#include "eonsim/solid.hpp"
#include "solid_constraints.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/regions.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "eonsim/checkpoint.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/solid_integrand.hpp"
#include "eonsim/field_layout.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
namespace eonsim {
namespace {
// Only accepted equilibria advance this path. Its parameter is dimensionless
// and independent of physical time, time integration history and checkpoints.
class StaticLoadPath {
    const SolidLoadControl& options;
    double accepted=0,increment;
    int count=0,retries=0;
public:
    explicit StaticLoadPath(const SolidLoadControl& control)
        :options(control),increment(control.initial_increment) {}
    double trial() const {
        if(count>=options.max_increments) throw StepRejected("Solid load_control exhausted max_increments before full load");
        const double target=accepted+increment;
        if(!(target>accepted)) throw StepRejected("Solid load increment cannot advance");
        return target>=1-32*std::numeric_limits<double>::epsilon()?1:target;
    }
    void accept(double factor,const NonlinearResult& result,double energy,bool log) {
        ++count;
        if(log) std::cout<<std::setprecision(16)<<"solid_load_step="<<count<<" load_factor="<<factor
            <<" increment="<<factor-accepted<<" load_energy="<<energy<<" iterations="<<result.iterations<<" residual="<<result.residual_norm<<'\n';
        accepted=factor;
        increment=std::min(options.maximum_increment,increment*options.growth);
        retries=0;
    }
    void reject(double factor,const StepRejected& error,bool log) {
        const double reduced=std::max(options.minimum_increment,(factor-accepted)*options.reduction);
        if(retries>=options.max_retries||!(accepted+reduced<factor&&accepted+reduced>accepted)) {
            std::ostringstream msg;
            msg<<std::setprecision(16)<<"Solid load retries exhausted (accepted_factor="<<accepted
               <<" attempted_factor="<<factor<<" retries="<<retries<<"): "<<error.what();
            throw StepRejected(msg.str());
        }
        increment=reduced;
        ++retries;
        if(log) std::cout<<std::setprecision(16)<<"solid_load_retry="<<retries<<" accepted_factor="<<accepted
            <<" attempted_factor="<<factor<<" next_increment="<<increment<<'\n';
    }
};

// Unknowns are (w,lambda), where u=w+lambda*lift and w has homogeneous
// constraints. The last rank owns lambda. Keep all physical global IDs and
// the original physical owned+ghost order outside the bordered system.
class SolidArcPath {
    using State=std::vector<double>;
    MPI_Comm comm;
    const MeshPartition& mesh;
    const AlgebraLayout& physical;
    const SolidArcLength& options;
    const bool owner;
    const std::size_t slot;
    const double weight;
    State lift,unit;
    bool ready=false;
    double slope=0,accepted=0,radius;
    double reference_force=0,force_unit=1;
    int count=0,retries=0;

    State unpack(const State& z) const {
        State u=z;
        u.erase(u.begin()+slot);
        for(std::size_t i=0;i<u.size();++i) u[i]+=z[slot]*lift[i];
        return u;
    }
    State pack(const State& u,double lambda) const {
        State z=u;
        for(std::size_t i=0;i<u.size();++i) z[i]-=lambda*lift[i];
        z.insert(z.begin()+slot,lambda);
        return z;
    }

    // g = (mean_nodes |du|^2 + (load_scale*dlambda)^2)/radius^2 - 1.
    // Only owned displacements contribute. PETSc sums the remote row, so no
    // collective is needed inside either the residual or the MatShell callback.
    void sphere(const State& u,const State& base,double dl,Vec r,Mat j,
                const State* direction=nullptr,double dl_direction=0) const {
        const double c=options.load_scale/radius;
        double value=0,derivative=0;
        State row(j?physical.owned:0);
        for(PetscInt i=0;i<physical.owned;++i) {
            const double d=(u[i]-base[i])/radius;
            const double a=2*weight*d/radius;
            value+=direction?a*(*direction)[i]:weight*d*d;
            if(j) { row[i]=a; derivative+=a*lift[i]; }
        }
        if(owner) {
            value+=direction?2*(c*dl)*c*dl_direction:(c*dl)*(c*dl)-1;
            derivative+=2*(c*dl)*c;
        }
        const auto id=physical.global;
        EONSIM_PETSC(VecSetValue(r,id,value,ADD_VALUES));
        if(j) {
            if(physical.owned) EONSIM_PETSC(MatSetValues(j,1,&id,physical.owned,
                physical.local_to_global.data(),row.data(),ADD_VALUES));
            EONSIM_PETSC(MatSetValue(j,id,id,derivative,ADD_VALUES));
        }
    }

    // Normalize the initial tangent, then each accepted physical secant.
    void normalize(State increment,double dl,double length) {
        if(!(length>0&&std::isfinite(length))) throw StepRejected("Invalid solid arc direction");
        for(auto& v:increment) v/=length;
        unit=std::move(increment);
        slope=dl/length;
        ready=true;
    }
public:
    SolidArcPath(MPI_Comm communicator,const MeshPartition& m,const AlgebraLayout& l,const SolidArcLength& arc,
                 const std::vector<PetscInt>& bc,const State& prescribed)
        :comm(communicator),mesh(m),physical(l),options(arc),owner(m.rank==m.ranks-1),
         slot(owner?std::size_t(l.owned):l.local_to_global.size()),weight(1./m.global_nodes),
         lift(l.local_to_global.size(),0),radius(arc.radius) {
        if(l.global==std::numeric_limits<PetscInt>::max())
            throw std::runtime_error("Arc-length border exceeds PETSc index range");
        for(std::size_t i=0;i<bc.size();++i) lift[bc[i]-l.begin]=prescribed[i];
        // A face/cell owner may need prescribed data from another rank.
        PetscOwner<Vec,VecDestroy> buffer;
        EONSIM_PETSC(VecCreateGhostWithArray(comm,l.owned,l.global,l.local_to_global.size()-l.owned,
            l.local_to_global.data()+l.owned,lift.data(),buffer.put()));
        EONSIM_PETSC(VecGhostUpdateBegin(buffer.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecGhostUpdateEnd(buffer.get(),INSERT_VALUES,SCATTER_FORWARD));
    }
    AlgebraLayout layout() const {
        auto l=physical;
        const auto id=l.global++;
        l.local_to_global.insert(l.local_to_global.begin()+slot,id);
        for(auto& n:owner?l.diagonal:l.off_diagonal) ++n;
        auto& rows=l.fields["arc_length"];
        if(owner) {
            ++l.owned;
            rows.push_back(id);
            l.diagonal.push_back(l.owned);
            l.off_diagonal.push_back(l.global-l.owned);
        }
        return l;
    }
    const State& lifting() const { return lift; }
    double force_weight() const { return 1./force_unit; }
    // Insert the extra K*lift term in the load column. The direct derivative
    // of the external force is inserted separately, even at lambda=0.
    void lift_column(Mat j,int n,const PetscInt* ids,const double* k,const double* local_lift) const {
        std::array<double,24> column{}; // 3 components, at most Hex8
        for(int i=0;i<n;++i) for(int b=0;b<n;++b) column[i]+=k[n*i+b]*local_lift[b];
        EONSIM_PETSC(MatSetValues(j,n,ids,1,&physical.global,column.data(),ADD_VALUES));
    }

    template<class Assemble,class Action>
    NonlinearResult correct(NonlinearSystem& system,const Config& config,const State& base,
                            const std::vector<PetscInt>& bc,const Assemble& assemble,
                            const Action& action,double& factor) {
        SolverConfig solver=config.solver;
        // Keep the dimensionless sphere constraint accurate when force
        // tolerances are loose. An explicit field tolerance takes precedence.
        if(solver.fields.empty()) {
            auto& t=solver.fields["structure"];
            t.absolute_tolerance=t.constraint_tolerance=solver.absolute_tolerance;
            t.relative_tolerance=solver.relative_tolerance;
        }
        if(!solver.fields.count("arc_length")) {
            auto& t=solver.fields["arc_length"];
            t.absolute_tolerance=std::min(1.e-10,solver.absolute_tolerance);
            t.relative_tolerance=solver.relative_tolerance;
        }
        const State zeros(bc.size(),0);
        NonlinearAssemblyPhases phases;
        if(!ready) {
            // At the stress-free origin solve K(0)*du + R_lambda(0)*dl = 0,
            // dl = 1. This initialization uses the same bordered graph as the
            // corrector, and avoids solving with K alone near a limit point.
            const auto tangent=[&](const State& z,Vec r) {
                action(base,unpack(z),r,0.,z[slot]);
                if(owner) EONSIM_PETSC(VecSetValue(r,physical.global,z[slot],ADD_VALUES));
            };
            const auto initial=[&](const State& z,Vec r,Mat j) {
                tangent(z,r);
                if(j) assemble(base,r,j,0.);
                if(owner) {
                    EONSIM_PETSC(VecSetValue(r,physical.global,-1.,ADD_VALUES));
                    if(j) {
                        // Preallocate the complete border on first assembly.
                        EONSIM_PETSC(MatSetValue(j,physical.global,physical.global,1.,ADD_VALUES));
                    }
                }
                if(j&&physical.owned) {
                    State row(physical.owned,0.);
                    EONSIM_PETSC(MatSetValues(j,1,&physical.global,physical.owned,
                        physical.local_to_global.data(),row.data(),ADD_VALUES));
                }
            };
            if(config.solid.matrix_free)
                phases.jacobian_action=[&](const State&,const State& h,Vec y){tangent(h,y);};
            // Start with dl=1 so that the initial structural field norm
            // includes the reference load. Starting at zero would force
            // absolute-only acceptance even for large SI force scales.
            auto guess=pack(base,0);
            guess[slot]=1;
            const auto start=system.solve(solver,guess,bc,zeros,initial,phases);
            // The initial free residual at dl=1 includes both external
            // forces and K*lift. Keep this reference even if the predictor
            // balances the loads to machine precision.
            for(const auto& field:start.field_residuals) if(field.name=="structure")
                reference_force=field.initial_rms*field.tolerance.residual_scale*std::sqrt(double(field.equation_rows));
            auto du=unpack(start.values);
            double local=0,global=0;
            for(PetscInt i=0;i<physical.owned;++i) local+=du[i]*du[i];
            collective::check(comm,MPI_Allreduce(&local,&global,1,MPI_DOUBLE,MPI_SUM,comm));
            if(!(global>0)) throw std::runtime_error("Solid arc_length requires a nonzero displacement or effective load");
            const double dl=start.values[slot];
            normalize(std::move(du),dl,std::hypot(std::sqrt(weight*global),options.load_scale*dl));
        }
        // Fix the force unit for this whole Newton solve, including line
        // searches. Scale the structural rows of R, J and Jv together.
        // Identity rows and the dimensionless sphere remain unchanged.
        const double predicted=accepted+radius*slope;
        const double magnitude=std::max(std::abs(accepted),std::abs(predicted));
        auto& structure=solver.fields.at("structure");
        if(config.solver.fields.count("structure")) {
            force_unit=structure.residual_scale;
            structure.residual_scale=1.; // already applied during assembly
        } else {
            force_unit=reference_force*magnitude;
            if(force_unit==0) force_unit=1.; // e.g. all displacements prescribed
        }
        if(!std::isfinite(force_unit)||!std::isfinite(force_weight()))
            throw StepRejected("Invalid solid arc force scale");
        auto predictor=base;
        for(std::size_t i=0;i<predictor.size();++i) predictor[i]+=radius*unit[i];
        const auto residual=[&](const State& z,Vec r,Mat j) {
            const auto u=unpack(z);
            assemble(u,r,j,z[slot]);
            sphere(u,base,z[slot]-accepted,r,j);
        };
        if(config.solid.matrix_free) phases.jacobian_action=[&](const State& z,const State& h,Vec y) {
            const auto u=unpack(z),v=unpack(h);
            action(u,v,y,z[slot],h[slot]);
            sphere(u,base,z[slot]-accepted,y,nullptr,&v,h[slot]);
        };
        auto result=system.solve(solver,pack(predictor,predicted),bc,zeros,residual,phases);
        factor=result.values[slot];
        result.values=unpack(result.values);
        result.raw_residual.erase(result.raw_residual.begin()+slot);
        // Boundary reactions and VTU momentum residuals use physical units.
        for(double& value:result.raw_residual) value*=force_unit;
        return result;
    }

    bool accept(const State& base,double factor,SolidResult& result,bool tagged) {
        const auto& u=result.nonlinear.values;
        const double dl=factor-accepted,c=options.load_scale;
        auto du=u;
        for(std::size_t i=0;i<du.size();++i) du[i]-=base[i];
        double local[6]{},sum[6]{};
        for(PetscInt i=0;i<physical.owned;++i) {
            local[0]+=du[i]*du[i];
            local[1]+=du[i]*unit[i];
            local[2]+=u[i]*u[i];
        }
        if(!tagged) for(std::size_t i=0;i<mesh.owned_nodes;++i) {
            const double x=mesh.nodes[i].position[0];
            if(std::abs(x-1)<1.e-12) { local[3]+=u[3*i]; local[4]+=1; }
            if(std::abs(x)<1.e-12) local[5]+=result.nonlinear.raw_residual[3*i];
        }
        collective::check(comm,MPI_Allreduce(local,sum,6,MPI_DOUBLE,MPI_SUM,comm));
        const double length=std::hypot(std::sqrt(weight*sum[0]),c*dl);
        if(!(weight*sum[1]+(c*dl)*(c*slope)>0))
            throw StepRejected("Solid arc corrector reversed the accepted path direction");
        const double error=std::abs(length/radius-1);
        // The collective field test already enforced g within its tolerance.
        if(!std::isfinite(error)) throw StepRejected("Nonfinite solid arc radius defect");
        normalize(std::move(du),dl,length);
        accepted=factor;
        result.arc_path.push_back({factor,radius,std::sqrt(weight*sum[2]),error,result.strain_energy,
            result.nonlinear.residual_norm,result.nonlinear.iterations,retries,
            sum[4]>0?sum[3]/sum[4]:0,sum[5]});
        ++count;
        if(mesh.rank==0) {
            std::cout<<std::setprecision(16)<<"solid_arc_step="<<count<<" load_factor="<<factor
                <<" radius="<<radius<<" displacement_rms="<<result.arc_path.back().displacement_rms;
            if(!tagged) std::cout<<" tip_displacement="<<result.arc_path.back().tip_displacement<<" reaction_x="<<sum[5];
            std::cout<<" arc_error="<<error<<" iterations="<<result.nonlinear.iterations
                <<" strain_energy="<<result.strain_energy<<" residual="<<result.nonlinear.residual_norm<<'\n';
        }
        radius=std::min(options.maximum_radius,radius*options.growth);
        retries=0;
        return count==options.steps;
    }
    void reject(const StepRejected& error) {
        if(!ready) throw StepRejected(std::string("Solid arc initial tangent failed: ")+error.what());
        const double reduced=std::max(options.minimum_radius,radius*options.reduction);
        if(retries>=options.max_retries||!(reduced<radius)) {
            std::ostringstream message;
            message<<"Solid arc retries exhausted (accepted_steps="<<count<<" load_factor="<<accepted
                   <<" radius="<<radius<<" retries="<<retries<<"): "<<error.what();
            throw StepRejected(message.str());
        }
        radius=reduced;
        ++retries;
        if(mesh.rank==0) std::cout<<std::setprecision(16)<<"solid_arc_retry="<<retries
            <<" accepted_steps="<<count<<" accepted_factor="<<accepted<<" next_radius="<<radius<<'\n';
    }
};

// Keep the local energy private until the full solve and recovery have succeeded.
struct SolidScaling {
    const std::vector<double>& scale;
    std::vector<double> energy;

    void prepare(const Config& config,const std::vector<const SolidMaterial*>& materials) {
        const auto& s=config.solid;
        if(!config.is(PhysicsModel::solid)||s.transient||s.arc_length||s.load_control||
           !config.checkpoint.empty()||!config.restart.empty())
            throw std::runtime_error("Scaled solid requires static solid without continuation or checkpoints");
        bool support=false,load=false;
        for(const auto& b:s.boundaries) {
            if(b.type==FluidBoundary::Type::follower_pressure||b.pressure_time||b.ramp_time!=0)
                throw std::runtime_error("Scaled solid requires fixed reference loads");
            if(b.type==FluidBoundary::Type::velocity) {
                support=true;
                for(int c:b.components) {
                    if(b.value.at(c)!=0) throw std::runtime_error("Scaled solid requires zero prescribed displacements");
                    for(int j=0;j<Space3::dimension;++j)
                        if(b.gradient[Space3::index(c,j)]!=0)
                            throw std::runtime_error("Scaled solid requires zero prescribed displacement gradients");
                }
            } else load=true;
        }
        if(!support||!load) throw std::runtime_error("Scaled solid requires explicit displacement and load boundaries");
        if(scale.size()!=materials.size()) throw std::runtime_error("Expected one Young modulus scale per local cell");
        for(std::size_t e=0;e<materials.size();++e) {
            if(materials[e]->law!=SolidLaw::linear) throw std::runtime_error("Scaled solid requires linear elasticity");
            const double young=materials[e]->young*scale[e];
            if(!(scale[e]>0&&young>0&&std::isfinite(young)))
                throw std::runtime_error("Scaled Young modulus must be finite and positive");
        }
        energy.resize(scale.size());
    }
};

SolidResult solve_solid_impl(MPI_Comm comm,const MeshPartition& mesh,const Config& config,SolidScaling* scaling)
{
    constexpr int components=Space3::dimension;
    const auto& s=config.solid;
    const bool bdf2=config.time_integration.scheme==TimeScheme::bdf2;
    const bool alpha=config.time_integration.scheme==TimeScheme::generalized_alpha;
    bool alpha_ready=false;
    if(bdf2&&!s.transient) throw std::runtime_error("BDF2 requires transient solid");
    if(alpha&&!s.transient) throw std::runtime_error("generalized_alpha requires transient solid");
    const bool tagged=!s.boundaries.empty();
    // Resolve tags once. Keep one coefficient set per region, even for a large mesh.
    const SolidMaterial fallback{s.young,s.poisson,s.density,s.law,s.coefficients};
    std::map<int,const SolidMaterial*> regions;
    for(const auto& r:s.regions) regions.emplace(r.first,&r.second);
    const auto materials=cell_materials(comm,mesh,regions,&fallback);
    const auto layout=make_field_layout(mesh,components,{{"structure",{0,1,2}}});
    MechanicsCells<SolidGeometry> batches;
    collective::local_stage(comm,"Solid reference geometry",[&] {
        if(scaling) scaling->prepare(config,materials);
        batches.prepare(mesh,[](auto tag,const auto& xyz) {
            return make_solid_geometry<decltype(tag)>(xyz);
        });
    });
    // Connectivity and the original material index stay together when a
    // mixed mesh is partitioned into batches. Gather only the requested field.
    const auto visit_cells=[&](auto&& work) {
        batches.visit([&](auto tag,std::size_t e,const auto& nodes,const auto& geometry) {
            using L=NodalLayout<decltype(tag),components>;
            const auto gather=[&](const auto& field) {
                using Value=typename std::decay_t<decltype(field)>::value_type;
                typename L::template State<Value> values;
                for(int a=0;a<L::nodes;++a) for(int c=0;c<components;++c)
                    values[L::dof(a,c)]=field[L::dof(nodes[a],c)];
                return values;
            };
            work(L{},geometry,*materials[e],gather,e);
        });
    };
    const auto parameters=[&](const SolidMaterial& m,std::size_t e,double rate_dt=0,double displacement_dt=0) {
        const double young=scaling?m.young*scaling->scale[e]:m.young;
        return SolidParameters{young,m.poisson,m.density,rate_dt,
            m.law,displacement_dt,&m.coefficients};
    };
    const auto boundary_plan=tagged?prepare_vector_boundaries(comm,mesh,layout,s.boundaries,components,false):FluidBoundaryPlan{};
    // Finite-strain laws already validate their deformed volumes. With a
    // current-area load even a small-strain cell needs a valid orientation:
    // the loaded face can translate through its opposite face without folding.
    const bool has_linear_follower=std::any_of(s.boundaries.begin(),s.boundaries.end(),[](const auto& b) {
        return b.type==FluidBoundary::Type::follower_pressure;
    })&&std::any_of(materials.begin(),materials.end(),[](const auto* m){return m->law==SolidLaw::linear;});
    const auto check_linear_volumes=[&](const std::vector<double>& d) {
        batches.visit([&](auto tag,std::size_t e,const auto& nodes,const auto&) {
            if(materials[e]->law!=SolidLaw::linear) return;
            using T=decltype(tag);
            std::array<Point,T::nodes> current{};
            for(int a=1;a<T::nodes;++a) for(int c=0;c<components;++c)
                current[a][c]=(mesh.nodes[nodes[a]].position[c]-mesh.nodes[nodes[0]].position[c])
                    +(d[components*nodes[a]+c]-d[components*nodes[0]+c]);
            try { validate_volume_geometry<T>(current); }
            catch(const std::runtime_error& error) {
                throw StepRejected(std::string("Invalid solid volume under follower pressure: ")+error.what());
            }
        });
    };
    std::vector<std::pair<PetscInt,double>> traction;
    std::vector<PetscInt> bc;
    if(!tagged) for(std::size_t n=0;n<mesh.owned_nodes;++n) for(int c=0;c<Space3::dimension;++c) {
        if(std::abs(mesh.nodes[n].position[c])<1e-12) bc.push_back(layout.local_to_global[components*n+c]);
    }
    std::vector<double> prescribed(bc.size(),0),displacement(layout.local_to_global.size(),0),velocity(displacement),acceleration(displacement);
    if(tagged) { for(const auto& c:boundary_plan.constraints) { bc.push_back(c.id); prescribed.push_back(c.value); } }
    if(!tagged) {
        int tags[6]{},global_tags[6]{};
        collective::local_stage(comm,"Solid block boundaries",[&] {
            visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
                const int t=face.physical_tag;
                if(t<1 || t>6) throw std::runtime_error("Solid block requires unit-cube tags 1..6");
                tags[t-1]=1;
                for(auto n:face.nodes) if(std::abs(mesh.nodes[n].position[(t-1)/2]-(t-1)%2)>1e-12)
                    throw std::runtime_error("Solid boundary tag/geometry mismatch");
                if(t!=2) return;
                for(std::size_t a=0;a<face.nodes.size();++a) {
                    double load=0;
                    for(const auto& q:rule) load-=s.traction*q.weight*q.value[a];
                    traction.emplace_back(layout.local_to_global[components*face.nodes[a]],load);
                }
            });
        });
        collective::check(comm,MPI_Allreduce(tags,global_tags,6,MPI_INT,MPI_MAX,comm));
        for(int v:global_tags) if(!v) throw std::runtime_error("Solid boundary missing");
    }
    if(config.restart.empty()) solid_detail::check_rigid_constraints(comm,mesh,layout,bc);
    SolidResult result;
    TimeHistory displacement_history(bdf2?displacement.size():0),velocity_history(bdf2?velocity.size():0);
    double previous_energy=0;
    std::vector<double> signature_parameters{double(s.law),s.young,s.poisson,s.density,s.traction,s.dt};
    append_solid_coefficients(signature_parameters,s.law,s.coefficients);
    for(const auto& [tag,m]:s.regions) {
        signature_parameters.insert(signature_parameters.end(),{double(tag),m.young,m.poisson,m.density,double(m.law)});
        append_solid_coefficients(signature_parameters,m.law,m.coefficients);
    }
    if(tagged) { FluidConfig f; f.boundaries=s.boundaries; const auto values=fluid_boundary_signature(f); signature_parameters.insert(signature_parameters.end(),values.begin(),values.end()); }
    if(bdf2) signature_parameters.insert(signature_parameters.end(),{20501.,2.});
    if(alpha) signature_parameters.insert(signature_parameters.end(),{20501.,3.,config.time_integration.rho_infinity});
    if(!config.time_control.events.empty()) {
        signature_parameters.push_back(20502.);
        signature_parameters.insert(signature_parameters.end(),config.time_control.events.begin(),config.time_control.events.end());
    }
    if(!config.time_control.step_sizes.empty()) {
        signature_parameters.insert(signature_parameters.end(),{20504.,double(config.time_control.step_sizes.size())});
        signature_parameters.insert(signature_parameters.end(),config.time_control.step_sizes.begin(),config.time_control.step_sizes.end());
    }
    const auto signature=state_signature(mesh,tagged?"solid_tagged":"solid",signature_parameters);
    int first=0;
    TimeStepper clock(s.dt,s.steps,config.time_control);
    if(!config.restart.empty()) {
        std::map<std::string,std::size_t> sizes{{"displacement",displacement.size()},
            {"velocity",velocity.size()},{"acceleration",acceleration.size()},{"energy",1}};
        if(bdf2) { sizes["previous_displacement"]=displacement.size(); sizes["previous_velocity"]=velocity.size(); sizes["time_metadata"]=1; }
        if(alpha) sizes["time_metadata"]=1;
        const auto saved=read_standalone_checkpoint(comm,config.time_integration.scheme,true,[&] {
            auto state=read_checkpoint(config.restart,mesh,signature,sizes);
            // Only velocity is prescribed during unloading. A corrupt support
            // displacement would otherwise persist through every later step.
            // Validate owned rows inside the collective restart error boundary.
            const auto field=config.solver.fields.find("structure");
            const bool custom=field!=config.solver.fields.end();
            const double scale=custom?field->second.constraint_scale:1.;
            const double limit=custom?field->second.constraint_tolerance:config.solver.absolute_tolerance;
            const auto check_support=[&](const char* name,bool displacement_field) {
                const auto& values=state.fields.at(name);
                for(std::size_t i=0;i<bc.size();++i) {
                    const auto row=bc[i]-layout.begin;
                    const double expected=displacement_field?prescribed[i]:0.;
                    if(std::abs(values.at(row)-expected)/scale>limit)
                        throw std::runtime_error(std::string("Invalid solid checkpoint support ")+name);
                }
            };
            check_support("displacement",true);
            check_support("velocity",false);
            // At step zero the previous fields are unused zero buffers.
            if(bdf2&&state.step>0) {
                check_support("previous_displacement",true);
                check_support("previous_velocity",false);
            }
            return state;
        });
        if((saved.step==0)!=(saved.time==0)||saved.step==std::numeric_limits<int>::max())
            throw std::runtime_error("Invalid solid checkpoint step/time");
        displacement=saved.fields.at("displacement"); velocity=saved.fields.at("velocity");
        acceleration=saved.fields.at("acceleration"); previous_energy=saved.fields.at("energy")[0]; first=saved.step+1;
        clock.restore(saved.step,saved.time,saved.next_dt,false,saved.time_correction);
        const bool needs_startup=saved.step==0||clock.at_event();
        if(bdf2) {
            displacement_history.previous=saved.fields.at("previous_displacement");
            velocity_history.previous=saved.fields.at("previous_velocity");
            const double previous_dt=saved.fields.at("time_metadata")[0];
            if(previous_dt<0||previous_dt>saved.time||(previous_dt==0)!=needs_startup)
                throw std::runtime_error("Invalid BDF2 solid checkpoint history step");
            displacement_history.previous_dt=velocity_history.previous_dt=previous_dt;
        }
        if(alpha) {
            const double ready=saved.fields.at("time_metadata")[0];
            if(ready!=(needs_startup?0.:1.)) throw std::runtime_error("Invalid alpha solid checkpoint history");
            alpha_ready=ready==1;
        }
        if(!clock.active(config.stop_after)) throw std::runtime_error("Restart must precede requested final step");
    }
    int step=first;
    std::optional<SolidArcPath> arc;
    if(s.arc_length) {
        if(s.transient||s.load_control) throw std::runtime_error("Arc length requires static mode without load_control");
        arc.emplace(comm,mesh,layout,*s.arc_length,bc,prescribed);
    }
    auto system=arc?NonlinearSystem(comm,arc->layout()):NonlinearSystem(comm,layout);
    console::StepTable table(config,clock,mesh.rank);
    std::optional<StaticLoadPath> loading;
    if(s.load_control) loading.emplace(*s.load_control);
    const bool log_load=mesh.rank==0&&!table.enabled();
    while(step==0 || (s.transient&&clock.active(config.stop_after))) {
        double factor=step==0&&loading?loading->trial():1;
        if(bdf2&&velocity_history.previous_dt>0) clock.next_dt=std::min(clock.next_dt,2*velocity_history.previous_dt);
        const double dt=step?clock.dt():0,time=clock.time+dt;
        const auto derivative=step?time_derivative(alpha?TimeScheme::backward_euler:config.time_integration.scheme,dt,velocity_history.previous_dt):TimeDerivative{};
        const bool alpha_step=alpha&&alpha_ready&&step;
        const AlphaStep alpha_map(step?dt:s.dt,config.time_integration.rho_infinity,true);
        const double integration_dt=alpha_step?alpha_map.effective_dt():derivative.effective_dt;
        const double displacement_dt=alpha_step?alpha_map.displacement_dt():integration_dt;
        auto effective_d=bdf2&&step?displacement_history.reference(displacement,derivative):std::vector<double>{};
        auto effective_v=bdf2&&step?velocity_history.reference(velocity,derivative):std::vector<double>{};
        if(alpha_step) {
            effective_d=displacement; effective_v=velocity;
            for(std::size_t i=0;i<displacement.size();++i) {
                effective_d[i]=alpha_map.displacement_reference(displacement[i],velocity[i],acceleration[i]);
                effective_v[i]=alpha_map.reference(velocity[i],acceleration[i]);
            }
        }
        const auto& reference_d=(bdf2&&step)||alpha_step?effective_d:displacement;
        const auto& reference_v=(bdf2&&step)||alpha_step?effective_v:velocity;
        try {
        // External residual at a given factor. The explicit load column
        // differentiates the factor at fixed physical displacement.
        const auto force_weight=[&] { return arc?arc->force_weight():1.; };
        const auto loads=[&](const std::vector<double>& x,Vec r,Mat j,double scale) {
            const auto insert=[&](int n,const PetscInt* ids,const double* unit) {
                std::array<double,12> values{};
                for(int i=0;i<n;++i) values[i]=scale*force_weight()*unit[i];
                EONSIM_PETSC(VecSetValues(r,n,ids,values.data(),ADD_VALUES));
                if(j&&arc) {
                    for(int i=0;i<n;++i) values[i]=force_weight()*unit[i];
                    EONSIM_PETSC(MatSetValues(j,n,ids,1,&layout.global,values.data(),ADD_VALUES));
                }
            };
            for(const auto& [id,load]:traction) insert(1,&id,&load);
            for(const auto& load:boundary_plan.loads) insert(load.dofs,load.ids.data(),load.residual.data());
            for(const auto& load:boundary_plan.followers) {
                auto pressure=load.evaluate(x,1.,j!=nullptr);
                insert(load.dofs,load.ids.data(),pressure.residual.data());
                if(!j) continue;
                for(int i=0;i<load.dofs*load.dofs;++i) pressure.tangent[i]*=scale*force_weight();
                EONSIM_PETSC(MatSetValues(j,load.dofs,load.ids.data(),load.dofs,load.ids.data(),pressure.tangent.data(),ADD_VALUES));
                if(arc) {
                    std::array<double,12> lift{};
                    for(int i=0;i<load.dofs;++i) lift[i]=arc->lifting()[3*load.nodes[i/3]+i%3];
                    arc->lift_column(j,load.dofs,load.ids.data(),pressure.tangent.data(),lift.data());
                }
            }
        };
        const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j,double scale) {
            if(step==0&&has_linear_follower) check_linear_volumes(x);
            const auto assemble_cells=[&](auto with_tangent) {
                constexpr bool tangent=decltype(with_tangent)::value;
                visit_cells([&](auto layout_tag,const auto& geometry,const auto& material,const auto& gather,std::size_t e) {
                    using L=decltype(layout_tag);
                    using State=typename L::template State<double>;
                    const auto ids=gather(layout.local_to_global);
                    auto local=solid_detail::evaluate<typename L::Topology,tangent>(
                        geometry,parameters(material,e,integration_dt,displacement_dt),gather(x),
                        step?gather(reference_d):State{},step?gather(reference_v):State{});
                    if(arc) {
                        for(auto& v:local.residual) v*=force_weight();
                        if constexpr(tangent) for(auto& v:local.tangent) v*=force_weight();
                    }
                    EONSIM_PETSC(VecSetValues(r,L::dofs,ids.data(),local.residual.data(),ADD_VALUES));
                    if constexpr(tangent) {
                        EONSIM_PETSC(MatSetValues(j,L::dofs,ids.data(),L::dofs,ids.data(),local.tangent.data(),ADD_VALUES));
                        if(arc) arc->lift_column(j,L::dofs,ids.data(),local.tangent.data(),gather(arc->lifting()).data());
                    }
                });
            };
            if(j) assemble_cells(std::true_type{});
            else assemble_cells(std::false_type{});
            if(step==0) loads(x,r,j,scale);
        };
        const auto action=[&](const auto& x,const auto& direction,Vec y,double scale,double dl) {
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t e) {
                using L=decltype(layout_tag);
                using State=typename L::template State<double>;
                const auto ids=gather(layout.local_to_global);
                auto action=solid_element_action(geometry,parameters(m,e,integration_dt,displacement_dt),
                    gather(x),gather(direction),step?gather(reference_d):State{});
                if(arc) for(auto& v:action) v*=force_weight();
                EONSIM_PETSC(VecSetValues(y,L::dofs,ids.data(),action.data(),ADD_VALUES));
            });
            if(step==0&&dl!=0) loads(x,y,nullptr,dl);
            if(step==0) for(const auto& load:boundary_plan.followers) {
                const auto action=load.action(x,direction,scale*force_weight());
                EONSIM_PETSC(VecSetValues(y,load.dofs,load.ids.data(),action.data(),ADD_VALUES));
            }
        };
        if(arc) result.nonlinear=arc->correct(system,config,displacement,bc,assemble,action,factor);
        else {
            NonlinearAssemblyPhases phases;
            if(s.matrix_free) phases.jacobian_action=[&](const auto& x,const auto& h,Vec y) {
                action(x,h,y,factor,0.);
            };
            auto step_values=step?std::vector<double>(prescribed.size(),0):prescribed;
            if(factor!=1) for(auto& value:step_values) value*=factor;
            result.nonlinear=system.solve(config.solver,step?velocity:displacement,bc,step_values,
                [&](const auto& x,Vec r,Mat j){assemble(x,r,j,factor);},phases);
        }
        // 所有未知量收敛后统一接受；回调从不修改这些历史。
        auto next_d=displacement,next_v=velocity,next_a=acceleration;
        if(step) {
            for(std::size_t n=0;n<displacement.size();++n) {
                const double stage=result.nonlinear.values[n];
                next_a[n]=alpha_step?alpha_map.endpoint_rate(velocity[n],acceleration[n],stage):(stage-reference_v[n])/integration_dt;
                const double stage_d=reference_d[n]+displacement_dt*stage;
                next_d[n]=alpha_step?alpha_map.endpoint(displacement[n],stage_d):stage_d;
                next_v[n]=alpha_step?alpha_map.endpoint(velocity[n],stage):stage;
            }
        } else next_d=result.nonlinear.values;
        double local[2]{},energy[2]{};
        collective::trial_stage<StepRejected>(comm,"Solid endpoint energy",[&] {
            if(step&&has_linear_follower) check_linear_volumes(next_d);
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t e) {
                using L=decltype(layout_tag);
                const auto stored=solid_detail::evaluate<typename L::Topology,false>(
                    geometry,parameters(m,e),gather(next_d),{},{}).strain_energy;
                local[0]+=stored;
                if(scaling) scaling->energy[e]=stored;
                const auto v=gather(next_v);
                double kinetic=0;
                for(int a=0;a<L::nodes;++a) for(int i=0;i<components;++i) for(int b=0;b<L::nodes;++b)
                    kinetic+=.5*solid_mass(geometry,m.density,a,b)*v[L::dof(a,i)]*v[L::dof(b,i)];
                local[1]+=kinetic;
            });
        });
        collective::check(comm,MPI_Allreduce(local,energy,2,MPI_DOUBLE,MPI_SUM,comm));
        result.strain_energy=energy[0]; result.kinetic_energy=energy[1];
        const double total=energy[0]+energy[1];
        if(!std::isfinite(total)||energy[0]<-1e-12||energy[1]<-1e-12) throw StepRejected("Invalid solid energy");
        // BE has monotone physical energy for the unloaded problem. BDF2's
        // stability is in a history-dependent norm, not this instantaneous sum.
        if(step && !bdf2 && !alpha && total>previous_energy+1e-9*std::max(1.,previous_energy))
            throw StepRejected("Unloaded BE solid gained energy");
        if(arc&&!arc->accept(displacement,factor,result,tagged)) {
            displacement=std::move(next_d);
            continue;
        }
        if(step==0&&loading) {
            loading->accept(factor,result.nonlinear,energy[0],log_load);
            if(factor<1) {
                displacement=std::move(next_d);
                continue;
            }
        }
        if(bdf2&&step) { displacement_history.commit(displacement,dt); velocity_history.commit(velocity,dt); }
        displacement=std::move(next_d); velocity=std::move(next_v); acceleration=std::move(next_a);
        if(alpha&&step) alpha_ready=true;
        previous_energy=total;
        if(step) clock.accept();
        if(bdf2&&clock.at_event()) displacement_history.previous_dt=velocity_history.previous_dt=0;
        if(alpha&&clock.at_event()) alpha_ready=false;
        if(!config.checkpoint.empty()) {
            Checkpoint saved{step,{{"displacement",displacement},{"velocity",velocity},{"acceleration",acceleration},{"energy",{total}}},clock.time,clock.next_dt,clock.correction()};
            if(bdf2) {
                saved.fields["previous_displacement"]=displacement_history.previous;
                saved.fields["previous_velocity"]=velocity_history.previous;
                saved.fields["time_metadata"]={velocity_history.previous_dt};
            }
            if(alpha) saved.fields["time_metadata"]={alpha_ready?1.:0.};
            write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
        }
        if(table.enabled())
            table.row(dt,
                {result.nonlinear.iterations,result.nonlinear.linear_iterations,result.nonlinear.residual_norm},
                {{"Strain E",energy[0]},{"Kinetic E",energy[1]}});
        else if(mesh.rank==0) std::cout << std::setprecision(16) << "solid_step=" << step << " time=" << time
            << " evaluation_time=" << (alpha_step?time-(1-alpha_map.p.alpha_f)*dt:time)
            << " strain_energy=" << energy[0] << " kinetic_energy=" << energy[1]
            << " total_energy=" << total << " residual=" << result.nonlinear.residual_norm
            << " time_order=" << (step?(alpha_step?2:derivative.order):0) << '\n';
        step=clock.step+1;
        } catch(const StepRejected& error) {
            if(step==0) {
                if(arc) { arc->reject(error); continue; }
                if(!loading) throw;
                loading->reject(factor,error,log_load);
                continue;
            }
            clock.reject(error.what());
            if(table.enabled()) table.retry(error.what());
            else if(mesh.rank==0) std::cout << "step_retry=" << clock.retries << " time=" << clock.time << " next_dt=" << clock.next_dt << '\n';
        }
    }
    const auto stage_residual=result.nonlinear.raw_residual;
    auto output_acceleration=acceleration;
    if(alpha) {
        // The generalized-alpha history acceleration is algorithmic; for
        // gamma!=1/2 it is not a second-order endpoint physical acceleration.
        // Recover the latter from M*a+f_int(d)=0 at the accepted endpoint.
        const auto assemble_acceleration=[&](const std::vector<double>& x,Vec r,Mat j) {
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t e) {
                using L=decltype(layout_tag);
                const auto ids=gather(layout.local_to_global);
                const auto trial=gather(x);
                auto residual=solid_detail::evaluate<typename L::Topology,false>(geometry,parameters(m,e),gather(displacement),{},{}).residual;
                typename L::template Matrix<double> matrix{};
                for(int a=0;a<L::nodes;++a) for(int b=0;b<L::nodes;++b) for(int c=0;c<components;++c) {
                    const double mass=solid_mass(geometry,m.density,a,b);
                    const auto row=L::dof(a,c),col=L::dof(b,c);
                    residual[row]+=mass*trial[col];
                    matrix[L::matrix(row,col)]+=mass;
                }
                EONSIM_PETSC(VecSetValues(r,L::dofs,ids.data(),residual.data(),ADD_VALUES));
                if(j) EONSIM_PETSC(MatSetValues(j,L::dofs,ids.data(),L::dofs,ids.data(),matrix.data(),ADD_VALUES));
            });
        };
        NonlinearAssemblyPhases phases;
        if(s.matrix_free) phases.jacobian_action=[&](const auto&,const auto& direction,Vec y) {
            visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t) {
                using L=decltype(layout_tag);
                const auto ids=gather(layout.local_to_global);
                const auto v=gather(direction);
                typename L::template State<double> action{};
                for(int a=0;a<L::nodes;++a) for(int b=0;b<L::nodes;++b) {
                    const double mass=solid_mass(geometry,m.density,a,b);
                    for(int c=0;c<components;++c) action[L::dof(a,c)]+=mass*v[L::dof(b,c)];
                }
                EONSIM_PETSC(VecSetValues(y,L::dofs,ids.data(),action.data(),ADD_VALUES));
            });
        };
        const auto endpoint=system.solve(config.solver,acceleration,bc,std::vector<double>(bc.size(),0),assemble_acceleration,phases);
        output_acceleration=endpoint.values;
        result.nonlinear.raw_residual=endpoint.raw_residual;
    }
    if(tagged) {
        // 每标签依次存面积、位移积分、速度积分、反力；尾部为去重后的总支座反力。
        constexpr int width=1+3*Space3::dimension;
        const auto total_offset=width*s.boundaries.size();
        std::vector<double> local(total_offset+Space3::dimension,0),global(local.size());
        for(std::size_t i=0;i<s.boundaries.size();++i) {
            const auto& b=s.boundaries[i];
            auto* sum=local.data()+width*i;
            // Reuse the exact reference-face moments prepared with the loads.
            for(const auto& m:boundary_plan.moments) if(m.tag==b.tag) {
                sum[0]+=m.weight;
                for(int c=0;c<components;++c) {
                    const auto dof=components*m.node+c;
                    sum[1+c]+=m.weight*displacement[dof];
                    sum[1+components+c]+=m.weight*velocity[dof];
                }
            }
            // 面由单元 owner 积分；反力由节点 owner 求和，不能沿面遍历重复计边缘节点。
            if(b.type==FluidBoundary::Type::velocity) for(std::size_t n=0;n<mesh.owned_nodes;++n) {
                const auto& tags=mesh.node_boundary_tags[n];
                if(std::find(tags.begin(),tags.end(),b.tag)!=tags.end()) for(int c:b.components)
                    sum[1+2*Space3::dimension+c]+=result.nonlinear.raw_residual[components*n+c];
            }
        }
        for(const auto& c:boundary_plan.constraints) {
            const auto dof=c.id-layout.begin;
            local[total_offset+dof%Space3::dimension]+=result.nonlinear.raw_residual[dof];
        }
        collective::check(comm,MPI_Allreduce(local.data(),global.data(),static_cast<int>(global.size()),MPI_DOUBLE,MPI_SUM,comm));
        for(double v:global) if(!std::isfinite(v)) throw std::runtime_error("Nonfinite solid boundary diagnostic");
        for(std::size_t i=0;i<s.boundaries.size();++i) {
            const auto& b=s.boundaries[i];
            const auto* sum=global.data()+width*i;
            if(!(sum[0]>0)) throw std::runtime_error("Invalid solid boundary area");
            SolidBoundarySummary summary;
            summary.tag=b.tag; summary.reference_area=sum[0];
            for(int c=0;c<Space3::dimension;++c) {
                summary.mean_displacement[c]=sum[1+c]/sum[0];
                summary.mean_velocity[c]=sum[1+Space3::dimension+c]/sum[0];
                summary.reaction[c]=sum[1+2*Space3::dimension+c];
            }
            if(b.type==FluidBoundary::Type::velocity) for(int c:b.components) summary.constrained[c]=true;
            result.boundaries.push_back(summary);
        }
        for(int c=0;c<Space3::dimension;++c) result.support_reaction[c]=global[total_offset+c];
    } else {
    double local[3]{},global[3]{};
    double tip=0,global_tip=0;
    for(std::size_t n=0;n<mesh.owned_nodes;++n) {
        for(int c=0;c<Space3::dimension;++c) {
            const double exact=(arc?result.arc_path.back().load_factor:1)*s.traction/s.young*(c==0?1:-s.poisson)*mesh.nodes[n].position[c];
            local[0]=std::max(local[0],std::abs(displacement[components*n+c]-exact));
        }
        if(std::abs(mesh.nodes[n].position[0])<1e-12) local[1]+=result.nonlinear.raw_residual[components*n];
        if(std::abs(mesh.nodes[n].position[0]-1)<1e-12) { tip+=displacement[components*n]; local[2]+=1; }
    }
    MPI_Allreduce(local,global,1,MPI_DOUBLE,MPI_MAX,comm);
    MPI_Allreduce(local+1,global+1,2,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(&tip,&global_tip,1,MPI_DOUBLE,MPI_SUM,comm);
    result.displacement_error=global[0]; result.reaction_x=global[1]; result.tip_displacement=global[2]>0?global_tip/global[2]:0;
    }
    result.fields={{"displacement",Space3::dimension,displacement},{"velocity",Space3::dimension,velocity},{"acceleration",Space3::dimension,output_acceleration},
                   {"momentum_residual",Space3::dimension,result.nonlinear.raw_residual}};
    if(alpha) {
        result.fields.push_back({"algorithmic_acceleration",Space3::dimension,acceleration});
        result.fields.push_back({"stage_momentum_residual",Space3::dimension,stage_residual});
    }
    if(s.cell_fields) collective::local_stage(comm,"Solid cell field recovery",[&] {
        auto& fields=result.cell_fields;
        fields={{"cauchy_stress",9,{}},{"strain",9,{}},{"von_mises",1,{}},{"jacobian",1,{}},
                {"min_jacobian",1,{}},{"strain_energy_density",1,{}}};
        for(auto& f:fields) f.values.resize(batches.size()*f.components);
        visit_cells([&](auto layout_tag,const auto& geometry,const auto& m,const auto& gather,std::size_t e) {
            using L=decltype(layout_tag);
            const auto q=solid_detail::cell_response<typename L::Topology>(geometry,parameters(m,e),gather(displacement));
            std::copy(q.stress.begin(),q.stress.end(),fields[0].values.begin()+9*e);
            std::copy(q.strain.begin(),q.strain.end(),fields[1].values.begin()+9*e);
            fields[2].values[e]=q.von_mises;
            fields[3].values[e]=q.jacobian;
            fields[4].values[e]=q.min_jacobian;
            fields[5].values[e]=q.energy;
        });
    });
    return result;
}
} // namespace

SolidResult solve_solid(MPI_Comm comm,const MeshPartition& mesh,const Config& config) {
    return solve_solid_impl(comm,mesh,config,nullptr);
}

SolidResult solve_scaled_solid(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
                               const std::vector<double>& young_scale,std::vector<double>& cell_energy) {
    SolidScaling scaling{young_scale,{}};
    auto result=solve_solid_impl(comm,mesh,config,&scaling);
    cell_energy=std::move(scaling.energy);
    return result;
}
} // namespace eonsim
