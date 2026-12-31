#include "eonsim/vem3d.hpp"
#include "vem3d_interface.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace eonsim::vem3d {
namespace {

// The reference coordinates and support masks do not change during solve().
// PETSc retains this space with the assembled P through numerical updates.
void configure_gamg(MPI_Comm comm,const Partition& mesh,NonlinearAssemblyPhases& phases,
                    PetscInt scalar_faces=0,bool normal=false) {
    phases.after_jacobian=[comm,&mesh,scalar_faces,normal](const std::vector<double>&,Mat p) {
        MatNullSpace existing=nullptr;
        EONSIM_PETSC(MatGetNearNullSpace(p,&existing));
        if(existing) return;
        EONSIM_PETSC(MatSetBlockSize(p,normal?1:3));

        // Translate and scale positions to avoid coordinate-origin dependent
        // loss of rank. Empty ranks participate without duplicating ghosts.
        // q vanishes for every affine motion, since X_c is the mean of
        // the corners. Only the original vertex triples carry rigid modes.
        const PetscInt n=mesh.layout.owned/3-scalar_faces;
        std::array<double,6> bounds;
        bounds.fill(std::numeric_limits<double>::lowest());
        for(PetscInt a=0;a<n;++a) for(int i=0;i<3;++i) {
            const double x=mesh.nodes[a].x[i];
            bounds[i]=std::max(bounds[i],x);
            bounds[3+i]=std::max(bounds[3+i],-x);
        }
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,bounds.data(),6,MPI_DOUBLE,MPI_MAX,comm));
        Vec3 center{};
        double radius=0.;
        for(int i=0;i<3;++i) {
            center[i]=.5*bounds[i]-.5*bounds[3+i];
            radius=std::max(radius,.5*bounds[i]+.5*bounds[3+i]);
        }
        if(!(radius>0&&std::isfinite(radius))) throw std::runtime_error("Invalid gamg reference extent");

        std::array<PetscOwner<Vec,VecDestroy>,6> vectors;
        std::array<Vec,6> basis{};
        PetscInt count=0;
        for(int k=0;k<6;++k) {
            EONSIM_PETSC(MatCreateVecs(p,vectors[k].put(),nullptr));
            Vec v=vectors[k].get();
            PetscScalar* entries;
            EONSIM_PETSC(VecGetArrayWrite(v,&entries));
            if(scalar_faces) std::fill_n(entries+3*n,scalar_faces,0.);
            for(PetscInt a=0;a<n;++a) {
                const auto& node=mesh.nodes[a];
                Vec3 motion{};
                if(k<3) motion[k]=1.;
                else {
                    // e_i cross (X - center)
                    const int j=(k+1)%3,l=(k+2)%3;
                    motion[j]=-(node.x[l]-center[l])/radius;
                    motion[l]= (node.x[j]-center[j])/radius;
                }
                for(int i=0;i<3;++i) entries[3*a+i]=node.mask[i]?0.:motion[i];
            }
            EONSIM_PETSC(VecRestoreArrayWrite(v,&entries));
            // Supports can remove a translation or make a rotation dependent.
            // Reorthogonalize the remaining modes in the global owned norm.
            PetscReal original,norm;
            EONSIM_PETSC(VecNorm(v,NORM_2,&original));
            for(int pass=0;pass<2&&count;++pass) {
                std::array<PetscScalar,6> dots{};
                EONSIM_PETSC(VecMDot(v,count,basis.data(),dots.data()));
                for(PetscInt i=0;i<count;++i) dots[i]=-dots[i];
                EONSIM_PETSC(VecMAXPY(v,count,dots.data(),basis.data()));
            }
            EONSIM_PETSC(VecNorm(v,NORM_2,&norm));
            if(norm<=1.e-12*original) continue;
            EONSIM_PETSC(VecScale(v,1./norm));
            basis[count++]=v;
        }
        if(!count&&normal) return; // Only scalar face corrections may be free.
        if(!count) throw std::runtime_error("No unconstrained gamg displacement modes");
        PetscOwner<MatNullSpace,MatNullSpaceDestroy> space;
        EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_FALSE,count,basis.data(),space.put()));
        EONSIM_PETSC(MatSetNearNullSpace(p,space.get()));
    };
}

using Frames=std::vector<NormalKinematics>;

struct Element {
    Projection geometry;
    std::vector<PetscInt> dofs;
    const Material* material=nullptr; // borrowed for solve(), fixed before Newton

    std::vector<NormalFace> traces;
    struct MovingTrace {
        std::size_t frame; // partition-local, shared between incident cells
        Vec3 load;         // carried only by the first cell on the owner
    };
    std::vector<MovingTrace> moving;

    // Centers follow the original corners in the sorted local element.
    // Overwrite from left to right: no unread xyz triple can be clobbered.
    void pull(double* data,std::size_t stride,bool pressure,const Frames& frames) const {
        const auto at=[&](std::size_t i)->double& {return data[i*stride];};
        std::size_t removed=0;
        for(std::size_t a=0;a<traces.size();++a) {
            const auto& face=traces[a];
            const auto* map=face.follower?&frames[moving[a].frame]:nullptr;
            double normal=0.;
            const auto start=3*face.center;
            for(int c=0;c<3;++c) {
                const double f=at(start+c);
                if(map) {
                    normal+=map->normal[c]*f;
                    for(std::size_t j=0;j<face.corners.size();++j) for(int d=0;d<3;++d)
                        at(3*face.corners[j]+d)+=map->jacobian[j][3*c+d]*f;
                } else {
                    normal+=face.normal[c]*f;
                    for(int corner:face.corners) at(3*corner+c)+=f/face.corners.size();
                }
            }
            at(start-removed)=normal;
            removed+=2;
        }
        if(pressure) at(dofs.size()-1)=at(dofs.size()-1+removed);
    }

    // The force conjugate to the physical center includes pressure and
    // the dead load. Its tangential part need not vanish at equilibrium.
    std::vector<Vec3> center_forces(std::vector<double>& f,double factor) const {
        std::vector<Vec3> forces(moving.size());
        for(std::size_t a=0;a<moving.size();++a) for(int c=0;c<3;++c) {
            auto& value=f[3*traces[a].center+c];
            value-=factor*moving[a].load[c];
            forces[a][c]=value;
        }
        return forces;
    }

    void pull_force(std::vector<double>& f,const Frames& frames) const {
        if(traces.empty()) return;
        pull(f.data(),1,true,frames);
        f.resize(dofs.size());
    }

    // Scatter one face's D(T^T)[direction] f. Only the original corner
    // rows and this face amplitude participate. Pressure is independent.
    template<class Add>
    void curvature(std::size_t a,const Frames& frames,const Vec3& force,
                   const std::vector<Vec3>& du,double dq,std::vector<Vec3>& out,Add add) const {
        const auto& face=traces[a];
        std::fill(out.begin(),out.end(),Vec3{});
        const double q=frames[moving[a].frame].geometric(force,du,dq,out);
        for(std::size_t j=0;j<out.size();++j) for(int c=0;c<3;++c)
            add(3*face.corners[j]+c,out[j][c]);
        add(3*face.center-2*a,q);
    }

    void add_geometric_action(std::vector<double>& action,const Frames& frames,
                              const std::vector<Vec3>& forces,const Cell& cell,
                              const std::vector<double>& increment,const std::vector<double>& direction,
                              const std::vector<PetscInt>& slot) const {
        for(std::size_t a=0;a<moving.size();++a) {
            const auto& f=traces[a];
            std::vector<Vec3> du(f.corners.size()),out(du.size());
            for(std::size_t j=0;j<du.size();++j)
                std::copy_n(increment.data()+3*cell.nodes[f.corners[j]],3,du[j].begin());
            curvature(a,frames,forces[a],du,direction[slot[cell.nodes[f.center]]],out,
                      [&](std::size_t row,double value){action[row]+=value;});
        }
    }

    // T^T K T for the assembled Newton matrix or the displacement
    // metric. Only Newton's exact tangent includes the force Hessian.
    void pull_matrix(std::vector<double>& k,bool pressure,const Frames& frames,
                     const std::vector<Vec3>& forces) const {
        if(traces.empty()) return;
        const auto n=dofs.size()-(pressure?0:1),full=n+2*traces.size();
        for(std::size_t i=0;i<full;++i) pull(k.data()+i*full,1,pressure,frames);
        for(std::size_t j=0;j<n;++j) pull(k.data()+j,full,pressure,frames);
        for(std::size_t i=1;i<n;++i)
            for(std::size_t j=0;j<n;++j) k[i*n+j]=k[i*full+j];
        k.resize(n*n);
        if(!pressure) return;
        for(std::size_t a=0;a<moving.size();++a) {
            const auto& f=traces[a];
            std::vector<Vec3> du(f.corners.size()),out(du.size());
            const auto column=[&](std::size_t j,double dq) {
                curvature(a,frames,forces[a],du,dq,out,
                          [&](std::size_t row,double value){k[row*n+j]+=value;});
            };
            for(std::size_t j=0;j<du.size();++j) for(int c=0;c<3;++c) {
                du[j][c]=1.;
                column(3*f.corners[j]+c,0.);
                du[j][c]=0.;
            }
            column(3*f.center-2*a,1.);
        }
    }

    Response response(const std::vector<Vec3>& u,bool tangent) const {
        const auto& m=*material;
        return evaluate(geometry,u,m.young,m.poisson,m.law,tangent,m.coefficients);
    }
};

std::vector<Vec3> gather(const Cell& cell,const std::vector<double>& u) {
    std::vector<Vec3> local(cell.nodes.size());
    for(std::size_t a=0;a<cell.nodes.size();++a)
        std::copy_n(u.data()+3*cell.nodes[a],3,local[a].begin());
    return local;
}

void report(MPI_Comm comm,const Problem& problem,const std::vector<Element>& plan,
            const NonlinearResult& result,Step& state) {
    const auto& mesh=problem.mesh;
    const bool pinned=problem.options.pressure_pin>=0;
    double local[4]={},sum[4]={};
    const double inf=std::numeric_limits<double>::infinity();
    double minima[2]={inf,inf},constraint=0;
    collective::local_stage(comm,"VEM3D accepted fields",[&] {
        state.reaction.resize(state.displacement.size());
        state.jacobian.resize(mesh.cells.size());
        if(problem.options.boundary_volume) {
            state.boundary_jacobian.resize(mesh.cells.size());
            state.min_fan_jacobian.resize(mesh.cells.size());
        }
        state.min_jacobian.resize(mesh.cells.size());
        state.pressure.resize(mesh.cells.size());
        state.fiber_stretch.resize(mesh.cells.size());
        state.sheet_stretch.resize(mesh.cells.size());
        state.cauchy.resize(mesh.cells.size()*9);
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            const auto& el=plan[e];
            const auto& m=*el.material;
            const auto u=gather(mesh.cells[e],state.displacement);
            auto r=problem.options.incompressible
                ?evaluate_incompressible(el.geometry,u,state.pressure[e],m.young,m.law,false,m.coefficients)
                :el.response(u,false);
            if(problem.options.incompressible)
                constraint=std::max(constraint,std::abs(r.force.back())/el.geometry.volume);
            minima[0]=std::min(minima[0],r.min_jacobian);
            state.min_jacobian[e]=r.min_jacobian;
            state.jacobian[e]=r.jacobian;
            if(problem.options.boundary_volume) {
                state.boundary_jacobian[e]=1.-r.force.back()/el.geometry.volume;
                state.min_fan_jacobian[e]=r.min_fan_jacobian;
                minima[1]=std::min(minima[1],r.min_fan_jacobian);
            }
            state.pressure[e]=r.pressure;
            if(pinned) {
                // Each cell occurs on exactly one rank. Include the pinned
                // cell in the measure, even though its algebraic row is fixed.
                local[2]+=el.geometry.volume*r.pressure;
                local[3]+=el.geometry.volume;
            }
            state.fiber_stretch[e]=r.fiber_stretch;
            state.sheet_stretch[e]=r.sheet_stretch;
            std::copy(r.cauchy.begin(),r.cauchy.end(),state.cauchy.begin()+9*e);
            local[0]+=r.energy;
        }
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
            const auto& node=mesh.nodes[i];
            const bool owned=i<std::size_t(mesh.layout.owned/3);
            for(int c=0;c<3;++c) {
                const auto d=3*i+c;
                state.reaction[d]=node.mask[c]?result.raw_residual[d]:0.;
                if(owned) local[1]+=.5*node.mass*state.velocity[d]*state.velocity[d];
                if(!std::isfinite(state.reaction[d])||!std::isfinite(state.acceleration[d]))
                    throw std::runtime_error("Non-finite VEM3D nodal field");
            }
        }
    });
    collective::check(comm,MPI_Allreduce(local,sum,pinned?4:2,MPI_DOUBLE,MPI_SUM,comm));
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,minima,problem.options.boundary_volume?2:1,MPI_DOUBLE,MPI_MIN,comm));
    state.min_j=minima[0];
    if(problem.options.boundary_volume) state.min_j_fan=minima[1];
    for(double x:sum) if(!std::isfinite(x)) throw std::runtime_error("Non-finite VEM3D field integral");
    if(pinned) {
        if(!(sum[3]>0.)) throw std::runtime_error("Invalid VEM3D reference volume");
        state.pressure_mean=sum[2]/sum[3];
        if(!std::isfinite(state.pressure_mean)) throw std::runtime_error("Non-finite VEM3D pressure mean");
    }
    if(problem.options.incompressible) {
        // A pressure gauge replaces a potentially redundant equation. Never
        // accept a step that violates that cell's original constraint.
        collective::check(comm,MPI_Allreduce(&constraint,&state.volume_constraint,1,MPI_DOUBLE,MPI_MAX,comm));
        if(!(state.volume_constraint<=1.e-9))
            throw std::runtime_error("Incompressible volume constraint failed; check loading and pressure_pin");
    }
    state.strain=sum[0];
    state.kinetic=sum[1];
    state.residual=result.residual_norm;
    state.iterations=result.iterations;
    state.linear_iterations=result.linear_iterations;
    state.rejections=result.domain_rejections;
    state.matrix_free_actions=result.matrix_free_actions;
    state.diagonal_updates=result.diagonal_updates;
}

// Rank-local order [owned displacement, owned cell pressure, ghost displacement].
// Only the displacement numbering needs a prefix shift across subdomains.
// COO includes the structural pressure diagonal, whose numerical value is zero.
Step solve_incompressible(MPI_Comm comm,const Problem& problem,std::vector<Element>& plan,Interface& contact,
                          Step state,std::vector<PetscInt> fixed,const SolverConfig& solver,
                          const std::function<void(const Step&)>& accepted) {
    const auto& o=problem.options;
    const auto& mesh=problem.mesh;
    const auto& l=mesh.layout;
    const auto cells=plan.size();
    int rank=0,ranks=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    // The geometric partition and VTK always store xyz. In each owner's
    // sorted node list, appended centers form a suffix, so the three prefix
    // sums also locate ghost scalars without a global numbering table.
    const auto first=l.global/3-o.internal_face_nodes;
    const auto is_face=[&](int i){return o.normal_enrichment&&mesh.ids[i]>=first;};
    PetscInt owned_faces=0;
    for(PetscInt i=0;i<l.owned/3;++i) if(is_face(i)) ++owned_faces;
    const PetscInt nu=l.owned-2*owned_faces;
    using Counts=std::array<long long,3>;
    const Counts mine{l.owned,static_cast<long long>(cells),owned_faces};
    std::vector<Counts> prefix(ranks+1);
    collective::check(comm,MPI_Allgather(mine.data(),3,MPI_LONG_LONG_INT,prefix[1].data(),
                                        3,MPI_LONG_LONG_INT,comm));
    for(int k=0;k<ranks;++k) for(int j=0;j<3;++j) prefix[k+1][j]+=prefix[k][j];
    const auto total_u=l.global-2*prefix.back()[2];
    if(prefix.back()[0]!=l.global||prefix.back()[2]!=(o.normal_enrichment?o.internal_face_nodes:0)||
       prefix.back()[1]>std::numeric_limits<PetscInt>::max()-total_u)
        throw std::runtime_error("Invalid VEM3D mixed layout size");
    if(o.pressure_pin>=prefix.back()[1]) throw std::invalid_argument("pressure_pin outside mesh");
    AlgebraLayout mixed;
    const bool exact_contact=o.contact.penalty&&!o.gamg;
    std::vector<double> scale,trial,increment,initial,prescribed;
    std::vector<PetscInt> rows,columns,slot;
    std::vector<const NormalFace*> trace;
    collective::local_stage(comm,"VEM3D independent pressure layout",[&] {
        const auto renumber=[&](PetscInt d)->PetscInt {
            const auto end=std::upper_bound(prefix.begin(),prefix.end(),d,
                         [](PetscInt row,const Counts& start){return row<start[0];});
            const auto& begin=*(end-1);
            const auto first_center=(*end)[0]-3*((*end)[2]-begin[2]);
            const auto row=d<first_center?d:first_center+(d-first_center)/3;
            return static_cast<PetscInt>(row-2*begin[2]+begin[1]);
        };
        mixed.begin=l.begin-2*prefix[rank][2]+prefix[rank][1];
        mixed.global=total_u+prefix.back()[1];
        mixed.owned=nu+static_cast<PetscInt>(cells);
        auto& displacements=mixed.fields["displacement"];
        auto& pressure=mixed.fields["pressure"];
        auto& ids=mixed.local_to_global;
        for(PetscInt j=0;j<mixed.owned;++j) {
            ids.push_back(mixed.begin+j);
            (j<nu?displacements:pressure).push_back(ids.back());
        }
        if(o.normal_enrichment) {
            trace.resize(mesh.nodes.size());
            for(const auto& f:problem.normal_faces) trace.at(f.center)=&f;
            slot.resize(trace.size());
        }
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
            const bool center=is_face(i);
            const auto base=renumber(l.local_to_global[3*i]);
            if(o.normal_enrichment) {
                if(center!=bool(trace[i])) throw std::runtime_error("Incomplete shared normal face layout");
                slot[i]=3*i<std::size_t(l.owned)?base-mixed.begin:static_cast<PetscInt>(ids.size());
            }
            if(3*i>=std::size_t(l.owned)) for(int c=0;c<(center?1:3);++c) ids.push_back(base+c);
        }
        if(o.contact.penalty) {
            auto contact_rows=l.local_to_global;
            for(auto& d:contact_rows) d=renumber(d);
            contact.set_equations(std::move(contact_rows));
        }
        for(auto& d:fixed) d=renumber(d);
        std::vector<bool> assigned(o.follower_enrichment?mesh.nodes.size():0);
        for(std::size_t e=0;e<cells;++e) {
            auto& el=plan[e];
            if(el.material->poisson!=.5)
                throw std::invalid_argument("incompressible requires poisson = 0.5");
            // p = (E/h) q. Use a congruent scaling so q has length units
            // and both residual blocks have force units, without a penalty.
            const double s=el.material->young/std::cbrt(el.geometry.volume);
            if(!(s>0&&std::isfinite(s))) throw std::invalid_argument("Invalid pressure scale");
            scale.push_back(s);
            if(o.normal_enrichment) {
                const auto& nodes=mesh.cells[e].nodes;
                el.dofs.clear();
                for(std::size_t a=0;a<nodes.size();++a) {
                    const int i=nodes[a];
                    if(!trace[i]) {
                        if(!el.traces.empty()) throw std::runtime_error("Noncanonical face numbering");
                        for(int c=0;c<3;++c) el.dofs.push_back(ids[slot[i]+c]);
                        continue;
                    }
                    auto f=*trace[i];
                    f.center=static_cast<int>(a);
                    for(int& corner:f.corners) {
                        const auto it=std::find(nodes.begin(),nodes.end(),corner);
                        if(it==nodes.end()||trace[corner]) throw std::runtime_error("Missing face corner");
                        corner=static_cast<int>(it-nodes.begin());
                    }
                    if(o.follower_enrichment) {
                        // One incident cell on the center owner carries the
                        // entire load, in both the residual and its Hessian.
                        const auto frame=static_cast<std::size_t>(trace[i]-problem.normal_faces.data());
                        const bool loaded=3*i<l.owned&&!assigned[i];
                        el.moving.push_back({frame,loaded?mesh.nodes[i].load:Vec3{}});
                        assigned[i]=true;
                    }
                    el.traces.push_back(std::move(f));
                    el.dofs.push_back(ids[slot[i]]);
                }
            } else for(auto& d:el.dofs) d=renumber(d);
            el.dofs.push_back(pressure[e]);
            if(mesh.cells[e].id==o.pressure_pin) fixed.push_back(pressure[e]);
            if(exact_contact) continue;
            // GAMG sees two uncoupled SPD blocks. The pressure mass never
            // contributes to the exact saddle residual or its derivative.
            const auto end=el.dofs.end()-(o.gamg?1:0);
            for(auto j=el.dofs.begin();j!=end;++j) {
                rows.insert(rows.end(),end-el.dofs.begin(),*j);
                columns.insert(columns.end(),el.dofs.begin(),end);
            }
            if(o.gamg) {
                rows.push_back(pressure[e]);
                columns.push_back(pressure[e]);
            }
        }
        initial.resize(ids.size());
        prescribed.resize(fixed.size());
        trial.resize(l.local_to_global.size());
        if(o.matrix_free) increment.resize(trial.size());
        state.pressure.resize(cells);
        state.pressure_dofs=static_cast<PetscInt>(prefix.back()[1]);
    });
    // The direct baseline needs off-body couplings, including candidates
    // which are initially inactive and may belong to a different rank.
    PetscOwner<Mat,MatDestroy> pattern;
    if(exact_contact) {
        PetscOwner<Mat,MatDestroy> graph;
        EONSIM_PETSC(MatCreate(comm,graph.put()));
        EONSIM_PETSC(MatSetSizes(graph.get(),mixed.owned,mixed.owned,mixed.global,mixed.global));
        EONSIM_PETSC(MatSetType(graph.get(),MATPREALLOCATOR));
        EONSIM_PETSC(MatSetUp(graph.get()));
        collective::local_stage(comm,"VEM3D mixed contact graph",[&] {
            for(const auto& el:plan) {
                const PetscInt n=static_cast<PetscInt>(el.dofs.size());
                EONSIM_PETSC(MatSetValues(graph.get(),n,el.dofs.data(),n,el.dofs.data(),nullptr,ADD_VALUES));
            }
            contact.seed(graph.get());
        });
        EONSIM_PETSC(MatAssemblyBegin(graph.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(graph.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatCreate(comm,pattern.put()));
        EONSIM_PETSC(MatSetSizes(pattern.get(),mixed.owned,mixed.owned,mixed.global,mixed.global));
        EONSIM_PETSC(MatSetType(pattern.get(),MATAIJ));
        EONSIM_PETSC(MatPreallocatorPreallocate(graph.get(),PETSC_TRUE,pattern.get()));
    }
    using Storage=NonlinearSystem::Storage;
    const auto split=o.normal_enrichment?Storage::mixed_gamg_scalar:Storage::mixed_gamg;
    NonlinearSystem system(comm,mixed,std::move(pattern),o.gamg?split:Storage::assembled);
    if(!exact_contact) system.set_jacobian_coo(rows,columns);
    std::vector<PetscInt>().swap(rows);
    std::vector<PetscInt>().swap(columns);
    // A failed line-search trial must not change the base point of a
    // later Krylov action. Keep separate frames and fields for the two.
    Frames current,frozen;
    std::vector<double> frozen_u;
    std::vector<std::vector<Vec3>> frozen_forces;
    if(o.follower_enrichment) collective::local_stage(comm,"VEM3D follower buffers",[&] {
        current.resize(problem.normal_faces.size());
        if(o.matrix_free) {
            frozen.resize(current.size());
            frozen_u.resize(trial.size());
            frozen_forces.resize(cells);
        }
    });
    // Every pressure is local. An owned center can still depend on
    // remote corners. Classify the complete trace before reading its q.
    enum class Phase { all, owned, halo };
    struct Work { std::vector<std::size_t> cells,faces; };
    Work owned,halo;
    const std::size_t local_nodes=l.owned/3;
    if(o.matrix_free_overlap) collective::local_stage(comm,"VEM3D mixed overlap plan",[&] {
        const auto local=[&](int i){return std::size_t(i)<local_nodes;};
        for(std::size_t e=0;e<cells;++e) {
            const auto& nodes=mesh.cells[e].nodes;
            (std::all_of(nodes.begin(),nodes.end(),local)?owned:halo).cells.push_back(e);
        }
        for(std::size_t a=0;a<problem.normal_faces.size();++a) {
            const auto& f=problem.normal_faces[a];
            const bool ready=local(f.center)&&std::all_of(f.corners.begin(),f.corners.end(),local);
            (ready?owned:halo).faces.push_back(a);
        }
    });
    const auto unpack=[&](const std::vector<double>& x,std::vector<double>& u,Frames& frames,
                          bool direction=false,Phase phase=Phase::all) {
        if(!o.normal_enrichment) {
            if(phase!=Phase::halo) std::copy_n(x.begin(),l.owned,u.begin());
            if(phase!=Phase::owned) std::copy(x.begin()+mixed.owned,x.end(),u.begin()+l.owned);
            return;
        }
        const auto end=phase==Phase::owned?local_nodes:trace.size();
        for(std::size_t i=phase==Phase::halo?local_nodes:0;i<end;++i) if(!trace[i])
            std::copy_n(x.begin()+slot[i],3,u.begin()+3*i);
        const auto& list=phase==Phase::owned?owned.faces:halo.faces;
        const auto count=phase==Phase::all?problem.normal_faces.size():list.size();
        for(std::size_t k=0;k<count;++k) {
            const auto a=phase==Phase::all?k:list[k];
            const auto& face=problem.normal_faces[a];
            const auto q=x[slot[face.center]];
            if(!face.follower) {
                for(int c=0;c<3;++c) {
                    double value=face.normal[c]*q;
                    for(int i:face.corners) value+=u[3*i+c]/face.corners.size();
                    u[3*face.center+c]=value;
                }
                continue;
            }
            std::vector<Vec3> corner(face.corners.size());
            for(std::size_t j=0;j<corner.size();++j)
                std::copy_n(u.data()+3*face.corners[j],3,corner[j].begin());
            Vec3 value;
            if(direction) value=frames[a].push(corner,q);
            else {
                std::vector<Vec3> X;
                X.reserve(corner.size());
                for(int i:face.corners) X.push_back(mesh.nodes[i].x);
                try {
                    frames[a]=NormalKinematics(X,corner,q);
                } catch(const std::domain_error& error) {
                    throw StepRejected("VEM3D face center "+std::to_string(mesh.ids[face.center])+": "+error.what());
                }
                value=frames[a].displacement;
            }
            std::copy(value.begin(),value.end(),u.begin()+3*face.center);
        }
    };
    NonlinearAssemblyPhases phases;
    if(o.gamg) configure_gamg(comm,mesh,phases,owned_faces,o.normal_enrichment);
    // Refresh even on iterations that reuse the assembled preconditioner.
    // Only the unprojected center forces are needed for the curvature term.
    if(o.matrix_free&&o.follower_enrichment) phases.prepare_jacobian_action=[&](const auto& base) {
        unpack(base,frozen_u,frozen);
        const double factor=double(phases.step)/o.steps;
        for(std::size_t e=0;e<cells;++e) {
            const auto& el=plan[e];
            if(el.moving.empty()) continue;
            const auto& m=*el.material;
            try {
                auto r=evaluate_incompressible(el.geometry,gather(mesh.cells[e],frozen_u),scale[e]*base[nu+e],
                                               m.young,m.law,false,m.coefficients);
                frozen_forces[e]=el.center_forces(r.force,factor);
            } catch(const std::domain_error& error) {
                throw StepRejected("VEM3D follower force: "+std::string(error.what()));
            }
        }
    };
    const auto apply=[&](const auto& base,const auto& direction,Vec out,Phase phase) {
        // The base is complete before either callback. Hold the lifted
        // owned direction until the ghost update fills the remaining slots.
        if(!o.follower_enrichment&&phase!=Phase::halo) unpack(base,trial,current);
        const auto& at=o.follower_enrichment?frozen_u:trial;
        unpack(direction,increment,frozen,true,phase);
        const auto& list=phase==Phase::owned?owned.cells:halo.cells;
        const auto count=phase==Phase::all?cells:list.size();
        for(std::size_t k=0;k<count;++k) {
            const auto e=phase==Phase::all?k:list[k];
            const auto& el=plan[e];
            const auto& m=*el.material;
            const auto& cell=mesh.cells[e];
            auto action=apply_incompressible_tangent(el.geometry,gather(cell,at),scale[e]*base[nu+e],
                        gather(cell,increment),scale[e]*direction[nu+e],m.young,m.law,m.coefficients);
            el.pull_force(action,frozen);
            if(o.follower_enrichment)
                el.add_geometric_action(action,frozen,frozen_forces[e],cell,increment,direction,slot);
            action.back()*=scale[e];
            EONSIM_PETSC(VecSetValues(out,static_cast<PetscInt>(el.dofs.size()),el.dofs.data(),
                                      action.data(),ADD_VALUES));
        }
        // Contact may reference off-body ghosts. Apply it exactly once.
        if(phase!=Phase::owned) contact.apply_tangent(at,state.displacement,increment,out,1.);
    };
    if(o.matrix_free) {
        phases.jacobian_action=[&](const auto& x,const auto& v,Vec y){apply(x,v,y,Phase::all);};
        if(o.matrix_free_overlap) {
            phases.jacobian_action_owned=[&](const auto& x,const auto& v,Vec y){apply(x,v,y,Phase::owned);};
            phases.jacobian_action_halo=[&](const auto& x,const auto& v,Vec y){apply(x,v,y,Phase::halo);};
        }
    }
    for(int step=1;step<=o.steps;++step) {
        phases.step=step;
        const double factor=double(step)/o.steps;
        for(std::size_t i=0;i<fixed.size();++i) {
            auto d=fixed[i]-mixed.begin;
            prescribed[i]=d<nu?factor*mesh.nodes[d/3].fixed[d%3]:0.;
        }
        const auto assemble=[&](const std::vector<double>& x,Vec residual,Mat jacobian) {
            unpack(x,trial,current);
            auto* entries=jacobian?system.jacobian_coo_values():nullptr;
            for(std::size_t e=0;e<cells;++e) {
                const auto& el=plan[e];
                const auto& m=*el.material;
                const auto& cell=mesh.cells[e];
                Response r;
                try {
                    r=evaluate_incompressible(el.geometry,gather(cell,trial),scale[e]*x[nu+e],
                                              m.young,m.law,jacobian&&!o.gamg,m.coefficients);
                } catch(const std::domain_error& error) {
                    throw StepRejected("VEM3D cell "+std::to_string(cell.id)+": "+error.what());
                }
                const auto n=el.dofs.size();
                const auto forces=el.center_forces(r.force,factor);
                el.pull_force(r.force,current);
                r.force.back()*=scale[e];
                EONSIM_PETSC(VecSetValues(residual,static_cast<PetscInt>(n),el.dofs.data(),r.force.data(),ADD_VALUES));
                if(jacobian&&o.gamg) {
                    // Reference metric with mu=E/3 and longitudinal modulus
                    // E. For p=(E/h)q the matching pressure mass is
                    // V(E/h)^2/E = E h. Both blocks exclude contact.
                    auto metric=evaluate(el.geometry,std::vector<Vec3>(cell.nodes.size()),
                                         m.young*(5./6.),.25,SolidLaw::linear,true);
                    el.pull_matrix(metric.tangent,false,current,forces);
                    entries=std::copy(metric.tangent.begin(),metric.tangent.end(),entries);
                    *entries++=m.young*std::cbrt(el.geometry.volume);
                } else if(jacobian) {
                    el.pull_matrix(r.tangent,true,current,forces);
                    for(std::size_t i=0;i+1<n;++i) {
                        r.tangent[i*n+n-1]*=scale[e];
                        r.tangent[(n-1)*n+i]*=scale[e];
                    }
                    if(exact_contact) {
                        const PetscInt count=static_cast<PetscInt>(n);
                        EONSIM_PETSC(MatSetValues(jacobian,count,el.dofs.data(),count,el.dofs.data(),
                                                  r.tangent.data(),ADD_VALUES));
                    } else entries=std::copy(r.tangent.begin(),r.tangent.end(),entries);
                }
            }
            contact.assemble(trial,state.displacement,residual,exact_contact?jacobian:nullptr,1.);
            for(PetscInt d=0;d<l.owned;d+=3) {
                auto load=mesh.nodes[d/3].load;
                for(auto& v:load) v*=-factor;
                const auto i=d/3;
                if(o.normal_enrichment&&trace[i]) {
                    if(o.follower_enrichment) continue; // carried by one incident element
                    // Body loads are accumulated on the owner in physical
                    // xyz. Distribute once, including to remote corners.
                    const auto& f=*trace[i];
                    const double q=std::inner_product(load.begin(),load.end(),f.normal.begin(),0.);
                    EONSIM_PETSC(VecSetValues(residual,1,&mixed.local_to_global[slot[i]],&q,ADD_VALUES));
                    for(double& v:load) v/=f.corners.size();
                    for(int j:f.corners)
                        EONSIM_PETSC(VecSetValues(residual,3,&mixed.local_to_global[slot[j]],load.data(),ADD_VALUES));
                } else EONSIM_PETSC(VecSetValues(residual,3,&mixed.local_to_global[d],load.data(),ADD_VALUES));
            }
        };
        auto result=system.solve(solver,initial,fixed,prescribed,assemble,phases);
        if(o.follower_enrichment) collective::local_stage(comm,"VEM3D accepted mixed displacement",[&] {
            unpack(result.values,trial,current);
        });
        else unpack(result.values,trial,current);
        state.displacement.swap(trial);
        // Reaction output follows the original displacement-only numbering.
        if(o.normal_enrichment) {
            std::vector<double> physical(state.displacement.size());
            for(std::size_t i=0;i<trace.size();++i) if(!trace[i])
                std::copy_n(result.raw_residual.begin()+slot[i],3,physical.begin()+3*i);
            result.raw_residual.swap(physical);
        } else result.raw_residual.erase(result.raw_residual.begin()+l.owned,result.raw_residual.begin()+mixed.owned);
        initial.swap(result.values);
        for(std::size_t e=0;e<cells;++e) state.pressure[e]=scale[e]*initial[nu+e];
        state.index=step;
        state.time=factor;
        report(comm,problem,plan,result,state);
        // trial now contains the previous accepted displacement. Commit slip
        // only after all volume constraints (including a pinned cell) pass.
        contact.accept(state,trial);
        if(accepted) collective::local_stage(comm,"VEM3D mixed output",[&]{accepted(state);});
    }
    return state;
}
} // namespace

PressureRank enriched_pressure_rank(const Problem& problem) {
    const auto& mesh=problem.mesh;
    const auto& o=problem.options;
    if(!o.incompressible||o.formulation!=Formulation::sfvem_adaptive||o.internal_face_nodes<=0)
        throw std::invalid_argument("Pressure rank requires enrich_internal_faces and at least one shared face");
    if(mesh.layout.owned!=mesh.layout.global||mesh.cells.empty()||mesh.ids.size()!=mesh.nodes.size())
        throw std::invalid_argument("Pressure rank requires the complete mesh on one rank");
    const auto first=mesh.layout.global/3-o.internal_face_nodes;
    // Each free center supplies three columns of B supported on just two
    // pressure rows. Nonzero opposite fluxes imply p_L=p_R
    // for any pressure in the kernel. Join only verified face neighbors.
    struct Flux {
        Vec3 sum{};
        double scale=0;
        int cell=-1,uses=0;
    };
    std::vector<Flux> flux(mesh.nodes.size());
    std::vector<const NormalFace*> trace;
    if(o.normal_enrichment) {
        trace.resize(mesh.nodes.size());
        for(const auto& f:problem.normal_faces) trace.at(f.center)=&f;
    }
    std::vector<int> parent(mesh.cells.size());
    std::iota(parent.begin(),parent.end(),0);
    const auto root=[&](int i) {
        while(parent[i]!=i) {
            parent[i]=parent[parent[i]];
            i=parent[i];
        }
        return i;
    };
    constexpr double tol=1.e-11;
    int checked=0;
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const auto& cell=mesh.cells[e];
        std::vector<Vec3> x;
        x.reserve(cell.nodes.size());
        for(int i:cell.nodes) x.push_back(mesh.nodes.at(i).x);
        // Validate the actual adaptive projection and discard it immediately.
        // At the reference state the constant gradient gives B for all laws.
        const auto g=project(x,cell.faces,o.formulation,o.max_order,true);
        for(std::size_t a=0;a<cell.nodes.size();++a) {
            const int i=cell.nodes[a];
            auto& f=flux[i];
            if(!f.uses) f.cell=static_cast<int>(e);
            ++f.uses;
            auto b=g.gradient[a];
            for(int c=0;c<3;++c) {
                b[c]*=g.volume;
                f.sum[c]+=b[c];
            }
            const double norm=std::hypot(b[0],b[1],b[2]);
            f.scale+=norm;
            if(!std::isfinite(f.scale)) throw std::runtime_error("Nonfinite reference pressure coupling");
            if(mesh.ids[i]<first) continue;
            if(!(norm>0)||mesh.nodes[i].mask!=std::array<int,3>{}||f.uses>2)
                throw std::runtime_error("Expected an unconstrained shared face center with nonzero flux");
            // A scalar center can probe only its normal component. The
            // corner-mean terms cancel in B^T 1 by the paired-flux check.
            if(o.normal_enrichment&&(!trace[i]||
               !(std::abs(std::inner_product(b.begin(),b.end(),trace[i]->normal.begin(),0.))>tol*norm)))
                throw std::runtime_error("Vanishing reference normal pressure coupling");
            if(f.uses==2) {
                if(f.cell==static_cast<int>(e)||std::hypot(f.sum[0],f.sum[1],f.sum[2])>tol*f.scale)
                    throw std::runtime_error("Unbalanced enriched face flux");
                parent[root(f.cell)]=root(static_cast<int>(e));
                ++checked;
            }
        }
    }
    if(checked!=o.internal_face_nodes) throw std::runtime_error("Incomplete enriched face graph");
    // A single body may have no pressure gauge when some normal traction
    // is known. Test each component's remaining constant before any pin.
    std::vector<bool> constant(parent.size(),true);
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const int body=root(static_cast<int>(e));
        for(int i:mesh.cells[e].nodes) {
            const auto& f=flux[i];
            if(root(f.cell)!=body) throw std::runtime_error("Bodies share vertices outside the face graph");
            for(int c=0;c<3;++c) if(!mesh.nodes[i].mask[c]&&std::abs(f.sum[c])>tol*f.scale)
                constant[body]=false;
        }
    }
    PressureRank result;
    for(std::size_t i=0;i<parent.size();++i) if(parent[i]==static_cast<int>(i)) {
        ++result.components;
        if(constant[i]) ++result.constant_modes;
    }
    result.rank=static_cast<int>(mesh.cells.size())-result.constant_modes;
    return result;
}

Step solve(MPI_Comm comm,const Problem& problem,const std::function<void(const Step&)>& accepted) {
    const auto& o=problem.options;
    const auto& mesh=problem.mesh;
    const auto& layout=mesh.layout;
    const auto count=layout.local_to_global.size();
    const double dt=o.dt;
    if(o.matrix_free_overlap&&(!o.matrix_free||!o.incompressible))
        throw std::invalid_argument("matrix_free_overlap requires matrix_free and incompressible");
    if(o.min_fan_jacobian!=-1.&&!(o.boundary_volume&&o.min_fan_jacobian>=0.&&o.min_fan_jacobian<1.))
        throw std::invalid_argument("min_fan_jacobian requires boundary_volume and a value in [0,1)");
    if(o.boundary_volume&&(!o.incompressible||o.formulation!=Formulation::sfvem_adaptive))
        throw std::invalid_argument("boundary_volume requires incompressible and sfvem_adaptive");
    if(o.follower_enrichment&&(!o.normal_enrichment||!o.incompressible||o.formulation!=Formulation::sfvem_adaptive))
        throw std::invalid_argument("Follower faces require normal incompressible adaptive SFVEM");
    if(o.incompressible&&(!o.mixed_pressure||o.jacobi||dt))
        throw std::invalid_argument("incompressible requires mixed statics without scalar Jacobi");
    if(o.gamg&&(!o.matrix_free||o.jacobi||(!o.incompressible&&(o.contact.penalty||o.search_distance))))
        throw std::invalid_argument("gamg requires matrix_free and, for contact, incompressible");
    if(o.jacobi&&!o.matrix_free) throw std::invalid_argument("Jacobi diagonal requires matrix_free");
    if(o.matrix_free&&o.formulation==Formulation::standard)
        throw std::invalid_argument("matrix_free requires SFVEM");
    if(o.mixed_pressure&&o.formulation==Formulation::standard)
        throw std::invalid_argument("mixed_pressure requires SFVEM");
    // Dynamic unknown = a_{n+1}. This avoids subtracting two almost identical
    // displacements and dividing the difference by dt² at small time steps.
    const double du=dt?.25*dt*dt:1.;
    Step state;
    Interface contact(comm,problem);
    const Material uniform{o.law,o.young,o.poisson,0.,o.coefficients};
    std::vector<Element> plan;
    std::vector<PetscInt> fixed;
    std::vector<double> prescribed,predictor,u;
    collective::local_stage(comm,"VEM3D reference geometry",[&] {
        state.displacement.assign(count,0.);
        state.contact.assign(count,0.);
        state.velocity.resize(count);
        state.acceleration.resize(count);
        predictor.resize(count);
        u.resize(count);
        state.projection_order.reserve(mesh.cells.size());
        plan.reserve(mesh.cells.size());
        for(const auto& cell:mesh.cells) {
            Element e;
            if(mesh.materials.empty()&&cell.material_id!=0)
                throw std::invalid_argument("Missing VEM3D material table");
            e.material=mesh.materials.empty()?&uniform:&mesh.materials.at(cell.material_id);
            if(o.boundary_volume&&e.material->law==SolidLaw::linear)
                throw std::invalid_argument("boundary_volume requires finite-strain materials");
            if(o.follower_enrichment&&e.material->law==SolidLaw::linear)
                throw std::invalid_argument("follower requires finite-strain materials");
            std::vector<Vec3> x;
            for(int i:cell.nodes) {
                x.push_back(mesh.nodes[i].x);
                for(int c=0;c<3;++c) e.dofs.push_back(layout.local_to_global[3*i+c]);
            }
            try {
                e.geometry=project(x,cell.faces,o.formulation,o.max_order,o.mixed_pressure,
                                   o.boundary_volume,o.min_fan_jacobian);
            } catch(const std::runtime_error& error) {
                throw std::runtime_error("VEM3D cell "+std::to_string(cell.id)+": "+error.what());
            }
            state.projection_order.push_back(e.geometry.order);
            plan.push_back(std::move(e));
        }
    });
    // Both sides can carry a nonzero initial pressure. Assemble their
    // balanced nodal forces before recovering free initial accelerations.
    contact.accept(state,state.displacement);
    collective::local_stage(comm,"VEM3D initial state",[&] {
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
            const auto& node=mesh.nodes[i];
            // Stress free reference state. Initial inertia balances all dead
            // loads and any initial penetration, on free components only.
            for(int c=0;c<3;++c) {
                const auto d=3*i+c;
                if(node.mask[c]&&d<std::size_t(layout.owned)) fixed.push_back(layout.local_to_global[d]);
                if(dt&&!node.mask[c]) {
                    state.velocity[d]=node.velocity[c];
                    state.acceleration[d]=(node.load[c]+state.contact[d])/node.mass;
                    if(!std::isfinite(state.acceleration[d])) throw std::runtime_error("Invalid initial acceleration");
                }
            }
        }
        prescribed.resize(fixed.size());
    });
    SolverConfig solver;
    solver.maximum_iterations=o.max_iterations;
    solver.absolute_tolerance=1.e-10;
    solver.relative_tolerance=1.e-10;
    if(o.incompressible)
        return solve_incompressible(comm,problem,plan,contact,std::move(state),std::move(fixed),solver,accepted);
    using Storage=NonlinearSystem::Storage;
    NonlinearSystem system(comm,layout,{},o.jacobi?Storage::vector_jacobi:o.gamg?Storage::gamg:Storage::assembled);
    // Map either a residual trial or the frozen Newton state through the
    // same Newmark predictor. A line search can overwrite the scratch u.
    const auto displacement_at=[&](const std::vector<double>& x)->const std::vector<double>& {
        if(!dt) return x;
        for(std::size_t i=0;i<count;++i) u[i]=predictor[i]+du*x[i];
        return u;
    };
    NonlinearAssemblyPhases phases;
    if(o.gamg) configure_gamg(comm,mesh,phases);
    // NonlinearSystem selects MatShell + FGMRES with either assembled P
    // or a distributed diagonal. It supplies synchronized state and direction,
    // sums off-rank contributions and replaces the constrained rows.
    if(o.matrix_free) phases.jacobian_action=[&](const std::vector<double>& base,
                                                const std::vector<double>& direction,Vec out) {
        const auto& frozen=displacement_at(base);
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            const auto& cell=mesh.cells[e];
            const auto& el=plan[e];
            const auto& m=*el.material;
            auto action=apply_tangent(el.geometry,gather(cell,frozen),gather(cell,direction),
                                      m.young,m.poisson,m.law,m.coefficients);
            if(dt) for(double& v:action) v*=du;
            EONSIM_PETSC(VecSetValues(out,static_cast<PetscInt>(el.dofs.size()),el.dofs.data(),
                                     action.data(),ADD_VALUES));
        }
        contact.apply_tangent(frozen,state.displacement,direction,out,du);
        // For an acceleration increment, J v = du K v + M v. Shared
        // nodal masses are already summed and belong to the owner once.
        if(dt) for(PetscInt d=0;d<layout.owned;d+=3) {
            Vec3 inertia{};
            for(int c=0;c<3;++c) inertia[c]=mesh.nodes[d/3].mass*direction[d+c];
            EONSIM_PETSC(VecSetValues(out,3,&layout.local_to_global[d],inertia.data(),ADD_VALUES));
        }
    };
    for(int step=0;step<o.steps;++step) {
        phases.step=step+1;
        const double factor=dt?1.:double(step+1)/o.steps;
        if(dt) for(std::size_t i=0;i<count;++i)
            predictor[i]=state.displacement[i]+dt*state.velocity[i]+du*state.acceleration[i];
        for(std::size_t i=0;i<fixed.size();++i) {
            const auto d=fixed[i]-layout.begin;
            prescribed[i]=factor*mesh.nodes[d/3].fixed[d%3];
        }
        const auto assemble=[&](const std::vector<double>& x,Vec residual,Mat jacobian,Vec diagonal=nullptr) {
            const auto& trial=displacement_at(x);
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                const auto& el=plan[e];
                const auto* ids=el.dofs.data();
                const auto n=static_cast<PetscInt>(el.dofs.size());
                Response r;
                std::vector<double> diag;
                try {
                    auto local=gather(mesh.cells[e],trial);
                    if(diagonal) {
                        const auto& m=*el.material;
                        diag=tangent_diagonal(el.geometry,local,m.young,m.poisson,m.law,m.coefficients,&r.force);
                    } else r=el.response(local,jacobian!=nullptr);
                } catch(const std::domain_error& error) {
                    // SNES drains remote insertions and rejects this trial collectively.
                    throw StepRejected("VEM3D cell "+std::to_string(mesh.cells[e].id)+": "+error.what());
                }
                EONSIM_PETSC(VecSetValues(residual,n,ids,r.force.data(),ADD_VALUES));
                if(diagonal) {
                    if(dt) for(auto& entry:diag) entry*=du;
                    EONSIM_PETSC(VecSetValues(diagonal,n,ids,diag.data(),ADD_VALUES));
                } else if(jacobian) {
                    if(dt) for(auto& entry:r.tangent) entry*=du;
                    EONSIM_PETSC(MatSetValues(jacobian,n,ids,n,ids,r.tangent.data(),ADD_VALUES));
                }
            }
            contact.assemble(trial,state.displacement,residual,jacobian,du,diagonal);
            // Dead loads and lumped inertia were integrated before partitioning.
            for(PetscInt d=0;d<layout.owned;d+=3) {
                const auto& node=mesh.nodes[d/3];
                const auto* ids=&layout.local_to_global[d];
                const double mass=dt?node.mass:0.;
                Vec3 rhs{};
                for(int c=0;c<3;++c) rhs[c]=mass*x[d+c]-factor*node.load[c];
                EONSIM_PETSC(VecSetValues(residual,3,ids,rhs.data(),ADD_VALUES));
                if(diagonal&&mass) {
                    const Vec3 lumped{mass,mass,mass};
                    EONSIM_PETSC(VecSetValues(diagonal,3,ids,lumped.data(),ADD_VALUES));
                } else if(jacobian&&mass) {
                    const double block[9]={mass,0,0,0,mass,0,0,0,mass};
                    EONSIM_PETSC(MatSetValues(jacobian,3,ids,3,ids,block,ADD_VALUES));
                }
            }
        };
        if(o.jacobi) phases.residual_and_diagonal=[assemble](const auto& x,Vec residual,Vec diagonal) {
            assemble(x,residual,nullptr,diagonal);
        };
        auto result=system.solve(solver,dt?state.acceleration:state.displacement,fixed,prescribed,assemble,phases);
        state.displacement.swap(u); // keep previous accepted coordinates for friction
        if(dt) {
            for(std::size_t i=0;i<count;++i) {
                state.displacement[i]=predictor[i]+du*result.values[i];
                state.velocity[i]+=.5*dt*(state.acceleration[i]+result.values[i]);
            }
            state.acceleration=std::move(result.values);
        } else state.displacement=std::move(result.values);
        state.index=step+1;
        state.time=dt?(step+1)*dt:factor;
        contact.accept(state,u);
        report(comm,problem,plan,result,state);
        if(accepted) collective::local_stage(comm,"VEM3D step output",[&] { accepted(state); });
    }
    return state;
}
} // namespace eonsim::vem3d
