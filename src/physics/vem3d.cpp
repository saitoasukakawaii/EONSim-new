#include "eonsim/vem3d.hpp"
#include "vem3d_interface.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::vem3d {
namespace {

struct Element {
    Projection geometry;
    std::vector<PetscInt> dofs;
    const Material* material=nullptr; // borrowed for solve(), fixed before Newton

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
    double local[2]={},sum[2]={};
    double min_j=std::numeric_limits<double>::infinity();
    collective::local_stage(comm,"VEM3D accepted fields",[&] {
        state.reaction.resize(state.displacement.size());
        state.jacobian.resize(mesh.cells.size());
        state.min_jacobian.resize(mesh.cells.size());
        state.pressure.resize(mesh.cells.size());
        state.fiber_stretch.resize(mesh.cells.size());
        state.sheet_stretch.resize(mesh.cells.size());
        state.cauchy.resize(mesh.cells.size()*9);
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            auto r=plan[e].response(gather(mesh.cells[e],state.displacement),false);
            min_j=std::min(min_j,r.min_jacobian);
            state.min_jacobian[e]=r.min_jacobian;
            state.jacobian[e]=r.jacobian;
            state.pressure[e]=r.pressure;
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
    collective::check(comm,MPI_Allreduce(local,sum,2,MPI_DOUBLE,MPI_SUM,comm));
    collective::check(comm,MPI_Allreduce(&min_j,&state.min_j,1,MPI_DOUBLE,MPI_MIN,comm));
    for(double x:sum) if(!std::isfinite(x)) throw std::runtime_error("Non-finite VEM3D energy or force");
    state.strain=sum[0];
    state.kinetic=sum[1];
    state.residual=result.residual_norm;
    state.iterations=result.iterations;
    state.linear_iterations=result.linear_iterations;
    state.rejections=result.domain_rejections;
    state.matrix_free_actions=result.matrix_free_actions;
    state.diagonal_updates=result.diagonal_updates;
}
} // namespace

Step solve(MPI_Comm comm,const Problem& problem,const std::function<void(const Step&)>& accepted) {
    const auto& o=problem.options;
    const auto& mesh=problem.mesh;
    const auto& layout=mesh.layout;
    const auto count=layout.local_to_global.size();
    const double dt=o.dt;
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
            std::vector<Vec3> x;
            for(int i:cell.nodes) {
                x.push_back(mesh.nodes[i].x);
                for(int c=0;c<3;++c) e.dofs.push_back(layout.local_to_global[3*i+c]);
            }
            try {
                e.geometry=project(x,cell.faces,o.formulation,o.max_order,o.mixed_pressure);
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
    using Storage=NonlinearSystem::Storage;
    NonlinearSystem system(comm,layout,{},o.jacobi?Storage::vector_jacobi:Storage::assembled);
    // Map either a residual trial or the frozen Newton state through the
    // same Newmark predictor. A line search can overwrite the scratch u.
    const auto displacement_at=[&](const std::vector<double>& x)->const std::vector<double>& {
        if(!dt) return x;
        for(std::size_t i=0;i<count;++i) u[i]=predictor[i]+du*x[i];
        return u;
    };
    NonlinearAssemblyPhases phases;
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
