#include "eonsim/vem3d.hpp"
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
};

struct Contact {
    double penetration=0,force=0,stiffness=0;
};

// The plane is fixed in space. The force on the body is positive along n.
// Areas stay in the reference configuration, so there is no follower term.
Contact contact(const Node& node,const Plane& plane,const double* u) {
    if(!node.contact_area) return {};
    double gap=-plane.offset;
    for(int c=0;c<3;++c) gap+=plane.normal[c]*(node.x[c]+u[c]);
    if(!std::isfinite(gap)) throw StepRejected("Non-finite contact gap");
    if(gap>=0) return {};
    double k=node.contact_area*plane.penalty;
    if(!std::isfinite(k*gap)) throw StepRejected("Non-finite contact force");
    return {-gap,-k*gap,k};
}

std::vector<Vec3> gather(const Cell& cell,const std::vector<double>& u) {
    std::vector<Vec3> local(cell.nodes.size());
    for(std::size_t a=0;a<cell.nodes.size();++a)
        std::copy_n(u.data()+3*cell.nodes[a],3,local[a].begin());
    return local;
}

void report(MPI_Comm comm,const Problem& problem,const std::vector<Element>& plan,
            const NonlinearResult& result,Step& state) {
    const auto& o=problem.options;
    const auto& mesh=problem.mesh;
    double local[4]={},sum[4]={};
    double min_j=std::numeric_limits<double>::infinity();
    int active=0;
    collective::local_stage(comm,"VEM3D accepted fields",[&] {
        state.contact.resize(state.displacement.size());
        state.reaction.resize(state.displacement.size());
        state.jacobian.resize(mesh.cells.size());
        state.cauchy.resize(mesh.cells.size()*9);
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            auto r=evaluate(plan[e].geometry,gather(mesh.cells[e],state.displacement),
                            o.young,o.poisson,o.law,false);
            min_j=std::min(min_j,r.jacobian);
            state.jacobian[e]=r.jacobian;
            std::copy(r.cauchy.begin(),r.cauchy.end(),state.cauchy.begin()+9*e);
            local[0]+=r.energy;
        }
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
            const auto& node=mesh.nodes[i];
            auto hit=contact(node,o.contact,&state.displacement[3*i]);
            const bool owned=i<std::size_t(mesh.layout.owned/3);
            if(owned) {
                active+=hit.penetration>0;
                local[2]+=.5*hit.force*hit.penetration;
                local[3]+=hit.force;
            }
            for(int c=0;c<3;++c) {
                const auto d=3*i+c;
                state.reaction[d]=node.mask[c]?result.raw_residual[d]:0.;
                state.contact[d]=hit.force*o.contact.normal[c];
                if(owned) local[1]+=.5*node.mass*state.velocity[d]*state.velocity[d];
                if(!std::isfinite(state.reaction[d])||!std::isfinite(state.acceleration[d]))
                    throw std::runtime_error("Non-finite VEM3D nodal field");
            }
        }
    });
    collective::check(comm,MPI_Allreduce(local,sum,4,MPI_DOUBLE,MPI_SUM,comm));
    collective::check(comm,MPI_Allreduce(&min_j,&state.min_j,1,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&active,&state.active_nodes,1,MPI_INT,MPI_SUM,comm));
    for(double x:sum) if(!std::isfinite(x)) throw std::runtime_error("Non-finite VEM3D energy or force");
    state.strain=sum[0];
    state.kinetic=sum[1];
    state.contact_energy=sum[2];
    state.contact_force=sum[3];
    state.residual=result.residual_norm;
    state.iterations=result.iterations;
    state.linear_iterations=result.linear_iterations;
    state.rejections=result.domain_rejections;
}
} // namespace

Step solve(MPI_Comm comm,const Problem& problem,const std::function<void(const Step&)>& accepted) {
    const auto& o=problem.options;
    const auto& mesh=problem.mesh;
    const auto& layout=mesh.layout;
    const auto count=layout.local_to_global.size();
    const double dt=o.dt;
    // Dynamic unknown = a_{n+1}. This avoids subtracting two almost identical
    // displacements and dividing the difference by dt² at small time steps.
    const double du=dt?.25*dt*dt:1.;
    Step state;
    std::vector<Element> plan;
    std::vector<PetscInt> fixed;
    std::vector<double> prescribed,predictor,u;
    collective::local_stage(comm,"VEM3D reference geometry",[&] {
        state.displacement.assign(count,0.);
        state.velocity.resize(count);
        state.acceleration.resize(count);
        predictor.resize(count);
        u.resize(count);
        for(const auto& cell:mesh.cells) {
            Element e;
            std::vector<Vec3> x;
            for(int i:cell.nodes) {
                x.push_back(mesh.nodes[i].x);
                for(int c=0;c<3;++c) e.dofs.push_back(layout.local_to_global[3*i+c]);
            }
            e.geometry=project(x,cell.faces);
            plan.push_back(std::move(e));
        }
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
            const auto& node=mesh.nodes[i];
            // Stress free reference state. Initial inertia balances all dead
            // loads and any initial penetration, on free components only.
            auto hit=contact(node,o.contact,&state.displacement[3*i]);
            for(int c=0;c<3;++c) {
                const auto d=3*i+c;
                if(node.mask[c]&&d<std::size_t(layout.owned)) fixed.push_back(layout.local_to_global[d]);
                if(dt&&!node.mask[c]) {
                    state.velocity[d]=node.velocity[c];
                    state.acceleration[d]=(node.load[c]+hit.force*o.contact.normal[c])/node.mass;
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
    NonlinearSystem system(comm,layout);
    for(int step=0;step<o.steps;++step) {
        const double factor=dt?1.:double(step+1)/o.steps;
        if(dt) for(std::size_t i=0;i<count;++i)
            predictor[i]=state.displacement[i]+dt*state.velocity[i]+du*state.acceleration[i];
        for(std::size_t i=0;i<fixed.size();++i) {
            const auto d=fixed[i]-layout.begin;
            prescribed[i]=factor*mesh.nodes[d/3].fixed[d%3];
        }
        const auto assemble=[&](const std::vector<double>& x,Vec residual,Mat jacobian) {
            for(std::size_t i=0;i<count;++i) u[i]=predictor[i]+du*x[i];
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                const auto& el=plan[e];
                const auto* ids=el.dofs.data();
                const auto n=static_cast<PetscInt>(el.dofs.size());
                Response r;
                try {
                    r=evaluate(el.geometry,gather(mesh.cells[e],u),o.young,o.poisson,o.law,jacobian!=nullptr);
                } catch(const std::domain_error& error) {
                    // SNES drains remote insertions and rejects this trial collectively.
                    throw StepRejected("VEM3D cell "+std::to_string(mesh.cells[e].id)+": "+error.what());
                }
                EONSIM_PETSC(VecSetValues(residual,n,ids,r.force.data(),ADD_VALUES));
                if(jacobian) {
                    if(dt) for(auto& entry:r.tangent) entry*=du;
                    EONSIM_PETSC(MatSetValues(jacobian,n,ids,n,ids,r.tangent.data(),ADD_VALUES));
                }
            }
            // Element forces are additive across ranks. Already integrated
            // nodal loads, inertia and contact are inserted once by the owner.
            for(PetscInt d=0;d<layout.owned;d+=3) {
                const auto& node=mesh.nodes[d/3];
                const auto* ids=&layout.local_to_global[d];
                const auto hit=contact(node,o.contact,&u[d]);
                const auto& normal=o.contact.normal;
                const double mass=dt?node.mass:0.;
                Vec3 rhs{};
                for(int c=0;c<3;++c) rhs[c]=mass*x[d+c]-factor*node.load[c]-hit.force*normal[c];
                EONSIM_PETSC(VecSetValues(residual,3,ids,rhs.data(),ADD_VALUES));
                if(jacobian&&(mass||hit.stiffness)) {
                    double block[9];
                    for(int c=0;c<3;++c) for(int k=0;k<3;++k)
                        block[3*c+k]=(c==k?mass:0.)+du*hit.stiffness*normal[c]*normal[k];
                    EONSIM_PETSC(MatSetValues(jacobian,3,ids,3,ids,block,ADD_VALUES));
                }
            }
        };
        auto result=system.solve(solver,dt?state.acceleration:state.displacement,fixed,prescribed,assemble);
        if(dt) {
            for(std::size_t i=0;i<count;++i) {
                state.displacement[i]=predictor[i]+du*result.values[i];
                state.velocity[i]+=.5*dt*(state.acceleration[i]+result.values[i]);
            }
            state.acceleration=std::move(result.values);
        } else state.displacement=std::move(result.values);
        state.index=step+1;
        state.time=dt?(step+1)*dt:factor;
        report(comm,problem,plan,result,state);
        if(accepted) collective::local_stage(comm,"VEM3D step output",[&] { accepted(state); });
    }
    return state;
}
} // namespace eonsim::vem3d
