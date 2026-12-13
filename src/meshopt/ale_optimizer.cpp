#include "eonsim/meshopt_ale.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::meshopt {
namespace {
using State=Tet4Vector::State<double>;
using Ids=Tet4Vector::State<PetscInt>;
struct Cell {
    Tet4Geometry geometry;
    AleMaterial material;
    Ids ids{};
    Tet4Topology::Nodal<LocalId> nodes{};
};
State gather(const Cell& cell,const std::vector<double>& x) {
    State d{};
    for(int a=0;a<4;++a)for(int c=0;c<3;++c)d[3*a+c]=x.at(3*cell.nodes[a]+c);
    return d;
}
void agree(MPI_Comm comm,const NonlinearAleOptions& o) {
    const double local[]{o.poisson,o.weight_power,o.min_relative_volume,o.min_mean_ratio,
        o.initial_fraction,o.minimum_fraction,double(o.maximum_attempts),double(o.matrix_free),
        o.solver.relative_tolerance,o.solver.absolute_tolerance,double(o.solver.maximum_iterations)};
    double canonical[11];std::copy(local,local+11,canonical);
    collective::check(comm,MPI_Bcast(canonical,11,MPI_DOUBLE,0,comm));
    collective::local_stage(comm,"ALE controls",[&] {
        if(!std::equal(local,local+11,canonical)||
           !(o.poisson>=0&&o.poisson<.49)||!(o.weight_power>=0&&o.weight_power<=2)||
           !(o.min_relative_volume>0&&o.min_relative_volume<=1)||
           !(o.min_mean_ratio>=0&&o.min_mean_ratio<=1)||
           !(o.minimum_fraction>0&&o.minimum_fraction<=o.initial_fraction&&o.initial_fraction<=1)||
           o.maximum_attempts<1||o.maximum_attempts>10000||
           !(o.solver.relative_tolerance>0)||!(o.solver.absolute_tolerance>0)||
           !std::isfinite(o.solver.relative_tolerance)||!std::isfinite(o.solver.absolute_tolerance)||
           o.solver.maximum_iterations<1||!o.solver.fields.empty()||!o.solver.pc_recipe.empty())
            throw std::invalid_argument("Invalid or inconsistent nonlinear ALE controls");
    });
}
}
NonlinearAleResult extend_hyperelastic(MPI_Comm comm,const MeshPartition& mesh,
    const std::vector<PetscInt>& fixed,const std::vector<double>& prescribed,
    const NonlinearAleOptions& o) {
    agree(comm,o);
    AlgebraLayout layout;std::vector<Point> accepted;std::vector<Cell> cells;
    int rank=0,size=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));collective::check(comm,MPI_Comm_size(comm,&size));
    collective::local_stage(comm,"ALE accepted mesh and boundary",[&] {
        if(mesh.rank!=rank||mesh.ranks!=size||mesh.topological_dimension!=3||mesh.general3d||
           mesh.reference_projection||mesh.global_cells<=0||mesh.global_nodes<=0||
           mesh.owned_nodes>mesh.nodes.size()||mesh.node_boundary_tags.size()!=mesh.nodes.size()||
           fixed.size()!=prescribed.size()||!std::is_sorted(fixed.begin(),fixed.end())||
           std::adjacent_find(fixed.begin(),fixed.end())!=fixed.end())
            throw std::invalid_argument("Nonlinear ALE requires a valid Tet4 partition and owned constraints");
        layout=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
        for(std::size_t i=0;i<fixed.size();++i)
            if(fixed[i]<layout.begin||fixed[i]>=layout.begin+layout.owned||!std::isfinite(prescribed[i]))
                throw std::invalid_argument("Invalid nonlinear ALE boundary increment");
        for(std::size_t a=0;a<mesh.owned_nodes;++a)if(!mesh.node_boundary_tags[a].empty())
            for(int c=0;c<3;++c)
                if(!std::binary_search(fixed.begin(),fixed.end(),layout.local_to_global[3*a+c]))
                    throw std::invalid_argument("Nonlinear ALE requires complete exterior Dirichlet data");
        for(const auto& n:mesh.nodes) {
            for(double v:n.position)if(!std::isfinite(v))throw std::invalid_argument("Invalid accepted ALE coordinate");
            accepted.push_back(n.position);
        }
        cells.reserve(mesh.cells.size());
        for(const auto& e:mesh.cells) {
            Cell cell;cell.nodes=e.nodes;Tet4Topology::Nodal<Point> x{};
            for(int a=0;a<4;++a) {
                x[a]=accepted.at(e.nodes[a]);
                for(int c=0;c<3;++c)cell.ids[3*a+c]=layout.local_to_global.at(3*e.nodes[a]+c);
            }
            cell.geometry=tet4_geometry(x);cells.push_back(cell);
        }
    });
    PetscInt count=static_cast<PetscInt>(fixed.size());
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&count,1,MPIU_INT,MPI_SUM,comm));
    if(count<3)throw std::invalid_argument("Nonlinear ALE requires boundary constraints");
    NonlinearAleResult result;result.before=quality(comm,mesh,accepted);
    const auto mean=result.before.volume/mesh.global_cells;
    std::vector<double> weights;
    collective::local_stage(comm,"ALE accepted material",[&] {
        for(auto& cell:cells) {
            const auto w=std::pow(mean/cell.geometry.volume,o.weight_power);
            if(!(w>0)||!std::isfinite(w))throw std::invalid_argument("Invalid ALE cell stiffening");
            cell.material={w,o.poisson,o.min_relative_volume};weights.push_back(w);
        }
    });
    // Linear extension serves only as a lifting predictor. All accepted
    // nonlinear stages use the original accepted geometry and M94 residual.
    Options predictor_options;predictor_options.method=Options::Method::linear_elasticity;
    predictor_options.poisson=o.poisson;predictor_options.solver=o.solver;
    const auto predictor=extend(comm,mesh,fixed,prescribed,predictor_options,weights);
    NonlinearSystem system(comm,layout);
    const auto validate_state=[&](const std::vector<double>& d) {
        std::vector<Point> x;
        collective::trial_stage<StepRejected>(comm,"ALE trial geometry",[&] {
            if(d.size()!=layout.local_to_global.size())throw std::runtime_error("ALE trial layout mismatch");
            x=accepted;
            for(std::size_t a=0;a<x.size();++a)for(int c=0;c<3;++c) {
                x[a][c]+=d[3*a+c];if(!std::isfinite(x[a][c]))throw StepRejected("Nonfinite ALE coordinates");
            }
            for(const auto& cell:cells) {
                Tet4Topology::Nodal<Point> y{};
                for(int a=0;a<4;++a)y[a]=x[cell.nodes[a]];
                double scale=0;
                for(int a=1;a<4;++a)for(int c=0;c<3;++c)
                    scale=std::max(scale,std::abs(y[a][c]-y[0][c]));
                if(!(scale>0)||!std::isfinite(scale))throw StepRejected("Collapsed or unrepresentable ALE trial edges");
                if(tet4_geometry(y).volume<o.min_relative_volume*cell.geometry.volume)
                    throw StepRejected("ALE physical relative volume floor");
            }
        });
        const auto q=quality(comm,mesh,x);
        if(q.minimum<o.min_mean_ratio)throw StepRejected("ALE minimum mean ratio floor");
        return q;
    };
    const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j) {
        for(const auto& cell:cells) {
            const auto e=ale_hyperelastic_element(cell.geometry,gather(cell,x),cell.material,j!=nullptr);
            EONSIM_PETSC(VecSetValues(r,12,cell.ids.data(),e.residual.data(),ADD_VALUES));
            if(j)EONSIM_PETSC(MatSetValues(j,12,cell.ids.data(),12,cell.ids.data(),e.tangent.data(),ADD_VALUES));
        }
    };
    NonlinearAssemblyPhases phases;
    if(o.matrix_free)phases.jacobian_action=[&](const std::vector<double>& x,const std::vector<double>& v,Vec r) {
        for(const auto& cell:cells) {
            const auto e=ale_hyperelastic_action(cell.geometry,gather(cell,x),gather(cell,v),cell.material);
            EONSIM_PETSC(VecSetValues(r,12,cell.ids.data(),e.data(),ADD_VALUES));
        }
    };
    std::vector<double> accepted_increment(layout.local_to_global.size(),0);
    double fraction=0,step=o.initial_fraction;
    for(int attempt=0;attempt<o.maximum_attempts&&fraction<1;++attempt) {
        const double next=std::min(1.,fraction+step);
        if(!(next>fraction))throw StepRejected("ALE load fraction cannot advance");
        std::vector<double> initial=accepted_increment,values=prescribed;
        for(std::size_t i=0;i<initial.size();++i)initial[i]+=(next-fraction)*predictor[i];
        for(double& v:values)v*=next;
        // PETSc's solution enforces Dirichlet data; the linear lifting also
        // contains ghost values. Check predictor before entering SNES.
        try {
            (void)validate_state(initial);
            auto solved=system.solve(o.solver,initial,fixed,values,assemble,phases);
            const auto q=validate_state(solved.values);
            collective::local_stage(comm,"ALE boundary acceptance",[&] {
                for(std::size_t i=0;i<fixed.size();++i) {
                    const double expected=values[i],actual=solved.values[fixed[i]-layout.begin];
                    if(!std::isfinite(actual)||std::abs(actual-expected)>1e-12*std::max(1.,std::abs(expected)))
                        throw std::runtime_error("Nonlinear ALE constraint mismatch");
                }
            });
            accepted_increment=std::move(solved.values);fraction=next;
            result.after=q;++result.accepted_stages;
            result.nonlinear_iterations+=solved.iterations;result.linear_iterations+=solved.linear_iterations;
            step=std::min(1.-fraction,2*step);
        }catch(const StepRejected&) {
            ++result.rejected_stages;step*=.5;
            if(step<o.minimum_fraction)throw StepRejected("Nonlinear ALE load continuation exhausted");
        }
    }
    if(fraction!=1)throw StepRejected("Nonlinear ALE did not reach full prescribed displacement");
    double energy=0;
    collective::trial_stage<StepRejected>(comm,"ALE final energy",[&] {
        for(const auto& cell:cells)
            energy+=ale_hyperelastic_element(cell.geometry,gather(cell,accepted_increment),cell.material,false).strain_energy;
        if(!std::isfinite(energy))throw StepRejected("Nonfinite local ALE final energy");
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&energy,1,MPI_DOUBLE,MPI_SUM,comm));
    if(!std::isfinite(energy))throw StepRejected("Nonfinite collective ALE final energy");
    result.energy=energy;result.increment=std::move(accepted_increment);
    return result;
}
}
