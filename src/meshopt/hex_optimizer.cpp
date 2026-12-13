#include "eonsim/meshopt_hex.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/scalar_hex_layout.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace eonsim::meshopt {
namespace {
std::vector<Point> local(const std::vector<LocalId>& ids,const std::vector<Point>& x) {
    std::vector<Point> result;result.reserve(ids.size());for(auto i:ids)result.push_back(x.at(i));return result;
}
std::vector<double> pack(const std::vector<Point>& x) {
    std::vector<double> result;result.reserve(3*x.size());for(const auto& p:x)for(auto c:p)result.push_back(c);return result;
}
std::vector<Point> unpack(const std::vector<double>& v) {
    std::vector<Point> x(v.size()/3);for(std::size_t a=0;a<x.size();++a)for(int c=0;c<3;++c)x[a][c]=v[3*a+c];return x;
}
double inverse_density(const Space3::Tensor<double>& m) {
    validate_metric(m);double l[3][3]{};
    for(int i=0;i<3;++i)for(int j=0;j<=i;++j) {
        double q=m[3*i+j];for(int k=0;k<j;++k)q-=l[i][k]*l[j][k];
        l[i][j]=i==j?std::sqrt(q):q/l[j][j];
    }
    const auto v=1/(l[0][0]*l[1][1]*l[2][2]);
    if(!(v>0)||!std::isfinite(v))throw std::invalid_argument("Invalid Hex metric density");
    return v;
}
HexQuality quality(const ScalarHexSpace& space,const std::vector<Point>& x,const std::vector<double>& floor={}) {
    HexQuality q{std::numeric_limits<double>::infinity(),1,0};
    for(std::size_t e=0;e<space.cells.size();++e) {
        const auto v=hex_quality(space.degree,local(space.cells[e],x),floor.empty()?0:floor[e]);
        q.certified_minimum=std::min(q.certified_minimum,v.certified_minimum);
        q.sample_mean_ratio=std::min(q.sample_mean_ratio,v.sample_mean_ratio);q.volume+=v.volume;
    }
    return q;
}
}
HexResult optimize_hex(MPI_Comm comm,const MeshPartition& mesh,const ScalarHexSpace& space,
                       const std::vector<Point>& coordinates,const HexOptions& o) {
    int size=0;collective::check(comm,MPI_Comm_size(comm,&size));
    if(size!=1||mesh.ranks!=1||!mesh.general3d||mesh.reference_projection||
       space.owned!=space.points.size()||space.points.size()!=coordinates.size()||
       space.cells.empty()||space.cells.size()!=mesh.cells3.size()||
       (!o.cell_metrics.empty()&&o.cell_metrics.size()!=space.cells.size())||
       !(o.min_relative_jacobian>0&&o.min_relative_jacobian<1)||o.iterations<1||o.backtracks<1||o.backtracks>60)
        throw std::invalid_argument("Hex TMOP requires valid complete serial Q2/Q3 geometry and controls");
    const auto scalar=make_scalar_hex_layout(comm,mesh,space);
    if(scalar.global>std::numeric_limits<PetscInt>::max()/3)throw std::invalid_argument("Hex geometry exceeds PETSc index range");
    AlgebraLayout l;l.owned=3*scalar.owned;l.global=3*scalar.global;l.begin=3*scalar.begin;
    std::vector<std::set<LocalId>> neighbors(coordinates.size());
    std::vector<bool> locked(coordinates.size());
    std::vector<int> region(coordinates.size());
    for(std::size_t a=0;a<locked.size();++a)locked[a]=!space.boundary_tags[a].empty();
    for(std::size_t e=0;e<space.cells.size();++e)for(auto a:space.cells[e]) {
        neighbors[a].insert(space.cells[e].begin(),space.cells[e].end());
        const auto tag=mesh.cells3[e].physical_tag;
        if(region[a]&&region[a]!=tag)locked[a]=true;
        region[a]=tag;
    }
    for(std::size_t a=0;a<coordinates.size();++a)for(int c=0;c<3;++c) {
        if(neighbors[a].empty())throw std::invalid_argument("Orphan Hex geometry node");
        l.local_to_global.push_back(3*scalar.local_to_global[a]+c);
        l.fields["mesh"].push_back(3*scalar.local_to_global[a]+c);
        l.diagonal.push_back(3*neighbors[a].size());l.off_diagonal.push_back(0);
    }
    auto x=coordinates;HexResult result;result.before=quality(space,x);
    Point lo=x.front(),hi=lo;
    for(const auto& v:x)for(int c=0;c<3;++c){lo[c]=std::min(lo[c],v[c]);hi[c]=std::max(hi[c],v[c]);}
    double scale=0;for(int c=0;c<3;++c)scale=std::max(scale,hi[c]-lo[c]);
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("Invalid Hex geometry scale");
    for(auto& v:x)for(int c=0;c<3;++c)v[c]=(v[c]-lo[c])/scale;
    const auto q0=quality(space,x);
    std::vector<double> floor,physical_floor,density;std::vector<HexTarget> targets;
    double density_sum=0;
    for(std::size_t e=0;e<space.cells.size();++e) {
        floor.push_back(o.min_relative_jacobian*certify_hex_jacobian(space.degree,local(space.cells[e],x)));
        physical_floor.push_back(o.min_relative_jacobian*certify_hex_jacobian(space.degree,local(space.cells[e],coordinates)));
        HexTarget t=o.target;if(!o.cell_metrics.empty())t.metric=o.cell_metrics[e];
        density.push_back(inverse_density(t.metric));density_sum+=density.back();targets.push_back(t);
    }
    if(!(density_sum>0)||!std::isfinite(density_sum))throw std::invalid_argument("Invalid Hex target density");
    for(std::size_t e=0;e<targets.size();++e)targets[e].volume=q0.volume*density[e]/density_sum;
    const auto energy=[&](const std::vector<Point>& y) {
        double sum=0;for(std::size_t e=0;e<space.cells.size();++e)
            sum+=hex_tmop_element(space.degree,local(space.cells[e],y),targets[e],false).energy;
        return sum;
    };
    result.energy_before=result.energy_after=energy(x);
    std::vector<PetscInt> fixed;std::vector<double> prescribed;
    for(std::size_t a=0;a<x.size();++a)if(locked[a])for(int c=0;c<3;++c) {
        fixed.push_back(l.local_to_global[3*a+c]);prescribed.push_back(x[a][c]);
    }
    if(fixed.empty())throw std::invalid_argument("Hex TMOP requires fixed boundary");
    const auto ids=[&](std::size_t e) {
        std::vector<PetscInt> v;v.reserve(3*space.cells[e].size());
        for(auto a:space.cells[e])for(int c=0;c<3;++c)v.push_back(l.local_to_global[3*a+c]);return v;
    };
    result.status="all_nodes_fixed";
    if(fixed.size()!=3*x.size()) {
        NonlinearSystem system(comm,l);
        const auto assemble=[&](const std::vector<double>& state,Vec r,Mat j) {
            const auto y=unpack(state);
            for(std::size_t e=0;e<space.cells.size();++e) {
                const auto v=local(space.cells[e],y);
                (void)certify_hex_jacobian(space.degree,v,floor[e]);
                const auto z=hex_tmop_element(space.degree,v,targets[e],j!=nullptr);
                const auto index=ids(e);const auto n=static_cast<PetscInt>(index.size());
                EONSIM_PETSC(VecSetValues(r,n,index.data(),z.residual.data(),ADD_VALUES));
                if(j)EONSIM_PETSC(MatSetValues(j,n,index.data(),n,index.data(),z.tangent.data(),ADD_VALUES));
            }
        };
        NonlinearAssemblyPhases phases;
        if(o.matrix_free)phases.jacobian_action=[&](const std::vector<double>& state,const std::vector<double>& dir,Vec r) {
            const auto y=unpack(state);
            for(std::size_t e=0;e<space.cells.size();++e) {
                std::vector<double> d;for(auto a:space.cells[e])for(int c=0;c<3;++c)d.push_back(dir[3*a+c]);
                const auto z=hex_tmop_action(space.degree,local(space.cells[e],y),targets[e],d);
                const auto index=ids(e);EONSIM_PETSC(VecSetValues(r,static_cast<PetscInt>(index.size()),index.data(),z.data(),ADD_VALUES));
            }
        };
        auto solver=o.solver;solver.maximum_iterations=std::min(solver.maximum_iterations,o.iterations);
        const auto solved=system.solve(solver,pack(x),fixed,prescribed,assemble,phases);
        result.nonlinear_iterations=solved.iterations;result.linear_iterations=solved.linear_iterations;
        const auto candidate=unpack(solved.values);
        result.status="quality_stalled";
        for(int k=0;k<o.backtracks;++k) {
            auto trial=x;const auto alpha=std::ldexp(1.,-k);
            for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)
                trial[a][c]+=alpha*(candidate[a][c]-x[a][c]);
            try {
                const auto q=quality(space,trial,floor);const auto e=energy(trial);
                if(q.sample_mean_ratio+1e-13>=q0.sample_mean_ratio&&
                   std::abs(q.volume-q0.volume)<=1e-10*q0.volume&&
                   e<=result.energy_before+1e-13*std::max(1.,std::abs(result.energy_before))) {
                    x=std::move(trial);result.energy_after=e;result.status=k==0?"stationary_solution":"damped_solution";break;
                }
            }catch(const StepRejected&){}
            ++result.rejected_trials;
        }
    }
    result.coordinates=coordinates;
    for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)
        result.coordinates[a][c]=lo[c]+scale*x[a][c];
    result.after=quality(space,result.coordinates,physical_floor);
    if(result.after.sample_mean_ratio+1e-13<result.before.sample_mean_ratio||
       std::abs(result.after.volume-result.before.volume)>1e-10*result.before.volume)
        throw StepRejected("Curved Hex final geometry quality acceptance failed");
    return result;
}
}
