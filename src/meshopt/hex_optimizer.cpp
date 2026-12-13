#include "eonsim/meshopt_hex.hpp"
#include "../core/collective_stage.hpp"
#include "eonsim/scalar_hex_layout.hpp"
#include "eonsim/form_graph.hpp"
#include <array>
#include <cstdint>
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
// Synchronize only the ghost rows requested by this existing algebra layout.
// The caller owns the accepted coordinates; no globally replicated vector.
std::vector<double> sync_owned(MPI_Comm comm,const AlgebraLayout& l,const std::vector<double>& values) {
    std::vector<double> out;
    collective::local_stage(comm,"Hex ghost input",[&] {
        if(values.size()!=l.local_to_global.size())throw std::invalid_argument("Hex ghost vector size");
        out.resize(values.size());
    });
    PetscOwner<Vec,VecDestroy> v;
    const PetscInt ng=static_cast<PetscInt>(values.size())-l.owned;
    EONSIM_PETSC(VecCreateGhost(comm,l.owned,l.global,ng,ng?l.local_to_global.data()+l.owned:nullptr,v.put()));
    PetscScalar* data=nullptr;
    EONSIM_PETSC(VecGetArray(v.get(),&data));
    for(PetscInt i=0;i<l.owned;++i)data[i]=values[i];
    EONSIM_PETSC(VecRestoreArray(v.get(),&data));
    EONSIM_PETSC(VecGhostUpdateBegin(v.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(v.get(),INSERT_VALUES,SCATTER_FORWARD));
    Vec local_form=nullptr;const PetscScalar* local_data=nullptr;
    EONSIM_PETSC(VecGhostGetLocalForm(v.get(),&local_form));
    EONSIM_PETSC(VecGetArrayRead(local_form,&local_data));
    for(std::size_t i=0;i<out.size();++i)out[i]=local_data[i];
    EONSIM_PETSC(VecRestoreArrayRead(local_form,&local_data));
    EONSIM_PETSC(VecGhostRestoreLocalForm(v.get(),&local_form));
    return out;
}

std::vector<bool> locked_entities(MPI_Comm comm,const MeshPartition& mesh,
    const ScalarHexSpace& space,const AlgebraLayout& scalar) {
    // Each cell contributes its region once. Merge incident region ranges
    // at the entity owner, then distribute the exact lock to its ghosts.
    // A partition cut alone is never a geometric boundary.
    int rank=0,size=1;collective::check(comm,MPI_Comm_rank(comm,&rank));collective::check(comm,MPI_Comm_size(comm,&size));
    constexpr GlobalId absent=std::numeric_limits<GlobalId>::max();
    struct Tags {GlobalId lo=absent,hi=-absent;bool exterior=false;};
    std::vector<Tags> tags;
    std::vector<int> send_count(size),receive_count(size),send_offset(size),receive_offset(size);
    std::vector<GlobalId> send,receive;
    collective::local_stage(comm,"Hex material incidence",[&] {
        tags.resize(space.points.size());
        for(std::size_t a=0;a<tags.size();++a)tags[a].exterior=!space.boundary_tags[a].empty();
        for(std::size_t e=0;e<space.cells.size();++e) {
            const GlobalId tag=mesh.cells3[e].physical_tag;
            if(tag<=0)throw std::invalid_argument("Hex requires positive material tags");
            for(auto a:space.cells[e]){tags[a].lo=std::min(tags[a].lo,tag);tags[a].hi=std::max(tags[a].hi,tag);}
        }
        if(space.points.size()-space.owned>static_cast<std::size_t>(std::numeric_limits<int>::max()/4))
            throw std::runtime_error("Hex material exchange exceeds MPI count");
        for(std::size_t a=0;a<tags.size();++a) {
            if(tags[a].lo==absent)throw std::invalid_argument("Orphan Hex geometry node");
            if(a>=space.owned)send_count.at(space.owners[a])+=4;
        }
        int total=0;for(int r=0;r<size;++r){send_offset[r]=total;total+=send_count[r];}
        send.resize(total);auto cursor=send_offset;
        for(std::size_t a=space.owned;a<tags.size();++a) {
            auto i=cursor[space.owners[a]];cursor[space.owners[a]]+=4;
            send[i]=scalar.local_to_global[a];send[i+1]=tags[a].lo;
            send[i+2]=tags[a].hi;send[i+3]=tags[a].exterior?1:0;
        }
    });
    collective::check(comm,MPI_Alltoall(send_count.data(),1,MPI_INT,receive_count.data(),1,MPI_INT,comm));
    collective::local_stage(comm,"Hex material receive allocation",[&] {
        GlobalId total=0;
        for(int r=0;r<size;++r){
            if(receive_count[r]<0||receive_count[r]%4||
               total+receive_count[r]>std::numeric_limits<int>::max())
                throw std::runtime_error("Hex material receive count invalid");
            receive_offset[r]=static_cast<int>(total);total+=receive_count[r];
        }
        receive.resize(static_cast<std::size_t>(total));
    });
    collective::check(comm,MPI_Alltoallv(send.data(),send_count.data(),send_offset.data(),MPI_INT64_T,
        receive.data(),receive_count.data(),receive_offset.data(),MPI_INT64_T,comm));
    std::vector<double> mask;
    collective::local_stage(comm,"Hex material owner merge",[&] {
        for(std::size_t i=0;i<receive.size();i+=4) {
            const auto a=receive[i]-scalar.begin;
            if(a<0||a>=scalar.owned||receive[i+1]<=0||receive[i+1]>receive[i+2]||
               (receive[i+3]!=0&&receive[i+3]!=1))throw std::runtime_error("Hex material owner record invalid");
            auto& t=tags[a];t.lo=std::min(t.lo,receive[i+1]);t.hi=std::max(t.hi,receive[i+2]);
            t.exterior=t.exterior||receive[i+3]!=0;
        }
        mask.assign(tags.size(),0.);
        for(std::size_t a=0;a<space.owned;++a)mask[a]=tags[a].exterior||tags[a].lo!=tags[a].hi;
    });
    const auto synced=sync_owned(comm,scalar,mask);
    return std::vector<bool>(synced.begin(),synced.end());
}
HexQuality quality(MPI_Comm comm,const ScalarHexSpace& space,const std::vector<Point>& x,const std::vector<double>& floor={}) {
    HexQuality q{std::numeric_limits<double>::infinity(),1,0};
    collective::trial_stage<StepRejected>(comm,"Hex quality",[&] {
        for(std::size_t e=0;e<space.cells.size();++e) {
            const auto v=hex_quality(space.degree,local(space.cells[e],x),floor.empty()?0:floor[e]);
            q.certified_minimum=std::min(q.certified_minimum,v.certified_minimum);
            q.sample_mean_ratio=std::min(q.sample_mean_ratio,v.sample_mean_ratio);q.volume+=v.volume;
        }
    });
    double mins[]{q.certified_minimum,q.sample_mean_ratio};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,mins,2,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&q.volume,1,MPI_DOUBLE,MPI_SUM,comm));
    q.certified_minimum=mins[0];q.sample_mean_ratio=mins[1];
    if(!(q.volume>0)||!std::isfinite(q.volume)||!(q.certified_minimum>0)||
       !std::isfinite(q.certified_minimum))throw StepRejected("Invalid global Hex geometry");
    return q;
}
}
HexResult optimize_hex(MPI_Comm comm,const MeshPartition& mesh,const ScalarHexSpace& space,
                       const std::vector<Point>& coordinates,const HexOptions& o) {
    int size=0;collective::check(comm,MPI_Comm_size(comm,&size));
    collective::local_stage(comm,"Hex optimizer input",[&] {
        if(mesh.ranks!=size||!mesh.general3d||mesh.reference_projection||
           space.points.size()!=coordinates.size()||space.cells.size()!=mesh.cells3.size()||
           (!o.cell_metrics.empty()&&o.cell_metrics.size()!=space.cells.size())||
           !(o.min_relative_jacobian>0&&o.min_relative_jacobian<1)||
           o.iterations<1||o.backtracks<1||o.backtracks>60||
           !(o.target.poisson>=0&&o.target.poisson<.49))
            throw std::invalid_argument("Hex TMOP requires valid conforming Q2/Q3 geometry and controls");
        for(const auto& x:coordinates)for(double v:x)if(!std::isfinite(v))
            throw std::invalid_argument("Nonfinite Hex geometry");
        validate_metric(o.target.metric);
    });
    double controls[]{double(space.degree),double(o.iterations),double(o.backtracks),double(o.matrix_free),
        o.min_relative_jacobian,o.target.poisson,o.target.metric[0],o.target.metric[1],o.target.metric[2],
        o.target.metric[3],o.target.metric[4],o.target.metric[5],o.target.metric[6],o.target.metric[7],o.target.metric[8]};
    auto canonical=std::array<double,15>{};std::copy_n(controls,15,canonical.begin());
    collective::check(comm,MPI_Bcast(canonical.data(),15,MPI_DOUBLE,0,comm));
    int variable=o.cell_metrics.empty()?0:1;
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&variable,1,MPI_INT,MPI_MAX,comm));
    collective::local_stage(comm,"Hex optimizer control agreement",[&] {
        if(!std::equal(canonical.begin(),canonical.end(),controls)||
           (variable&&o.cell_metrics.size()!=space.cells.size()))
            throw std::invalid_argument("Hex optimizer controls differ across ranks");
    });
    const auto scalar=make_scalar_hex_layout(comm,mesh,space);
    if(scalar.global>std::numeric_limits<PetscInt>::max()/3)throw std::invalid_argument("Hex geometry exceeds PETSc index range");
    AlgebraLayout l;l.owned=3*scalar.owned;l.global=3*scalar.global;l.begin=3*scalar.begin;
    std::vector<FormSupport> forms;
    collective::local_stage(comm,"Hex vector layout",[&] {
        for(std::size_t a=0;a<coordinates.size();++a)for(int c=0;c<3;++c) {
            l.local_to_global.push_back(3*scalar.local_to_global[a]+c);
            if(a<space.owned)l.fields["mesh"].push_back(3*scalar.local_to_global[a]+c);
        }
        forms.reserve(space.cells.size());
        for(const auto& cell:space.cells) {
            std::vector<PetscInt> ids;ids.reserve(3*cell.size());
            for(auto a:cell)for(int c=0;c<3;++c)ids.push_back(l.local_to_global[3*a+c]);
            forms.push_back({ids,ids});
        }
    });
    const auto graph=build_form_graph(comm,l,forms);
    l.diagonal=graph.diagonal;l.off_diagonal=graph.off_diagonal;
    const auto synced=sync_owned(comm,l,pack(coordinates));
    collective::local_stage(comm,"Hex input coordinate identity",[&] {
        if(synced!=pack(coordinates))throw std::invalid_argument("Hex ghost geometry disagrees with its owner");
    });
    const auto locked=locked_entities(comm,mesh,space,scalar);
    auto x=coordinates;HexResult result;result.before=quality(comm,space,x);
    Point lo{},hi{};lo.fill(std::numeric_limits<double>::infinity());hi.fill(-std::numeric_limits<double>::infinity());
    for(std::size_t a=0;a<space.owned;++a)for(int c=0;c<3;++c){lo[c]=std::min(lo[c],x[a][c]);hi[c]=std::max(hi[c],x[a][c]);}
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,lo.data(),3,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,hi.data(),3,MPI_DOUBLE,MPI_MAX,comm));
    double scale=0;for(int c=0;c<3;++c)scale=std::max(scale,hi[c]-lo[c]);
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("Invalid Hex geometry scale");
    for(auto& v:x)for(int c=0;c<3;++c)v[c]=(v[c]-lo[c])/scale;
    const auto q0=quality(comm,space,x);
    std::vector<double> floor,physical_floor,density;std::vector<HexTarget> targets;
    double density_sum=0;
    collective::trial_stage<StepRejected>(comm,"Hex target initialization",[&] {
        for(std::size_t e=0;e<space.cells.size();++e) {
            floor.push_back(o.min_relative_jacobian*certify_hex_jacobian(space.degree,local(space.cells[e],x)));
            physical_floor.push_back(o.min_relative_jacobian*certify_hex_jacobian(space.degree,local(space.cells[e],coordinates)));
            HexTarget t=o.target;if(variable)t.metric=o.cell_metrics[e];
            density.push_back(inverse_density(t.metric));density_sum+=density.back();targets.push_back(t);
        }
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&density_sum,1,MPI_DOUBLE,MPI_SUM,comm));
    if(!(density_sum>0)||!std::isfinite(density_sum))throw std::invalid_argument("Invalid Hex target density");
    for(std::size_t e=0;e<targets.size();++e)targets[e].volume=q0.volume*density[e]/density_sum;
    const auto energy=[&](const std::vector<Point>& y) {
        double sum=0;
        collective::trial_stage<StepRejected>(comm,"Hex target energy",[&] {
            for(std::size_t e=0;e<space.cells.size();++e)
                sum+=hex_tmop_element(space.degree,local(space.cells[e],y),targets[e],false).energy;
            if(!std::isfinite(sum))throw StepRejected("Nonfinite Hex target energy");
        });
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&sum,1,MPI_DOUBLE,MPI_SUM,comm));
        if(!std::isfinite(sum))throw StepRejected("Nonfinite global Hex target energy");
        return sum;
    };
    result.energy_before=result.energy_after=energy(x);
    std::vector<PetscInt> fixed;std::vector<double> prescribed;
    for(std::size_t a=0;a<space.owned;++a)if(locked[a])for(int c=0;c<3;++c) {
        fixed.push_back(l.local_to_global[3*a+c]);prescribed.push_back(x[a][c]);
    }
    GlobalId global_fixed=static_cast<GlobalId>(fixed.size());
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&global_fixed,1,MPI_INT64_T,MPI_SUM,comm));
    if(!global_fixed)throw std::invalid_argument("Hex TMOP requires fixed boundary");
    const auto ids=[&](std::size_t e)->const std::vector<PetscInt>& {return forms[e].rows;};
    result.status="all_nodes_fixed";
    if(global_fixed!=l.global) {
        NonlinearSystem system(comm,l);
        const auto assemble=[&](const std::vector<double>& state,Vec r,Mat j) {
            const auto y=unpack(state);
            for(std::size_t e=0;e<space.cells.size();++e) {
                const auto v=local(space.cells[e],y);
                (void)certify_hex_jacobian(space.degree,v,floor[e]);
                const auto z=hex_tmop_element(space.degree,v,targets[e],j!=nullptr);
                const auto& index=ids(e);const auto n=static_cast<PetscInt>(index.size());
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
                const auto& index=ids(e);EONSIM_PETSC(VecSetValues(r,static_cast<PetscInt>(index.size()),index.data(),z.data(),ADD_VALUES));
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
                const auto q=quality(comm,space,trial,floor);const auto e=energy(trial);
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
    result.coordinates=unpack(sync_owned(comm,l,pack(result.coordinates)));
    result.after=quality(comm,space,result.coordinates,physical_floor);
    if(result.after.sample_mean_ratio+1e-13<result.before.sample_mean_ratio||
       std::abs(result.after.volume-result.before.volume)>1e-10*result.before.volume)
        throw StepRejected("Curved Hex final geometry quality acceptance failed");
    return result;
}
}
