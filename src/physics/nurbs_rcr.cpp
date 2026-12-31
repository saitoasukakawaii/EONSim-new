#include "nurbs_rcr.hpp"
#include "eonsim/fsi.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace eonsim::iga::detail {
FixedOutlet::FixedOutlet(const LocalFsiRcr& port,const std::vector<PetscInt>& global,double dt)
    :tag_(port.outlet.tag) {
    const auto& o=port.outlet;
    if(tag_<=0 || o.moving_plane_axis!=-1 || !(o.proximal_resistance>=0.) ||
       !(o.distal_resistance>0.) || !(o.compliance>0.) || !std::isfinite(o.compliance) ||
       !std::isfinite(o.distal_resistance) || !std::isfinite(port.capacitor) ||
       !std::isfinite(port.time))
        throw std::invalid_argument("Invalid or moving NURBS RCR outlet");
    const RcrStage stage(o,port.capacitor,dt,port.time);
    offset_=stage.offset;
    impedance_=stage.total_impedance;
    capacitive_=stage.capacitance_impedance;
    std::map<PetscInt,double> merged;
    for(const auto& [slot,w]:port.weights) {
        if(slot<0 || static_cast<std::size_t>(slot)>=global.size() || !std::isfinite(w))
            throw std::invalid_argument("Invalid NURBS RCR flux weight");
        merged[slot]+=w;
    }
    for(const auto& [slot,w]:merged) {
        if(!std::isfinite(w)) throw std::invalid_argument("NURBS flux weight overflow");
        if(w==0.) continue;
        slots_.push_back(slot);
        rows_.push_back(global[slot]);
        weights_.push_back(w);
    }
    if(rows_.empty() || rows_.size()>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()))
        throw std::invalid_argument("Invalid NURBS outlet support");
    work_.resize(rows_.size());
}

double FixedOutlet::flow(const std::vector<double>& x) const {
    double q=0.;
    for(std::size_t i=0;i<slots_.size();++i) q=std::fma(weights_[i],x[slots_[i]],q);
    return q;
}

void FixedOutlet::add(const std::vector<double>& x,Vec result,bool tangent) {
    const double pressure=std::fma(impedance_,flow(x),tangent?0.:offset_);
    for(std::size_t i=0;i<work_.size();++i) work_[i]=weights_[i]*pressure;
    EONSIM_PETSC(VecSetValues(result,static_cast<PetscInt>(rows_.size()),rows_.data(),work_.data(),ADD_VALUES));
}

void FixedOutlet::insert_column(Vec column) {
    const auto scale=std::sqrt(impedance_);
    for(std::size_t i=0;i<work_.size();++i) work_[i]=weights_[i]*scale;
    EONSIM_PETSC(VecSetValues(column,static_cast<PetscInt>(rows_.size()),rows_.data(),work_.data(),ADD_VALUES));
}

FsiRcrSample FixedOutlet::observe(const std::vector<double>& x) const {
    const double q=flow(x);
    return {tag_,q,std::fma(impedance_,q,offset_),std::fma(capacitive_,q,offset_)};
}

std::vector<FixedOutlet> fixed_outlets(MPI_Comm comm,const std::vector<PetscInt>& global,
                                       const std::vector<LocalFsiRcr>& ports,double dt,
                                       std::vector<int>* ordered_tags) {
    if(ordered_tags) ordered_tags->clear();
    std::vector<FixedOutlet> result;
    std::vector<int> local;
    collective::local_stage(comm,"Prepare fixed NURBS RCR outlets",[&] {
        if(ports.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::length_error("Too many local RCR tags");
        result.reserve(ports.size());
        for(const auto& port:ports) {
            result.emplace_back(port,global,dt);
            local.push_back(port.outlet.tag);
        }
    });
    // Exchange only tag ownership, never face vectors. A split outlet with
    // separate partial fluxes would omit the cross-face terms of the tangent.
    long long total=static_cast<long long>(local.size());
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&total,1,MPI_LONG_LONG_INT,MPI_SUM,comm));
    if(!total) return result;
    if(total>std::numeric_limits<int>::max()) throw std::length_error("Too many global RCR tags");
    int ranks=0;
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    const int n=static_cast<int>(local.size());
    std::vector<int> counts,starts,tags;
    collective::local_stage(comm,"Allocate RCR tag exchange",[&] {
        counts.resize(ranks);
        starts.resize(ranks);
        tags.resize(static_cast<std::size_t>(total));
    });
    collective::check(comm,MPI_Allgather(&n,1,MPI_INT,counts.data(),1,MPI_INT,comm));
    for(int i=1;i<ranks;++i) starts[i]=starts[i-1]+counts[i-1];
    collective::check(comm,MPI_Allgatherv(local.data(),n,MPI_INT,tags.data(),counts.data(),starts.data(),MPI_INT,comm));
    std::sort(tags.begin(),tags.end());
    if(std::adjacent_find(tags.begin(),tags.end())!=tags.end())
        throw std::runtime_error("Each fixed NURBS RCR tag must be integrated exactly once");
    if(ordered_tags) *ordered_tags=std::move(tags);
    return result;
}
} // namespace eonsim::iga::detail
