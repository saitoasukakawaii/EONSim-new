#pragma once
#include "eonsim/vascular_boundary.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "fsi/rcr_coupling.hpp"
#include "../core/collective_stage.hpp"

namespace eonsim::fluid_detail {
// Static condensation of the FSI pressure port. With b=integral N n,
// Q=b^T u, R=b(offset+Z Q), J=Z b b^T. Only the owner inserts each row.
struct FixedPort {
    std::vector<PetscInt> columns;
    std::vector<double> weights,row;
    std::vector<std::pair<PetscInt,double>> owned;
    FixedPort(MPI_Comm comm,const FluidBoundaryPlan& plan,AlgebraLayout& layout,int tag) {
        // Exchange only trace entries, independent of the interior mesh size.
        std::map<PetscInt,double> local;
        for(const auto& m:plan.moments) if(m.tag==tag)
            for(int c=0;c<3;++c) if(m.outward[c]!=0)
                local[layout.local_to_global[FlowNode::dof(m.node,c)]]+=m.outward[c];
        int ranks=0;
        collective::check(comm,MPI_Comm_size(comm,&ranks));
        std::vector<int> sizes(ranks),offsets(ranks);
        const int n=static_cast<int>(local.size());
        collective::check(comm,MPI_Allgather(&n,1,MPI_INT,sizes.data(),1,MPI_INT,comm));
        int total=0;
        for(int rank=0;rank<ranks;++rank) {
            if(sizes[rank]<0||sizes[rank]>std::numeric_limits<int>::max()-total)
                throw std::runtime_error("RCR trace exceeds MPI count");
            offsets[rank]=total;
            total+=sizes[rank];
        }
        std::vector<PetscInt> ids,all_ids(total);
        std::vector<double> values,all_values(total);
        for(const auto& [id,w]:local) { ids.push_back(id);values.push_back(w); }
        collective::check(comm,MPI_Allgatherv(ids.data(),n,MPIU_INT,all_ids.data(),sizes.data(),offsets.data(),MPIU_INT,comm));
        collective::check(comm,MPI_Allgatherv(values.data(),n,MPI_DOUBLE,all_values.data(),sizes.data(),offsets.data(),MPI_DOUBLE,comm));
        std::map<PetscInt,double> trace;
        for(int i=0;i<total;++i) trace[all_ids[i]]+=all_values[i];
        for(const auto& [id,w]:trace) if(w!=0) {
            columns.push_back(id);
            weights.push_back(w);
            if(id>=layout.begin&&id<layout.begin+layout.owned) owned.emplace_back(id-layout.begin,w);
        }
        if(columns.empty()) throw std::runtime_error("Empty RCR trace");
        row.resize(columns.size());
        const PetscInt diag=static_cast<PetscInt>(owned.size()),off=static_cast<PetscInt>(columns.size())-diag;
        for(const auto& v:owned) {
            auto& d=layout.diagonal.at(v.first);
            auto& o=layout.off_diagonal.at(v.first);
            d+=std::min(diag,layout.owned-d);
            o+=std::min(off,layout.global-layout.owned-o);
        }
    }
};
struct FixedPorts {
    std::vector<FixedPort> ports;
    std::vector<fsi_detail::OutletState> history;
    std::vector<RcrStage> stages;
    std::vector<double> flux;
    FixedPorts(MPI_Comm comm,const FluidBoundaryPlan& plan,AlgebraLayout& layout,const FluidConfig& f) {
        for(const auto& o:f.rcr_outlets) {
            ports.emplace_back(comm,plan,layout,o.tag);
            history.push_back({o.initial_capacitor_pressure,o.initial_capacitor_pressure,0});
        }
        flux.resize(ports.size());
    }
    void measure(MPI_Comm comm,const std::vector<double>& x) {
        if(ports.empty()) return;
        std::fill(flux.begin(),flux.end(),0.);
        for(std::size_t i=0;i<ports.size();++i)
            for(const auto& [k,w]:ports[i].owned) flux[i]+=w*x[k];
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,flux.data(),static_cast<int>(flux.size()),MPI_DOUBLE,MPI_SUM,comm));
    }
    void assemble(MPI_Comm comm,PetscInt begin,const std::vector<double>& x,Vec r,Mat j) {
        measure(comm,x);
        for(std::size_t i=0;i<ports.size();++i) {
            auto& port=ports[i];
            const auto& stage=stages[i];
            const double p=std::fma(stage.total_impedance,flux[i],stage.offset);
            for(const auto& [k,w]:port.owned) {
                const PetscInt id=begin+k;
                EONSIM_PETSC(VecSetValue(r,id,w*p,ADD_VALUES));
                if(j) {
                    for(std::size_t n=0;n<port.row.size();++n)
                        port.row[n]=w*stage.total_impedance*port.weights[n];
                    EONSIM_PETSC(MatSetValues(j,1,&id,static_cast<PetscInt>(port.row.size()),port.columns.data(),port.row.data(),ADD_VALUES));
                }
            }
        }
    }
    std::vector<double> pack() const {
        std::vector<double> out;
        for(const auto& h:history) out.insert(out.end(),{h.capacitor,h.previous,h.rate});
        return out;
    }
    void restore(const std::vector<double>& data) {
        for(std::size_t i=0;i<history.size();++i) history[i]={data.at(3*i),data.at(3*i+1),data.at(3*i+2)};
    }
    void accept(MPI_Comm comm,const std::vector<double>& x,bool alpha,const AlphaStep& map) {
        measure(comm,x);
        for(std::size_t i=0;i<ports.size();++i) {
            auto& h=history[i];
            const auto& s=stages[i];
            const double pc=std::fma(s.capacitance_impedance,flux[i],s.endpoint?s.capacitor_offset:s.offset);
            const double rate=static_cast<double>(s.rate_offset+s.rate_impedance*flux[i]);
            h=fsi_detail::advance_outlet(h,pc,rate,alpha&&!s.endpoint,map,map.h);
            if(!std::isfinite(h.capacitor)||!std::isfinite(h.rate)) throw std::runtime_error("Nonfinite RCR state");
        }
    }
};
}
