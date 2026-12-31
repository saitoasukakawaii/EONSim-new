#pragma once
#include "assembly_plan.hpp"
#include <algorithm>
#include <numeric>

namespace eonsim::fsi_detail {

// Each destination stripe belongs to exactly one queue. Runs that span
// stripes are split once at setup. The stable scatter below keeps all
// contributions to a given scalar in the original cell/row/column order,
// including repeated entries from eliminated wall and ALE aliases.
struct FsiCooTiles {
    static constexpr std::size_t tile=256;
    static constexpr std::uint32_t stripe=64;
    struct Span {
        std::uint32_t target;
        std::uint32_t source:23;
        std::uint32_t length:8;
        std::uint32_t trace:1;
    };
    static_assert(sizeof(Span)==8);
    static_assert(tile*FsiCellComponents::max_dofs*FsiCellComponents::max_dofs<=(1u<<23));
    std::vector<Span> spans;
    std::vector<std::size_t> offsets;

    void build(const std::vector<FsiCellAssembly>& cells,
               const std::vector<FsiAssemblyPlan::Run>& runs,
               std::size_t stride,std::size_t workers) {
        if(workers<2||stride>FsiCellComponents::max_dofs)
            throw std::logic_error("Invalid FSI COO tile dimensions");
        const auto width=stride*stride;
        const auto queues=((cells.size()+tile-1)/tile)*workers;
        offsets.assign(queues+1,0);
        const auto visit=[&](const auto& emit) {
            for(std::size_t e=0;e<cells.size();++e) {
                const auto& cell=cells[e];
                if(cell.active.dofs()>static_cast<int>(stride)||cell.coo_begin>cell.coo_end||cell.coo_end>runs.size())
                    throw std::logic_error("Invalid FSI COO tile source");
                const auto base=(e%tile)*width;
                const auto first=(e/tile)*workers;
                for(auto k=cell.coo_begin;k<cell.coo_end;++k) {
                    const auto& run=runs[k];
                    for(std::uint32_t start=0;start<run.length;) {
                        const auto target=run.target+start;
                        const auto n=std::min(run.length-start,stripe-target%stripe);
                        const auto source=static_cast<std::uint32_t>(base+run.source+start);
                        emit(first+(target/stripe)%workers,Span{target,source,n,run.trace});
                        start+=n;
                    }
                }
            }
        };
        visit([&](std::size_t queue,Span){++offsets[queue+1];});
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        spans.resize(offsets.back());
        auto cursor=offsets;
        visit([&](std::size_t queue,Span span){spans[cursor[queue]++]=span;});
    }

    // Pure numerical scatter. No allocation, PETSc or MPI on worker threads.
    void scatter(std::size_t queue,const double* batch,double* values,double mesh_dt) const noexcept {
        for(std::size_t k=offsets[queue];k<offsets[queue+1];++k) {
            const auto& span=spans[k];
            const auto* src=batch+span.source;
            auto* dst=values+span.target;
            const auto add=[&](int n) {
                if(span.trace) {
                    for(int i=0;i<n;++i) dst[i]+=src[i]*mesh_dt;
                } else {
                    for(int i=0;i<n;++i) dst[i]+=src[i];
                }
            };
            switch(span.length) {
                case 1:add(1);break;
                case 3:add(3);break;
                case 4:add(4);break;
                case 7:add(7);break;
                default:add(span.length);
            }
        }
    }
};

} // namespace eonsim::fsi_detail
