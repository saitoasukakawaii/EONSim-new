#include "../src/physics/fsi/coo_tiles.hpp"
#include <cstring>
#include <iostream>
#include <stdexcept>

using namespace eonsim;
using namespace eonsim::fsi_detail;

namespace {
void check(bool ok) {
    if(!ok) throw std::runtime_error("Incorrect tiled FSI COO scatter");
}

// Independently emulate the serial cell / run iteration. Queue order is
// reversed to exercise independence without a runtime dependency on OpenMP.
void exercise(std::size_t count,std::size_t workers) {
    constexpr int stride=28;
    constexpr int width=stride*stride;
    constexpr int entries=732;
    std::vector<FsiAssemblyPlan::Run> runs;
    std::vector<FsiCellAssembly> cells;
    std::vector<double> batch(width*FsiCooTiles::tile);
    for(std::size_t e=0;e<count;++e) {
        const bool fluid=(e%3!=0);
        const FsiCellComponents active=fluid?FsiCellComponents(0,7):FsiCellComponents(7,3);
        const auto first=runs.size();
        if(e%10!=9) {
            // An unaligned interval spanning four stripe boundaries,
            // a repeated target, and mixed trace factors in one cell.
            if(fluid) runs.push_back({63,511,255,0});
            runs.push_back({59,0,7,1});
            runs.push_back({62,4,4,0});
            runs.push_back({63,12,1,1});
            runs.push_back({static_cast<std::uint32_t>(128+e%523),16,3,0});
        }
        cells.push_back({active,0,first,runs.size()});
    }
    FsiCooTiles plan;
    plan.build(cells,runs,stride,workers);
    check(plan.offsets.size()==((count+FsiCooTiles::tile-1)/FsiCooTiles::tile)*workers+1);
    check(plan.offsets.back()==plan.spans.size());
    for(double dt:{0.,0.002,0.125}) {
        std::vector<double> reference(entries,1.1),trial(reference);
        for(std::size_t begin=0;begin<count;begin+=FsiCooTiles::tile) {
            const auto end=std::min(begin+FsiCooTiles::tile,count);
            for(auto e=begin;e<end;++e) {
                const auto& cell=cells[e];
                auto* tangent=batch.data()+(e-begin)*width;
                for(int k=0;k<cell.active.dofs()*cell.active.dofs();++k)
                    tangent[k]=(e%2?-1.:1.)*(k+1.)/(e+1.+dt);
                for(auto k=cell.coo_begin;k<cell.coo_end;++k) {
                    const auto& run=runs[k];
                    for(int i=0;i<run.length;++i)
                        reference[run.target+i]+=tangent[run.source+i]*(run.trace?dt:1.);
                }
            }
            std::vector<std::size_t> owner(entries,workers);
            for(auto w=workers;w>0;--w) {
                const auto q=begin/FsiCooTiles::tile*workers+(w-1);
                for(auto i=plan.offsets[q];i<plan.offsets[q+1];++i) {
                    const auto& s=plan.spans[i];
                    check(s.source+s.length<=(end-begin)*width);
                    for(std::uint32_t j=0;j<s.length;++j) {
                        auto& prior=owner.at(s.target+j);
                        check(prior==workers||prior==w-1);
                        prior=w-1;
                    }
                }
                plan.scatter(q,batch.data(),trial.data(),dt);
            }
            check(!std::memcmp(trial.data(),reference.data(),sizeof(double)*entries));
        }
    }
}
} // namespace

int main() {
    for(auto n:{0,1,255,256,257,517})
        for(auto workers:{2,3,8}) exercise(n,workers);
    std::cout<<"fsi_coo_tiles_verified\n";
}
