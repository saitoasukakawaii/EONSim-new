#pragma once
#include "scalar_hex_gpu_kernels.hpp"
#include "../algebra/linear/fsi_kernels.hpp"
#include "../algebra/linear/gpu_operator.hpp"
#include "../algebra/linear/gpu_kernels.hpp"
#include <algorithm>
#include <climits>
#include <numeric>

namespace eonsim::hex_detail {
// Host is the private scalar Hex MatShell context. Keep its CPU multiply
// intact for the lift, nullspace test and independent final residual.
template<class Host>
class DeviceHex final:public gpu::DeviceOperator {
    HexBasis basis;
    nonlinear_detail::FixedExchange halo;
    int owned=0,ghosts=0,cells=0,traces=0,terms=0;
    gpu::Buffer<int> nodes,offsets,sources,send_map;
    gpu::Buffer<unsigned char> fixed;
    gpu::Buffer<double> metric,robin,contributions,send,ghost;
    bool ready=false;

    template<class T> void upload(gpu::Buffer<T>& dst,const std::vector<T>& values) {
        dst.reserve(values.size());
        stream.upload(dst.data(),values.data(),values.size());
    }

    void setup(const Host& op,const std::vector<PetscInt>& permutation) {
        const int n=basis.nodes;
        const auto total=op.cells.size()*n*n*n+op.traces.size()*n*n;
        if(total>INT_MAX||halo.source.size()>INT_MAX-total)
            throw std::length_error("CUDA Hex contributions exceed local index range");
        terms=static_cast<int>(total);
        cells=static_cast<int>(op.cells.size());
        traces=static_cast<int>(op.traces.size());
        std::vector<int> column;
        std::vector<double> metrics(std::size_t(cells)*384),weights;
        column.reserve(total);
        weights.reserve(std::size_t(traces)*16);
        const auto append=[&](int id) {
            if(id<0||id>=owned+ghosts) throw std::runtime_error("Invalid CUDA Hex node");
            column.push_back(op.fixed[id]?-1:id<owned?id:owned+static_cast<int>(permutation[id-owned]));
        };
        for(int c=0;c<cells;++c) {
            const auto& cell=op.cells[c];
            for(auto id:cell.dofs) append(id);
            for(int d=0;d<6;++d) for(int q=0;q<64;++q)
                metrics[std::size_t(c)*384+64*d+q]=cell.quadrature.metric[q][d];
        }
        for(const auto& trace:op.traces) {
            for(auto id:trace.dofs) append(id);
            const auto& w=trace.quadrature.robin_weight;
            weights.insert(weights.end(),w.begin(),w.end());
        }
        if(column.size()!=total) throw std::runtime_error("Invalid CUDA Hex connectivity");
        // The transpose restriction gathers cell, face and returned ghost
        // contributions in a stable order. No atomic floating point adds.
        std::vector<int> rows(std::size_t(owned)+ghosts+1),entries,pack;
        pack.reserve(halo.source.size());
        for(auto id:halo.source) {
            if(id<0||id>=owned) throw std::runtime_error("Invalid CUDA Hex halo source");
            pack.push_back(static_cast<int>(id));
        }
        for(int id:column) if(id>=0) ++rows[id+1];
        for(int id:pack) if(!op.fixed[id]) ++rows[id+1];
        std::partial_sum(rows.begin(),rows.end(),rows.begin());
        entries.resize(rows.back());
        auto next=rows;
        for(int i=0;i<terms;++i) if(column[i]>=0) entries[next[column[i]]++]=i;
        for(std::size_t i=0;i<pack.size();++i) if(!op.fixed[pack[i]])
            entries[next[pack[i]]++]=terms+static_cast<int>(i);
        contributions.reserve(total+pack.size());
        send.reserve(pack.size());
        ghost.reserve(ghosts);
        fixed.reserve(owned);
        stream.upload(fixed.data(),op.fixed.data(),owned);
        upload(nodes,column);
        upload(offsets,rows);
        upload(sources,entries);
        upload(send_map,pack);
        upload(metric,metrics);
        upload(robin,weights);
        stream.wait();
    }
public:
    DeviceHex(const gpu::Team& t,gpu::Stream& s):DeviceOperator(t,s) {}
    const char* name() const override { return "hex_partial"; }
    std::size_t bytes() const override {
        return nodes.bytes()+offsets.bytes()+sources.bytes()+send_map.bytes()+fixed.bytes()+
            metric.bytes()+robin.bytes()+contributions.bytes()+send.bytes()+ghost.bytes();
    }

    void prepare(Mat matrix,Vec prototype) override {
        products=0;
        halo_bytes=0;
        rebuilt=refreshed=!ready;
        // A scalar Hex shell is immutable and lives for one solve only.
        if(ready) return;
        Host* context=nullptr;
        std::vector<PetscSFNode> owners;
        team.local("CUDA Hex layout",[&] {
            EONSIM_PETSC(MatShellGetContext(matrix,&context));
            const auto& space=*context->space;
            basis=context->basis;
            PetscInt first,last;
            EONSIM_PETSC(VecGetOwnershipRange(prototype,&first,&last));
            if((basis.nodes!=3&&basis.nodes!=4)||space.begin!=first||space.owned!=std::size_t(last-first)||
               space.algebra_ids.size()<space.owned||space.algebra_ids.size()>INT_MAX||
               context->fixed.size()!=space.algebra_ids.size())
                throw std::runtime_error("Invalid CUDA Hex Q2/Q3 local layout");
            owned=static_cast<int>(space.owned);
            ghosts=static_cast<int>(space.algebra_ids.size()-space.owned);
            PetscLayout layout=nullptr;
            EONSIM_PETSC(MatGetLayouts(matrix,nullptr,&layout));
            owners.resize(ghosts);
            for(int i=0;i<ghosts;++i) {
                const auto id=space.algebra_ids[owned+i];
                EONSIM_PETSC(PetscLayoutFindOwnerIndex(layout,id,&owners[i].rank,&owners[i].index));
            }
            if(ghosts&&team.size==1) throw std::runtime_error("Unexpected serial Hex ghost nodes");
        });
        std::vector<PetscInt> order;
        if(team.size>1) order=halo.build(team.comm,owners,true);
        team.local("CUDA Hex setup",[&] { setup(*context,order); });
        ready=true;
    }

    void apply(double* x,double* y) override {
        ++products;
        if(team.size>1) {
            team.local("CUDA Hex halo pack",[&] {
                gpu::check(gpu::gather(stream.queue,static_cast<int>(halo.send.size()),send_map.data(),x,send.data()),
                           "CUDA Hex halo gather");
                stream.download(halo.send.data(),send.data(),halo.send.size());
                stream.wait();
            });
            halo.start_packed();
            halo.finish();
        }
        team.local("CUDA Hex contraction",[&] {
            stream.upload(ghost.data(),halo.recv.data(),halo.recv.size());
            gpu::check(apply_hex(stream.queue,basis,cells,traces,
                {owned,nodes.data(),metric.data(),robin.data(),x,ghost.data(),contributions.data()}),"CUDA Hex tensor");
            if(team.size>1) {
                gpu::check(reduce_hex(stream.queue,ghosts,offsets.data()+owned,sources.data(),contributions.data(),
                    ghost.data()),"CUDA Hex ghost rows");
                stream.download(halo.recv.data(),ghost.data(),halo.recv.size());
                stream.wait();
            }
        });
        if(team.size>1) {
            halo.reverse_packed();
            halo_bytes+=2*(halo.send.size()+halo.recv.size())*sizeof(double);
        }
        team.local("CUDA Hex owned rows",[&] {
            if(!halo.send.empty()) stream.upload(contributions.data()+terms,halo.send.data(),halo.send.size());
            gpu::check(reduce_hex(stream.queue,owned,offsets.data(),sources.data(),contributions.data(),
                y,fixed.data(),x),"CUDA Hex row sum");
        });
    }
};
} // namespace eonsim::hex_detail
