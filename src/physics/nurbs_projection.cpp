#include "nurbs_fsi_detail.hpp"
#include <stdexcept>

namespace eonsim::iga {
namespace {
using Index=std::size_t;
using Vector=std::vector<double>;

GrevilleTransfer transpose(const GrevilleTransfer& c) {
    GrevilleTransfer t;
    auto& g=t.graph;
    g.offsets.resize(c.graph.offsets.size());
    for(Index col:c.graph.columns) ++g.offsets[col+1];
    for(Index k=1;k<g.offsets.size();++k) g.offsets[k]+=g.offsets[k-1];
    auto next=g.offsets;
    g.columns.resize(c.graph.columns.size());
    t.values.resize(c.values.size());
    for(Index i=0;i+1<c.graph.offsets.size();++i)
        for(Index k=c.graph.offsets[i];k<c.graph.offsets[i+1];++k) {
            const auto dst=next[c.graph.columns[k]]++;
            g.columns[dst]=i;
            t.values[dst]=c.values[k];
        }
    return t;
}

// Accumulate one row at a time. Only the touched indices need clearing.
// This avoids storing the intermediate C^T P or any dense patch matrix.
struct Row {
    std::vector<Index> touched;
    std::vector<unsigned char> seen;
    Vector values;
    explicit Row(Index n):seen(n),values(n) {}
    void add(Index col,double x) {
        if(!seen[col]) {
            touched.push_back(col);
            seen[col]=1;
        }
        values[col]+=x;
    }
    void clear() {
        for(Index col:touched) {
            seen[col]=0;
            values[col]=0;
        }
        touched.clear();
    }
};

template<bool symbolic,class Output>
void project(const GrevilleTransfer& ct,const LowOrderPattern& p,const Vector& entries,
             const GrevilleTransfer& c,const detail::PatchPair& pair,double dt,Output emit) {
    const Index n=p.offsets.size()-1;
    Row middle(n),out(n);
    for(Index i=0;i<n;++i) {
        for(Index a=ct.graph.offsets[i];a<ct.graph.offsets[i+1];++a) {
            const Index row=ct.graph.columns[a];
            for(Index b=p.offsets[row];b<p.offsets[row+1];++b)
                middle.add(p.columns[b],symbolic?0.:ct.values[a]*entries[b]);
        }
        for(Index j:middle.touched) {
            // C_1 already contains the trace contribution to interior mesh
            // samples. Only these columns need dt when the time step changes.
            const bool mesh=j>=pair.mesh(0) && j<pair.mesh(pair.inner);
            for(Index b=c.graph.offsets[j];b<c.graph.offsets[j+1];++b) {
                const Index col=c.graph.columns[b];
                const double scale=(mesh && col<pair.mesh(0))?dt:1.;
                out.add(col,symbolic?0.:middle.values[j]*c.values[b]*scale);
            }
        }
        emit(i,out);
        middle.clear();
        out.clear();
    }
}
} // namespace

GrevillePreconditioner::GrevillePreconditioner(const FsiPatch& patch)
    :pair_(patch.pair_),low_(patch.low_order_pattern()),transfer_(patch.greville_transfer(1.)),
     transpose_(transpose(patch.greville_transfer())) {
    auto& p=projected_;
    p.offsets.reserve(patch.size()+1);
    p.offsets.push_back(0);
    project<true>(transpose_,low_,{},transfer_,*pair_,1.,[&](Index,Row& row) {
        std::sort(row.touched.begin(),row.touched.end());
        p.columns.insert(p.columns.end(),row.touched.begin(),row.touched.end());
        p.offsets.push_back(p.columns.size());
    });
}

std::vector<double> GrevillePreconditioner::values(const FsiLinearization& frozen) const {
    // A different patch can have identical connectivity but different rational
    // weights. Reusing its transform would silently change the preconditioner.
    if(pair_!=frozen.data_->pair)
        throw std::invalid_argument("Greville preconditioner belongs to a different NURBS patch");
    const auto low=frozen.low_order_values(low_);
    Vector output(projected_.columns.size());
    project<false>(transpose_,low_,low,transfer_,*pair_,frozen.data_->p.dt,[&](Index i,const Row& row) {
        for(Index k=projected_.offsets[i];k<projected_.offsets[i+1];++k) {
            output[k]=row.values[projected_.columns[k]];
            if(!std::isfinite(output[k])) throw StepRejected("Nonfinite projected NURBS preconditioner");
        }
    });
    return output;
}

} // namespace eonsim::iga
