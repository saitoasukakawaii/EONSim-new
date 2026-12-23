#pragma once
// Local real-double blocks. No PETSc handles, communication or global-sized work arrays.
#include "eonsim/dof_semantics.hpp"
#include <algorithm>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

namespace eonsim::blocked {

// Only consecutive components share storage. A pressure next to its velocity
// may join it. Mesh and solid copies of the same point remain distinct.
template<class I>
std::vector<I> partition(I n,I nodal_width,const std::vector<DofKey>& keys) {
    if(n<0||nodal_width<0||(nodal_width&&n%nodal_width)||
       (!keys.empty()&&keys.size()!=static_cast<std::size_t>(n)))
        throw std::invalid_argument("Invalid local block layout");
    std::vector<I> cuts{0};
    for(I i=1;i<n;++i) {
        bool join=false;
        if(keys.empty()) join=nodal_width&&i%nodal_width;
        else {
            const auto& a=keys[i-1];
            const auto& b=keys[i];
            join=a.kind==DofEntity::vertex&&a.kind==b.kind&&a.entity==b.entity&&
                 a.domain==b.domain&&a.mode==b.mode&&a.space==b.space;
        }
        if(!join) cuts.push_back(i);
    }
    if(n) cuts.push_back(n);
    return cuts;
}

// Row-major scalar slab for a single BAIJ block row, shaped [bs][nblocks*bs].
// Each input row may touch a different subset of the columns (e.g. Dirichlet).
template<class I>
struct FixedRow {
    std::vector<I> columns;
    std::vector<double> slab;

    void reset() { columns.clear(); }
    void include(I size,I count,const I* ids) {
        for(I j=0;j<count;++j) columns.push_back(ids[j]/size);
    }
    void allocate(I size) {
        std::sort(columns.begin(),columns.end());
        columns.erase(std::unique(columns.begin(),columns.end()),columns.end());
        if(columns.size()>slab.max_size()/size/size) throw std::length_error("BSR row too large");
        slab.assign(columns.size()*size*size,0.);
    }
    void fill(I size,I row,I count,const I* ids,const double* values) {
        auto it=columns.begin();
        for(I j=0;j<count;++j) {
            const auto block=ids[j]/size;
            while(it!=columns.end()&&*it<block) ++it;
            if(it==columns.end()||*it!=block) throw std::invalid_argument("Inconsistent BSR row");
            slab[(row*columns.size()+static_cast<std::size_t>(it-columns.begin()))*size+ids[j]%size]=values[j];
        }
    }
};

// Explicit VBR: local scalar partitions, compressed block rows and offsets
// into row-major, possibly rectangular dense blocks. One packing map per
// fixed AIJ graph, reused across Newton iterations without borrowing CSR data.
template<class I>
struct VariableRows {
    std::vector<I> rows,cols,column;
    std::vector<std::size_t> ptr,offset,slot;
    std::vector<double> values;

    static void check(const std::vector<I>& cuts) {
        if(cuts.empty()||cuts.front()!=0||
           std::adjacent_find(cuts.begin(),cuts.end(),std::greater_equal<I>())!=cuts.end())
            throw std::invalid_argument("Invalid VBR partition");
    }
    void build(const std::vector<I>& r,const std::vector<I>& c,const I* ia,const I* ja) {
        check(r); check(c);
        if(!ia||ia[0]!=0) throw std::invalid_argument("Invalid CSR row offsets");
        rows=r; cols=c;
        ptr.assign(1,0); offset.assign(1,0); column.clear(); slot.clear();
        std::vector<I> block(c.back());
        for(std::size_t j=0;j+1<c.size();++j)
            std::fill(block.begin()+c[j],block.begin()+c[j+1],static_cast<I>(j));
        std::vector<std::size_t> location(c.size()-1);
        std::vector<I> touched;
        for(std::size_t k=0;k+1<r.size();++k) {
            touched.clear();
            for(I i=r[k];i<r[k+1];++i) {
                if(ia[i+1]<ia[i]) throw std::invalid_argument("Unordered CSR row offsets");
                for(I t=ia[i];t<ia[i+1];++t) {
                    if(!ja||ja[t]<0||ja[t]>=c.back()||(t>ia[i]&&ja[t]<=ja[t-1]))
                        throw std::invalid_argument("Invalid or duplicate AIJ column");
                    const I b=block[ja[t]];
                    if(location[b]==0) {
                        touched.push_back(b);
                        location[b]=1;
                    }
                }
            }
            std::sort(touched.begin(),touched.end());
            for(const auto b:touched) {
                column.push_back(b);
                const auto width=static_cast<std::size_t>(c[b+1]-c[b]);
                const auto height=static_cast<std::size_t>(r[k+1]-r[k]);
                if(width>(values.max_size()-offset.back())/height)
                    throw std::length_error("VBR value buffer too large");
                location[b]=offset.back();
                offset.push_back(offset.back()+width*height);
            }
            ptr.push_back(column.size());
            for(I i=r[k];i<r[k+1];++i) for(I t=ia[i];t<ia[i+1];++t) {
                const auto b=block[ja[t]];
                const auto width=static_cast<std::size_t>(c[b+1]-c[b]);
                slot.push_back(location[b]+(i-r[k])*width+(ja[t]-c[b]));
            }
            for(auto b:touched) location[b]=0;
        }
        values.assign(offset.back(),0.);
    }
    void update(const double* a) {
        // Every stored CSR entry is overwritten, including numeric zeros.
        // Padding is zeroed on build and never targeted by a slot.
        for(std::size_t i=0;i<slot.size();++i) values[slot[i]]=a[i];
    }
    // Accumulate into y. Owning caller initializes y once for both MPI parts.
    template<bool Transpose=false>
    void add(const double* x,double* y) const noexcept {
        for(std::size_t k=0;k+1<rows.size();++k)
            for(auto p=ptr[k];p<ptr[k+1];++p) {
                const I b=column[p];
                const auto* v=values.data()+offset[p];
                for(I i=rows[k];i<rows[k+1];++i)
                    for(I j=cols[b];j<cols[b+1];++j) {
                        if constexpr(Transpose) y[j]+=(*v++)*x[i];
                        else y[i]+=(*v++)*x[j];
                    }
            }
    }
};
} // namespace eonsim::blocked
