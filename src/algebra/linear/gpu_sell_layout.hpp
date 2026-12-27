#pragma once
#include <algorithm>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace eonsim::gpu {

// One immutable local sparsity pattern. The row permutation never changes
// column numbers or the order of entries within a row. Retain O(rows) host
// indices for subsequent numeric refreshes, no per-nonzero inverse map.
struct SellLayout {
    int height;
    std::vector<int> source,order,offset;

    template<class Index>
    SellLayout(int n,const Index* ia,int c,int sigma):height(c) {
        if(n<0||!ia||ia[0]!=0||c<1||c>256||sigma<1)
            throw std::invalid_argument("Invalid SELL-C-sigma shape");
        source.resize(std::size_t(n)+1);
        for(int i=0;i<n;++i) {
            if(ia[i+1]<ia[i]||ia[i+1]>INT_MAX) throw std::length_error("Invalid SELL input row offsets");
            source[i+1]=static_cast<int>(ia[i+1]);
        }
        order.resize(n);
        std::iota(order.begin(),order.end(),0);
        if(sigma>1) for(int first=0;first<n;) {
            const int last=first+std::min(n-first,sigma);
            std::stable_sort(order.begin()+first,order.begin()+last,
                [&](int a,int b) { return length(a)>length(b); });
            first=last;
        }
        offset.reserve(std::size_t(n)/c+2);
        offset.push_back(0);
        for(int first=0;first<n;) {
            const int last=first+std::min(n-first,c);
            int width=0;
            for(int i=first;i<last;++i) width=std::max(width,length(order[i]));
            if(width>(INT_MAX-offset.back())/c)
                throw std::length_error("SELL-C-sigma padded matrix exceeds 32-bit indexing");
            offset.push_back(offset.back()+width*c);
            first=last;
        }
    }

    int length(int row) const { return source[row+1]-source[row]; }
    int slots() const { return offset.back(); }
    int rows() const { return static_cast<int>(order.size()); }

    template<class T,class Read>
    std::vector<T> pack(T padding,const Read& read) const {
        std::vector<T> result(slots(),padding);
        for(int i=0;i<rows();++i) {
            const int r=order[i];
            const auto start=std::size_t(offset[i/height])+i%height;
            for(int k=0;k<length(r);++k) result[start+std::size_t(k)*height]=read(source[r]+k);
        }
        return result;
    }
};

// The slot address in the FP64 array never changes. In a slice that fits,
// encode columns relative to their minimum after MPI ghost remapping.
// A wider slice uses the original 32-bit column numbers, with no truncation.
struct SellRange {
    int first; // column slot in the corresponding narrow or wide array
    int base;  // negative for a wide slice
};

struct SellColumns {
    std::vector<SellRange> ranges;
    std::vector<std::uint16_t> narrow;
    std::vector<int> wide;

    SellColumns(const SellLayout& plan,std::vector<int> indices) {
        if(indices.size()!=std::size_t(plan.slots()))
            throw std::invalid_argument("Inconsistent SELL column storage");
        const auto slices=plan.offset.size()-1;
        const auto metadata=slices*sizeof(SellRange);
        const auto saving=sizeof(int)-sizeof(std::uint16_t);
        if(saving*indices.size()<=metadata) {
            wide=std::move(indices);
            return;
        }
        ranges.reserve(slices);
        int count=0;
        for(std::size_t s=0;s<slices;++s) {
            const int first=plan.offset[s],end=plan.offset[s+1];
            int lo=INT_MAX,hi=-1;
            for(int j=first;j<end;++j) {
                const int col=indices[j];
                if(col>=0) {
                    lo=std::min(lo,col);
                    hi=std::max(hi,col);
                }
            }
            if(hi<0) lo=0;
            if(hi-lo<=std::numeric_limits<std::uint16_t>::max()) {
                ranges.push_back({count,lo});
                count+=end-first;
            } else ranges.push_back({first-count,-1});
        }
        // Do not pay more for descriptors than the saved column bytes.
        if(saving*count<=metadata) {
            ranges.clear();
            wide=std::move(indices);
            return;
        }
        narrow.resize(count);
        wide.resize(indices.size()-count);
        for(std::size_t s=0;s<slices;++s) {
            const auto range=ranges[s];
            const int first=plan.offset[s],end=plan.offset[s+1];
            if(range.base<0) {
                std::copy(indices.begin()+first,indices.begin()+end,wide.begin()+range.first);
            } else {
                // Padding is never read. Zero is only a placeholder here.
                for(int j=first;j<end;++j) narrow[range.first+(j-first)]=
                    indices[j]<0?0:static_cast<std::uint16_t>(indices[j]-range.base);
            }
        }
    }
};
} // namespace eonsim::gpu
