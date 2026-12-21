#pragma once
#include <petscsys.h>
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <stdexcept>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace eonsim::nonlinear_detail {
// Local Arnoldi basis. Each row slab packs short contiguous slices of all
// columns so the current x slice stays in L1 while visiting the basis.
// Only the caller performs reductions or changes the orthogonalization rule.
class ArnoldiPanel {
    // 7 KiB per column gives long streams without a 4 KiB stride between them.
    static constexpr int rows_per_slab=896;
    struct alignas(64) Slice { double v[rows_per_slab]; };
    std::vector<Slice> data;
    std::size_t rows=0,capacity=0;

#if defined(__AVX2__)
    static double horizontal_sum(__m256d x) noexcept {
        const auto halves=_mm_add_pd(_mm256_castpd256_pd128(x),_mm256_extractf128_pd(x,1));
        return _mm_cvtsd_f64(_mm_add_sd(halves,_mm_unpackhi_pd(halves,halves)));
    }
#endif
    template<int N>
    static void dot_columns(const Slice* v,int n,const double* x,double* out) noexcept {
        double sums[N]{};
        int i=0;
#if defined(__AVX2__)
        // Two independent accumulators per column break the reduction chain.
        __m256d lo[N]{},hi[N]{};
        for(;i+8<=n;i+=8) {
            const auto a=_mm256_loadu_pd(x+i),b=_mm256_loadu_pd(x+i+4);
            for(int k=0;k<N;++k) {
                lo[k]=_mm256_add_pd(lo[k],_mm256_mul_pd(a,_mm256_load_pd(v[k].v+i)));
                hi[k]=_mm256_add_pd(hi[k],_mm256_mul_pd(b,_mm256_load_pd(v[k].v+i+4)));
            }
        }
        for(int k=0;k<N;++k) sums[k]=horizontal_sum(_mm256_add_pd(lo[k],hi[k]));
#endif
        for(;i<n;++i)
            for(int k=0;k<N;++k) sums[k]+=v[k].v[i]*x[i];
        for(int k=0;k<N;++k) out[k]+=sums[k];
    }

    template<int N>
    static void add_columns(const Slice* v,int n,const double* coeff,double* x) noexcept {
        int i=0;
#if defined(__AVX2__)
        __m256d h[N];
        for(int k=0;k<N;++k) h[k]=_mm256_set1_pd(coeff[k]);
        for(;i+8<=n;i+=8) {
            auto a=_mm256_loadu_pd(x+i),b=_mm256_loadu_pd(x+i+4);
            for(int k=0;k<N;++k) {
                a=_mm256_add_pd(a,_mm256_mul_pd(h[k],_mm256_load_pd(v[k].v+i)));
                b=_mm256_add_pd(b,_mm256_mul_pd(h[k],_mm256_load_pd(v[k].v+i+4)));
            }
            _mm256_storeu_pd(x+i,a);
            _mm256_storeu_pd(x+i+4,b);
        }
#endif
        for(;i<n;++i)
            for(int k=0;k<N;++k) x[i]+=coeff[k]*v[k].v[i];
    }

    int extent(std::size_t offset) const noexcept {
        return static_cast<int>(std::min<std::size_t>(rows-offset,rows_per_slab));
    }
public:
    // A resize starts a new basis. Repeated solves reuse the allocation.
    void resize(PetscInt local_rows,int max_columns) {
        if(local_rows<0||max_columns<0) throw std::invalid_argument("Negative Arnoldi panel size");
        const auto n=static_cast<std::size_t>(local_rows);
        const auto slabs=n/rows_per_slab+(n%rows_per_slab!=0);
        const auto m=static_cast<std::size_t>(max_columns);
        if(m&&slabs>data.max_size()/m) throw std::length_error("Arnoldi panel too large");
        data.resize(slabs*m);
        rows=n;
        capacity=m;
    }
    void store(int j,const double* x) noexcept {
        assert(j>=0&&static_cast<std::size_t>(j)<capacity);
        for(std::size_t r=0;r<rows;r+=rows_per_slab)
            std::copy_n(x+r,extent(r),data[(r/rows_per_slab)*capacity+j].v);
    }
    // out[0:count] = V^T x, without MPI. A zero-row rank contributes zeros.
    void dots(int count,const double* x,double* out) const noexcept {
        assert(count>=0&&static_cast<std::size_t>(count)<=capacity);
        if(!count) return;
        std::fill_n(out,count,0.);
        for(std::size_t r=0;r<rows;r+=rows_per_slab) {
            const auto* v=data.data()+(r/rows_per_slab)*capacity;
            const int n=extent(r);
            int j=0;
            for(;j<=count-4;j+=4) dot_columns<4>(v+j,n,x+r,out+j);
            if(j<=count-2) { dot_columns<2>(v+j,n,x+r,out+j); j+=2; }
            if(j<count) dot_columns<1>(v+j,n,x+r,out+j);
        }
    }
    // x += V coeff, preserving the order of the columns.
    void add(int count,const double* coeff,double* x) const noexcept {
        assert(count>=0&&static_cast<std::size_t>(count)<=capacity);
        if(!count) return;
        for(std::size_t r=0;r<rows;r+=rows_per_slab) {
            const auto* v=data.data()+(r/rows_per_slab)*capacity;
            const int n=extent(r);
            int j=0;
            for(;j<=count-4;j+=4) add_columns<4>(v+j,n,coeff+j,x+r);
            if(j<=count-2) { add_columns<2>(v+j,n,coeff+j,x+r); j+=2; }
            if(j<count) add_columns<1>(v+j,n,coeff+j,x+r);
        }
    }
};
} // namespace eonsim::nonlinear_detail
