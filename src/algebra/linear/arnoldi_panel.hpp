#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>
#if defined(__AVX512F__) || defined(__AVX2__)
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

#if defined(__AVX512F__) || defined(__AVX2__)
    static double horizontal_sum(__m256d x) noexcept {
        const auto halves=_mm_add_pd(_mm256_castpd256_pd128(x),_mm256_extractf128_pd(x,1));
        return _mm_cvtsd_f64(_mm_add_sd(halves,_mm_unpackhi_pd(halves,halves)));
    }
#endif
    template<int N>
    static void dot_columns(const Slice* v,int n,const double* x,double* out) noexcept {
        double sums[N]{};
        int i=0;
#if defined(__AVX512F__)
        // A ZMM holds the two AVX2 reduction chains in its lower and upper
        // halves. Fold them in the same order, including the scalar tail.
        __m512d acc[N]{};
        for(;i+8<=n;i+=8) {
            const auto a=_mm512_loadu_pd(x+i);
            for(int k=0;k<N;++k)
                acc[k]=_mm512_add_pd(acc[k],_mm512_mul_pd(a,_mm512_load_pd(v[k].v+i)));
        }
        for(int k=0;k<N;++k) {
            const auto lo=_mm512_maskz_extractf64x4_pd(0x0f,acc[k],0);
            const auto hi=_mm512_maskz_extractf64x4_pd(0x0f,acc[k],1);
            sums[k]=horizontal_sum(_mm256_add_pd(lo,hi));
        }
#elif defined(__AVX2__)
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
#if defined(__AVX512F__)
        __m512d h[N];
        for(int k=0;k<N;++k) h[k]=_mm512_set1_pd(coeff[k]);
        for(;i+8<=n;i+=8) {
            auto a=_mm512_loadu_pd(x+i);
            for(int k=0;k<N;++k)
                a=_mm512_add_pd(a,_mm512_mul_pd(h[k],_mm512_load_pd(v[k].v+i)));
            _mm512_storeu_pd(x+i,a);
        }
        if(i<n) {
            const auto mask=static_cast<__mmask8>((1u<<(n-i))-1u);
            auto a=_mm512_maskz_loadu_pd(mask,x+i);
            for(int k=0;k<N;++k) {
                const auto b=_mm512_maskz_load_pd(mask,v[k].v+i);
                a=_mm512_add_pd(a,_mm512_mul_pd(h[k],b));
            }
            _mm512_mask_storeu_pd(x+i,mask,a);
            return;
        }
#elif defined(__AVX2__)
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

    // The final column group sees the actual residual, including cancellation.
    // Accumulate its squares in registers before the updated rows leave L1.
    template<int N>
    static double finish_columns(const Slice* v,int n,const double* coeff,double* x) noexcept {
        int i=0;
        double sum=0.;
#if defined(__AVX2__)
        __m256d h[N];
        for(int k=0;k<N;++k) h[k]=_mm256_set1_pd(coeff[k]);
        auto u=_mm256_setzero_pd(),w=u;
        for(;i+8<=n;i+=8) {
            auto a=_mm256_loadu_pd(x+i),b=_mm256_loadu_pd(x+i+4);
            for(int k=0;k<N;++k) {
                a=_mm256_add_pd(a,_mm256_mul_pd(h[k],_mm256_load_pd(v[k].v+i)));
                b=_mm256_add_pd(b,_mm256_mul_pd(h[k],_mm256_load_pd(v[k].v+i+4)));
            }
            u=_mm256_add_pd(u,_mm256_mul_pd(a,a));
            w=_mm256_add_pd(w,_mm256_mul_pd(b,b));
            _mm256_storeu_pd(x+i,a);
            _mm256_storeu_pd(x+i+4,b);
        }
        alignas(32) double lanes4[4];
        _mm256_store_pd(lanes4,_mm256_add_pd(u,w));
        sum=(lanes4[0]+lanes4[1])+(lanes4[2]+lanes4[3]);
#endif
        for(;i<n;++i) {
            double a=x[i];
            for(int k=0;k<N;++k) a+=coeff[k]*v[k].v[i];
            x[i]=a;
            sum+=a*a;
        }
        return sum;
    }
    int extent(std::size_t offset) const noexcept {
        return static_cast<int>(std::min<std::size_t>(rows-offset,rows_per_slab));
    }
public:
    int workers=1;
    static constexpr auto slab_size=rows_per_slab;
    static constexpr int lanes =
#if defined(__AVX512F__)
        8;
#elif defined(__AVX2__)
        4;
#else
        1;
#endif
    // Full-width dot products only. Both x86 paths handle 8 rows per
    // iteration, and the 896-row slab size is a multiple of 8.
    std::uint64_t dot_vectors(int columns) const noexcept {
        static_assert(rows_per_slab%8==0);
        return lanes==1 ? 0 : (rows/8)*(8/lanes)*static_cast<std::uint64_t>(columns);
    }
    // A resize starts a new basis. Repeated solves reuse the allocation.
    void resize(std::int64_t local_rows,int max_columns) {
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
#ifdef _OPENMP
        if(workers>1&&count>=8&&rows>=4096) {
            // Split on a four-column boundary. Each dot visits slabs in
            // serial order, with no cross-thread floating-point reduction.
#pragma omp parallel for schedule(static) num_threads(workers)
            for(int j=0;j<count;j+=4) {
                for(std::size_t r=0;r<rows;r+=rows_per_slab) {
                    auto* v=data.data()+(r/rows_per_slab)*capacity+j;
                    const auto n=extent(r);
                    if(count-j>=4) dot_columns<4>(v,n,x+r,out+j);
                    else {
                        if(count-j>=2) dot_columns<2>(v,n,x+r,out+j);
                        if((count-j)&1) dot_columns<1>(v+count-j-1,n,x+r,out+count-1);
                    }
                }
            }
            return;
        }
#endif
        std::size_t next=0;
        complete_dots(count,x,out,next,rows);
    }
    // Consume only slabs whose last row has received its halo contribution.
    // The cursor is local to one multiply. Dot order matches dots() exactly.
    void complete_dots(int count,const double* x,double* out,std::size_t& next,
                       std::size_t ready) const noexcept {
        assert(ready<=rows&&next<=ready&&count>=0&&static_cast<std::size_t>(count)<=capacity);
        for(;next<ready&&next+extent(next)<=ready;next+=extent(next)) {
            const auto r=next;
            const auto* v=data.data()+(r/rows_per_slab)*capacity;
            const int n=extent(r);
            int j=0;
#if defined(__AVX512F__)
            for(;j<=count-8;j+=8) dot_columns<8>(v+j,n,x+r,out+j);
#endif
            for(;j<=count-4;j+=4) dot_columns<4>(v+j,n,x+r,out+j);
            if(j<=count-2) { dot_columns<2>(v+j,n,x+r,out+j); j+=2; }
            if(j<count) dot_columns<1>(v+j,n,x+r,out+j);
        }
    }
    // As in add(), visit the columns in order. Only the last group also
    // measures the norm. A rank without rows still contributes zero to MPI.
    double add_norm2(int count,const double* coeff,double* x) const noexcept {
        assert(count>0&&static_cast<std::size_t>(count)<=capacity);
        double sum=0.;
        for(std::size_t r=0;r<rows;r+=rows_per_slab) {
            const auto* v=data.data()+(r/rows_per_slab)*capacity;
            const int n=extent(r);
            int j=0;
            for(;j<count-4;j+=4) add_columns<4>(v+j,n,coeff+j,x+r);
            switch(count-j) {
                case 4: sum+=finish_columns<4>(v+j,n,coeff+j,x+r); break;
                case 3: sum+=finish_columns<3>(v+j,n,coeff+j,x+r); break;
                case 2: sum+=finish_columns<2>(v+j,n,coeff+j,x+r); break;
                case 1: sum+=finish_columns<1>(v+j,n,coeff+j,x+r); break;
            }
        }
        return sum;
    }
    void normalize_store(int col,double factor,double* x) noexcept {
        assert(col>=0&&static_cast<std::size_t>(col)<capacity);
        for(std::size_t r=0;r<rows;r+=rows_per_slab) {
            auto* dst=data[(r/rows_per_slab)*capacity+col].v;
            for(int i=0,n=extent(r);i<n;++i) {
                const double y=x[r+i]*factor;
                x[r+i]=y;
                dst[i]=y;
            }
        }
    }
    // x += V coeff, preserving the order of the columns.
    void add(int count,const double* coeff,double* x) const noexcept {
        assert(count>=0&&static_cast<std::size_t>(count)<=capacity);
        if(!count) return;
        auto slab=[&](std::size_t r) {
            const auto* v=data.data()+(r/rows_per_slab)*capacity;
            const int n=extent(r);
            int j=0;
#if defined(__AVX512F__)
            for(;j<=count-8;j+=8) add_columns<8>(v+j,n,coeff+j,x+r);
#endif
            for(;j<=count-4;j+=4) add_columns<4>(v+j,n,coeff+j,x+r);
            if(j<=count-2) { add_columns<2>(v+j,n,coeff+j,x+r); j+=2; }
            if(j<count) add_columns<1>(v+j,n,coeff+j,x+r);
        };
#ifdef _OPENMP
        if(workers>1&&count>=4&&rows>=4096) {
#pragma omp parallel for schedule(static) num_threads(workers)
            for(std::size_t r=0;r<rows;r+=rows_per_slab) slab(r);
            return;
        }
#endif
        for(std::size_t r=0;r<rows;r+=rows_per_slab) slab(r);
    }
};
} // namespace eonsim::nonlinear_detail
