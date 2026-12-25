#pragma once
/** @file Small SoA arithmetic pack for independent fluid/solid element actions.
 * Each lane belongs to one cell. No reductions or reordering within a cell;
 * no fast-math requirement, MPI, PETSc or allocation in arithmetic operations.
 */
#include <array>
#include <cstddef>
#if defined(__AVX512F__) && defined(EONSIM_ELEMENT_SIMD) && EONSIM_ELEMENT_SIMD
#include <immintrin.h>
#define EONSIM_ACTION_AVX512 1
#endif
#if defined(EONSIM_ELEMENT_SIMD) && EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#define EONSIM_ACTION_SIMD _Pragma("omp simd")
#else
#define EONSIM_ACTION_SIMD
#endif
namespace eonsim {
#ifdef EONSIM_ACTION_AVX512
inline constexpr std::size_t action_batch_width=8;
#else
inline constexpr std::size_t action_batch_width=4;
#endif
struct alignas(action_batch_width*sizeof(double)) ActionLanes {
    static constexpr std::size_t width=action_batch_width;
    std::array<double,width> values{};
    ActionLanes()=default;
    ActionLanes(double value) { values.fill(value); }
#ifdef EONSIM_ACTION_AVX512
    // Only the internal SoA packs require alignment. Cell inputs and outputs
    // keep their scalar layout, including the last partially filled pack.
    __m512d load() const { return _mm512_load_pd(values.data()); }
    static ActionLanes packed(__m512d x) {
        ActionLanes out;
        _mm512_store_pd(out.values.data(),x);
        return out;
    }
    friend ActionLanes operator+(const ActionLanes& a,const ActionLanes& b) {
        return packed(_mm512_add_pd(a.load(),b.load()));
    }
    friend ActionLanes operator-(const ActionLanes& a,const ActionLanes& b) {
        return packed(_mm512_sub_pd(a.load(),b.load()));
    }
    friend ActionLanes operator*(const ActionLanes& a,const ActionLanes& b) {
        return packed(_mm512_mul_pd(a.load(),b.load()));
    }
    friend ActionLanes operator/(const ActionLanes& a,const ActionLanes& b) {
        return packed(_mm512_div_pd(a.load(),b.load()));
    }
    ActionLanes& operator+=(const ActionLanes& b) { return *this=*this+b; }
    ActionLanes& operator-=(const ActionLanes& b) { return *this=*this-b; }
#else
    friend ActionLanes operator+(const ActionLanes& a,const ActionLanes& b) {
        ActionLanes out;
        EONSIM_ACTION_SIMD
        for(std::size_t i=0;i<width;++i) out.values[i]=a.values[i]+b.values[i];
        return out;
    }
    friend ActionLanes operator-(const ActionLanes& a,const ActionLanes& b) {
        ActionLanes out;
        EONSIM_ACTION_SIMD
        for(std::size_t i=0;i<width;++i) out.values[i]=a.values[i]-b.values[i];
        return out;
    }
    friend ActionLanes operator*(const ActionLanes& a,const ActionLanes& b) {
        ActionLanes out;
        EONSIM_ACTION_SIMD
        for(std::size_t i=0;i<width;++i) out.values[i]=a.values[i]*b.values[i];
        return out;
    }
    friend ActionLanes operator/(const ActionLanes& a,const ActionLanes& b) {
        ActionLanes out;
        EONSIM_ACTION_SIMD
        for(std::size_t i=0;i<width;++i) out.values[i]=a.values[i]/b.values[i];
        return out;
    }
    ActionLanes& operator+=(const ActionLanes& b) {
        EONSIM_ACTION_SIMD
        for(std::size_t i=0;i<width;++i) values[i]+=b.values[i];
        return *this;
    }
    ActionLanes& operator-=(const ActionLanes& b) {
        EONSIM_ACTION_SIMD
        for(std::size_t i=0;i<width;++i) values[i]-=b.values[i];
        return *this;
    }
#endif
};
}
#undef EONSIM_ACTION_AVX512
#undef EONSIM_ACTION_SIMD
