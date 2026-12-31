#pragma once
#include "../../core/kernel_threads.hpp"
#include <cstdio>
#include <string>
#include <petscmat.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>
#ifdef __AVX2__
#include <immintrin.h>
#endif
#ifdef _OPENMP
#include <atomic>
#include <omp.h>
#endif

namespace eonsim::pc_detail::packed_icc {
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
// Optional sequential ICC backend for the local ASM subdomains. PETSc owns the
// symbolic/numeric factorization and the original solve. Only the solve of a
// supported, independently checked factor is replaced. Never share work between
// matrices: an ASM reset may change both the local dimension and the ordering.
using Operation=void(*)(void);
using Symbolic=PetscErrorCode(*)(Mat,Mat,IS,const MatFactorInfo*);
using Numeric=PetscErrorCode(*)(Mat,Mat,const MatFactorInfo*);
using Solve=PetscErrorCode(*)(Mat,Vec,Vec);
inline constexpr char key[]="EONSimPackedICC";

// The global build disables contraction for assembly reproducibility. Use
// hardware FMA only here, in a separately verified approximate inverse.
inline double add_product(double x,double y,double sum) {
#if defined(FP_FAST_FMA) || defined(__FMA__)
    return std::fma(x,y,sum);
#else
    return x*y+sum;
#endif
}

struct Panel {
    PetscInt first,count;
    std::size_t column,value;
    bool triple;
    std::uint16_t tiles;
    double d0,d1,d2,u01,u02,u12;
};

// Each tile contains 3 rows by 4 consecutive targets. Keeping the targets
// adjacent permits unit-stride loads and stores in both triangular solves.
// Only the backward dot products change summation order.
#ifdef __AVX2__
inline __m256d tile_add(__m256d x,const double* a,__m256d sum) {
#ifdef __FMA__
    return _mm256_fmadd_pd(x,_mm256_loadu_pd(a),sum);
#else
    return _mm256_add_pd(sum,_mm256_mul_pd(x,_mm256_loadu_pd(a)));
#endif
}
inline double tile_sum(__m256d x) {
    const auto s=_mm_add_pd(_mm256_castpd256_pd128(x),_mm256_extractf128_pd(x,1));
    return _mm_cvtsd_f64(_mm_add_sd(s,_mm_unpackhi_pd(s,s)));
}
#endif

#ifdef _OPENMP
struct Schedule {
    std::vector<PetscInt> offset,ids;
    std::vector<PetscInt> cut;
    // Merge consecutive thin levels without permuting their topological
    // order. One worker owns each merged interval, so no level inside it
    // needs a barrier. Wider levels retain the cost-weighted split.
    void fold_thin() {
        std::size_t last=0;
        for(std::size_t l=1;l<offset.size();) {
            const auto lo=offset[l-1];
            auto end=l;
            if(offset[l]-lo<=3)
                while(end+1<offset.size()&&offset[end+1]-offset[end]<=3) ++end;
            ++last;
            cut[last]=end>l?offset[end]:cut[l];
            offset[last]=offset[end];
            l=end+1;
        }
        offset.resize(last+1);
        cut.resize(last+1);
    }

    // The two-thread layout often has a few large separator panels in a
    // level. Split contiguous ranges by nonzeros once per numeric factor.
    template<class Cost>
    void balance(Cost cost) {
        cut.resize(offset.size());
        for(std::size_t l=1;l<offset.size();++l) {
            const auto begin=offset[l-1],end=offset[l];
            std::size_t total=0,left=0;
            for(auto k=begin;k<end;++k) total+=cost(ids[k]);
            auto mid=begin;
            while(mid<end&&2*left+cost(ids[mid])<=total) left+=cost(ids[mid++]);
            cut[l]=mid;
        }
    }

    // Stable bucketing preserves row locality within a level.
    void build(const std::vector<PetscInt>& depth) {
        offset.assign(*std::max_element(depth.begin(),depth.end())+2,0);
        ids.resize(depth.size());
        for(auto l:depth) ++offset[l+1];
        for(std::size_t i=1;i<offset.size();++i) offset[i]+=offset[i-1];
        auto next=offset;
        for(PetscInt i=0;i<static_cast<PetscInt>(depth.size());++i) ids[next[depth[i]]++]=i;
    }
};

struct Levels {
    Schedule forward,backward;
    int actual_threads=0;
    std::size_t original_depth=0;
    std::vector<PetscInt> row;
    std::vector<std::uint16_t> source;
    std::vector<double> lower;

    // The serial forward scatter can have many writers to the same target.
    // Transpose just the inter-panel entries, in source row order, so every
    // row is reduced by a single owner with the original accumulation order.
    bool build(const std::vector<Panel>& panels,const std::vector<PetscInt>& order,
               const PetscInt* ptr,const PetscInt* col,const double* a) {
        const auto count=static_cast<PetscInt>(panels.size());
        std::vector<PetscInt> owner(order.size(),-1),f(count),b(count);
        for(auto i:order) {
            if(owner[i]!=-1) return false; // output permutation must be injective
            owner[i]=0;
        }
        for(PetscInt p=0;p<count;++p) {
            const auto& panel=panels[p];
            for(PetscInt k=0;k<(panel.triple?3:1);++k) owner[panel.first+k]=p;
        }
        row.assign(order.size()+1,0);
        for(PetscInt i=0;i<static_cast<PetscInt>(order.size());++i) {
            const auto p=owner[i];
            for(PetscInt j=ptr[i];j<ptr[i+1]-1;++j) {
                const auto q=owner[col[j]];
                if(p==q) continue;
                ++row[col[j]+1];
                f[q]=std::max(f[q],f[p]+1);
            }
        }
        for(std::size_t i=1;i<row.size();++i) row[i]+=row[i-1];
        lower.resize(row.back());
        source.resize(row.back());
        auto next=row;
        // Reverse traversal permits computing the independent backward
        // schedule in this same pass. Fill each lower row from its end.
        for(auto i=static_cast<PetscInt>(order.size());i-->0;) {
            const auto p=owner[i];
            for(PetscInt j=ptr[i];j<ptr[i+1]-1;++j) {
                const auto q=owner[col[j]];
                if(p==q) continue;
                const auto pos=--next[col[j]+1];
                lower[pos]=a[j];
                source[pos]=static_cast<std::uint16_t>(i);
                b[p]=std::max(b[p],b[q]+1);
            }
        }
        forward.build(f);
        backward.build(b);
        return true;
    }
    double gather(PetscInt i,double v,const double* t) const {
        for(PetscInt j=row[i];j<row[i+1];++j) v=add_product(lower[j],t[source[j]],v);
        return v;
    }
};
#endif

struct Context {
    bool reported_fallback=false;
    Symbolic symbolic=nullptr;
    Numeric numeric=nullptr;
    Solve original=nullptr;
    std::vector<PetscInt> order;
    std::vector<Panel> panels;
    std::vector<std::uint16_t> columns;
    std::vector<double> values,work;
    PetscInt threads=1;
    PetscBool tiles=PETSC_FALSE;
    PetscBool stream=PETSC_FALSE;
    PetscBool compact=PETSC_FALSE;
    PetscBool fold=PETSC_FALSE;
    PetscBool pair_tiles=PETSC_FALSE;
    std::size_t tile_pairs=0;
#ifdef __AVX2__
    // Back substitution consumes complete target components, unlike the
    // forward scatter. Pack its rows in sweep order once per numeric factor.
    struct alignas(32) Transpose { double row[3][4]; };
    std::vector<Transpose> reverse_tiles;
#endif
    bool solid=false,folded=false;
    PetscBool balance=PETSC_FALSE;
    PetscBool pair_schedule=PETSC_FALSE;
    PetscBool cache_tiles=PETSC_FALSE;
    bool nodal=false,lookahead=false,interleave=false;
    std::size_t tile_count=0;
    std::size_t padded_columns=0;
    PetscBool report=PETSC_FALSE,timing=PETSC_FALSE;
    double factor_seconds=0,solve_seconds=0;
    unsigned long long factors=0,solves=0;
    std::string prefix;
    ~Context() {
        if(timing&&factors)
            std::fprintf(stderr,"icc_cost prefix=%s factors=%llu factor_s=%.12g solves=%llu triangular_s=%.12g\n",
                prefix.empty()?"unclassified":prefix.c_str(),factors,factor_seconds,solves,solve_seconds);
    }
#ifdef _OPENMP
    std::unique_ptr<Levels> levels;
#endif

    // Cover a shared tail by disjoint windows. A missing entry
    // has a zero coefficient in each of the three rows. This trades extra
    // factor storage for eliminating the serial singleton update/dot loops.
    // Every valid target in a window already belongs to this or a later
    // panel. Serial scatter may touch a gap, but never another writer.
    void pack_stream(Panel& p,const PetscInt* row,const PetscInt* col,const double* a) {
        const auto i=p.first;
        const auto* targets=col+row[i]+2;
        const int width=nodal?3:4;
        for(PetscInt j=0;j<p.count;) {
            const PetscInt base=nodal?(targets[j]/3)*3:targets[j];
            columns.push_back(static_cast<std::uint16_t>(nodal?(base/3)*4:base));
            const auto offset=values.size();
            values.resize(offset+3*width,0.);
            do {
                const auto k=offset+(targets[j]-base);
                values[k]=a[row[i]+2+j];
                values[k+width]=a[row[i+1]+1+j];
                values[k+2*width]=a[row[i+2]+j];
                ++j;
            } while(j<p.count&&targets[j]-base<width);
            ++p.tiles;
        }
        padded_columns+=width*p.tiles-p.count;
        p.count=0;
        if(nodal) p.first=(i/3)*4;
    }

    // Let T be the unit lower 3x3 forward substitution on this node, D
    // the diagonal of reciprocal pivots, B the signed upper tail. Scatter
    // (T^t B)^t r directly from the unmodified node residual, store T^t D T r
    // for the reverse sweep, then add (T^t B) x_tail. Thus neither sweep
    // needs the within-node recurrence. Apply only to the packed copy of
    // each freshly computed numeric factor, including any zero-padded gaps.
    void fold_node(Panel& p) {
        const double a=p.u01,b=p.u02,c=p.u12;
        for(std::size_t j=p.value;j<values.size();j+=9) {
            for(int k=0;k<3;++k) {
                auto* v=values.data()+j+k;
                v[3]=add_product(c,v[6],v[3]);
                v[0]=add_product(a,v[3],add_product(b,v[6],v[0]));
            }
        }
        // Reuse the six panel coefficients for the symmetric T^t D T.
        const double r=add_product(a,c,b);
        p.u02=r*p.d2;
        p.u12=c*p.d2;
        p.u01=add_product(c,p.u02,a*p.d1);
        p.d0=add_product(r,p.u02,add_product(a,a*p.d1,p.d0));
        p.d1=add_product(c,p.u12,p.d1);
    }

#ifdef __AVX2__
    void pack_pairs() {
        for(const auto& p:panels) tile_pairs+=p.tiles/2;
        if(!tile_pairs) return;
        reverse_tiles.resize(tile_count);
        std::size_t offset=0;
        for(auto it=panels.rbegin();it!=panels.rend();++it) {
            const auto* v=values.data()+it->value;
            for(int j=0;j<it->tiles;++j,v+=9) {
                auto& dst=reverse_tiles[offset++];
                for(int k=0;k<3;++k) {
                    for(int l=0;l<3;++l) dst.row[k][l]=v[3*l+k];
                    dst.row[k][3]=0.;
                }
            }
        }
    }

    // Accumulate all three output components in SIMD lanes. Three partial
    // vectors per parity preserve the compact kernel's even/odd split, odd
    // tail and final (0+2)+(1+3) reduction without a horizontal sum per row.
    inline void paired_dot(const Panel& p,const double* t,const std::uint16_t* c,
                           double& z,double& y,double& w) const {
        const auto* a=reverse_tiles.data()+(tile_count-p.column-p.tiles);
        auto u0=_mm256_setzero_pd(),u1=u0,u2=u0,v0=u0,v1=u0,v2=u0;
        int j=0;
        for(;j+1<p.tiles;j+=2,a+=2) {
            if(lookahead&&j+5<p.tiles) {
                _mm_prefetch(reinterpret_cast<const char*>(t+c[j+4]),_MM_HINT_T0);
                _mm_prefetch(reinterpret_cast<const char*>(t+c[j+5]),_MM_HINT_T0);
            }
            const auto* x=t+c[j];
            const auto* b=t+c[j+1];
            u0=tile_add(_mm256_broadcast_sd(x),a[0].row[0],u0);
            v0=tile_add(_mm256_broadcast_sd(b),a[1].row[0],v0);
            u1=tile_add(_mm256_broadcast_sd(x+1),a[0].row[1],u1);
            v1=tile_add(_mm256_broadcast_sd(b+1),a[1].row[1],v1);
            u2=tile_add(_mm256_broadcast_sd(x+2),a[0].row[2],u2);
            v2=tile_add(_mm256_broadcast_sd(b+2),a[1].row[2],v2);
        }
        u0=_mm256_add_pd(u0,v0);
        u1=_mm256_add_pd(u1,v1);
        u2=_mm256_add_pd(u2,v2);
        if(j<p.tiles) {
            const auto* x=t+c[j];
            u0=tile_add(_mm256_broadcast_sd(x),a->row[0],u0);
            u1=tile_add(_mm256_broadcast_sd(x+1),a->row[1],u1);
            u2=tile_add(_mm256_broadcast_sd(x+2),a->row[2],u2);
        }
        alignas(32) double sum[4];
        _mm256_store_pd(sum,_mm256_add_pd(_mm256_add_pd(u0,u2),u1));
        z+=sum[0]; y+=sum[1]; w+=sum[2];
    }
#endif

    // F = U^T D U. In the scalar SeqSBAIJ ICC representation, each row
    // contains -U above the diagonal followed by the reciprocal pivot.
    // Consecutive rows of vector elements often have identical tails after
    // RCM. Store one column stream and three coefficients per shared entry.
    bool pack(PetscInt n,const PetscInt* row,const PetscInt* col,const double* a) {
#ifdef _OPENMP
        levels.reset();
#endif
        panels.clear();
        tile_count=0;
        tile_pairs=0;
#ifdef __AVX2__
        reverse_tiles.clear();
#endif
        padded_columns=0;
        nodal=false;
        folded=false;
        columns.clear();
        values.clear();
        if(n<=0||n>std::numeric_limits<std::uint16_t>::max()||
           static_cast<std::size_t>(n)!=order.size()||row[0]!=0) return false;
        for(PetscInt i=0;i<n;++i) {
            if(row[i+1]<=row[i]||col[row[i+1]-1]!=i||order[i]<0||order[i]>=n) return false;
            for(PetscInt j=row[i];j<row[i+1]-1;++j)
                if(col[j]<=i||col[j]>=n||(j>row[i]&&col[j]<=col[j-1])) return false;
        }
        const auto triple_at=[&](PetscInt i) {
            const PetscInt b=row[i],end=row[i+1]-1;
            return i+2<n && end-b>=2 && col[b]==i+1 && col[b+1]==i+2 &&
                row[i+2]-row[i+1]==end-b && row[i+3]-row[i+2]==end-b-1 &&
                col[row[i+1]]==i+2 &&
                std::equal(col+b+2,col+end,col+row[i+1]+1) &&
                std::equal(col+b+2,col+end,col+row[i+2]);
        };
        // A pure three-component factor can pad only the work vector.
        // Its 3x3 blocks need nine doubles instead of twelve. All offsets
        // into the padded vector must still fit the uint16 column stream.
        nodal=compact&&threads==1&&n%3==0&&(n/3)*4-1<=std::numeric_limits<std::uint16_t>::max();
        for(PetscInt i=0;nodal&&i<n;i+=3) nodal=triple_at(i);
        folded=nodal&&solid&&fold;
        if(nodal) work.assign((n/3)*4,0.);
        else if(stream&&threads==1) work.assign(n+3,0.); // Last window can start at n-1.
        else work.resize(n);
        values.reserve(row[n]-n);
        for(PetscInt i=0;i<n;) {
            const PetscInt b=row[i],end=row[i+1]-1;
            const bool triple=nodal||triple_at(i);
            Panel p{i,end-b-(triple?2:0),columns.size(),values.size(),triple,0,a[end],0,0,0,0,0};
            if(triple) {
                p.d1=a[row[i+2]-1]; p.d2=a[row[i+3]-1];
                p.u01=a[b]; p.u02=a[b+1]; p.u12=a[row[i+1]];
                if(nodal||(stream&&threads==1)) {
                    pack_stream(p,row,col,a);
                    if(folded) fold_node(p);
                    tile_count+=p.tiles;
                    panels.push_back(p);
                    i+=3;
                    continue;
                }
            }
            // Store every full tile first, followed by singleton targets.
            // Strictly sorted, matching tails prove all four target indices.
            const bool tiled=tiles&&triple&&threads==1;
            const auto full=[&](PetscInt j) {
                return j+4<=p.count&&col[b+2+j+3]-col[b+2+j]==3;
            };
            if(tiled) for(PetscInt j=0;j<p.count;) {
                if(!full(j)) { ++j; continue; }
                columns.push_back(static_cast<std::uint16_t>(col[b+2+j]));
                for(int k=0;k<3;++k) {
                    const auto* src=a+row[i+k]+(2-k)+j;
                    values.insert(values.end(),src,src+4);
                }
                ++p.tiles;
                j+=4;
            }
            for(PetscInt j=0;j<p.count;++j) {
                if(p.tiles&&full(j)) { j+=3; continue; }
                columns.push_back(static_cast<std::uint16_t>(col[b+(triple?2:0)+j]));
                values.push_back(a[b+(triple?2:0)+j]);
                if(triple) {
                    values.push_back(a[row[i+1]+1+j]);
                    values.push_back(a[row[i+2]+j]);
                }
            }
            p.count-=4*p.tiles;
            tile_count+=p.tiles;
            panels.push_back(p);
            i+=triple?3:1;
        }
        if(values.empty()) return false;
        // Each four-lane load from a three-wide coefficient row overlaps
        // the next row. The corresponding fourth work lane is always zero.
        if(nodal) values.push_back(0.);
#ifdef __AVX2__
        if(pair_tiles&&solid&&nodal) pack_pairs();
#endif
#ifdef _OPENMP
        if(threads>1) {
            auto plan=std::make_unique<Levels>();
            if(!plan->build(panels,order,row,col,a)) return false;
            plan->original_depth=plan->forward.offset.size()-1;
            if((balance||pair_schedule)&&threads==2) {
                plan->forward.balance([&](PetscInt id)->std::size_t {
                    const auto& p=panels[id];
                    return (p.triple?6:1)+plan->row[p.first+(p.triple?3:1)]-plan->row[p.first];
                });
                plan->backward.balance([&](PetscInt id)->std::size_t {
                    const auto& p=panels[id];
                    return p.triple?6+3*std::size_t(p.count)+12*std::size_t(p.tiles):1+p.count;
                });
                if(pair_schedule) {
                    plan->forward.fold_thin();
                    plan->backward.fold_thin();
                }
            }
            // A chain has no parallel work in either direction.
            if(plan->original_depth<panels.size()) levels=std::move(plan);
        }
#endif
        return true;
    }

    template<bool scale,bool nodes=false,bool Fold=false,bool Pair=false>
    void backward(const Panel& p,double* t) const {
        static_assert(!Fold||(nodes&&!scale));
        static_assert(!Pair||(nodes&&!scale));
        constexpr int width=nodes?3:4;
        const auto i=p.first;
        const auto* c=columns.data()+p.column;
        const auto* a=values.data()+p.value;
        double z=t[i];
        if constexpr(scale) z*=p.d0;
        if(Fold||p.triple) {
            double y=t[i+1],w=t[i+2];
            if constexpr(scale) {y*=p.d1;w*=p.d2;}
#ifdef __AVX2__
            if constexpr(Pair) {
                if(p.tiles) paired_dot(p,t,c,z,y,w);
            } else
#endif
            if(p.tiles) {
#ifdef __AVX2__
                auto u0=_mm256_setzero_pd(),u1=u0,u2=u0;
                int j=0;
                if(nodes||stream) {
                    // Two independent sets of sums shorten the FMA chain
                    // before the three coupled diagonal updates.
                    auto v0=u0,v1=u0,v2=u0;
                    for(;j+1<p.tiles;j+=2,a+=6*width) {
                        if(lookahead&&j+5<p.tiles) {
                            _mm_prefetch(reinterpret_cast<const char*>(t+c[j+4]),_MM_HINT_T0);
                            _mm_prefetch(reinterpret_cast<const char*>(t+c[j+5]),_MM_HINT_T0);
                        }
                        const auto x=_mm256_loadu_pd(t+c[j]);
                        const auto y1=_mm256_loadu_pd(t+c[j+1]);
                        u0=tile_add(x,a,u0);
                        u1=tile_add(x,a+width,u1);
                        u2=tile_add(x,a+2*width,u2);
                        v0=tile_add(y1,a+3*width,v0);
                        v1=tile_add(y1,a+4*width,v1);
                        v2=tile_add(y1,a+5*width,v2);
                    }
                    u0=_mm256_add_pd(u0,v0);
                    u1=_mm256_add_pd(u1,v1);
                    u2=_mm256_add_pd(u2,v2);
                }
                for(;j<p.tiles;++j,a+=3*width) {
                    const auto v=_mm256_loadu_pd(t+c[j]);
                    u0=tile_add(v,a,u0);
                    u1=tile_add(v,a+width,u1);
                    u2=tile_add(v,a+2*width,u2);
                }
                z+=tile_sum(u0); y+=tile_sum(u1); w+=tile_sum(u2);
#else
                for(int j=0;j<p.tiles;++j,a+=3*width) for(int k=0;k<width;++k) {
                    const auto v=t[c[j]+k];
                    z=add_product(a[k],v,z);
                    y=add_product(a[k+width],v,y);
                    w=add_product(a[k+2*width],v,w);
                }
#endif
                c+=p.tiles;
            }
            if constexpr(!Fold) {
                if constexpr(!Pair) for(PetscInt j=0;j<p.count;++j,a+=3) {
                    const double v=t[c[j]];
                    z=add_product(a[0],v,z);
                    y=add_product(a[1],v,y);
                    w=add_product(a[2],v,w);
                }
                y+=p.u12*w;
                z+=p.u01*y+p.u02*w;
            }
            t[i+1]=y; t[i+2]=w;
        } else {
            for(PetscInt j=0;j<p.count;++j) z=add_product(a[j],t[c[j]],z);
        }
        t[i]=z;
    }

#ifdef _OPENMP
    void parallel_apply(const double* rhs,double* x) {
        auto* t=work.data();
        const auto& f=levels->forward;
        const auto& b=levels->backward;
        // Each counter has one writer. A release publishes the completed
        // rows and the matching acquire protects dependent reads, including
        // the transition between the two sweeps. No reset within a solve.
        struct alignas(64) Progress { std::atomic<std::size_t> done{0}; };
        Progress progress[2];
#pragma omp parallel num_threads(threads)
        {
#pragma omp master
            { levels->actual_threads=omp_get_num_threads(); }
            const int tid=omp_get_thread_num(),team=omp_get_num_threads();
            const bool paired=pair_schedule&&team==2;
            const auto arrive=[&](std::size_t phase) {
                progress[tid].done.store(phase,std::memory_order_release);
                while(progress[1-tid].done.load(std::memory_order_acquire)<phase) {
#if defined(__AVX2__)
                    _mm_pause();
#endif
                }
            };
            // Use the actual team size. A runtime may supply only one worker.
            auto boundary=[&](const Schedule& s,std::size_t l,int part) {
                const auto lo=s.offset[l-1],hi=s.offset[l];
                if(!part) return lo;
                if(part==team) return hi;
                if(team==2&&!s.cut.empty()) return s.cut[l];
                const auto n=hi-lo;
                return PetscInt(lo+(n/team)*part+std::min<PetscInt>(part,n%team));
            };
            for(std::size_t l=1;l<f.offset.size();++l) {
                const auto end=boundary(f,l,tid+1);
                for(PetscInt k=boundary(f,l,tid);k<end;++k) {
                    const auto& p=panels[f.ids[k]];
                    const auto i=p.first;
                    // Traverse the three independent lower rows together; the
                    // within-panel edges remain explicit and in their original order.
                    if(interleave&&p.triple) {
                        const auto& ptr=levels->row;
                        PetscInt a=ptr[i],b0=ptr[i+1],c0=ptr[i+2];
                        double z=rhs[order[i]],y=rhs[order[i+1]],w=rhs[order[i+2]];
                        const auto step=[&](double& v,PetscInt& j) {
                            v=add_product(levels->lower[j],t[levels->source[j]],v);
                            ++j;
                        };
                        while(a<ptr[i+1]&&b0<ptr[i+2]&&c0<ptr[i+3]) {
                            step(z,a); step(y,b0); step(w,c0);
                        }
                        while(a<ptr[i+1]) step(z,a);
                        while(b0<ptr[i+2]) step(y,b0);
                        while(c0<ptr[i+3]) step(w,c0);
                        t[i]=z;
                        t[i+1]=y+p.u01*z;
                        t[i+2]=w+p.u02*z+p.u12*t[i+1];
                        continue;
                    }
                    const auto z=levels->gather(i,rhs[order[i]],t);
                    t[i]=z;
                    if(p.triple) {
                        const auto y=levels->gather(i+1,rhs[order[i+1]],t)+p.u01*z;
                        t[i+1]=y;
                        t[i+2]=levels->gather(i+2,rhs[order[i+2]],t)+p.u02*z+p.u12*y;
                    }
                }
                if(paired) arrive(l);
                else {
#pragma omp barrier
                }
            }
            // Keep forward values unscaled until their last consumer is
            // done. Fold D^-1 and the output permutation into backsolve.
            for(std::size_t l=1;l<b.offset.size();++l) {
                const auto end=boundary(b,l,tid+1);
                for(PetscInt k=boundary(b,l,tid);k<end;++k) {
                    const auto& p=panels[b.ids[k]];
                    backward<true>(p,t);
                    for(PetscInt j=p.first;j<=p.first+(p.triple?2:0);++j) x[order[j]]=t[j];
                }
                if(paired) {
                    if(l+1<b.offset.size()) arrive(f.offset.size()-1+l);
                } else {
#pragma omp barrier
                }
            }
        }
    }
#endif

    template<bool nodes,bool Prefetch=false,bool Fold=false,bool Pair=false>
    void serial_solve(const double* rhs,double* x) {
        static_assert(!Fold||nodes);
        static_assert(!Pair||nodes);
        constexpr int width=nodes?3:4;
        auto* t=work.data();
        if constexpr(nodes) {
            for(std::size_t i=0,j=0;i<order.size();i+=3,j+=4) {
                t[j]=rhs[order[i]]; t[j+1]=rhs[order[i+1]]; t[j+2]=rhs[order[i+2]];
            }
        } else for(std::size_t i=0;i<order.size();++i) t[i]=rhs[order[i]];
        for(const auto& p:panels) {
            const auto i=p.first;
            const auto* c=columns.data()+p.column;
            const auto* a=values.data()+p.value;
            const double z=t[i];
            if constexpr(!Fold) t[i]=z*p.d0;
            if(Fold||p.triple) {
                const double y=Fold?t[i+1]:t[i+1]+p.u01*z;
                const double w=Fold?t[i+2]:t[i+2]+p.u02*z+p.u12*y;
                if constexpr(Fold) {
                    t[i]=add_product(p.u02,w,add_product(p.u01,y,p.d0*z));
                    t[i+1]=add_product(p.u12,w,add_product(p.u01,z,p.d1*y));
                    t[i+2]=add_product(p.u12,y,add_product(p.u02,z,p.d2*w));
                } else {
                    t[i+1]=y*p.d1; t[i+2]=w*p.d2;
                }
                if(p.tiles) {
#ifdef __AVX2__
                    const auto broadcast=[](double s) {
                        return nodes?_mm256_set_pd(0.,s,s,s):_mm256_set1_pd(s);
                    };
                    const auto u0=broadcast(z),u1=broadcast(y),u2=broadcast(w);
                    int j=0;
                    // Distinct nodal columns are disjoint four-lane windows.
                    // Two update chains can run concurrently, including on
                    // sparse tails with non-consecutive target indices.
                    if constexpr(Pair) for(;j+1<p.tiles;j+=2,a+=18) {
                        if constexpr(Prefetch) if(j+5<p.tiles) {
                            _mm_prefetch(reinterpret_cast<const char*>(t+c[j+4]),_MM_HINT_T0);
                            _mm_prefetch(reinterpret_cast<const char*>(t+c[j+5]),_MM_HINT_T0);
                        }
                        auto* d0=t+c[j];
                        auto* d1=t+c[j+1];
                        auto v0=tile_add(u0,a,_mm256_loadu_pd(d0));
                        auto v1=tile_add(u0,a+9,_mm256_loadu_pd(d1));
                        v0=tile_add(u1,a+3,v0);
                        v1=tile_add(u1,a+12,v1);
                        _mm256_storeu_pd(d0,tile_add(u2,a+6,v0));
                        _mm256_storeu_pd(d1,tile_add(u2,a+15,v1));
                    }
                    // Two consecutive nonoverlapping tiles reuse all broadcasts.
                    // Nodal tiles are 4-wide in the work vector including padding.
                    else if(cache_tiles) for(;j+1<p.tiles;j+=2,a+=6*width) {
                        if(j+7<p.tiles) {
                            _mm_prefetch(reinterpret_cast<const char*>(t+c[j+6]),_MM_HINT_T0);
                            _mm_prefetch(reinterpret_cast<const char*>(t+c[j+7]),_MM_HINT_T0);
                        }
                        auto* d=t+c[j]; auto* e=t+c[j+1];
                        auto v=tile_add(u0,a,_mm256_loadu_pd(d));
                        auto q=tile_add(u0,a+3*width,_mm256_loadu_pd(e));
                        _mm256_storeu_pd(d,tile_add(u2,a+2*width,tile_add(u1,a+width,v)));
                        _mm256_storeu_pd(e,tile_add(u2,a+5*width,tile_add(u1,a+4*width,q)));
                    }
                    for(;j<p.tiles;++j,a+=3*width) {
                        if constexpr(Prefetch) if(j+4<p.tiles) _mm_prefetch(
                            reinterpret_cast<const char*>(t+c[j+4]),_MM_HINT_T0);
                        auto* dst=t+c[j];
                        const auto v=tile_add(u0,a,_mm256_loadu_pd(dst));
                        _mm256_storeu_pd(dst,tile_add(u2,a+2*width,tile_add(u1,a+width,v)));
                    }
#else
                    for(int j=0;j<p.tiles;++j,a+=3*width) for(int k=0;k<width;++k) {
                        auto& dst=t[c[j]+k];
                        dst=add_product(a[k+2*width],w,add_product(a[k+width],y,add_product(a[k],z,dst)));
                    }
#endif
                    c+=p.tiles;
                }
                if constexpr(!Fold) for(PetscInt j=0;j<p.count;++j,a+=3)
                    t[c[j]]=add_product(a[2],w,add_product(a[1],y,add_product(a[0],z,t[c[j]])));
            } else {
                for(PetscInt j=0;j<p.count;++j) t[c[j]]=add_product(a[j],z,t[c[j]]);
            }
        }
        if(interleave) {
            // Finalize the permutation while a completed panel is still hot.
            for(auto it=panels.rbegin();it!=panels.rend();++it) {
                backward<false,nodes,Fold,Pair>(*it,t);
                const auto i=it->first;
                const auto base=nodes?i/4*3:i;
                x[order[base]]=t[i];
                if(it->triple) {
                    x[order[base+1]]=t[i+1];
                    x[order[base+2]]=t[i+2];
                }
            }
            return;
        }
        for(auto it=panels.rbegin();it!=panels.rend();++it) backward<false,nodes,Fold,Pair>(*it,t);
        if constexpr(nodes) {
            for(std::size_t i=0,j=0;i<order.size();i+=3,j+=4) {
                x[order[i]]=t[j]; x[order[i+1]]=t[j+1]; x[order[i+2]]=t[j+2];
            }
        } else for(std::size_t i=0;i<order.size();++i) x[order[i]]=t[i];
    }

    void serial_apply(const double* rhs,double* x) {
#ifdef __AVX2__
        if(tile_pairs) {
            if(folded&&lookahead) return serial_solve<true,true,true,true>(rhs,x);
            if(folded) return serial_solve<true,false,true,true>(rhs,x);
            if(lookahead) return serial_solve<true,true,false,true>(rhs,x);
            return serial_solve<true,false,false,true>(rhs,x);
        }
#endif
        if(folded&&lookahead) serial_solve<true,true,true>(rhs,x);
        else if(folded) serial_solve<true,false,true>(rhs,x);
        else if(lookahead&&nodal) serial_solve<true,true>(rhs,x);
        else if(lookahead) serial_solve<false,true>(rhs,x);
        else if(nodal) serial_solve<true>(rhs,x);
        else serial_solve<false>(rhs,x);
    }

    void apply(const double* rhs,double* x) {
#ifdef _OPENMP
        if(levels) return parallel_apply(rhs,x);
#endif
        serial_apply(rhs,x);
    }
};

inline PetscErrorCode solve(Mat f,Vec rhs,Vec x) {
    Context* ctx=nullptr;
    PetscCall(PetscObjectContainerQuery(reinterpret_cast<PetscObject>(f),key,&ctx));
    const double* b=nullptr;
    double* y=nullptr;
    PetscCall(VecGetArrayRead(rhs,&b));
    PetscCall(VecGetArrayWrite(x,&y));
    const auto start=ctx->timing?MPI_Wtime():0.;
    ctx->apply(b,y);
    if(ctx->timing) { ctx->solve_seconds+=MPI_Wtime()-start; ++ctx->solves; }
    PetscCall(VecRestoreArrayWrite(x,&y));
    PetscCall(VecRestoreArrayRead(rhs,&b));
    return PETSC_SUCCESS;
}

// Probe on every numeric refresh. A backend/layout change or incompatible
// permutation must leave the native solve in place, never a previous cache.
inline PetscErrorCode verify(Mat f,Context& ctx,bool& ok,double& relative) {
    const auto n=static_cast<PetscInt>(ctx.order.size());
    std::vector<double> rhs(n),ref(n),test(n);
    for(PetscInt i=0;i<n;++i)
        rhs[i]=static_cast<double>((std::uint32_t(i)*2654435761u+1013904223u)>>8)/8388608.-1.;
    Vec b=nullptr,x=nullptr;
    PetscCall(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,rhs.data(),&b));
    PetscCall(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,ref.data(),&x));
    const auto error=ctx.original(f,b,x);
    PetscCall(VecDestroy(&x));
    PetscCall(VecDestroy(&b));
    PetscCall(error);
    ctx.apply(rhs.data(),test.data());
    double scale=0.,diff=0.;
    for(PetscInt i=0;i<n;++i) {
        if(!std::isfinite(ref[i])||!std::isfinite(test[i])) return PETSC_SUCCESS;
        scale=std::max(scale,std::abs(ref[i]));
        diff=std::max(diff,std::abs(ref[i]-test[i]));
    }
    if(scale>0.) relative=diff/scale;
    ok=scale>0 && diff<=1.e-11*scale;
    return PETSC_SUCCESS;
}

inline PetscErrorCode numeric(Mat f,Mat a,const MatFactorInfo* info) {
    Context* ctx=nullptr;
    auto obj=reinterpret_cast<PetscObject>(f);
    PetscCall(PetscObjectContainerQuery(obj,key,&ctx));
    if(ctx->original) PetscCall(MatSetOperation(f,MATOP_SOLVE,reinterpret_cast<Operation>(ctx->original)));
    const auto start=ctx->timing?MPI_Wtime():0.;
    PetscCall(ctx->numeric(f,a,info));
    if(ctx->timing) {
        ctx->factor_seconds+=MPI_Wtime()-start;
        ++ctx->factors;
    }
    if(ctx->timing||ctx->report||ctx->fold||ctx->pair_tiles) {
        const char* prefix=nullptr;
        PetscCall(MatGetOptionsPrefix(a,&prefix));
        if(!prefix||!*prefix) PetscCall(MatGetOptionsPrefix(f,&prefix));
        ctx->prefix=prefix?prefix:"";
        ctx->solid=ctx->prefix=="fieldsplit_solid_sub_";
    }
    Operation op=nullptr;
    PetscCall(MatGetOperation(f,MATOP_SOLVE,&op));
    ctx->original=reinterpret_cast<Solve>(op);
    PetscBool sbaij=PETSC_FALSE;
    MatFactorError error;
    PetscInt bs=0;
    PetscCall(MatFactorGetError(f,&error));
    PetscCall(PetscObjectTypeCompare(obj,MATSEQSBAIJ,&sbaij));
    PetscCall(MatGetBlockSize(f,&bs));
    if(!op||!sbaij||bs!=1||error!=MAT_FACTOR_NOERROR) return PETSC_SUCCESS;
    PetscInt n=0;
    const PetscInt *row=nullptr,*col=nullptr;
    PetscBool done=PETSC_FALSE;
    PetscCall(MatGetRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&n,&row,&col,&done));
    if(!done) return PETSC_SUCCESS;
    double* values=nullptr;
    PetscCall(MatSeqSBAIJGetArray(f,&values));
    bool packed=false;
    try { packed=ctx->pack(n,row,col,values); } catch(...) { packed=false; }
    PetscCall(MatSeqSBAIJRestoreArray(f,&values));
    PetscCall(MatRestoreRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&n,&row,&col,&done));
    bool ok=false;
    double relative=-1.;
    if(packed) {
        try { PetscCall(verify(f,*ctx,ok,relative)); } catch(...) { ok=false; }
    }
    if(ok) PetscCall(MatSetOperation(f,MATOP_SOLVE,reinterpret_cast<Operation>(solve)));
    else if(!ctx->reported_fallback) {
        PetscCall(PetscPrintf(PETSC_COMM_SELF,"optimization_fallback kernel=icc effective=PETSc reason=packing or probe failed\n"));
        ctx->reported_fallback=true;
    }
    if(ctx->report) {
        int rank=0,team=1;
        std::size_t depth=0,original=0;
        PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&rank));
#ifdef _OPENMP
        if(ok&&ctx->levels) {
            team=ctx->levels->actual_threads;
            depth=ctx->levels->forward.offset.size()-1;
            original=ctx->levels->original_depth;
        }
#endif
        PetscCall(PetscPrintf(PETSC_COMM_SELF,"eon_icc rank=%d packed=%d rows=%zu panels=%zu "
            "threads=%" PetscInt_FMT " team=%d levels=%zu probe_relative=%.12g tiles=%zu stream=%d padded=%zu compact=%d interleave=%d paired=%d original_levels=%zu solid=%d fold=%d pair_tiles=%d tile_pairs=%zu\n",
            rank,int(ok),ctx->order.size(),ctx->panels.size(),ctx->threads,team,depth,relative,ctx->tile_count,
            int(ok&&!ctx->nodal&&ctx->stream&&ctx->threads==1&&ctx->tile_count),ctx->padded_columns,int(ok&&ctx->nodal),int(ok&&ctx->interleave),
            int(ok&&ctx->pair_schedule&&team==2),original,int(ctx->solid),int(ok&&ctx->folded),
            int(ok&&ctx->tile_pairs!=0),ok?ctx->tile_pairs:std::size_t(0)));
    }
    PetscCall(PetscInfo(f,"eon_icc: packed=%d rows=%zu panels=%zu\n",int(ok),ctx->order.size(),ctx->panels.size()));
    return PETSC_SUCCESS;
}

inline PetscErrorCode symbolic(Mat f,Mat a,IS p,const MatFactorInfo* info) {
    Context* ctx=nullptr;
    PetscCall(PetscObjectContainerQuery(reinterpret_cast<PetscObject>(f),key,&ctx));
    PetscCall(ctx->symbolic(f,a,p,info));
    Operation op=nullptr;
    PetscCall(MatGetOperation(f,MATOP_CHOLESKY_FACTOR_NUMERIC,&op));
    if(!op) return PETSC_SUCCESS;
    if(op!=reinterpret_cast<Operation>(numeric)) ctx->numeric=reinterpret_cast<Numeric>(op);
    ctx->order.clear();
    if(p) {
        PetscInt n=0;
        PetscCall(ISGetLocalSize(p,&n));
        if(n>0&&n<=std::numeric_limits<std::uint16_t>::max()) {
            const PetscInt* order=nullptr;
            PetscCall(ISGetIndices(p,&order));
            try { ctx->order.assign(order,order+n); } catch(...) { ctx->order.clear(); }
            PetscCall(ISRestoreIndices(p,&order));
        }
    }
    PetscCall(MatSetOperation(f,MATOP_CHOLESKY_FACTOR_NUMERIC,reinterpret_cast<Operation>(numeric)));
    return PETSC_SUCCESS;
}

inline PetscErrorCode create(Mat a,MatFactorType type,Mat* f) {
    PetscInt threads=1;
    PetscCall(kernel_threads("-eon_threads_icc","-eon_icc_threads",&threads));
    PetscCheck(threads>=1&&threads<=256,PETSC_COMM_SELF,PETSC_ERR_ARG_OUTOFRANGE,
               "-eon_icc_threads must be in 1..256");
#ifndef _OPENMP
    PetscCheck(threads==1,PETSC_COMM_SELF,PETSC_ERR_SUP,"-eon_icc_threads > 1 requires OpenMP");
#else
    if(threads>1) {
        int provided=MPI_THREAD_SINGLE;
        PetscCallMPI(MPI_Query_thread(&provided));
        PetscCheck(provided>=MPI_THREAD_FUNNELED,PETSC_COMM_SELF,PETSC_ERR_SUP,
                   "-eon_icc_threads > 1 requires at least MPI_THREAD_FUNNELED");
    }
#endif
    PetscCall(MatGetFactor(a,MATSOLVERPETSC,type,f));
    Operation op=nullptr;
    PetscCall(MatGetOperation(*f,MATOP_ICCFACTOR_SYMBOLIC,&op));
    if(!op) return PETSC_SUCCESS;
    auto ctx=std::unique_ptr<Context>(new(std::nothrow) Context);
    if(!ctx) return PETSC_SUCCESS;
    PetscInt kernels=0;
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-eon_fsi_accel",&kernels,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_p0_icc_cache",&ctx->cache_tiles,nullptr));
    ctx->lookahead=kernels&256;
    ctx->interleave=(kernels&16384)||ctx->cache_tiles;
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_balance",&ctx->balance,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_pair",&ctx->pair_schedule,nullptr));
    PetscCheck(!ctx->pair_schedule||threads==2,PETSC_COMM_SELF,PETSC_ERR_ARG_OUTOFRANGE,
               "-eon_icc_pair requires -eon_icc_threads 2");
    ctx->threads=threads;
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_timing",&ctx->timing,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_tiles",&ctx->tiles,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_stream",&ctx->stream,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_compact",&ctx->compact,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_fold",&ctx->fold,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_pair_tiles",&ctx->pair_tiles,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_icc_report",&ctx->report,nullptr));
    ctx->symbolic=reinterpret_cast<Symbolic>(op);
    PetscCall(PetscObjectContainerCompose(reinterpret_cast<PetscObject>(*f),key,ctx.get(),[](void** p) {
        delete static_cast<Context*>(*p);
        *p=nullptr;
        return PETSC_SUCCESS;
    }));
    ctx.release();
    PetscCall(MatSetOperation(*f,MATOP_ICCFACTOR_SYMBOLIC,reinterpret_cast<Operation>(symbolic)));
    return PETSC_SUCCESS;
}
inline PetscErrorCode register_solver() {
    return MatSolverTypeRegister("eon_icc",MATSEQAIJ,MAT_FACTOR_ICC,create);
}
#else
inline PetscErrorCode register_solver() { return PETSC_SUCCESS; }
#endif
} // namespace eonsim::pc_detail::packed_icc
