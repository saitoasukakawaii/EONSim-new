#pragma once
#include <petscsys.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>
#if defined(__AVX2__) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX) && !defined(PETSC_USE_64BIT_INDICES)
#include <immintrin.h>
#define EONSIM_NEST_BLOCK_AVX2
#endif

namespace eonsim::nonlinear_detail {
/**
 * 单侧 M5 标量乘法的行块计划。借用 16 个叶块完成置换后的列号。
 * 缓存模式下系数原位更新；直接读取模式仅持久化叶号和行偏移，
 * 每次调用提供当前有效的 SeqAIJ 只读视图，不保留 PETSc 数值指针。
 * 本地列与 halo 列独立建表，空行、不同稀疏模式及约束行均按实际 CSR 处理。
 */
class NestBlockSpMV {
    struct Location { PetscInt offset; int leaf; };
    union Source {
        const PetscScalar* cached;
        Location location;
    };
    struct Row {
        const PetscInt* col=nullptr;
        Source source{};
        PetscInt n=0;
        bool matches(const Row& other,int shift=0) const noexcept {
            if(n!=other.n) return false;
            for(PetscInt j=0;j<n;++j) if(other.col[j]-col[j]!=shift) return false;
            return true;
        }
        bool triples() const noexcept {
            if(n<12||n%3) return false;
            for(PetscInt j=0;j<n;j+=3)
                if(col[j+1]-col[j]!=1||col[j+2]-col[j]!=2) return false;
            return true;
        }
    };
    struct Block {
        const PetscInt* col;
        Source source[4];
        PetscInt row,n;
        int width; // -3 表示三行列号分别偏移 0,1,2
        bool triples;
    };
    std::vector<Block> blocks;

    // 借用系数时只保存 4 个叶号与对应的行偏移。列号按乘法顺序
    // 连续存放，不再跨过相邻分量重复的 CSR 列表。
    struct CompactBlock {
        std::size_t first;
        PetscInt row,n,offset[4];
        std::uint8_t leaf[4];
        std::int8_t width;
        bool triples;
        bool identical=false,zero=false;
    };
    std::vector<CompactBlock> packed;
    std::vector<std::uint16_t> narrow;
    std::vector<PetscInt> wide;

    template<class Index>
    void pack(std::vector<Index>& columns,std::size_t count) {
        columns.resize(count);
        packed.reserve(blocks.size());
        std::size_t next=0;
        for(const auto& b:blocks) {
            auto& p=packed.emplace_back();
            p.first=next;
            p.row=b.row;
            p.n=b.n;
            p.width=static_cast<std::int8_t>(b.width);
            p.triples=b.triples;
            for(int k=0;k<(b.width<0?-b.width:b.width);++k) {
                const auto loc=b.source[k].location;
                p.offset[k]=loc.offset;
                p.leaf[k]=static_cast<std::uint8_t>(loc.leaf);
            }
            const int step=b.triples?3:1;
            for(PetscInt j=0;j<b.n;j+=step) columns[next++]=static_cast<Index>(b.col[j]);
        }
        std::vector<Block>().swap(blocks);
    }
    void compact_columns() {
        std::size_t count=0;
        bool fits=true;
        for(const auto& b:blocks) {
            count+=b.triples?b.n/3:b.n;
            // n 是输出行数；尤其对 halo，不能用它推断输入列号上界。
            constexpr auto top=std::numeric_limits<std::uint16_t>::max();
            const PetscInt limit=b.width<0?top-2:top;
            if(fits) fits=std::all_of(b.col,b.col+b.n,[=](PetscInt c){return c>=0&&c<=limit;});
        }
        if(fits) pack(narrow,count);
        else pack(wide,count);
    }

    // 同一输入向量供多个输出行共用。保持各原始叶块的累加顺序，
    // 包括 Panel::add<1> 的四路归约和尾项，避免改变 Krylov 轨迹。
    template<int Width,bool Borrow,bool Shift=false,class Entry,class Index>
    static void add(const Entry& b,const Index* c,const PetscScalar* x,PetscScalar* y,
                    const PetscScalar* const* values) noexcept {
        constexpr bool compact=std::is_same_v<Entry,CompactBlock>;
        const PetscScalar* a[Width];
        for(int k=0;k<Width;++k) {
            if constexpr(compact) {
                const int r=(Shift&&b.identical)?0:k;
                a[k]=values[b.leaf[r]]+b.offset[r];
            }
            else if constexpr(Borrow) {
                const auto loc=b.source[k].location;
                a[k]=values[loc.leaf]+loc.offset;
            } else a[k]=b.source[k].cached;
        }
        auto* dst=y+b.row;
        PetscInt j=0;
#ifdef EONSIM_NEST_BLOCK_AVX2
        __m256d sums[Width]{};
        auto consume=[&](const __m256d v,PetscInt pos) {
            for(int k=0;k<Width;++k)
                sums[k]=_mm256_add_pd(sums[k],_mm256_mul_pd(_mm256_loadu_pd(a[k]+pos),v));
        };
        if constexpr(Width>=3&&!Shift) if(b.triples) {
            // 四个输入节点恰为三个寄存器。只读各节点的三个实际分量，
            // 最后一个节点也无需向量尾部填充或越界读取。
            constexpr int step=compact?1:3;
            const auto* u=c;
            for(;b.n-j>=12;j+=12,u+=4*step) {
                const auto* p=x+u[0];
                const auto* q=x+u[step];
                const auto* r=x+u[2*step];
                const auto* s=x+u[3*step];
                consume(_mm256_set_m128d(_mm_loadh_pd(_mm_load_sd(p+2),q),_mm_loadu_pd(p)),j);
                consume(_mm256_set_m128d(_mm_loadu_pd(r),_mm_loadu_pd(q+1)),j+4);
                consume(_mm256_set_m128d(_mm_loadu_pd(s+1),_mm_loadh_pd(_mm_load_sd(r+2),s)),j+8);
            }
            // 最后 6 或 9 项仍应先累加 1 或 2 个完整的四路向量。
            if constexpr(compact) if(b.n-j>=6) {
                const auto* p=x+u[0];
                const auto* q=x+u[1];
                consume(_mm256_set_m128d(_mm_loadh_pd(_mm_load_sd(p+2),q),_mm_loadu_pd(p)),j);
                j+=4;
                if(b.n-j>=4) {
                    consume(_mm256_set_m128d(_mm_loadu_pd(x+u[2]),_mm_loadu_pd(q+1)),j);
                    j+=4;
                }
            }
        }
        for(;b.n-j>=4;j+=4) {
            if constexpr(compact&&Shift) {
                // 各节点的 xyz 连续。四个节点各读三个分量，寄存器内
                // 转回三个独立点积，无需三次 gather，也不读第四个分量。
                const auto* p=x+c[j];
                const auto* q=x+c[j+1];
                const auto* r=x+c[j+2];
                const auto* s=x+c[j+3];
                const auto pr=_mm256_set_m128d(_mm_loadu_pd(r),_mm_loadu_pd(p));
                const auto qs=_mm256_set_m128d(_mm_loadu_pd(s),_mm_loadu_pd(q));
                const auto z=_mm256_set_m128d(_mm_loadh_pd(_mm_load_sd(r+2),s+2),
                                              _mm_loadh_pd(_mm_load_sd(p+2),q+2));
                sums[0]=_mm256_add_pd(sums[0],_mm256_mul_pd(_mm256_loadu_pd(a[0]+j),_mm256_unpacklo_pd(pr,qs)));
                sums[1]=_mm256_add_pd(sums[1],_mm256_mul_pd(_mm256_loadu_pd(a[1]+j),_mm256_unpackhi_pd(pr,qs)));
                sums[2]=_mm256_add_pd(sums[2],_mm256_mul_pd(_mm256_loadu_pd(a[2]+j),z));
            } else {
                const auto* indices=reinterpret_cast<const __m128i*>(c+j);
                const auto ids=sizeof(Index)==2?_mm_cvtepu16_epi32(_mm_loadl_epi64(indices)):_mm_loadu_si128(indices);
                if constexpr(Shift) {
                    for(int k=0;k<Width;++k) {
                        const auto v=_mm256_i32gather_pd(x+k,ids,8);
                        sums[k]=_mm256_add_pd(sums[k],_mm256_mul_pd(_mm256_loadu_pd(a[k]+j),v));
                    }
                } else consume(_mm256_i32gather_pd(x,ids,8),j);
            }
        }
        for(int k=0;k<Width;++k) {
            const auto half=_mm_add_pd(_mm256_castpd256_pd128(sums[k]),_mm256_extractf128_pd(sums[k],1));
            dst[k]+=_mm_cvtsd_f64(_mm_hadd_pd(half,half));
        }
#endif
        if constexpr(compact&&Width>=3&&!Shift) if(b.triples) {
            for(;j<b.n;++j) {
                const auto v=x[c[j/3]+j%3];
                for(int k=0;k<Width;++k) dst[k]+=a[k][j]*v;
            }
            return;
        }
        for(;j<b.n;++j) {
            const auto* v=x+c[j];
            for(int k=0;k<Width;++k) dst[k]+=a[k][j]*v[Shift?k:0];
        }
    }
    template<class Index,class Output>
    void multiply_compact(const Index* columns,const PetscScalar* x,Output output,
                          const PetscScalar* const* values,bool skip) const noexcept {
        for(const auto& b:packed) {
            if(skip&&b.zero) continue;
            const auto* c=columns+b.first;
            auto* y=output(b.leaf[0]%4);
            switch(b.width) {
                case 4: add<4,true>(b,c,x,y,values); break;
                case 3: add<3,true>(b,c,x,y,values); break;
                case -3: add<3,true,true>(b,c,x,y,values); break;
                default: add<1,true>(b,c,x,y,values);
            }
        }
    }
public:
    // Separate physical input groups used by the BIPN product. Every row
    // of a block is from the same column field, even across output fields.
    template<class Output>
    void grouped(const PetscScalar* x,Output output,const PetscScalar* const* values) const noexcept {
        if(!narrow.empty()) multiply_compact(narrow.data(),x,output,values,false);
        else multiply_compact(wide.data(),x,output,values,false);
    }
    // History and verification products use the same graph. Keep the
    // original Panel::add_values order, including its scalar tail lanes.
    template<int W>
    void batch(const PetscScalar* x,PetscScalar* y,const PetscScalar* const* values) const noexcept {
        static_assert(W>=2&&W<=6);
#if defined(__AVX2__) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
        constexpr int lanes=W>=4?4:2;
#else
        constexpr int lanes=W;
#endif
        auto run=[&](const auto* indices) {
            for(const auto& b:packed) {
                const auto* col=indices+b.first;
                const int rows=b.width<0?3:b.width;
                for(int k=0;k<rows;++k) {
                    const auto* a=values[b.leaf[k]]+b.offset[k];
                    auto* dst=y+std::size_t(W)*(b.row+k);
                    PetscScalar sum[W]{};
                    for(int w=0;w<lanes;++w) sum[w]=dst[w];
                    const int shift=b.width<0?k:0;
                    auto term=[&](PetscInt j,PetscInt index) {
                        const auto* in=x+std::size_t(W)*index;
                        for(int w=0;w<W;++w) sum[w]+=a[j]*in[w];
                    };
                    if(b.triples) {
                        for(PetscInt j=0;j<b.n;j+=3) {
                            const auto base=col[j/3];
                            term(j,base); term(j+1,base+1); term(j+2,base+2);
                        }
                    } else for(PetscInt j=0;j<b.n;++j) term(j,col[j]+shift);
                    for(int w=0;w<lanes;++w) dst[w]=sum[w];
                    for(int w=lanes;w<W;++w) dst[w]+=sum[w];
                }
            }
        };
        if(!narrow.empty()) run(narrow.data());
        else run(wide.data());
    }

    std::uint64_t nnz=0,shared_nnz=0,groups3=0,groups4=0,shifted=0,triples=0;
    std::uint64_t same_nnz=0,zero_nnz=0;
    // Re-evaluate at the first scalar action of each matrix generation.
    // Reuse coefficients only for bitwise equal rows. Do not delete scalar
    // entries from partial rows: that would change the SIMD reduction order.
    void classify(const PetscScalar* const* values) noexcept {
        same_nnz=zero_nnz=0;
        for(auto& b:packed) {
            if(b.width==-3) {
                const auto* a=values[b.leaf[0]]+b.offset[0];
                const auto bytes=b.n*sizeof(*a);
                b.identical=!std::memcmp(a,values[b.leaf[1]]+b.offset[1],bytes)&&
                            !std::memcmp(a,values[b.leaf[2]]+b.offset[2],bytes);
                if(b.identical) same_nnz+=2*b.n;
            } else if(b.leaf[0]==3||b.leaf[0]==7) {
                // Mesh to flow coupling can vanish on the initial tangent.
                b.zero=true;
                for(int k=0;k<b.width&&b.zero;++k) {
                    const auto* a=values[b.leaf[k]]+b.offset[k];
                    b.zero=std::all_of(a,a+b.n,[](auto v){return v==0.;});
                }
                if(b.zero) zero_nnz+=b.width*b.n;
            }
        }
    }
    bool active() const noexcept { return !blocks.empty()||!packed.empty(); }
    std::size_t compact_bytes() const noexcept {
        return narrow.size()*sizeof(std::uint16_t)+wide.size()*sizeof(PetscInt);
    }
    int compact_index_bits() const noexcept { return !narrow.empty()?16:!wide.empty()?8*sizeof(PetscInt):0; }

    /// 仅借用模式可用 compact。未匹配到行块时由调用方走原始叶块路径。
    template<class Panel>
    void build(const Panel* leaves,PetscInt n,bool borrow=false,bool compact=false) {
        *this={};
        std::vector<Row> rows(n);
        // 同一输出行按列场顺序叠加，允许相邻的速度和压力行来自不同叶块。
        for(int field=0;field<4;++field) {
            std::fill(rows.begin(),rows.end(),Row{});
            for(int k=field;k<16;k+=4) {
                const auto& a=leaves[k];
                nnz+=a.col.size();
                for(std::size_t i=0;i<a.row.size();++i) {
                    const auto j=a.start[i];
                    auto& row=rows[a.row[i]];
                    row.col=a.col.data()+j;
                    row.n=a.start[i+1]-j;
                    if(borrow) row.source.location={j,k};
                    else row.source.cached=a.coefficients.data()+j;
                }
            }
            for(PetscInt i=0;i<n;) {
                const auto& r=rows[i];
                if(!r.n) { ++i; continue; }
                int w=1;
                bool shift=false;
                if(n-i>=3) {
                    if(r.matches(rows[i+1])&&r.matches(rows[i+2])) {
                        w=n-i>=4&&r.matches(rows[i+3])?4:3;
                        if(w==4) ++groups4;
                        else ++groups3;
                    } else if(r.matches(rows[i+1],1)&&r.matches(rows[i+2],2)) {
                        w=3;
                        shift=true;
                        ++shifted;
                    }
                }
                const bool run=w>=3&&!shift&&r.triples();
                if(run) ++triples;
                if(w>1) shared_nnz+=std::uint64_t(w)*r.n;
                Block b{r.col,{},i,r.n,shift?-w:w,run};
                for(int k=0;k<w;++k) b.source[k]=rows[i+k].source;
                blocks.push_back(b);
                i+=w;
            }
        }
        if(!shared_nnz) std::vector<Block>().swap(blocks);
        else if(borrow&&compact) compact_columns();
    }

    /// 累加到调用方提供的 y。单次乘法无动态分配，x 与 y 不可重叠。
    template<bool Borrow=false>
    void multiply_add(const PetscScalar* x,PetscScalar* y,const PetscScalar* const* values=nullptr,
                      std::size_t count=0) const noexcept {
        if constexpr(Borrow) {
            // Retain the original propagation of non-finite input entries.
            const bool skip=zero_nnz&&count&&std::all_of(x,x+count,[](auto v){return std::isfinite(v);});
            auto output=[y](int){ return y; };
            if(!narrow.empty()) return multiply_compact(narrow.data(),x,output,values,skip);
            if(!wide.empty()) return multiply_compact(wide.data(),x,output,values,skip);
        }
        for(const auto& b:blocks) switch(b.width) {
            case 4: add<4,Borrow>(b,b.col,x,y,values); break;
            case 3: add<3,Borrow>(b,b.col,x,y,values); break;
            case -3: add<3,Borrow,true>(b,b.col,x,y,values); break;
            default: add<1,Borrow>(b,b.col,x,y,values);
        }
    }
};
}
#undef EONSIM_NEST_BLOCK_AVX2
