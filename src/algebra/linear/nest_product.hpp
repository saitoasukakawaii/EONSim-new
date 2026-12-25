#pragma once
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include <array>
#include <map>
#include "outer_spmv.hpp"
#include "fsi_kernels.hpp"
#include <numeric>
#include <functional>
#include <cstdint>
#include <algorithm>
#include <memory>
#if defined(__AVX2__) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
#include <immintrin.h>
#endif
#if defined(__AVX512F__) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
#define EONSIM_NEST_AVX512
#endif

namespace eonsim::nonlinear_detail {
// A single halo over the union of the four column fields. Keep each leaf's
// own CSR order. Numeric caches are invalidated on every exact publication.
struct NestProduct {
    struct Panel {
        Mat seq=nullptr;
        std::vector<PetscInt> start,col,row;
        std::vector<PetscScalar> coefficients;
        void build(Mat block,PetscInt dst,PetscInt base,const std::vector<PetscInt>* remote) {
            if(!block) return;
            PetscInt n;
            const PetscInt *ia,*ja;
            PetscBool done;
            EONSIM_PETSC(MatGetRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done));
            if(!done) throw std::runtime_error("M5 leaf needs CPU AIJ storage");
            if(ia[n]) {
                seq=block;
                // Some off-diagonal couplings have only interface rows.
                // Avoid scanning the empty interior on each Arnoldi product.
                for(PetscInt i=0;i<n;++i) if(ia[i]!=ia[i+1]) {
                    row.push_back(dst+i);
                    start.push_back(ia[i]);
                }
                start.push_back(ia[n]);
                coefficients.resize(ia[n]);
                col.resize(ia[n]);
                for(PetscInt j=0;j<ia[n];++j) col[j]=remote?remote->at(ja[j]):base+ja[j];
            }
            EONSIM_PETSC(MatRestoreRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done));
        }
        void refresh() {
            if(!seq) return;
            const PetscScalar* data=nullptr;
            EONSIM_PETSC(MatSeqAIJGetArrayRead(seq,&data));
            std::copy_n(data,coefficients.size(),coefficients.data());
            EONSIM_PETSC(MatSeqAIJRestoreArrayRead(seq,&data));
        }
        template<int W>
        std::uint64_t add(const PetscScalar* x,PetscScalar* y) const noexcept {
            const auto* v=coefficients.data();
            std::uint64_t paired=0;
            for(std::size_t i=0;i<row.size();++i) {
                auto j=start[i];
                const auto end=start[i+1];
                auto* dst=y+std::size_t(W)*row[i];
#if defined(__AVX2__) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
#ifdef EONSIM_NEST_AVX512
                // H4 stores four adjacent right-hand sides per source.
                // Pair equal-length rows, keeping both dot products in CSR order.
                if constexpr(W==4) {
                    if(i+1<row.size()&&start[i+2]-end==end-j) {
                        auto* other=y+4*std::size_t(row[i+1]);
                        auto pair=[](const double* u,const double* z) {
                            return _mm512_insertf64x4(_mm512_castpd256_pd512(_mm256_loadu_pd(u)),
                                                     _mm256_loadu_pd(z),1);
                        };
                        auto sum=pair(dst,other);
                        for(auto k=end;j<end;++j,++k) {
                            const auto coeff=_mm512_mask_blend_pd(0xf0,_mm512_set1_pd(v[j]),_mm512_set1_pd(v[k]));
                            const auto inputs=pair(x+4*std::size_t(col[j]),x+4*std::size_t(col[k]));
                            sum=_mm512_add_pd(sum,_mm512_mul_pd(coeff,inputs));
                        }
                        _mm256_storeu_pd(dst,_mm512_castpd512_pd256(sum));
                        _mm256_storeu_pd(other,_mm512_extractf64x4_pd(sum,1));
                        ++paired;
                        ++i;
                        continue;
                    }
                }
#endif
                if constexpr(W>=4) {
                    auto sum=_mm256_loadu_pd(dst);
                    double tail[2]{};
                    for(;j<end;++j) {
                        const auto* z=x+std::size_t(W)*col[j];
                        sum=_mm256_add_pd(sum,_mm256_mul_pd(_mm256_set1_pd(v[j]),_mm256_loadu_pd(z)));
                        for(int w=4;w<W;++w) tail[w-4]+=v[j]*z[w];
                    }
                    _mm256_storeu_pd(dst,sum);
                    for(int w=4;w<W;++w) dst[w]+=tail[w-4];
                    continue;
                }
                if constexpr(W==2||W==3) {
                    auto sum=_mm_loadu_pd(dst);
                    double tail=0.;
                    for(;j<end;++j) {
                        const auto* z=x+std::size_t(W)*col[j];
                        sum=_mm_add_pd(sum,_mm_mul_pd(_mm_set1_pd(v[j]),_mm_loadu_pd(z)));
                        if constexpr(W==3) tail+=v[j]*z[2];
                    }
                    _mm_storeu_pd(dst,sum);
                    if constexpr(W==3) dst[2]+=tail;
                    continue;
                }
#if !defined(PETSC_USE_64BIT_INDICES)
                if constexpr(W==1) {
                    auto sum=_mm256_setzero_pd();
                    for(;end-j>=4;j+=4) {
                        const auto ids=_mm_loadu_si128(reinterpret_cast<const __m128i*>(col.data()+j));
                        sum=_mm256_add_pd(sum,_mm256_mul_pd(_mm256_loadu_pd(v+j),_mm256_i32gather_pd(x,ids,8)));
                    }
                    const auto half=_mm_add_pd(_mm256_castpd256_pd128(sum),_mm256_extractf128_pd(sum,1));
                    dst[0]+=_mm_cvtsd_f64(_mm_hadd_pd(half,half));
                }
#endif
#endif
                for(;j<end;++j) for(int w=0;w<W;++w) dst[w]+=v[j]*x[std::size_t(W)*col[j]+w];
            }
            return paired;
        }
    };
    std::array<Panel,32> panels;
    PetscOwner<PetscSF,PetscSFDestroy> halo;
    PetscInt accel=0;
    std::array<MPI_Datatype,7> types;
    NestProduct() { types.fill(MPI_DATATYPE_NULL); }
    FixedExchange fixed;
    struct Stream {
        OuterSpMV::Block block;
        std::array<std::vector<PetscInt>,16> dst;
        bool active=false;
        std::uint64_t packets=0;
#if defined(EONSIM_NEST_AVX512) && !defined(PETSC_USE_64BIT_INDICES)
        // One SIMD lane per output row. Sort only within small windows so
        // similar row lengths share a register without losing input locality.
        // A strip stores exactly its nnz, including the masked ragged suffix.
        struct Strip {
            std::array<PetscInt,8> rows{},lengths{};
            PetscInt offset=0;
            int size=0;
        };
        std::vector<Strip> strips;
        void interleave(const std::vector<PetscInt>& ia,std::vector<PetscInt>& ja) {
            block.wide.resize(ja.size());
            block.values.resize(ja.size());
            std::array<PetscInt,64> window;
            PetscInt pos=0;
            const auto length=[&](PetscInt r){return ia[r+1]-ia[r];};
            for(std::size_t first=0;first+1<ia.size();first+=window.size()) {
                int used=0;
                for(auto r=first;r<std::min(first+window.size(),ia.size()-1);++r)
                    if(length(r)) window[used++]=static_cast<PetscInt>(r);
                std::sort(window.begin(),window.begin()+used,[&](auto a,auto b) {
                    return length(a)!=length(b)?length(a)>length(b):a<b;
                });
                for(int i=0;i<used;i+=8) {
                    auto& s=strips.emplace_back();
                    s.size=std::min(8,used-i);
                    s.offset=pos;
                    for(int l=0;l<s.size;++l) {
                        s.rows[l]=window[i+l];
                        s.lengths[l]=length(s.rows[l]);
                    }
                    for(PetscInt k=0;k<s.lengths[0];++k)
                        for(int l=0;l<s.size&&s.lengths[l]>k;++l) {
                            const auto index=ia[s.rows[l]]+k;
                            block.wide[pos]=ja[index];
                            ja[index]=pos++;
                        }
                }
            }
        }
#endif
        template<bool Add>
        void multiply(const double* x,double* y) const noexcept {
#if defined(EONSIM_NEST_AVX512) && !defined(PETSC_USE_64BIT_INDICES)
            for(const auto& s:strips) {
                const auto rows=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s.rows.data()));
                const auto valid=static_cast<__mmask8>((1u<<s.size)-1);
                auto sum=Add?_mm512_mask_i32gather_pd(_mm512_setzero_pd(),valid,rows,y,8):_mm512_setzero_pd();
                auto pos=s.offset;
                PetscInt j=0;
                // Common prefix needs no masks or lane-count updates.
                for(;j<s.lengths[7];++j,pos+=8) {
                    const auto ids=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(block.wide.data()+pos));
                    const auto u=_mm512_i32gather_pd(ids,x,8);
                    sum=_mm512_add_pd(sum,_mm512_mul_pd(_mm512_loadu_pd(block.values.data()+pos),u));
                }
                for(int lanes=std::min(s.size,7);j<s.lengths[0];--lanes) {
                    const auto mask=static_cast<__mmask8>((1u<<lanes)-1);
                    for(;j<s.lengths[lanes-1];++j,pos+=lanes) {
                        const auto ids=_mm512_castsi512_si256(_mm512_maskz_loadu_epi32(mask,block.wide.data()+pos));
                        const auto u=_mm512_mask_i32gather_pd(_mm512_setzero_pd(),mask,ids,x,8);
                        const auto a=_mm512_maskz_loadu_pd(mask,block.values.data()+pos);
                        sum=_mm512_mask_add_pd(sum,mask,sum,_mm512_mul_pd(a,u));
                    }
                }
                _mm512_mask_i32scatter_pd(y,valid,rows,sum,8);
            }
#else
            block.multiply<Add>(x,y);
#endif
        }
        // The concatenated indices are temporary. Persist just SIMD panels
        // and the direct mapping from each independent numerical leaf.
        void build(Panel* leaves,PetscInt n,std::size_t columns,bool adaptive) {
            std::vector<PetscInt> ia(n+1);
            for(int k=0;k<16;++k) {
                const auto& l=leaves[k];
                for(std::size_t i=0;i<l.row.size();++i) ia[l.row[i]+1]+=l.start[i+1]-l.start[i];
            }
            std::partial_sum(ia.begin(),ia.end(),ia.begin());
            if(!ia.back()) return;
            auto next=ia;
            std::vector<PetscInt> ja(ia.back());
            for(int k=0;k<16;++k) {
                const auto& l=leaves[k];
                dst[k].resize(l.col.size());
                for(std::size_t i=0;i<l.row.size();++i)
                    for(auto j=l.start[i];j<l.start[i+1];++j) {
                        auto pos=next[l.row[i]]++;
                        dst[k][j]=pos;
                        ja[pos]=l.col[j];
                    }
            }
            auto make_plan=[&] {
                block.streamed=true;
                if(columns<=65536) block.build(n,ia.data(),ja.data(),block.narrow,false,true);
                else block.build(n,ia.data(),ja.data(),block.wide,false,true);
                block.panels.swap(block.graph);
                std::size_t shared=0;
                for(const auto& p:block.panels)
                    if(std::abs(int(p.width))>1) shared+=std::size_t(std::abs(int(p.width)))*p.n;
                return !adaptive||shared*4>=ja.size();
            };
#if defined(EONSIM_NEST_AVX512) && !defined(PETSC_USE_64BIT_INDICES)
            // Keep the same adaptive admission rule as the four-lane path.
            active=!adaptive||make_plan();
            block={};
            if(active) {
                interleave(ia,ja);
                packets=strips.size();
            }
#else
            active=make_plan();
            if(active) for(const auto& p:block.panels) {
                const auto w=std::abs(int(p.width));
                if(w==4) ++packets;
                for(int lane=0;lane<w;++lane)
                    for(PetscInt j=0;j<p.n;++j) ja[p.offset+lane*p.n+j]=p.offset+j*w+lane;
            }
#endif
            if(!active) { block={}; dst={}; return; }
            for(auto& map:dst) for(auto& pos:map) pos=ja[pos];
        }
        void refresh(const Panel* leaves) {
            if(!active) return;
            for(int k=0;k<16;++k) {
                const auto& from=leaves[k].coefficients;
                for(std::size_t j=0;j<from.size();++j) block.values[dst[k][j]]=from[j];
            }
        }
    } streams[2];
    std::vector<PetscInt> order;
    std::vector<PetscScalar> input,ghost,output;
    std::uint64_t single=0,batch=0,exchanges=0;
    // Count only solver applications, excluding the MatMult self-check.
    std::uint64_t simd_packets=0,h4_pairs=0;
#if defined(EONSIM_NEST_AVX512) && !defined(PETSC_USE_64BIT_INDICES)
    static constexpr int spmv_lanes=8;
#elif defined(__AVX2__)
    static constexpr int spmv_lanes=4;
#else
    static constexpr int spmv_lanes=1;
#endif
    bool current=false;
    std::function<void(NestProduct&)> after_publish;
    double refresh_seconds=0,wait_seconds=0,single_seconds=0,batch_seconds=0;
    std::uint64_t refreshes=0;
    ~NestProduct() {
        halo={};
        for(auto& t:types) if(t!=MPI_DATATYPE_NULL) MPI_Type_free(&t);
    }
    static NestProduct* find(Mat a) {
        PetscObject holder=nullptr;
        EONSIM_PETSC(PetscObjectQuery((PetscObject)a,"EONSimNestProduct",&holder));
        void* raw=nullptr;
        if(holder) EONSIM_PETSC(PetscContainerGetPointer((PetscContainer)holder,&raw));
        return static_cast<NestProduct*>(raw);
    }
    static void attach(Mat a,const std::vector<PetscInt>* const fields[4]) {
        const auto comm=PetscObjectComm((PetscObject)a);
        auto state=std::make_unique<NestProduct>();
        state->init(a,fields);
        PetscOwner<PetscContainer,PetscContainerDestroy> holder;
        EONSIM_PETSC(PetscContainerCreate(comm,holder.put()));
        EONSIM_PETSC(PetscContainerSetPointer(holder.get(),state.get()));
#if PETSC_VERSION_GE(3,23,0)
        EONSIM_PETSC(PetscContainerSetCtxDestroy(holder.get(),[](void** p)->PetscErrorCode {
            delete static_cast<NestProduct*>(*p);
            *p=nullptr;
            return PETSC_SUCCESS;
        }));
#else
        EONSIM_PETSC(PetscContainerSetUserDestroy(holder.get(),[](void* p)->PetscErrorCode {
            delete static_cast<NestProduct*>(p);
            return PETSC_SUCCESS;
        }));
#endif
        state.release();
        EONSIM_PETSC(PetscObjectCompose((PetscObject)a,"EONSimNestProduct",(PetscObject)holder.get()));
    }
    void init(Mat a,const std::vector<PetscInt>* const fields[4]) {
        const auto comm=PetscObjectComm((PetscObject)a);
        accel=collective_kernels(comm);
        PetscInt lo,hi,base[4];
        EONSIM_PETSC(MatGetOwnershipRange(a,&lo,&hi));
        for(int f=0;f<4;++f) {
            base[f]=static_cast<PetscInt>(order.size());
            for(auto id:*fields[f]) order.push_back(id-lo);
        }
        int size;
        collective::check(comm,MPI_Comm_size(comm,&size));
        std::vector<PetscInt> bases(4*size);
        collective::check(comm,MPI_Allgather(base,4,MPIU_INT,bases.data(),4,MPIU_INT,comm));
        std::map<std::pair<int,PetscInt>,PetscInt> unique;
        std::vector<PetscSFNode> nodes;
        collective::local_stage(comm,"M5 fused leaf product",[&] {
            for(int k=0;k<16;++k) {
                Mat leaf,local,off=nullptr;
                EONSIM_PETSC(MatNestGetSubMat(a,k/4,k%4,&leaf));
                local=leaf;
                const PetscInt* global=nullptr;
                if(size>1) EONSIM_PETSC(MatMPIAIJGetSeqAIJ(leaf,&local,&off,&global));
                panels[k].build(local,base[k/4],base[k%4],nullptr);
                if(!off) continue;
                PetscLayout layout;
                EONSIM_PETSC(MatGetLayouts(leaf,nullptr,&layout));
                PetscInt count;
                EONSIM_PETSC(MatGetSize(off,nullptr,&count));
                std::vector<PetscInt> ids(count);
                for(PetscInt j=0;j<count;++j) {
                    PetscSFNode node;
                    EONSIM_PETSC(PetscLayoutFindOwnerIndex(layout,global[j],&node.rank,&node.index));
                    node.index+=bases[4*node.rank+k%4];
                    const auto pair=unique.emplace(std::make_pair(node.rank,node.index),nodes.size());
                    if(pair.second) nodes.push_back(node);
                    ids[j]=pair.first->second;
                }
                panels[k+16].build(off,base[k/4],0,&ids);
            }
            input.resize(6*order.size());
            output.resize(input.size());
            ghost.resize(6*nodes.size());
            for(int k=0;k<32;++k) {
                auto& panel=panels[k];
                for(auto& r:panel.row) r=order[r];
                if(k<16) for(auto& c:panel.col) c=order[c];
            }
        });
        EONSIM_PETSC(PetscSFCreate(comm,halo.put()));
        EONSIM_PETSC(PetscSFSetGraph(halo.get(),hi-lo,nodes.size(),nullptr,PETSC_COPY_VALUES,nodes.data(),PETSC_COPY_VALUES));
        // Exchange the local physical permutation once. All subsequent
        // single-column products read and write PETSc vectors in place.
        std::vector<PetscInt> ids(nodes.size());
        EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPIU_INT,order.data(),ids.data(),MPI_REPLACE));
        EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPIU_INT,order.data(),ids.data(),MPI_REPLACE));
        for(std::size_t i=0;i<nodes.size();++i) nodes[i].index=ids[i];
        if(accel&8) {
            const auto perm=fixed.build(comm,nodes);
            auto original=nodes;
            for(std::size_t i=0;i<perm.size();++i) nodes[perm[i]]=original[i];
            for(int k=16;k<32;++k) for(auto& c:panels[k].col) c=perm[c];
        }
        if(accel&4) collective::local_stage(comm,"M5 SIMD packing",[&] {
            streams[0].build(panels.data(),hi-lo,order.size(),accel&512);
            streams[1].build(panels.data()+16,hi-lo,nodes.size(),accel&512);
        });
        EONSIM_PETSC(PetscSFReset(halo.get()));
        EONSIM_PETSC(PetscSFSetGraph(halo.get(),hi-lo,nodes.size(),nullptr,PETSC_COPY_VALUES,nodes.data(),PETSC_COPY_VALUES));
        EONSIM_PETSC(PetscSFSetUp(halo.get()));
        for(int w=2;w<=6;++w) {
            collective::check(comm,MPI_Type_contiguous(w,MPIU_SCALAR,&types[w]));
            collective::check(comm,MPI_Type_commit(&types[w]));
        }
    }
    template<int W> void apply(const Vec* x,const Vec* y,bool history=false) {
        static_assert(W>=1&&W<=6);
        const auto start=MPI_Wtime();
        if(!current) {
            for(auto& panel:panels) panel.refresh();
            for(int k=0;k<2;++k) streams[k].refresh(panels.data()+16*k);
            current=true;
            ++refreshes;
            refresh_seconds+=MPI_Wtime()-start;
        }
        const PetscScalar* src=input.data();
        PetscScalar* dst=output.data();
        if constexpr(W==1) {
            EONSIM_PETSC(VecGetArrayRead(x[0],&src));
            EONSIM_PETSC(VecGetArrayWrite(y[0],&dst));
        } else for(int w=0;w<W;++w) {
            const PetscScalar* v;
            EONSIM_PETSC(VecGetArrayRead(x[w],&v));
            for(std::size_t i=0;i<order.size();++i) input[W*i+w]=v[i];
            EONSIM_PETSC(VecRestoreArrayRead(x[w],&v));
        }
        const auto type=W==1?MPIU_SCALAR:types[W];
        const bool stable=W==1&&(accel&8);
        if(stable) fixed.start(src);
        else EONSIM_PETSC(PetscSFBcastBegin(halo.get(),type,src,ghost.data(),MPI_REPLACE));
        std::fill_n(dst,W*order.size(),0.);
        if(W==1&&streams[0].active) streams[0].multiply<false>(src,dst);
        else for(int k=0;k<16;++k) if(panels[k].seq) h4_pairs+=panels[k].add<W>(src,dst);
        const auto wait=MPI_Wtime();
        if(stable) fixed.finish();
        else EONSIM_PETSC(PetscSFBcastEnd(halo.get(),type,src,ghost.data(),MPI_REPLACE));
        wait_seconds+=MPI_Wtime()-wait;
        const auto* far=stable?fixed.recv.data():ghost.data();
        if(W==1&&streams[1].active) streams[1].multiply<true>(far,dst);
        else for(int k=16;k<32;++k) if(panels[k].seq) h4_pairs+=panels[k].add<W>(far,dst);
        if constexpr(W==1&&spmv_lanes>1) simd_packets+=streams[0].packets+streams[1].packets;
        ++exchanges;
        if constexpr(W==1) {
            EONSIM_PETSC(VecRestoreArrayWrite(y[0],&dst));
            EONSIM_PETSC(VecRestoreArrayRead(x[0],&src));
        } else for(int w=0;w<W;++w) {
            PetscScalar* v;
            EONSIM_PETSC(VecGetArrayWrite(y[w],&v));
            for(std::size_t i=0;i<order.size();++i) v[i]=output[W*i+w];
            EONSIM_PETSC(VecRestoreArrayWrite(y[w],&v));
        }
        ((history||W>1)?batch_seconds:single_seconds)+=MPI_Wtime()-start;
        ++((history||W>1)?batch:single);
    }
};
}
#undef EONSIM_NEST_AVX512
