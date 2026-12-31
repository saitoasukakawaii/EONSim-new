#pragma once
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include "fsi_kernels.hpp"
#include <memory>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace eonsim::nonlinear_detail {
// One instance per solver. Prepare again before each solve, even on an
// unchanged graph. The tangent is immutable during that solve.
class OuterSpMV {
public:
    struct Block {
        // Consecutive rows with the same graph share one column index. A
        // negative width means that column j in lane k refers to x[j+k].
        struct Panel {
            PetscInt row,offset,n,index;
            std::int8_t width;
            std::uint8_t run=1;
            bool uniform=false;
            bool coupled=false;
        };
        std::vector<Panel> panels,graph;
        bool compressed=false,streamed=false,full_rows=false,paired=false,tiled=false;
        PetscInt tile_count=0;
        int workers=1;
        FixedExchange* progress=nullptr;
        mutable int poll_error=MPI_SUCCESS;
        std::vector<std::uint16_t> narrow;
        std::vector<PetscInt> wide;
        std::vector<double> values;
        std::size_t cut=0;
        PetscObjectId id=0;
        PetscObjectState pattern=0;

        // Full node couplings often give 4 x 7 or 3 x 3 tiles. Verify every
        // column, since constraints, interface aliases and halo numbering can
        // interrupt a run even if the row length is divisible by the stride.
        template<int Run>
        static bool consecutive(const PetscInt* col,PetscInt n) noexcept {
            if(n%Run) return false;
            for(PetscInt i=0;i<n;i+=Run)
                for(int j=1;j<Run;++j) if(col[i+j]-col[i]!=j) return false;
            return true;
        }

        // A fluid node can have four full rows followed by three mesh
        // rows. Only join them if every ALE column is exactly the suffix
        // of the same seven-entry run, including on the MPI off-block.
        // The compressed run test above has already proved each lane.
        template<class Index>
        void mark_tiles(const Index* col) noexcept {
            for(std::size_t i=1;i<graph.size();++i) {
                auto& p=graph[i-1];
                const auto& q=graph[i];
                if(p.run!=7||q.row!=p.row+4||(q.run!=3&&q.width!=-3)) continue;
                const auto count=p.n/7;
                if(q.n/q.run!=count) continue;
                PetscInt j=0;
                while(j<count&&col[q.index+j]-col[p.index+j]==4) ++j;
                if(j==count) { p.coupled=true; ++tile_count; }
            }
        }

        template<class Index>
        void build(PetscInt n,const PetscInt* ia,const PetscInt* ja,std::vector<Index>& columns,bool skip,bool stream) {
            auto& plan=(skip||stream)?graph:panels;
            plan.clear();
            // A trimmed panel can disappear at any subsequent refresh.
            full_rows=!skip;
            columns.clear();
            values.resize(ia[n]);
            PetscInt total=0;
            for(PetscInt i=0;i<n;) {
                const auto start=ia[i],len=ia[i+1]-start;
                if(!len) { full_rows=false; ++i; continue; }
                // The graph itself must prove each shared or shifted lane,
                // including at constraints, ghost boundaries and port rows.
                int width=1;
                bool shifted=false;
                while(width<4&&width<n-i&&ia[i+width+1]-ia[i+width]==len) {
                    const auto* row=ja+ia[i+width];
                    if(width==1) shifted=row[0]!=ja[start];
                    const int delta=shifted?width:0;
                    PetscInt j=0;
                    while(j<len&&row[j]-ja[start+j]==delta) ++j;
                    if(j<len) break;
                    ++width;
                }
                if(width<3) width=1;
                std::uint8_t run=1;
                if(stream&&!shifted) {
                    if(width==4&&consecutive<7>(ja+start,len)) run=7;
                    if(width==3&&consecutive<3>(ja+start,len)) run=3;
                }
                const auto lanes=static_cast<std::int8_t>(shifted&&width>1?-width:width);
                plan.push_back({i,start,len,total,lanes,run});
                if(!skip)
                    for(PetscInt j=0;j<len;j+=run) columns.push_back(static_cast<Index>(ja[start+j]));
                total+=len/run;
                i+=width;
            }
            if(skip) columns.resize(total);
            if(skip||stream) panels.reserve(plan.size());
            tile_count=0;
            if(tiled&&stream) mark_tiles(columns.data());
        }

        template<int Width>
        static void transpose(const double* src,double* dst,PetscInt n) noexcept {
            for(PetscInt j=0;j<n;++j)
                for(int k=0;k<Width;++k) dst[Width*j+k]=src[j+k*n];
        }

        // Fuse exact-zero filtering with the transpose. Even for shifted
        // panels every lane has to be zero before dropping this entry.
        template<int Width,class Index>
        static PetscInt compact(const PetscInt* col,const double* src,PetscInt n,
                                Index* indices,double* dst) noexcept {
            PetscInt kept=0;
            for(PetscInt j=0;j<n;++j) {
                bool any=false;
                for(int k=0;k<Width;++k) {
                    const double value=src[j+k*n];
                    dst[Width*kept+k]=value;
                    any|=value!=0.;
                }
                indices[kept]=static_cast<Index>(col[j]);
                kept+=any;
            }
            return kept;
        }

        template<class Index>
        void pack(const PetscInt* ja,const double* a,Index* columns) noexcept {
            // The unfiltered graph supplies offsets only. Rebuild all active
            // lengths and indices directly from AIJ on each numeric refresh.
            panels.clear();
            PetscInt offset=0,index=0;
            for(const auto& p:graph) {
                const auto* col=ja+p.offset;
                const auto* src=a+p.offset;
                auto* dst=values.data()+offset;
                auto* idx=columns+index;
                const int width=p.width<0?-p.width:p.width;
                const auto kept=width==4?compact<4>(col,src,p.n,idx,dst):
                                width==3?compact<3>(col,src,p.n,idx,dst):
                                         compact<1>(col,src,p.n,idx,dst);
                if(!kept) continue;
                panels.push_back({p.row,offset,kept,index,p.width});
                offset+=width*kept;
                index+=kept;
            }
        }

        // Keep graph offsets in AIJ coordinates. Recompute packed offsets
        // every refresh: shifted components may stop sharing coefficients.
        void stream_values(const double* a) noexcept {
            panels.clear();
            PetscInt offset=0;
            for(auto p:graph) {
                const auto* src=a+p.offset;
                auto* dst=values.data()+offset;
                p.offset=offset;
                // Some componentwise operators have identical rows at
                // shifted columns. Share only bit-identical coefficients.
                if(p.width==-3) {
                    const auto bytes=sizeof(double)*p.n;
                    p.uniform=!std::memcmp(src,src+p.n,bytes)&&!std::memcmp(src,src+2*p.n,bytes);
                }
                const int width=p.uniform?1:std::abs(int(p.width));
                if(width==1) std::copy_n(src,p.n,dst);
                else if(width==4) transpose<4>(src,dst,p.n);
                else transpose<3>(src,dst,p.n);
                panels.push_back(p);
                offset+=width*p.n;
            }
        }

        void refresh(Mat block,PetscInt rows,PetscInt cols,bool skip,bool stream,bool tiles=false) {
            cut=0;
            PetscObjectId current=0;
            PetscObjectState nz=0;
            EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(block),&current));
            EONSIM_PETSC(MatGetNonzeroState(block,&nz));
            const bool rebuild=!id||id!=current||nz!=pattern||compressed!=skip||streamed!=stream||tiled!=tiles;
            if(rebuild||skip) {
                if(rebuild) id=0;
                PetscInt n=0;
                const PetscInt *ia=nullptr,*ja=nullptr;
                PetscBool done=PETSC_FALSE;
                EONSIM_PETSC(MatGetRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done));
                if(!done) throw std::runtime_error("AIJ row access failed for outer SpMV");
                try {
                    if(n!=rows) throw std::runtime_error("Unexpected outer SpMV block rows");
                    if(rebuild) {
                        tiled=tiles;
                        wide.clear();
                        narrow.clear();
                        if(cols<=1+std::numeric_limits<std::uint16_t>::max()) build(n,ia,ja,narrow,skip,stream);
                        else build(n,ia,ja,wide,skip,stream);
                    }
                    if(skip) {
                        const double* a=nullptr;
                        EONSIM_PETSC(MatSeqAIJGetArrayRead(block,&a));
                        if(wide.empty()) pack(ja,a,narrow.data());
                        else pack(ja,a,wide.data());
                        EONSIM_PETSC(MatSeqAIJRestoreArrayRead(block,&a));
                    }
                } catch(...) {
                    (void)MatRestoreRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done);
                    throw;
                }
                EONSIM_PETSC(MatRestoreRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done));
                id=current;
                pattern=nz;
                compressed=skip;
                streamed=stream;
            }
            if(skip) return;
            const double* a=nullptr;
            EONSIM_PETSC(MatSeqAIJGetArrayRead(block,&a));
            if(stream) stream_values(a);
            else for(const auto& p:panels) {
                auto* dst=values.data()+p.offset;
                const auto* src=a+p.offset;
                if(p.width==1) std::copy_n(src,p.n,dst);
                else if(p.width==4||p.width==-4) transpose<4>(src,dst,p.n);
                else transpose<3>(src,dst,p.n);
            }
            EONSIM_PETSC(MatSeqAIJRestoreArrayRead(block,&a));
        }

        // Vectorize across outputs, keeping the original order of every dot
        // product. MPIAIJ's off-diagonal phase starts with the owned result.
        template<int Width,bool Shift,bool Add,int Run=1,bool Uniform=false,class Index>
        static void product(const Index* col,const double* a,PetscInt n,const double* x,double* y) noexcept {
            static_assert(!Uniform||(Width==3&&Shift&&Run==1));
            static_assert(!Shift||Run==1);
#if defined(__AVX2__)
            if constexpr(Width==3) {
                auto pair=Add?_mm_loadu_pd(y):_mm_setzero_pd();
                double tail=Add?y[2]:0.;
                for(PetscInt j=0;j<n;j+=Run) {
                    const auto* v=x+*col++;
                    for(int k=0;k<Run;++k) {
                        const auto d=Shift?_mm_loadu_pd(v):_mm_load1_pd(v+k);
                        const auto b=Uniform?_mm_load1_pd(a+j):_mm_loadu_pd(a+3*(j+k));
                        pair=_mm_add_pd(pair,_mm_mul_pd(d,b));
                        tail+=v[Shift?2:k]*a[Uniform?j:3*(j+k)+2];
                    }
                }
                _mm_storeu_pd(y,pair);
                y[2]=tail;
                return;
            }
            if constexpr(Width==4) {
                auto sum=Add?_mm256_loadu_pd(y):_mm256_setzero_pd();
                for(PetscInt j=0;j<n;j+=Run) {
                    const auto* v=x+*col++;
                    for(int k=0;k<Run;++k) {
                        const auto d=Shift?_mm256_loadu_pd(v):_mm256_broadcast_sd(v+k);
                        sum=_mm256_add_pd(sum,_mm256_mul_pd(d,_mm256_loadu_pd(a+4*(j+k))));
                    }
                }
                _mm256_storeu_pd(y,sum);
                return;
            }
#endif
            double sum[Width]{};
            if constexpr(Add) std::copy_n(y,Width,sum);
            for(PetscInt j=0;j<n;j+=Run) {
                const auto* v=x+*col++;
                for(int k=0;k<Run;++k)
                    for(int lane=0;lane<Width;++lane)
                        sum[lane]+=v[Shift?lane:k]*a[Uniform?j:Width*(j+k)+lane];
            }
            std::copy_n(sum,Width,y);
        }

        // Interleave two independent length-variable row panels. Each dot
        // still accumulates left-to-right, including its original halo prefix.
        static bool pairable(const Panel& a,const Panel& b) noexcept {
            return a.width==4&&b.width==4&&a.run==b.run;
        }
#if defined(__AVX2__)
        // Reuse a single index and the same x[4..6] loads for both
        // outputs. The four-fluid and three-mesh accumulators advance
        // independently, in their original AIJ column order. Never read
        // a fourth lane from a three-component tile.
        template<bool Add,bool Shift,bool Uniform,class Index,class Consume>
        void coupled_product(const Panel& p,const Panel& q,const Index* col,
                             const double* x,double* y,Consume& consume) const noexcept {
            const auto* a=values.data()+p.offset;
            const auto* b=values.data()+q.offset;
            auto fluid=Add?_mm256_loadu_pd(y+p.row):_mm256_setzero_pd();
            auto mesh=Add?_mm_loadu_pd(y+q.row):_mm_setzero_pd();
            double tail=Add?y[q.row+2]:0.;
            for(PetscInt j=0;j<p.n;j+=7) {
                const auto* v=x+*col++;
                for(int k=0;k<4;++k)
                    fluid=_mm256_add_pd(fluid,_mm256_mul_pd(_mm256_broadcast_sd(v+k),_mm256_loadu_pd(a+4*k)));
                for(int k=0;k<3;++k) {
                    const auto d=_mm256_broadcast_sd(v+4+k);
                    fluid=_mm256_add_pd(fluid,_mm256_mul_pd(d,_mm256_loadu_pd(a+16+4*k)));
                    if constexpr(!Shift) {
                        mesh=_mm_add_pd(mesh,_mm_mul_pd(_mm256_castpd256_pd128(d),_mm_loadu_pd(b+3*k)));
                        tail+=v[4+k]*b[3*k+2];
                    }
                }
                if constexpr(Shift) {
                    mesh=_mm_add_pd(mesh,_mm_mul_pd(_mm_loadu_pd(v+4),Uniform?_mm_load1_pd(b):_mm_loadu_pd(b)));
                    tail+=v[6]*b[Uniform?0:2];
                }
                a+=28;
                b+=Shift?(Uniform?1:3):9;
            }
            _mm256_storeu_pd(y+p.row,fluid);
            consume(q.row,y);
            _mm_storeu_pd(y+q.row,mesh);
            y[q.row+2]=tail;
        }

        template<bool Add,int Run,class Index,class Consume>
        void pair_product(const Panel& p,const Panel& q,const Index* col,
                          const double* x,double* y,Consume& consume) const noexcept {
            const auto* a=values.data()+p.offset;
            const auto* b=values.data()+q.offset;
            const auto* u=col+p.index;
            const auto* v=col+q.index;
            auto left=Add?_mm256_loadu_pd(y+p.row):_mm256_setzero_pd();
            auto right=Add?_mm256_loadu_pd(y+q.row):_mm256_setzero_pd();
            const PetscInt n=std::min(p.n,q.n);
            for(PetscInt j=0;j<n;j+=Run) {
                const auto* l=x+*u++;
                const auto* r=x+*v++;
                for(int k=0;k<Run;++k) {
                    left=_mm256_add_pd(left,_mm256_mul_pd(_mm256_broadcast_sd(l+k),_mm256_loadu_pd(a+4*(j+k))));
                    right=_mm256_add_pd(right,_mm256_mul_pd(_mm256_broadcast_sd(r+k),_mm256_loadu_pd(b+4*(j+k))));
                }
            }
            _mm256_storeu_pd(y+p.row,left);
            if(p.n>n) product<4,false,true,Run>(u,a+4*n,p.n-n,x,y+p.row);
            consume(q.row,y);
            _mm256_storeu_pd(y+q.row,right);
            if(q.n>n) product<4,false,true,Run>(v,b+4*n,q.n-n,x,y+q.row);
        }
#endif
        template<bool Add,bool Stream,class Index,class Consume>
        void multiply(const Index* col,const double* x,double* y,Consume& consume,
                      std::size_t first,std::size_t last) const noexcept {
            for(auto i=first;i<last;++i) {
                const auto& p=panels[i];
#ifdef _OPENMP
                if(progress&&(i&255)==0&&omp_get_thread_num()==0&&!progress->requests.empty()) {
                    int done=0;
                    if(!poll_error) poll_error=MPI_Testall(int(progress->requests.size()),progress->requests.data(),&done,MPI_STATUSES_IGNORE);
                }
#endif
                consume(p.row,y);
#if defined(__AVX2__)
                if constexpr(Stream) if(p.coupled&&i+1<last) {
                    const auto& q=panels[++i];
                    const auto* c=col+p.index;
                    if(q.run==3) coupled_product<Add,false,false>(p,q,c,x,y,consume);
                    else if(q.uniform) coupled_product<Add,true,true>(p,q,c,x,y,consume);
                    else coupled_product<Add,true,false>(p,q,c,x,y,consume);
                    continue;
                }
                if constexpr(Stream) if(paired&&i+1<last&&pairable(p,panels[i+1])) {
                    const auto& q=panels[++i];
                    if(p.run==7) pair_product<Add,7>(p,q,col,x,y,consume);
                    else pair_product<Add,1>(p,q,col,x,y,consume);
                    continue;
                }
#endif
                const auto* c=col+p.index;
                const auto* a=values.data()+p.offset;
                auto* dst=y+p.row;
                if constexpr(Stream) {
                    if(p.run==7) { product<4,false,Add,7>(c,a,p.n,x,dst); continue; }
                    if(p.run==3) { product<3,false,Add,3>(c,a,p.n,x,dst); continue; }
                    if(p.uniform) { product<3,true,Add,1,true>(c,a,p.n,x,dst); continue; }
                }
                switch(p.width) {
                    case  4: product<4,false,Add>(c,a,p.n,x,dst); break;
                    case  3: product<3,false,Add>(c,a,p.n,x,dst); break;
                    case -3: product<3,true,Add>(c,a,p.n,x,dst); break;
                    case -4: product<4,true,Add>(c,a,p.n,x,dst); break;
                    default: product<1,false,Add>(c,a,p.n,x,dst);
                }
            }
        }
        template<bool Add>
        void multiply(const double* x,double* y) const noexcept {
            multiply<Add>(x,y,[](PetscInt,const double*) noexcept {});
        }
        template<bool Add,class Consume>
        void multiply(const double* x,double* y,Consume consume) const noexcept {
#ifdef _OPENMP
            // The Arnoldi consumer has a single monotone cursor. Flush once
            // in apply_completed after all disjoint ranges are visible.
            if(workers>1&&panels.size()>=48) {
#pragma omp parallel num_threads(workers)
                {
                    const std::size_t tid=omp_get_thread_num(),team=omp_get_num_threads();
                    range<Add>(x,y,[](PetscInt,const double*) noexcept {},
                               panels.size()*tid/team,panels.size()*(tid+1)/team);
                }
                return;
            }
#endif
            range<Add>(x,y,consume,0,panels.size());
        }
        template<bool Add,class Consume>
        void range(const double* x,double* y,Consume consume,std::size_t first,std::size_t last) const noexcept {
            if(streamed) {
                if(wide.empty()) multiply<Add,true>(narrow.data(),x,y,consume,first,last);
                else multiply<Add,true>(wide.data(),x,y,consume,first,last);
            } else {
                if(wide.empty()) multiply<Add,false>(narrow.data(),x,y,consume,first,last);
                else multiply<Add,false>(wide.data(),x,y,consume,first,last);
            }
        }
#ifdef _OPENMP
        // The output ranges are disjoint. Partition by bytes of live
        // coefficients, not AIJ capacity: trim and uniform panels can
        // change this cut at every numerical refresh of a fixed graph.
        template<bool Add>
        int parallel(const double* x,double* y) noexcept {
            if(!cut&&panels.size()>1) {
                const auto& p=panels.back();
                const auto half=(p.offset+p.n*(p.uniform?1:std::abs(int(p.width))))/2;
                const auto mid=std::lower_bound(panels.begin()+1,panels.end()-1,half,
                    [](const Panel& item,PetscInt v){return item.offset<v;});
                cut=static_cast<std::size_t>(mid-panels.begin());
            }
            int actual=1;
#pragma omp parallel num_threads(2)
            {
                const int tid=omp_get_thread_num(),team=omp_get_num_threads();
                if(!tid) actual=team;
                // A runtime may provide a single worker. Always cover all
                // panels and leave all PETSc and MPI calls on the caller.
                range<Add>(x,y,[](PetscInt,const double*) noexcept {},
                           tid?cut:0,tid||team==1?panels.size():cut);
            }
            return actual;
        }
#endif
    };

private:
    Block owned,external;
    PetscOwner<PetscSF,PetscSFDestroy> halo;
    std::unique_ptr<FixedExchange> fixed;
    std::vector<PetscInt> receive_order;
    std::vector<PetscInt> ghosts;
    std::vector<double> remote;
    PetscObjectId matrix_id=0;
    PetscInt rows=0;
    struct Stamp {
        PetscObjectId id=0;
        PetscObjectState values=0,pattern=0;
        void read(Mat a) {
            EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(a),&id));
            EONSIM_PETSC(MatGetState(a,&values));
            EONSIM_PETSC(MatGetNonzeroState(a,&pattern));
        }
        bool operator==(const Stamp& other) const noexcept {
            return id==other.id&&values==other.values&&pattern==other.pattern;
        }
    };
    std::array<Stamp,3> saved{};
    bool valid=false,trimmed=false,hit=false;

public:
    // Exposed latency excludes communication overlapped with local work.
    struct PhaseTotals {
        bool enabled=false;
        double post=0.,local=0.,wait=0.,remote=0.;
    } phases;
    PetscInt pair_count=0;
    PetscInt tile_count() const noexcept {
        return owned.tile_count+(halo.get()?external.tile_count:0);
    }
    void set_pairs(bool enabled) {
        owned.paired=external.paired=enabled;
        if(!enabled) {pair_count=0;return;}
        pair_count=0;
        for(const auto* block:{&owned,&external}) {
            const auto& plan=block->panels;
            for(std::size_t i=1;i<plan.size();++i) if(Block::pairable(plan[i-1],plan[i])) {
                ++pair_count;
                ++i;
            }
        }
    }
    void threads(PetscInt local,PetscInt halo,bool poll) {
        owned.workers=local;
        external.workers=halo;
        owned.progress=poll?fixed.get():nullptr;
    }
    bool cache_hit() const noexcept { return hit; }
    bool persistent() const noexcept { return bool(fixed); }
    bool prepare(Mat a,Vec prototype,bool skip_zeros=false,bool reuse=false,bool stream=false,bool pin=false,bool tiles=false) {
        return prepare_rectangular(a,prototype,prototype,skip_zeros,reuse,stream,pin,tiles);
    }
    bool prepare_rectangular(Mat a,Vec x,Vec y,bool skip_zeros,bool reuse=false,bool stream=false,bool pin=false,bool tiles=false) {
        hit=false;
        const auto obj=reinterpret_cast<PetscObject>(a);
        const auto comm=PetscObjectComm(obj);
        PetscBool seq=PETSC_FALSE,mpi=PETSC_FALSE,assembled=PETSC_FALSE,cpu_x=PETSC_FALSE,cpu_y=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(obj,MATSEQAIJ,&seq));
        EONSIM_PETSC(PetscObjectTypeCompare(obj,MATMPIAIJ,&mpi));
        EONSIM_PETSC(MatAssembled(a,&assembled));
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(x),mpi?VECMPI:VECSEQ,&cpu_x));
        if(y==x) cpu_y=cpu_x;
        else EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(y),mpi?VECMPI:VECSEQ,&cpu_y));
        PetscInt lo=0,hi=0,left=0,right=0,first=0,last=0,start=0,end=0;
        if((seq||mpi)&&assembled&&cpu_x&&cpu_y) {
            EONSIM_PETSC(VecGetOwnershipRange(y,&lo,&hi));
            EONSIM_PETSC(VecGetOwnershipRange(x,&left,&right));
            EONSIM_PETSC(MatGetOwnershipRange(a,&first,&last));
            EONSIM_PETSC(MatGetOwnershipRangeColumn(a,&start,&end));
        }
        const bool supported=(seq||mpi)&&assembled&&cpu_x&&cpu_y&&first==lo&&last==hi&&start==left&&end==right;
        Mat diag=a,off=nullptr;
        const PetscInt* g=nullptr;
        PetscInt ng=0;
        if(supported&&mpi) {
            EONSIM_PETSC(MatMPIAIJGetSeqAIJ(a,&diag,&off,&g));
            EONSIM_PETSC(MatGetLocalSize(off,nullptr,&ng));
        }
        PetscObjectId id=0;
        EONSIM_PETSC(PetscObjectGetId(obj,&id));
        // A rank can update a local AIJ block independently of its parent.
        // Reuse the numeric pack only on unanimous agreement, piggybacking
        // on the existing halo / fallback decision.
        std::array<Stamp,3> current{};
        if(supported&&reuse) {
            current[0].read(a);
            if(mpi) { current[1].read(diag); current[2].read(off); }
        }
        constexpr int fallback=1,rebuild=2,refresh=4;
        int request=0,decision=0;
        if(!supported||(ng&&!g)||(skip_zeros&&stream)||(tiles&&!stream)) request=fallback;
#ifndef __AVX2__
        else if(tiles) request=fallback;
#endif
        else if(mpi&&(id!=matrix_id||!halo.get()||pin!=bool(fixed)||ghosts.size()!=static_cast<std::size_t>(ng)||
                      (ng&&!std::equal(ghosts.begin(),ghosts.end(),g)))) request=rebuild;
        if(!reuse||!valid||trimmed!=skip_zeros||owned.streamed!=stream||owned.tiled!=tiles||current!=saved) request|=refresh;
        collective::check(comm,MPI_Allreduce(&request,&decision,1,MPI_INT,MPI_BOR,comm));
        if(!decision) { hit=true; return true; }
        valid=false;
        if(decision&fallback) return false;
        rows=hi-lo;
        collective::local_stage(comm,"Outer SpMV packing",[&] {
            owned.refresh(diag,rows,end-start,skip_zeros,stream,tiles);
            if(mpi) external.refresh(off,rows,ng,skip_zeros,stream,tiles);
            if(decision&rebuild) {
                ghosts.resize(ng);
                remote.resize(ng);
                if(ng) std::copy_n(g,ng,ghosts.data());
            }
        });
        if(decision&rebuild) {
            halo={};
            PetscLayout layout=nullptr;
            EONSIM_PETSC(MatGetLayouts(a,nullptr,&layout));
            EONSIM_PETSC(PetscSFCreate(comm,halo.put()));
            EONSIM_PETSC(PetscSFSetGraphLayout(halo.get(),layout,ng,nullptr,PETSC_COPY_VALUES,g));
            fixed.reset();
            receive_order.clear();
            if(pin) {
                // Use the actual layout, also on send-only ranks. Sorted
                // MPIAIJ ghost maps consume the receive buffer directly.
                std::vector<PetscSFNode> nodes(ng);
                for(PetscInt j=0;j<ng;++j)
                    EONSIM_PETSC(PetscLayoutFindOwnerIndex(layout,g[j],&nodes[j].rank,&nodes[j].index));
                fixed=std::make_unique<FixedExchange>();
                receive_order=fixed->build(comm,nodes);
                if(std::is_sorted(receive_order.begin(),receive_order.end())) receive_order.clear();
            }
        }
        if(!mpi) { halo={}; fixed.reset(); }
        matrix_id=id;
        saved=current;
        valid=reuse;
        trimmed=skip_zeros;
        return true;
    }

    void apply(Mat,Vec x,Vec y) {
        apply_completed(x,y,[](PetscInt,const double*) noexcept {});
    }
    template<bool Parallel=false,class Consume>
    int apply_completed(Vec x,Vec y,Consume consume) {
        int team=1;
#ifndef _OPENMP
        static_assert(!Parallel,"Threaded SpMV needs OpenMP");
#endif
        const double* src=nullptr;
        double* dst=nullptr;
        EONSIM_PETSC(VecGetArrayRead(x,&src));
        EONSIM_PETSC(VecGetArrayWrite(y,&dst));
        const auto t0=phases.enabled?MPI_Wtime():0.;
        if(fixed) fixed->start(src);
        else if(halo.get()) EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPIU_SCALAR,src,remote.data(),MPI_REPLACE));
        const auto t1=phases.enabled?MPI_Wtime():0.;
        // A full owned graph writes every output lane before the additive
        // halo. Avoid pre-touching the worker's cache lines on the caller.
        if(rows&&((!Parallel&&!owned.tiled)||!owned.full_rows)) std::fill_n(dst,rows,0.);
#ifdef _OPENMP
        if constexpr(Parallel) team=owned.parallel<false>(src,dst);
        else
#endif
        if(fixed||halo.get()) owned.multiply<false>(src,dst,[](PetscInt,const double*) noexcept {});
        else owned.multiply<false>(src,dst,consume);
        const auto t2=phases.enabled?MPI_Wtime():0.;
        double t3=t2;
        const auto add_remote=[&](const double* far) {
#ifdef _OPENMP
            if constexpr(Parallel) {
                // Avoid spawning another team for short halo tails.
                if(external.values.size()>=8192&&external.panels.size()>1)
                    team=std::min(team,external.parallel<true>(far,dst));
                else external.multiply<true>(far,dst);
                return;
            }
#endif
            external.multiply<true>(far,dst,consume);
        };
        if(fixed) {
            fixed->finish();
            if(phases.enabled) t3=MPI_Wtime();
            collective::check(fixed->channel,owned.poll_error);
            for(std::size_t i=0;i<receive_order.size();++i) remote[i]=fixed->recv[receive_order[i]];
            add_remote(receive_order.empty()?fixed->recv.data():remote.data());
        } else if(halo.get()) {
            EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPIU_SCALAR,src,remote.data(),MPI_REPLACE));
            if(phases.enabled) t3=MPI_Wtime();
            add_remote(remote.data());
        }
        consume(rows,dst);
        if(phases.enabled) {
            phases.post+=t1-t0;
            phases.local+=t2-t1;
            phases.wait+=t3-t2;
            phases.remote+=MPI_Wtime()-t3;
        }
        EONSIM_PETSC(VecRestoreArrayWrite(y,&dst));
        EONSIM_PETSC(VecRestoreArrayRead(x,&src));
        return team;
    }
};
}
