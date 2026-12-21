#pragma once
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace eonsim::nonlinear_detail {
// One instance per solver. Prepare again before each solve, even on an
// unchanged graph. The tangent is immutable during that solve.
class OuterSpMV {
    struct Block {
        // Consecutive rows with the same graph share one column index. A
        // negative width means that column j in lane k refers to x[j+k].
        struct Panel { PetscInt row,offset,n,index; int width; };
        std::vector<Panel> panels,graph;
        bool compressed=false;
        std::vector<std::uint16_t> narrow;
        std::vector<PetscInt> wide;
        std::vector<double> values;
        PetscObjectId id=0;
        PetscObjectState pattern=0;

        template<class Index>
        void build(PetscInt n,const PetscInt* ia,const PetscInt* ja,std::vector<Index>& columns,bool skip) {
            auto& plan=skip?graph:panels;
            plan.clear();
            columns.clear();
            values.resize(ia[n]);
            PetscInt total=0;
            for(PetscInt i=0;i<n;) {
                const auto start=ia[i],len=ia[i+1]-start;
                if(!len) { ++i; continue; }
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
                plan.push_back({i,start,len,total,shifted&&width>1?-width:width});
                if(!skip)
                    for(PetscInt j=0;j<len;++j) columns.push_back(static_cast<Index>(ja[start+j]));
                total+=len;
                i+=width;
            }
            if(skip) {
                columns.resize(total);
                panels.reserve(plan.size());
            }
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

        void refresh(Mat block,PetscInt rows,PetscInt cols,bool skip) {
            PetscObjectId current=0;
            PetscObjectState nz=0;
            EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(block),&current));
            EONSIM_PETSC(MatGetNonzeroState(block,&nz));
            const bool rebuild=!id||id!=current||nz!=pattern||compressed!=skip;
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
                        wide.clear();
                        narrow.clear();
                        if(cols<=1+std::numeric_limits<std::uint16_t>::max()) build(n,ia,ja,narrow,skip);
                        else build(n,ia,ja,wide,skip);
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
            }
            if(skip) return;
            const double* a=nullptr;
            EONSIM_PETSC(MatSeqAIJGetArrayRead(block,&a));
            for(const auto& p:panels) {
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
        template<int Width,bool Shift,bool Add,class Index>
        static void product(const Index* col,const double* a,PetscInt n,const double* x,double* y) noexcept {
#if defined(__AVX2__)
            if constexpr(Width==3) {
                auto pair=Add?_mm_loadu_pd(y):_mm_setzero_pd();
                double tail=Add?y[2]:0.;
                for(PetscInt j=0;j<n;++j) {
                    const auto* v=x+col[j];
                    const auto d=Shift?_mm_loadu_pd(v):_mm_load1_pd(v);
                    pair=_mm_add_pd(pair,_mm_mul_pd(d,_mm_loadu_pd(a+3*j)));
                    tail+=v[Shift?2:0]*a[3*j+2];
                }
                _mm_storeu_pd(y,pair);
                y[2]=tail;
                return;
            }
            if constexpr(Width==4) {
                auto sum=Add?_mm256_loadu_pd(y):_mm256_setzero_pd();
                for(PetscInt j=0;j<n;++j) {
                    const auto* v=x+col[j];
                    const auto d=Shift?_mm256_loadu_pd(v):_mm256_broadcast_sd(v);
                    sum=_mm256_add_pd(sum,_mm256_mul_pd(d,_mm256_loadu_pd(a+4*j)));
                }
                _mm256_storeu_pd(y,sum);
                return;
            }
#endif
            double sum[Width]{};
            if constexpr(Add) std::copy_n(y,Width,sum);
            for(PetscInt j=0;j<n;++j)
                for(int k=0;k<Width;++k) sum[k]+=x[col[j]+(Shift?k:0)]*a[Width*j+k];
            std::copy_n(sum,Width,y);
        }

        template<bool Add,class Index>
        void multiply(const Index* col,const double* x,double* y) const noexcept {
            for(const auto& p:panels) {
                const auto* c=col+p.index;
                const auto* a=values.data()+p.offset;
                auto* dst=y+p.row;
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
            if(wide.empty()) multiply<Add>(narrow.data(),x,y);
            else multiply<Add>(wide.data(),x,y);
        }
    };

    Block owned,external;
    PetscOwner<PetscSF,PetscSFDestroy> halo;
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
    bool cache_hit() const noexcept { return hit; }
    bool prepare(Mat a,Vec prototype,bool skip_zeros=false,bool reuse=false) {
        return prepare_rectangular(a,prototype,prototype,skip_zeros,reuse);
    }
    bool prepare_rectangular(Mat a,Vec x,Vec y,bool skip_zeros,bool reuse=false) {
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
        if(!supported||(ng&&!g)) request=fallback;
        else if(mpi&&(id!=matrix_id||!halo.get()||ghosts.size()!=static_cast<std::size_t>(ng)||
                      (ng&&!std::equal(ghosts.begin(),ghosts.end(),g)))) request=rebuild;
        if(!reuse||!valid||trimmed!=skip_zeros||current!=saved) request|=refresh;
        collective::check(comm,MPI_Allreduce(&request,&decision,1,MPI_INT,MPI_BOR,comm));
        if(!decision) { hit=true; return true; }
        valid=false;
        if(decision&fallback) return false;
        rows=hi-lo;
        collective::local_stage(comm,"Outer SpMV packing",[&] {
            owned.refresh(diag,rows,end-start,skip_zeros);
            if(mpi) external.refresh(off,rows,ng,skip_zeros);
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
        }
        if(!mpi) halo={};
        matrix_id=id;
        saved=current;
        valid=reuse;
        trimmed=skip_zeros;
        return true;
    }

    void apply(Mat,Vec x,Vec y) {
        const double* src=nullptr;
        double* dst=nullptr;
        EONSIM_PETSC(VecGetArrayRead(x,&src));
        EONSIM_PETSC(VecGetArrayWrite(y,&dst));
        if(halo.get()) EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPIU_SCALAR,src,remote.data(),MPI_REPLACE));
        if(rows) std::fill_n(dst,rows,0.);
        owned.multiply<false>(src,dst);
        if(halo.get()) {
            EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPIU_SCALAR,src,remote.data(),MPI_REPLACE));
            external.multiply<true>(remote.data(),dst);
        }
        EONSIM_PETSC(VecRestoreArrayWrite(y,&dst));
        EONSIM_PETSC(VecRestoreArrayRead(x,&src));
    }
};
}
