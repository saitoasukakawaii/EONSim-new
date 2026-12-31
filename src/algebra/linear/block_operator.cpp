#include "block_operator.hpp"
#include "block_rows.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include <cstring>
#include <limits>
#include <memory>

namespace eonsim::blocked {
namespace {
using Cuts=std::vector<PetscInt>;
using Operation=void(*)(void);

struct Vbr {
    Cuts rows;
    VariableRows<PetscInt> local,remote;
    PetscOwner<PetscSF,PetscSFDestroy> halo;
    std::vector<double> buffer;
    PetscObjectId source=0;
    PetscObjectState graph=0;
    bool ready=false;

    static PetscErrorCode destroy(
#if PETSC_VERSION_GE(3,23,0)
        void** ptr) {
        delete static_cast<Vbr*>(*ptr);
        *ptr=nullptr;
#else
        void* ptr) {
        delete static_cast<Vbr*>(ptr);
#endif
        return PETSC_SUCCESS;
    }

    // Both maps use local indices. Ghost labels come from the owning rank,
    // even if a receiver needs only part of a physical group.
    void setup(Mat mat,Mat diagonal,Mat other,PetscInt count,const PetscInt* ghosts) {
        auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(mat));
        halo={};
        Cuts owner,labels;
        if(other) {
            collective::local_stage(comm,"VBR halo storage",[&] {
                owner.resize(rows.back());
                labels.resize(count);
                buffer.resize(count);
                PetscInt start=0;
                EONSIM_PETSC(MatGetOwnershipRangeColumn(mat,&start,nullptr));
                for(std::size_t i=0;i+1<rows.size();++i)
                    std::fill(owner.begin()+rows[i],owner.begin()+rows[i+1],start+rows[i]);
            });
            PetscLayout layout=nullptr;
            EONSIM_PETSC(MatGetLayouts(mat,nullptr,&layout));
            EONSIM_PETSC(PetscSFCreate(comm,halo.put()));
            EONSIM_PETSC(PetscSFSetGraphLayout(halo.get(),layout,count,nullptr,PETSC_COPY_VALUES,ghosts));
            EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPIU_INT,owner.data(),labels.data(),MPI_REPLACE));
            EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPIU_INT,owner.data(),labels.data(),MPI_REPLACE));
        }
        collective::local_stage(comm,"VBR symbolic graph",[&] {
            auto build=[&](VariableRows<PetscInt>& target,Mat part,const Cuts& columns) {
                const PetscInt *ia=nullptr,*ja=nullptr;
                PetscInt n=0;
                PetscBool done=PETSC_FALSE;
                EONSIM_PETSC(MatGetRowIJ(part,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done));
                if(!done) throw std::runtime_error("VBR needs readable AIJ rows");
                try {
                    if(n!=rows.back()) throw std::runtime_error("VBR row partition mismatch");
                    const PetscInt empty=0;
                    target.build(rows,columns,n?ia:&empty,ja);
                } catch(...) {
                    (void)MatRestoreRowIJ(part,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done);
                    throw;
                }
                EONSIM_PETSC(MatRestoreRowIJ(part,0,PETSC_FALSE,PETSC_FALSE,&n,&ia,&ja,&done));
            };
            build(local,diagonal,rows);
            if(other) {
                Cuts cuts{0};
                for(PetscInt i=1;i<count;++i)
                    if(labels[i]!=labels[i-1]||ghosts[i]!=ghosts[i-1]+1) cuts.push_back(i);
                if(count) cuts.push_back(count);
                build(remote,other,cuts);
            }
        });
    }
    void pack(Mat mat,bool mpi) {
        const auto obj=reinterpret_cast<PetscObject>(mat);
        const auto comm=PetscObjectComm(obj);
        Mat diagonal=mat,other=nullptr;
        const PetscInt* ghosts=nullptr;
        PetscInt count=0;
        if(mpi) {
            EONSIM_PETSC(MatMPIAIJGetSeqAIJ(mat,&diagonal,&other,&ghosts));
            EONSIM_PETSC(MatGetLocalSize(other,nullptr,&count));
        }
        PetscObjectId id=0;
        PetscObjectState pattern=0;
        EONSIM_PETSC(PetscObjectGetId(obj,&id));
        EONSIM_PETSC(MatGetNonzeroState(mat,&pattern));
        int rebuild=!ready||source!=id||graph!=pattern;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&rebuild,1,MPI_INT,MPI_MAX,comm));
        ready=false;
        if(rebuild) setup(mat,diagonal,other,count,ghosts);
        auto update=[](VariableRows<PetscInt>& target,Mat block) {
            const PetscScalar* a=nullptr;
            EONSIM_PETSC(MatSeqAIJGetArrayRead(block,&a));
            target.update(a);
            EONSIM_PETSC(MatSeqAIJRestoreArrayRead(block,&a));
        };
        update(local,diagonal);
        if(other) update(remote,other);
        source=id; graph=pattern; ready=true;
    }

    template<bool Transpose>
    static PetscErrorCode multiply(Mat mat,Vec x,Vec y) {
        Vbr* self=nullptr;
        PetscCall(MatShellGetContext(mat,&self));
        if(!self||!self->ready) return PETSC_ERR_ARG_WRONGSTATE;
        const double* in=nullptr;
        double* out=nullptr;
        PetscCall(VecGetArrayRead(x,&in));
        PetscCall(VecGetArrayWrite(y,&out));
        auto sf=self->halo.get();
        auto* buf=self->buffer.data();
        if(self->rows.back()) std::fill_n(out,self->rows.back(),0.);
        if constexpr(Transpose) {
            self->local.add<true>(in,out);
            if(sf) {
                std::fill(self->buffer.begin(),self->buffer.end(),0.);
                self->remote.add<true>(in,buf);
                PetscCall(PetscSFReduceBegin(sf,MPIU_SCALAR,buf,out,MPI_SUM));
                PetscCall(PetscSFReduceEnd(sf,MPIU_SCALAR,buf,out,MPI_SUM));
            }
        } else {
            if(sf) PetscCall(PetscSFBcastBegin(sf,MPIU_SCALAR,in,buf,MPI_REPLACE));
            self->local.add(in,out);
            if(sf) {
                PetscCall(PetscSFBcastEnd(sf,MPIU_SCALAR,in,buf,MPI_REPLACE));
                self->remote.add(buf,out);
            }
        }
        PetscCall(VecRestoreArrayWrite(y,&out));
        PetscCall(VecRestoreArrayRead(x,&in));
        return PETSC_SUCCESS;
    }
};

// Build the union of all scalar row patterns in a block. Each BAIJ row is
// inserted once, including its zero padding, with global block column IDs.
void pack_bsr(MPI_Comm comm,Mat dst,Mat src) {
    PetscInt first=0,last=0,bs=0;
    PetscBool assembled=PETSC_FALSE;
    EONSIM_PETSC(MatGetOwnershipRange(src,&first,&last));
    EONSIM_PETSC(MatGetBlockSize(dst,&bs));
    EONSIM_PETSC(MatAssembled(dst,&assembled));
    FixedRow<PetscInt> row;
    auto gather=[&](PetscInt base,bool numeric) {
        if(!numeric) row.reset();
        for(PetscInt i=0;i<bs;++i) {
            const PetscInt* cols=nullptr;
            const double* vals=nullptr;
            PetscInt count=0;
            EONSIM_PETSC(MatGetRow(src,base+i,&count,&cols,numeric?&vals:nullptr));
            try {
                if(numeric) row.fill(bs,i,count,cols,vals);
                else row.include(bs,count,cols);
            } catch(...) {
                (void)MatRestoreRow(src,base+i,&count,&cols,numeric?&vals:nullptr);
                throw;
            }
            EONSIM_PETSC(MatRestoreRow(src,base+i,&count,&cols,numeric?&vals:nullptr));
        }
        if(!numeric) row.allocate(bs);
    };
    if(!assembled) {
        Cuts diag,off;
        collective::local_stage(comm,"BSR block preallocation",[&] {
            for(PetscInt i=first;i<last;i+=bs) {
                gather(i,false);
                const auto d=std::count_if(row.columns.begin(),row.columns.end(),
                    [&](PetscInt b){return b>=first/bs&&b<last/bs;});
                diag.push_back(static_cast<PetscInt>(d));
                off.push_back(static_cast<PetscInt>(row.columns.size()-d));
            }
        });
        EONSIM_PETSC(MatXAIJSetPreallocation(dst,bs,diag.data(),off.data(),nullptr,nullptr));
        EONSIM_PETSC(MatSetOption(dst,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
    } else EONSIM_PETSC(MatZeroEntries(dst));
    collective::local_stage(comm,"BSR numeric refresh",[&] {
        for(PetscInt i=first;i<last;i+=bs) {
            gather(i,false);
            if(row.columns.empty()) continue;
            gather(i,true);
            const PetscInt id=i/bs;
            EONSIM_PETSC(MatSetValuesBlocked(dst,1,&id,static_cast<PetscInt>(row.columns.size()),
                                           row.columns.data(),row.slab.data(),INSERT_VALUES));
        }
    });
}
} // namespace

PetscOwner<Mat,MatDestroy> create(MPI_Comm comm,const AlgebraLayout& l,bool matrix_free) {
    PetscOwner<Mat,MatDestroy> result;
    char name[24]="csr";
    PetscInt size=0;
    PetscBool specified=PETSC_FALSE,report=PETSC_FALSE;
    enum { csr,bsr,vbr };
    int mode=csr;
    collective::local_stage(comm,"Block matrix options",[&] {
        PetscBool found=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-eon_matrix_format",name,sizeof(name),&found));
        if(!found||!std::strcmp(name,"csr")) mode=csr;
        else if(!std::strcmp(name,"bsr")) mode=bsr;
        else if(!std::strcmp(name,"vbr")) mode=vbr;
        else throw std::invalid_argument("-eon_matrix_format expects csr, bsr or vbr");
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_block_size",&size,&specified));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_matrix_report",&report,nullptr));
        if(specified&&(mode!=bsr||size<=0)) throw std::invalid_argument("-eon_block_size requires bsr and a positive size");
        if(mode==csr) return;
        if(matrix_free) throw std::invalid_argument("BSR/VBR require an assembled operator");
        PetscInt nest=0;
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_matnest",&nest,nullptr));
        if(nest) throw std::invalid_argument("-fsi_matnest conflicts with BSR/VBR");
        for(const char* flag:{"-eon_gpu","-snes_mf","-snes_mf_operator","-snes_fd","-snes_fd_color","-eon_outer_spmv","-ksp_diagonal_scale"}) {
            PetscBool active=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,flag,&active,nullptr));
            if(active) throw std::invalid_argument(std::string(flag)+" conflicts with BSR/VBR");
        }
        if(mode==bsr) {
            if(!specified) size=l.nodal_width;
            if(size>0&&size>std::numeric_limits<PetscInt>::max()/size)
                throw std::invalid_argument("BSR dense block exceeds the PETSc index range");
            if(size<=0||l.owned%size||l.begin%size||l.global%size)
                throw std::invalid_argument("BSR requires an aligned nodal layout or -eon_block_size dividing every local size. Use vbr for mixed layouts");
        }
    });
    const PetscInt settings[]={mode,size,specified,report};
    PetscInt lo[4],hi[4];
    collective::check(comm,MPI_Allreduce(settings,lo,4,MPIU_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(settings,hi,4,MPIU_INT,MPI_MAX,comm));
    if(!std::equal(lo,lo+4,hi)) throw std::invalid_argument("Matrix format options differ across ranks");
    if(mode==bsr) {
        EONSIM_PETSC(MatCreate(comm,result.put()));
        EONSIM_PETSC(MatSetSizes(result.get(),l.owned,l.owned,l.global,l.global));
        EONSIM_PETSC(MatSetType(result.get(),MATBAIJ));
        EONSIM_PETSC(MatSetBlockSize(result.get(),size));
        // Exact counts are available only once the AIJ assembly is complete.
    } else if(mode==vbr) {
        std::unique_ptr<Vbr> ctx;
        collective::local_stage(comm,"VBR owned partitions",[&] {
            ctx=std::make_unique<Vbr>();
            ctx->rows=partition(l.owned,l.nodal_width,l.owned_semantics);
        });
        EONSIM_PETSC(MatCreateShell(comm,l.owned,l.owned,l.global,l.global,ctx.get(),result.put()));
        EONSIM_PETSC(MatShellSetContextDestroy(result.get(),Vbr::destroy));
        ctx.release();
        EONSIM_PETSC(MatShellSetOperation(result.get(),MATOP_MULT,reinterpret_cast<Operation>(Vbr::multiply<false>)));
        EONSIM_PETSC(MatShellSetOperation(result.get(),MATOP_MULT_TRANSPOSE,reinterpret_cast<Operation>(Vbr::multiply<true>)));
    }
    if(report) EONSIM_PETSC(PetscPrintf(comm,"eon_matrix format=%s block_size=%" PetscInt_FMT " assembled=aij pc=aij\n",
                                       mode==bsr?"bsr":mode==vbr?"vbr":"csr",size));
    return result;
}

void refresh(Mat action,Mat assembled) {
    const auto obj=reinterpret_cast<PetscObject>(assembled);
    const auto comm=PetscObjectComm(obj);
    PetscBool seq=PETSC_FALSE,mpi=PETSC_FALSE,shell=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(obj,MATSEQAIJ,&seq));
    EONSIM_PETSC(PetscObjectTypeCompare(obj,MATMPIAIJ,&mpi));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(action),MATSHELL,&shell));
    if(!seq&&!mpi) throw std::runtime_error("BSR/VBR require CPU AIJ assembly");
    if(shell) {
        Vbr* ctx=nullptr;
        EONSIM_PETSC(MatShellGetContext(action,&ctx));
        ctx->pack(assembled,mpi);
    } else pack_bsr(comm,action,assembled);
    EONSIM_PETSC(MatAssemblyBegin(action,MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(action,MAT_FINAL_ASSEMBLY));
}
} // namespace eonsim::blocked
