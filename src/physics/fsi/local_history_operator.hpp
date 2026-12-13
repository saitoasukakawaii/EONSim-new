#pragma once
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>

namespace eonsim::fsi_detail {
// Rank-local, compressed contribution storage. The global operator is
// sum_r S_row(r)^T L_r S_col(r), with ADD_VALUES for overlapping rows.
// No globally assembled matrix or globally replicated state. Local values
// ARE retained; this is partial assembly, not a zero-storage AD transpose.
// Context and borrowed layout vectors must survive every call. Nonreentrant.
class LocalHistoryOperator {
    struct Entry {PetscInt row,col;double value;};
    struct Gather {
        std::vector<PetscInt> indices;
        PetscOwner<Vec,VecDestroy> local;
        PetscOwner<VecScatter,VecScatterDestroy> scatter;
        void prepare(MPI_Comm comm,Vec global){
            collective::local_stage(comm,"history action index plan",[&]{
                std::sort(indices.begin(),indices.end());indices.erase(std::unique(indices.begin(),indices.end()),indices.end());
                if(indices.size()>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()))
                    throw std::overflow_error("history gather exceeds PETSc index width");
            });
            auto n=static_cast<PetscInt>(indices.size());PetscOwner<IS,ISDestroy> from,to;
            EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,n,local.put()));
            EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,n,indices.data(),PETSC_COPY_VALUES,from.put()));
            EONSIM_PETSC(ISCreateStride(PETSC_COMM_SELF,n,0,1,to.put()));
            EONSIM_PETSC(VecScatterCreate(global,from.get(),local.get(),to.get(),scatter.put()));
        }
        PetscInt index(PetscInt i)const{
            auto it=std::lower_bound(indices.begin(),indices.end(),i);
            if(it==indices.end()||*it!=i)throw std::logic_error("unplanned history action index");
            return static_cast<PetscInt>(it-indices.begin());
        }
    };
    MPI_Comm comm_;
    Vec rows_,cols_;
    bool actions_,ready_=false;
    PetscOwner<Mat,MatDestroy> matrix_;
    std::vector<Entry> entries_;
    Gather rows_gather_,cols_gather_;
    static PetscErrorCode apply(Mat m,Vec x,Vec y,bool transpose){
        PetscFunctionBeginUser;
        void* raw=nullptr;PetscCall(MatShellGetContext(m,&raw));auto& a=*static_cast<LocalHistoryOperator*>(raw);
        PetscCheck(a.ready_&&x!=y,a.comm_,PETSC_ERR_ARG_WRONGSTATE,"Unready or aliased history action");
        auto& src=transpose?a.rows_gather_:a.cols_gather_;auto& dst=transpose?a.cols_gather_:a.rows_gather_;
        PetscCall(VecScatterBegin(src.scatter.get(),x,src.local.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(VecScatterEnd(src.scatter.get(),x,src.local.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(VecSet(dst.local.get(),0.));
        const PetscScalar* input=nullptr;PetscScalar* output=nullptr;
        PetscCall(VecGetArrayRead(src.local.get(),&input));PetscCall(VecGetArray(dst.local.get(),&output));
        for(const auto& e:a.entries_)if(transpose)output[e.col]+=e.value*input[e.row];else output[e.row]+=e.value*input[e.col];
        PetscCall(VecRestoreArray(dst.local.get(),&output));PetscCall(VecRestoreArrayRead(src.local.get(),&input));
        PetscCall(VecSet(y,0.));
        PetscCall(VecScatterBegin(dst.scatter.get(),dst.local.get(),y,ADD_VALUES,SCATTER_REVERSE));
        PetscCall(VecScatterEnd(dst.scatter.get(),dst.local.get(),y,ADD_VALUES,SCATTER_REVERSE));
        PetscFunctionReturn(0);
    }
    static PetscErrorCode forward(Mat a,Vec x,Vec y){return apply(a,x,y,false);}
    static PetscErrorCode transpose(Mat a,Vec x,Vec y){return apply(a,x,y,true);}
public:
    LocalHistoryOperator(MPI_Comm comm,Vec rows,Vec cols,bool actions):comm_(comm),rows_(rows),cols_(cols),actions_(actions){
        PetscInt nr,nc,R,C;EONSIM_PETSC(VecGetLocalSize(rows,&nr));EONSIM_PETSC(VecGetLocalSize(cols,&nc));
        EONSIM_PETSC(VecGetSize(rows,&R));EONSIM_PETSC(VecGetSize(cols,&C));
        if(actions){
            EONSIM_PETSC(MatCreateShell(comm,nr,nc,R,C,this,matrix_.put()));
            EONSIM_PETSC(MatShellSetOperation(matrix_.get(),MATOP_MULT,(void(*)(void))forward));
            EONSIM_PETSC(MatShellSetOperation(matrix_.get(),MATOP_MULT_TRANSPOSE,(void(*)(void))transpose));
        }else{
            EONSIM_PETSC(MatCreateAIJ(comm,nr,nc,R,C,std::min<PetscInt>(64,nc),nullptr,std::min<PetscInt>(64,C-nc),nullptr,matrix_.put()));
            EONSIM_PETSC(MatSetOption(matrix_.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
            EONSIM_PETSC(MatSetOption(matrix_.get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_TRUE));
        }
    }
    LocalHistoryOperator(const LocalHistoryOperator&)=delete;
    LocalHistoryOperator& operator=(const LocalHistoryOperator&)=delete;
    Mat get()const{return matrix_.get();}
    void insert(PetscInt row,PetscInt col,double value){
        if(ready_)throw std::logic_error("history operator already frozen");
        if(!std::isfinite(value))throw std::runtime_error("nonfinite history derivative");
        if(value==0)return;
        if(actions_)entries_.push_back({row,col,value});
        else EONSIM_PETSC(MatSetValue(matrix_.get(),row,col,value,ADD_VALUES));
    }
    void finish(){
        if(!actions_){EONSIM_PETSC(MatAssemblyBegin(get(),MAT_FINAL_ASSEMBLY));EONSIM_PETSC(MatAssemblyEnd(get(),MAT_FINAL_ASSEMBLY));ready_=true;return;}
        collective::local_stage(comm_,"compress local history contributions",[&]{
            std::stable_sort(entries_.begin(),entries_.end(),[](const Entry& a,const Entry& b){return std::tie(a.row,a.col)<std::tie(b.row,b.col);});
            std::size_t n=0;
            for(const auto e:entries_){
                if(n&&entries_[n-1].row==e.row&&entries_[n-1].col==e.col)entries_[n-1].value+=e.value;
                else entries_[n++]=e;
            }
            entries_.resize(n);entries_.erase(std::remove_if(entries_.begin(),entries_.end(),[](const Entry& e){return e.value==0;}),entries_.end());
            PetscInt R,C;EONSIM_PETSC(VecGetSize(rows_,&R));EONSIM_PETSC(VecGetSize(cols_,&C));
            for(const auto& e:entries_){
                if(e.row<0||e.row>=R||e.col<0||e.col>=C||!std::isfinite(e.value))throw std::runtime_error("invalid local history entry");
                rows_gather_.indices.push_back(e.row);cols_gather_.indices.push_back(e.col);
            }
            entries_.shrink_to_fit();
        });
        rows_gather_.prepare(comm_,rows_);cols_gather_.prepare(comm_,cols_);
        collective::local_stage(comm_,"local history compact indices",[&]{
            for(auto& e:entries_){e.row=rows_gather_.index(e.row);e.col=cols_gather_.index(e.col);}
            rows_gather_.indices.shrink_to_fit();cols_gather_.indices.shrink_to_fit();
        });
        ready_=true;
    }
    // Lower-bound retained numerical plan size; excludes PETSc scatter
    // internals and temporary assembly capacity, which require RSS profiling.
    unsigned long long retained_entries()const{return entries_.size();}
    unsigned long long retained_bytes()const{
        return entries_.capacity()*sizeof(Entry)+(rows_gather_.indices.capacity()+cols_gather_.indices.capacity())*sizeof(PetscInt);
    }
};
}
