#pragma once
#include "eonsim/pc_plan.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

// Conversion prototype. The assembled, constrained AIJ remains the reference.
// The compact trace PC can borrow lower couplings without assuming symmetry.
namespace eonsim::nonlinear_detail {
struct FsiNest {
    using Matrix=PetscOwner<Mat,MatDestroy>;
    using Vector=PetscOwner<Vec,VecDestroy>;
    struct Level {
        PetscOwner<IS,ISDestroy> index[3];
        IS sets[3]{};
        Matrix blocks[9],matrix;
        int n=0;
        void init(Mat parent,const PcBlock& plan,int count) {
            const auto comm=PetscObjectComm((PetscObject)parent);
            PetscInt lo,hi;
            EONSIM_PETSC(MatGetOwnershipRange(parent,&lo,&hi));
            n=count;
            std::vector<PetscInt> cover;
            for(int i=0;i<n;++i) {
                const auto& ids=plan.children.at(i).parent_rows;
                cover.insert(cover.end(),ids.begin(),ids.end());
                EONSIM_PETSC(ISCreateGeneral(comm,ids.size(),ids.data(),PETSC_COPY_VALUES,index[i].put()));
                sets[i]=index[i].get();
            }
            std::sort(cover.begin(),cover.end());
            int bad=cover.size()!=std::size_t(hi-lo);
            for(auto id:cover) bad|=id!=lo++;
            if(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||bad)
                throw std::runtime_error("FSI MatNest requires exact disjoint local coverage");
        }
        void extract(Mat parent,bool graph) {
            for(int k=0;k<n*n;++k) {
                if(graph) blocks[k]=Matrix{};
                EONSIM_PETSC(MatCreateSubMatrix(parent,sets[k/n],sets[k%n],
                    graph?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX,blocks[k].put()));
            }
        }
        void publish(bool graph,Mat fluid=nullptr) {
            if(graph) {
                Mat parts[9]{};
                for(int k=0;k<n*n;++k) parts[k]=blocks[k].get();
                if(fluid) parts[0]=fluid;
                if(!matrix.get()) {
                    EONSIM_PETSC(MatCreateNest(PetscObjectComm((PetscObject)parts[0]),n,sets,n,sets,parts,matrix.put()));
                    EONSIM_PETSC(MatNestSetVecType(matrix.get(),VECSTANDARD));
                } else EONSIM_PETSC(MatNestSetSubMats(matrix.get(),n,sets,n,sets,parts));
                for(int k=0;k<n*n;++k) {
                    Mat block=nullptr;
                    EONSIM_PETSC(MatNestGetSubMat(matrix.get(),k/n,k%n,&block));
                    if(block!=parts[k]) throw std::runtime_error("MatNest child identity mismatch");
                    MatInfo info{};
                    PetscInt m,l;
                    EONSIM_PETSC(MatGetSize(block,&m,&l));
                    EONSIM_PETSC(MatGetInfo(blocks[k].get(),MAT_GLOBAL_SUM,&info));
                    EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)block),
                        "nest_block fields=%d row=%d col=%d m=%d n=%d nnz=%.0f payload_estimate_bytes=%.0f\n",
                        n,k/n,k%n,int(m),int(l),info.nz_used,info.nz_allocated*(sizeof(PetscInt)+sizeof(PetscScalar))));
                }
            }
            EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        }
    } top,fluid;
    Mat source=nullptr;
    PetscInt mode=0;
    PetscBool check=PETSC_FALSE;
    PetscObjectState pattern=0;
    int updates=0;
    bool startup=false;
    Mat root() const { return top.matrix.get(); }
    Mat a() const { return mode==2?root():source; }
    Mat p() const { return mode==1?root():source; }

    static double verify(Mat original,Mat candidate) {
        Vector x,y,z;
        EONSIM_PETSC(MatCreateVecs(original,x.put(),y.put()));
        EONSIM_PETSC(VecDuplicate(y.get(),z.put()));
        PetscInt lo,hi;
        PetscScalar* v;
        EONSIM_PETSC(VecGetOwnershipRange(x.get(),&lo,&hi));
        EONSIM_PETSC(VecGetArrayWrite(x.get(),&v));
        for(auto i=lo;i<hi;++i) v[i-lo]=std::sin(713.+double(i)*1.618033989);
        EONSIM_PETSC(VecRestoreArrayWrite(x.get(),&v));
        double worst=0;
        for(int op=0;op<3;++op) {
            auto action=[&](Mat mat,Vec out) {
                if(op==0) EONSIM_PETSC(MatMult(mat,x.get(),out));
                else if(op==1) EONSIM_PETSC(MatMultAdd(mat,x.get(),x.get(),out));
                else EONSIM_PETSC(MatGetDiagonal(mat,out));
            };
            action(original,y.get()); action(candidate,z.get());
            PetscReal ref,diff;
            EONSIM_PETSC(VecNorm(y.get(),NORM_2,&ref));
            EONSIM_PETSC(VecAXPY(z.get(),-1.,y.get()));
            EONSIM_PETSC(VecNorm(z.get(),NORM_2,&diff));
            if(!std::isfinite(diff)||!std::isfinite(ref)||diff>std::max(1e-13,1e-11*ref))
                throw std::runtime_error("Converted MatNest action disagrees with constrained AIJ");
            worst=std::max(worst,diff/std::max(.01,double(ref)));
        }
        return worst;
    }

    void refresh(bool pc_refresh,bool same_startup=false) {
        if(startup&&same_startup) { startup=false; return; }
        startup=false;
        if(mode==1&&!pc_refresh) return;
        const auto begin=MPI_Wtime();
        auto comm=PetscObjectComm((PetscObject)source);
        PetscObjectState current;
        EONSIM_PETSC(MatGetNonzeroState(source,&current));
        int graph=!updates||current!=pattern;
        if(MPI_Allreduce(MPI_IN_PLACE,&graph,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
            throw std::runtime_error("MatNest pattern vote failed");
        pattern=current;
        top.extract(source,graph);
        if(!updates) fluid.init(top.blocks[0].get(),*fluid_plan,2);
        fluid.extract(top.blocks[0].get(),graph);
        const auto extracted=MPI_Wtime();
        fluid.publish(graph);
        top.publish(graph,fluid.matrix.get());
        if(mode==1&&graph) EONSIM_PETSC(PetscObjectCompose((PetscObject)root(),"EONSimSplitAIJ",(PetscObject)source));
        const auto published=MPI_Wtime();
        const double error=(check||graph)?std::max(verify(source,root()),verify(top.blocks[0].get(),fluid.matrix.get())):-1;
        ++updates;
        EONSIM_PETSC(PetscPrintf(comm,
            "nest_update mode=%d update=%d graph=%d extract_seconds=%.10g publish_seconds=%.10g check=%.12g conversion=1\n",
            int(mode),updates,graph,extracted-begin,published-extracted,error));
    }
    const PcBlock* fluid_plan=nullptr; // owned by the same retained workspace
    void init(Mat j,const PcBlock& plan) {
        if(plan.children.size()!=3||plan.children[0].name!="fluid"||plan.children[1].name!="solid"||
           plan.children[2].name!="mesh"||plan.children[0].children.size()!=2)
            throw std::runtime_error("FSI MatNest needs the physical three-way trace plan");
        source=j;
        top.init(j,plan,3);
        fluid_plan=&plan.children[0];
        refresh(true);
        startup=true;
    }
};
}
