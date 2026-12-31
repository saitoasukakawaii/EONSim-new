#include "../src/algebra/preconditioner/velocity_block_ilu.hpp"
#include "../src/algebra/preconditioner/pc_internal.hpp"
#include "../src/core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

namespace {
using namespace eonsim;
using pc_detail::VelocityBlockIlu;
using pc_detail::common_check;
using Matrix=PetscOwner<Mat,MatDestroy>;
using Vector=PetscOwner<Vec,VecDestroy>;
using Solver=PetscOwner<KSP,KSPDestroy>;
constexpr auto option="-eon_velocity_block_ilu";

// Dense nonsymmetric 3x3 blocks. Strict diagonal dominance keeps the local
// solves well conditioned, while distinct lower/upper blocks expose transposes.
double coefficient(PetscInt i,PetscInt j,int version) {
    const int r=i%3,s=j%3;
    // A strongly coupled wall-normal line with weak transverse couplings.
    if(version==2&&r==s) return i==j?4097.:-2048.;
    if(i==j) return 13.+(i%11)*.25+version*.75;
    if(i/3==j/3) return (2.+r+3*s+version)/32.;
    if(j<i) return -(1.+2*r+s+version)/16.;
    return -(2.+r+3*s+2*version)/32.;
}

void check_layout_rejected(MPI_Comm comm,int rank,int size,bool missing_entry) {
    // Only the last owner has an incomplete velocity node or block. All other
    // owners have to participate in the same rejection before any solve.
    const PetscInt n=!missing_entry&&rank==size-1?4:6;
    Matrix a;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,PETSC_DECIDE,PETSC_DECIDE,n,nullptr,0,nullptr,a.put()));
    PetscInt lo,hi;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&lo,&hi));
    for(auto i=lo;i<hi;++i) for(auto j=lo;j<hi;++j) {
        if(missing_entry&&rank==size-1&&i==lo&&j==hi-1) continue;
        EONSIM_PETSC(MatSetValue(a.get(),i,j,coefficient(i,j,0),INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    VelocityBlockIlu op;
    Solver ksp;
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
    bool rejected=false;
    try {
        if(op.configure(comm,ksp.get(),a.get(),false)) op.rebuild();
    } catch(const std::runtime_error& e) {
        rejected=std::string(e.what()).find(missing_entry?"complete 3x3 blocks":"complete xyz triples")!=std::string::npos;
    }
    common_check(comm,rejected,"missing collective velocity block ILU layout diagnostic");
}

void run(MPI_Comm comm) {
    int rank,size;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    // The four-rank partition includes an empty owner and a single node
    // whose two neighbors are both remote.
    const PetscInt nodes=size==4&&rank==1?0:size==4&&rank==2?1:rank+4;
    const PetscInt n=3*nodes;
    Matrix a;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,PETSC_DECIDE,PETSC_DECIDE,
        std::min<PetscInt>(9,n),nullptr,6,nullptr,a.put()));
    PetscInt lo,hi,total;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&lo,&hi));
    EONSIM_PETSC(MatGetSize(a.get(),&total,nullptr));
    Vector x,rhs,reference;
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),reference.put()));
    VelocityBlockIlu op;
    Solver ksp;
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    double worst=0.;
    for(int step=0;step<4;++step) {
        // First refresh changes all factors. The second changes only
        // inter-rank entries, so the local inverse must give the same answer.
        const int version=step==3?2:step?1:0;
        for(auto i=lo;i<hi;++i) {
            const auto first=std::max<PetscInt>(0,3*(i/3-1));
            const auto last=std::min<PetscInt>(total,3*(i/3+2));
            for(auto j=first;j<last;++j) {
                double value=coefficient(i,j,version);
                if(step==2&&(j<lo||j>=hi)) value*=-3.;
                EONSIM_PETSC(MatSetValue(a.get(),i,j,value,INSERT_VALUES));
            }
        }
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
        if(!step) {
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,option,"false"));
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_velocity_fused_ilu","false"));
            common_check(comm,!op.configure(comm,ksp.get(),a.get(),false),"velocity block ILU ignored opt-out");
            if(size>1) {
                EONSIM_PETSC(PetscOptionsSetValue(nullptr,option,rank?"false":"true"));
                bool rejected=false;
                try { op.configure(comm,ksp.get(),a.get(),false); }
                catch(const std::runtime_error& e) { rejected=std::string(e.what()).find("inconsistent")!=std::string::npos; }
                common_check(comm,rejected,"velocity block ILU missed inconsistent options");
            }
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,option,"true"));
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_velocity_fused_ilu","true"));
            common_check(comm,op.configure(comm,ksp.get(),a.get(),true),"velocity block ILU ignored opt-in");
            PC pc;
            EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
            PetscBool shell=PETSC_FALSE,preonly=PETSC_FALSE;
            EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCSHELL,&shell));
            EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp.get()),KSPPREONLY,&preonly));
            common_check(comm,shell&&preonly,"velocity block ILU did not install PREONLY and PCSHELL");
        }
        op.rebuild();
        for(int probe=0;probe<2;++probe) {
            // Block ILU(0) is exact for each private block tridiagonal
            // system. Manufacture its RHS directly, excluding all ghosts.
            auto exact=[&](PetscInt i) {
                return probe?(i+1)/16.+((7*i)%13-6)/8.:1.+(i%3)*.25;
            };
            PetscScalar* b=nullptr;
            EONSIM_PETSC(VecGetArrayWrite(rhs.get(),&b));
            for(auto i=lo;i<hi;++i) {
                b[i-lo]=0.;
                for(auto j=lo;j<hi;++j) if(std::abs(i/3-j/3)<=1)
                    b[i-lo]+=coefficient(i,j,version)*exact(j);
            }
            EONSIM_PETSC(VecRestoreArrayWrite(rhs.get(),&b));
            EONSIM_PETSC(KSPSolve(ksp.get(),rhs.get(),x.get()));
            KSPConvergedReason reason;
            EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
            common_check(comm,reason>0,"velocity block ILU solve failed");
            const bool active=op.fused;
            op.fused=false;
            EONSIM_PETSC(KSPSolve(ksp.get(),rhs.get(),reference.get()));
            op.fused=active;
            PetscBool equal;
            EONSIM_PETSC(VecEqual(x.get(),reference.get(),&equal));
            common_check(comm,equal,"velocity xyz solve differs from PETSc MatSolve");
            PetscScalar* error=nullptr;
            EONSIM_PETSC(VecGetArray(x.get(),&error));
            for(auto i=lo;i<hi;++i) error[i-lo]-=exact(i);
            EONSIM_PETSC(VecRestoreArray(x.get(),&error));
            PetscReal norm;
            EONSIM_PETSC(VecNorm(x.get(),NORM_INFINITY,&norm));
            common_check(comm,norm<1.e-12,"velocity block ILU differs from the exact local solution");
            worst=std::max(worst,double(norm));
        }
    }
    check_layout_rejected(comm,rank,size,false);
    check_layout_rejected(comm,rank,size,true);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,option));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_velocity_fused_ilu"));
    EONSIM_PETSC(PetscPrintf(comm,"velocity_block_ilu_test ranks=%d refreshes=3 max_error=%.12g\n",size,worst));
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int status=0;
    try { run(PETSC_COMM_WORLD); }
    catch(const std::exception& e) { std::cerr<<e.what()<<'\n';status=1; }
    if(PetscFinalize()) return 1;
    return status;
}
