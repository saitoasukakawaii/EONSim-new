#include "../src/algebra/preconditioner/pc_internal.hpp"
#include "../src/core/collective_stage.hpp"
#include <petscsf.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>

namespace eonsim::pc_detail {
#include "../src/algebra/preconditioner/pressure_gmg.hpp"
}

namespace {
using namespace eonsim;
using namespace eonsim::pc_detail;
using pressure_gmg::Matrix;
using pressure_gmg::Point;
using Vector=PetscOwner<Vec,VecDestroy>;

// Five hexes stacked along z. The permutation is its own inverse. Neither
// pressure numbering nor ownership identifies a column or an axial plane.
PetscInt permute(PetscInt row) { return (row*7)%24; }

void check_transfer(MPI_Comm comm,Mat p,std::vector<Point>& fine,int stride) {
    std::vector<Point> coarse;
    for(const auto& x:fine) {
        const int k=static_cast<int>(x[2]+2.);
        if(k==5||k%(2*stride)==0) coarse.push_back(x);
    }
    PetscInt nf,nc;
    EONSIM_PETSC(MatGetLocalSize(p,&nf,&nc));
    common_check(comm,nf==static_cast<PetscInt>(fine.size())&&nc==static_cast<PetscInt>(coarse.size()),
        "pressure GMG lost coarse ownership");
    Vector u,v;
    EONSIM_PETSC(MatCreateVecs(p,u.put(),v.put()));
    // Constants and different affine profiles per line expose transverse
    // mixing and the non-midpoint interpolation in the short last interval.
    for(bool constant:{true,false}) {
        auto field=[&](const Point& x) {
            return constant?1.:(2.+x[0]+3.*x[1])*(4.+x[2]);
        };
        PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(u.get(),&values));
        for(PetscInt j=0;j<nc;++j) values[j]=field(coarse[j]);
        EONSIM_PETSC(VecRestoreArrayWrite(u.get(),&values));
        EONSIM_PETSC(MatMult(p,u.get(),v.get()));
        const PetscScalar* output=nullptr;
        EONSIM_PETSC(VecGetArrayRead(v.get(),&output));
        bool good=true;
        for(PetscInt j=0;j<nf;++j) good=good&&std::abs(output[j]-field(fine[j]))<1e-12;
        EONSIM_PETSC(VecRestoreArrayRead(v.get(),&output));
        common_check(comm,good,"pressure GMG failed affine reproduction");
    }
    fine=std::move(coarse);
}

void run(MPI_Comm comm) {
    int rank,size;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    // Leave one owner empty in the four-rank test.
    const PetscInt n=size==4?(rank==1?0:8):PETSC_DECIDE;
    Matrix graph,schur;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,24,24,5,nullptr,5,nullptr,graph.put()));
    PcBlock fluid;
    fluid.children.resize(2);
    // Exercise role lookup with pressure preceding velocity.
    fluid.children[1].name="velocity";
    auto& pressure=fluid.children[0];
    pressure.name="pressure";
    pressure.global=24;
    PetscInt end;
    EONSIM_PETSC(MatGetOwnershipRange(graph.get(),&pressure.begin,&end));
    for(PetscInt row=pressure.begin;row<end;++row) {
        const auto i=permute(row);
        pressure.root_rows.push_back(9*row+3);
        fluid.trace_pressure_coordinates.push_back({double(i%2),double((i/2)%2),double(i/4)-2.});
        fluid.trace_pressure_vertex.push_back(1);
        EONSIM_PETSC(MatSetValue(graph.get(),row,row,6.,INSERT_VALUES));
        for(auto j:{i-4,i+4,i^1,i^2}) if(j>=0&&j<24)
            EONSIM_PETSC(MatSetValue(graph.get(),row,permute(j),-1.,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(graph.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(graph.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatDuplicate(graph.get(),MAT_COPY_VALUES,schur.put()));
    EONSIM_PETSC(MatShift(schur.get(),2.));
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"probe_"));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),schur.get(),schur.get()));
    auto configure=[&] {return pressure_gmg::configure(comm,ksp.get(),graph.get(),fluid,true);};
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_pressure_gmg_levels","0"));
    if(configure()) throw std::runtime_error("pressure GMG did not honor opt out");
    auto rejected=[&](const char* reason) {
        bool caught=false;
        try { configure(); }
        catch(const std::runtime_error& e) { caught=std::string(e.what()).find(reason)!=std::string::npos; }
        common_check(comm,caught,"missing pressure GMG diagnostic");
    };
    if(size>1) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_pressure_gmg_levels",rank?"2":"0"));
        rejected("identical");
    }
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_pressure_gmg_axis","2"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_pressure_gmg_levels","5"));
    rejected("more levels");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_pressure_gmg_levels","4"));
    if(!rank) fluid.trace_pressure_vertex[0]=0;
    rejected("vertex coordinates");
    if(!rank) {
        fluid.trace_pressure_vertex[0]=1;
        fluid.trace_pressure_coordinates[0][0]=.125;
    }
    rejected("neighboring vertices");
    if(!rank) fluid.trace_pressure_coordinates[0][0]=0.;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-probe_pc_type","jacobi"));
    if(!configure()) throw std::runtime_error("pressure GMG did not honor opt in");
    EONSIM_PETSC(KSPSetUp(ksp.get()));
    PC pc,coarse_pc;
    KSP coarse;
    EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
    EONSIM_PETSC(PCMGGetCoarseSolve(pc,&coarse));
    EONSIM_PETSC(KSPGetPC(coarse,&coarse_pc));
    PetscBool jacobi=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(coarse_pc),PCJACOBI,&jacobi));
    common_check(comm,jacobi,"pressure preset did not reach the coarse solve");
    auto coordinates=fluid.trace_pressure_coordinates;
    Mat current=schur.get();
    for(PetscInt level=3;level>=1;--level) {
        Mat p;
        EONSIM_PETSC(PCMGGetInterpolation(pc,level,&p));
        check_transfer(comm,p,coordinates,1<<(3-level));
        Matrix expected;
        EONSIM_PETSC(MatPtAP(current,p,MAT_INITIAL_MATRIX,PETSC_DEFAULT,expected.put()));
        KSP next;
        EONSIM_PETSC(PCMGGetSmoother(pc,level-1,&next));
        EONSIM_PETSC(KSPGetOperators(next,&current,nullptr));
        EONSIM_PETSC(MatAXPY(expected.get(),-1.,current,SAME_NONZERO_PATTERN));
        PetscReal mismatch;
        EONSIM_PETSC(MatNorm(expected.get(),NORM_FROBENIUS,&mismatch));
        if(!(mismatch<1e-12)) throw std::runtime_error("pressure GMG did not restrict the Schur operator");
    }
    // S changes while the exact pressure graph stays fixed. A stale coarse
    // hierarchy or using the wrong operator breaks this scaling identity.
    Vector b,x,y;
    EONSIM_PETSC(MatCreateVecs(schur.get(),x.put(),b.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),y.put()));
    EONSIM_PETSC(VecSet(b.get(),1.));
    auto apply=[&](Vec solution) {
        EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),solution));
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
        common_check(comm,reason>0,"pressure GMG preconditioner failed");
    };
    apply(x.get());
    PetscReal norm;
    EONSIM_PETSC(VecNorm(x.get(),NORM_2,&norm));
    if(!std::isfinite(norm)||norm<=0.) throw std::runtime_error("invalid pressure GMG action");
    EONSIM_PETSC(MatScale(schur.get(),2.));
    EONSIM_PETSC(KSPSetReusePreconditioner(ksp.get(),PETSC_FALSE));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),schur.get(),schur.get()));
    EONSIM_PETSC(KSPSetUp(ksp.get()));
    apply(y.get());
    EONSIM_PETSC(VecAXPY(x.get(),-2.,y.get()));
    PetscReal error;
    EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
    if(!(error<1e-12*norm)) throw std::runtime_error("pressure GMG Schur refresh failed");
    EONSIM_PETSC(PetscPrintf(comm,"pressure_gmg_test ranks=%d refresh_error=%.12g\n",size,double(error/norm)));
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
