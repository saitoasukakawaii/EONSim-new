#include "eonsim/nonlinear_system.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>

using namespace eonsim;
namespace {
void check(MPI_Comm comm,bool ok,const char* message) {
    const int local=!ok;
    int any=0;
    MPI_Allreduce(&local,&any,1,MPI_INT,MPI_MAX,comm);
    if(any) throw std::runtime_error(message);
}
void verify(MPI_Comm comm) {
    int rank=0,size=0;
    MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    AlgebraLayout layout;
    layout.global=2; layout.owned=size==1?2:(rank<2?1:0); layout.begin=size==1?0:std::min(rank,2);
    for(PetscInt i=0;i<layout.owned;++i) layout.local_to_global.push_back(layout.begin+i);
    layout.fields["state"]=layout.local_to_global;
    layout.diagonal.assign(layout.owned,1); layout.off_diagonal.assign(layout.owned,0);
    NonlinearSystem system(comm,layout);
    SolverConfig config;
    config.absolute_tolerance=1e-10; config.relative_tolerance=0;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_type","fgmres"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_type","none"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_rtol","1e-12"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_atol","1e-14"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_true_residual","true"));
    NonlinearAssemblyPhases phases;
    phases.preconditioner_context={.125};
    phases.prediction_context=std::array<double,5>{};
    std::vector<double> initial(layout.owned,0.),prescribed;
    std::vector<PetscInt> rows;
    double target[]={1.,1.},diag[]={1.,1.};
    double curvature=0.;
    const auto assemble=[&](const std::vector<double>& x,Vec f,Mat j) {
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto row=layout.begin+i;
            const double value=diag[row]*(x[i]-target[row])*(1.+curvature*(x[i]+target[row]));
            EONSIM_PETSC(VecSetValue(f,row,value,ADD_VALUES));
            if(j) EONSIM_PETSC(MatSetValue(j,row,row,diag[row]*(1.+2.*curvature*x[i]),ADD_VALUES));
        }
    };
    const auto solve=[&](PetscInt step,int hits) {
        phases.step=step;
        const auto result=system.solve(config,initial,rows,prescribed,assemble,phases);
        bool valid=result.recycle_projections==hits&&result.residual_norm<1e-10;
        for(PetscInt i=0;i<layout.owned;++i) {
            const double expected=!rows.empty()&&rows[0]==layout.begin+i?prescribed[0]:target[layout.begin+i];
            valid=valid&&std::abs(result.values[i]-expected)<1e-10;
        }
        check(comm,valid,"Unexpected projection count, endpoint or original residual");
        return result;
    };
    const auto cold=solve(1,0);
    check(comm,cold.recycle_vector_creations==0,"Default allocated a predictor");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_step_predict_newton","1"));
    solve(2,0);
    diag[0]=2.; diag[1]=4.; target[0]=target[1]=3.;
    const auto warm=solve(3,1);
    check(comm,warm.linear_iterations==0,"Current-J projection did not solve a parallel correction");
    // The new RHS (8,-4) is orthogonal to current J*(1,1)=(2,4).
    target[0]=4.; target[1]=-1.;
    const auto rejected=solve(4,0);
    check(comm,rejected.linear_iterations>0,"Orthogonal direction escaped the strict gate");
    if(rank==0) phases.preconditioner_context[0]*=2.;
    solve(5,0); solve(6,1);
    if(rank==0) (*phases.prediction_context)[4]=3.;
    solve(7,0); solve(8,1);
    phases.attempt=2;
    solve(8,0);
    phases.attempt=1;
    solve(9,0); solve(10,1);
    solve(12,0);
    if(rank==0) { rows={0}; prescribed={1.}; }
    solve(13,0); solve(14,1);
    if(rank==0) prescribed={2.};
    solve(15,0); solve(16,1);
    config.absolute_tolerance=2e-10;
    solve(17,0);
    target[1]=0.; // The constrained row starts at its prescribed value.
    check(comm,solve(18,0).linear_iterations==0,"Zero-Newton seed fixture was active");
    target[1]=1.; solve(19,0);
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_step_predict_newton","2"));
    solve(20,0); solve(21,0); // Both trajectories have only one correction.
    curvature=.1;
    const auto two_cold=solve(22,0),two_warm=solve(23,1);
    check(comm,two_cold.iterations>=2&&two_warm.linear_iterations<two_cold.linear_iterations,
          "Matching second Newton ordinal did not save a Krylov iteration");
    curvature=0.;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_step_predict_newton","1"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_adaptive_pc","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_pc_max_reuse","100"));
    solve(24,0); solve(25,0); solve(26,1);
    diag[1]*=4.;
    check(comm,solve(27,0).pc_drift_refreshes>0,"Fixture missed a real adaptive PC rebuild");
    solve(28,0); solve(29,1);
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_true_residual","false"));
    bool failed=false;
    try { solve(30,0); } catch(const std::runtime_error& e) {
        failed=std::string(e.what()).find("Step prediction requires")!=std::string::npos;
    }
    check(comm,failed,"Prediction accepted a disabled original-residual guard");
    if(rank==0) std::cout<<"step_prediction passed on "<<size<<" ranks\n";
}
}
int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int status=0;
    try { verify(PETSC_COMM_WORLD); }
    catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; status=1; }
    PetscFinalize();
    return status;
}
