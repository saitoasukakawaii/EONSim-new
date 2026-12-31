#include "../src/algebra/preconditioner/pc_internal.hpp"
#include "../src/core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>

namespace eonsim::pc_detail {
#include "../src/algebra/preconditioner/ale_components.hpp"
}

namespace {
using namespace eonsim;
using namespace eonsim::pc_detail;

double load(PetscInt node,int d) {return .25+node*(d+1.)-d;}

// On a chain ICC with RCM solves each subdomain exactly. Compare all three
// restricted columns to independent tridiagonal solves including both halos.
void check(MPI_Comm comm,KSP solver,Vec rhs,Vec result,double diagonal,double edge=1.) {
    EONSIM_PETSC(KSPSolve(solver,rhs,result));
    KSPConvergedReason reason;
    EONSIM_PETSC(KSPGetConvergedReason(solver,&reason));
    PetscInt first,last,rows;
    EONSIM_PETSC(VecGetOwnershipRange(rhs,&first,&last));
    EONSIM_PETSC(VecGetSize(rhs,&rows));
    const auto start=std::max<PetscInt>(0,first/3-1);
    const auto n=std::min(last/3+1,rows/3)-start;
    std::vector<double> pivot(n),x(n);
    const PetscScalar* value;
    EONSIM_PETSC(VecGetArrayRead(result,&value));
    bool ok=reason>0;
    for(int d=0;d<3;++d) {
        for(PetscInt j=0;j<n;++j) {
            pivot[j]=diagonal-(j?edge*edge/pivot[j-1]:0.);
            x[j]=load(start+j,d)+(j?edge*x[j-1]/pivot[j-1]:0.);
        }
        for(PetscInt j=n-1;j>=0;--j) x[j]=(x[j]+(j+1<n?edge*x[j+1]:0.))/pivot[j];
        for(PetscInt j=first/3;j<last/3;++j)
            ok=ok&&std::abs(value[3*j+d-first]-x[j-start])<1e-11;
    }
    EONSIM_PETSC(VecRestoreArrayRead(result,&value));
    common_check(comm,ok,"ALE xyz restricted scalar solve mismatch");
}

void run(MPI_Comm comm) {
    int rank,size;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    constexpr PetscInt local=15;
    const PetscInt begin=rank*local,rows=local*size;
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,local,local,rows,rows,4,nullptr,1,nullptr,a.put()));
    auto assemble=[&] {
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    };
    for(PetscInt row=begin;row<begin+local;++row) {
        EONSIM_PETSC(MatSetValue(a.get(),row,row,4.,INSERT_VALUES));
        if(row>=3) EONSIM_PETSC(MatSetValue(a.get(),row,row-3,-1.,INSERT_VALUES));
        if(row+3<rows) EONSIM_PETSC(MatSetValue(a.get(),row,row+3,-1.,INSERT_VALUES));
    }
    EONSIM_PETSC(MatSetValue(a.get(),begin,begin+1,0.,INSERT_VALUES));
    EONSIM_PETSC(MatSetValue(a.get(),begin+2,begin+8,0.,INSERT_VALUES));
    assemble();
    AleComponentsPC components;
    PetscOwner<KSP,KSPDestroy> solver;
    EONSIM_PETSC(KSPCreate(comm,solver.put()));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_ale_components","false"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_ale_fused_rhs","false"));
    if(components.configure(comm,solver.get(),a.get(),false)) throw std::runtime_error("ALE opt-out ignored");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_ale_components","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_ale_fused_rhs","true"));
    if(!components.configure(comm,solver.get(),a.get(),true)) throw std::runtime_error("ALE opt-in ignored");
    components.rebuild();
    PetscOwner<Vec,VecDestroy> rhs,result;
    EONSIM_PETSC(MatCreateVecs(a.get(),result.put(),rhs.put()));
    PetscScalar* values;
    EONSIM_PETSC(VecGetArrayWrite(rhs.get(),&values));
    for(PetscInt i=0;i<local;++i) values[i]=load((begin+i)/3,i%3);
    EONSIM_PETSC(VecRestoreArrayWrite(rhs.get(),&values));
    check(comm,solver.get(),rhs.get(),result.get(),4.);
    EONSIM_PETSC(MatShift(a.get(),1.));
    components.updated();
    check(comm,solver.get(),rhs.get(),result.get(),4.);
    components.rebuild();
    check(comm,solver.get(),rhs.get(),result.get(),5.);
    auto reject=[&](PetscInt row,PetscInt col,double value,double old) {
        if(!rank) EONSIM_PETSC(MatSetValue(a.get(),row,col,value,INSERT_VALUES));
        assemble();
        bool caught=false;
        try {components.updated();}
        catch(const std::runtime_error& e) {
            caught=std::string(e.what()).find("identical uncoupled xyz")!=std::string::npos;
        }
        common_check(comm,caught,"ALE accepted a coupled or unequal component");
        if(!rank) EONSIM_PETSC(MatSetValue(a.get(),row,col,old,INSERT_VALUES));
        assemble();
    };
    reject(0,1,1.e-20,0.);
    reject(1,1,5.5,5.);
    const double eps=std::numeric_limits<double>::epsilon();
    reject(1,1,5.+64.*eps*5.,5.);
    if(!rank) EONSIM_PETSC(MatSetValue(a.get(),1,1,5.+8.*eps*5.,INSERT_VALUES));
    assemble();
    components.updated();
    components.rebuild();
    check(comm,solver.get(),rhs.get(),result.get(),5.);
    // A thin-layer chain, with strong normal stiffness relative to a unit
    // reaction. Check a fresh, nontrivially ordered ICC and the native solve.
    for(PetscInt row=begin;row<begin+local;++row) {
        EONSIM_PETSC(MatSetValue(a.get(),row,row,4097.,INSERT_VALUES));
        if(row>=3) EONSIM_PETSC(MatSetValue(a.get(),row,row-3,-2048.,INSERT_VALUES));
        if(row+3<rows) EONSIM_PETSC(MatSetValue(a.get(),row,row+3,-2048.,INSERT_VALUES));
    }
    assemble();
    components.updated();
    components.rebuild();
    check(comm,solver.get(),rhs.get(),result.get(),4097.,2048.);
    PetscOwner<Vec,VecDestroy> reference;
    EONSIM_PETSC(VecDuplicate(result.get(),reference.put()));
    components.fused=false;
    check(comm,solver.get(),rhs.get(),reference.get(),4097.,2048.);
    PetscBool equal;
    EONSIM_PETSC(VecEqual(result.get(),reference.get(),&equal));
    common_check(comm,equal,"ALE xyz triangular solve differs from PETSc PCApply");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_ale_fused_rhs"));
    EONSIM_PETSC(PetscPrintf(comm,"ale_components_test ranks=%d verified\n",size));
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int status=0;
    try {run(PETSC_COMM_WORLD);}
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';status=1;}
    if(PetscFinalize()) return 1;
    return status;
}
