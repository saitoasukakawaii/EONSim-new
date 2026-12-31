#include "eonsim/discretization.hpp"
#include "eonsim/krylov_space.hpp"
#include "eonsim/woodbury.hpp"
#include "eonsim/pc_plan.hpp"
#include "../src/core/kernel_threads.hpp"
#include "../src/algebra/preconditioner/pc_internal.hpp"
#include <iostream>

using namespace eonsim;
namespace {
void require(bool ok) {
    if(!ok) throw std::runtime_error("portable numerical contract failed");
}
void verify() {
    static_assert(FiniteElement<Tri3Topology,2>::Vector::dofs==12);
    static_assert(FiniteElement<Hex8Topology>::Flow::dofs==32);
    static_assert(FiniteElement<Tet4Topology>::Coupled<true>::dofs==40);
    for(int n:{4,5,6,8})
        require(visit_element<3>(n,1,[](auto fe){return fe.nodes;})==n);
    require(visit_element<2>(3,2,[](auto fe){return fe.nodes;})==6);
    bool rejected=false;
    try { visit_element<3>(4,2,[](auto){}); } catch(const std::runtime_error&) { rejected=true; }
    require(rejected);
    PetscOwner<KSP,KSPDestroy> fluid,solid,mesh;
    EONSIM_PETSC(KSPCreate(PETSC_COMM_SELF,mesh.put()));
    EONSIM_PETSC(KSPCreate(PETSC_COMM_SELF,solid.put()));
    EONSIM_PETSC(KSPCreate(PETSC_COMM_SELF,fluid.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(fluid.get(),"nested_fieldsplit_fluid_"));
    EONSIM_PETSC(KSPSetOptionsPrefix(mesh.get(),"nested_fieldsplit_mesh_"));
    EONSIM_PETSC(KSPSetOptionsPrefix(solid.get(),"nested_fieldsplit_solid_"));
    KSP solvers[]={mesh.get(),fluid.get(),solid.get()};
    EONSIM_PETSC(pc_detail::order_fields(PETSC_COMM_SELF,solvers,3,pc_detail::physics_roles));
    require(solvers[0]==fluid.get()&&solvers[1]==solid.get()&&solvers[2]==mesh.get());
    PcBlock block;
    block.children.resize(3);
    block.children[0].name="mesh"; block.children[1].name="fluid"; block.children[2].name="solid";
    require(&block.split(1)==&block.child("solid"));
    block.children[2].name="mesh";
    rejected=false;
    try { block.child("mesh"); } catch(const std::runtime_error&) { rejected=true; }
    require(rejected);
    // A two-way, non-symmetric coupling independent of the FSI layout.
    WoodburyCore<2> core;
    double gram[2][2]={{1.,.5},{.25,0.}},rhs[2]={1.,2.},x[2]={1.,2.};
    require(core.factor(2,gram));
    require(core.update(rhs,[&](int j,double c){for(int i=0;i<2;++i)x[i]+=gram[i][j]*c;}));
    require(std::abs(-.5*x[1]-1)<1.e-13&&std::abs(x[1]-.25*x[0]-2)<1.e-13);
    gram[1][0]=0;
    require(!core.factor(2,gram)&&!core.solve(rhs,x));

    PetscOwner<Mat,MatDestroy> a;
    PetscOwner<Vec,VecDestroy> b,y;
    EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,2,2,1,nullptr,a.put()));
    EONSIM_PETSC(MatSetValue(a.get(),0,0,2.,INSERT_VALUES));
    EONSIM_PETSC(MatSetValue(a.get(),1,1,3.,INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatCreateVecs(a.get(),y.put(),b.put()));
    CorrectionHistory<3> history;
    for(int i:{0,0,1}) {
        EONSIM_PETSC(VecSet(y.get(),0));
        EONSIM_PETSC(VecSetValue(y.get(),i,1.,INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(y.get()));
        EONSIM_PETSC(VecAssemblyEnd(y.get()));
        history.push(y.get(),3);
    }
    history.advance();
    KrylovSpace space;
    for(int pass=0;pass<2;++pass) {
        EONSIM_PETSC(MatShift(a.get(),pass));
        EONSIM_PETSC(VecSet(b.get(),1.));
        EONSIM_PETSC(VecSet(y.get(),0.));
        require(space.project_current(a.get(),b.get(),y.get(),history.corrections.data(),history.count,1.e-12)==2);
        EONSIM_PETSC(MatMult(a.get(),y.get(),b.get()));
        EONSIM_PETSC(VecShift(b.get(),-1.));
        PetscReal norm;
        EONSIM_PETSC(VecNorm(b.get(),NORM_2,&norm));
        require(norm<1.e-13);
    }
    history.advance();
    require(history.count==0);
    PetscInt workers=1;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_threads_spmv","3"));
    EONSIM_PETSC(kernel_threads("-eon_threads_spmv","-eon_p0_spmv_threads",&workers,2));
    require(workers==1);
}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int rc=0;
    try { verify(); }
    catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; rc=1; }
    return PetscFinalize()?1:rc;
}
