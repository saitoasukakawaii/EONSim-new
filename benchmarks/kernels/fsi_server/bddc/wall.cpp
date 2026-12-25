// Independent thin-wall benchmark. Always form the operator from EONSim Tet4
// tangents, including their consistent mass term. Each cell belongs to exactly
// one subdomain. The clamped x=0 plane is eliminated in both assemblies.
#include <petscksp.h>
#include "eonsim/solid_element.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#if defined(PETSC_USE_COMPLEX) || !defined(PETSC_USE_REAL_DOUBLE)
#error "This real-valued benchmark requires double precision PETSc"
#endif

namespace {
using namespace eonsim;
struct Mesh {
    PetscInt nx=16, ny=8, nz=2;
    PetscReal contrast=1., thickness=.06;
    PetscInt node(PetscInt i,PetscInt j,PetscInt k) const {
        return i ? ((i-1)*(ny+1)+j)*(nz+1)+k : -1;
    }
    Point point(PetscInt i,PetscInt j,PetscInt k) const {
        return {2.*i/nx,1.*j/ny,thickness*k/nz};
    }
    PetscInt unknowns() const { return 3*nx*(ny+1)*(nz+1); }
};

// The free-node layout is contiguous globally. Overlapping local numbering
// comes solely from the incident element set, independent of AIJ row ownership.
PetscErrorCode assemble(const Mesh &m,Mat *a,Mat *p,PetscInt *local,PetscReal *error)
{
    PetscFunctionBeginUser;
    MPI_Comm comm=PETSC_COMM_WORLD;
    PetscMPIInt ranks,rank,dims[2]={};
    PetscCallMPI(MPI_Comm_size(comm,&ranks));
    PetscCallMPI(MPI_Comm_rank(comm,&rank));
    PetscCallMPI(MPI_Dims_create(ranks,2,dims));
    PetscCheck(m.nx>=dims[0]&&m.ny>=dims[1],comm,PETSC_ERR_ARG_SIZ,"Too many subdomains for this mesh");
    const PetscInt x=rank%dims[0],y=rank/dims[0];
    const PetscInt x0=x*m.nx/dims[0],x1=(x+1)*m.nx/dims[0];
    const PetscInt y0=y*m.ny/dims[1],y1=(y+1)*m.ny/dims[1];
    const PetscInt n=m.unknowns();
    const PetscInt nnode=n/3;
    const PetscInt nowned=3*(nnode/ranks+(rank<nnode%ranks));
    std::vector<PetscInt> ids;
    for(PetscInt i=std::max<PetscInt>(x0,1);i<=x1;++i)
        for(PetscInt j=y0;j<=y1;++j)for(PetscInt k=0;k<=m.nz;++k)
            for(int c=0;c<3;++c)ids.push_back(3*m.node(i,j,k)+c);
    *local=static_cast<PetscInt>(ids.size());
    Mat part;
    PetscCall(MatCreateSeqAIJ(PETSC_COMM_SELF,*local,*local,std::min<PetscInt>(*local,81),nullptr,&part));
    PetscCall(MatCreateAIJ(comm,nowned,nowned,n,n,std::min<PetscInt>(nowned,81),nullptr,
                           std::min<PetscInt>(n-nowned,81),nullptr,a));
    // Freudenthal subdivision of each brick into six matching positive tets.
    constexpr int corner[6][4]={{0,1,3,7},{0,3,2,7},{0,2,6,7},{0,6,4,7},{0,4,5,7},{0,5,1,7}};
    for(PetscInt i=x0;i<x1;++i)for(PetscInt j=y0;j<y1;++j)for(PetscInt k=0;k<m.nz;++k) {
        const bool strip=(j==m.ny/3||j==2*m.ny/3);
        const SolidParameters params{1.e3*(strip?m.contrast:1.),.35,1.,.01,SolidLaw::linear,.01};
        for(const auto& tet:corner) {
            Tet4Topology::Nodal<Point> coords;
            PetscInt gid[12],lid[12];
            for(int b=0;b<4;++b) {
                const auto h=tet[b];
                const PetscInt u=i+(h&1),v=j+((h>>1)&1),w=k+(h>>2);
                coords[b]=m.point(u,v,w);
                for(int c=0;c<3;++c) {
                    const int row=Tet4Vector::dof(b,c);
                    gid[row]=3*m.node(u,v,w)+c;
                    lid[row]=u?std::lower_bound(ids.begin(),ids.end(),gid[row])-ids.begin():-1;
                    PetscCheck(!u||(lid[row]<*local&&ids[lid[row]]==gid[row]),comm,PETSC_ERR_PLIB,"Bad map");
                }
            }
            const auto cell=solid_element(tet4_geometry(coords),params,{},{},{},true);
            PetscCall(MatSetValues(*a,12,gid,12,gid,cell.tangent.data(),ADD_VALUES));
            PetscCall(MatSetValues(part,12,lid,12,lid,cell.tangent.data(),ADD_VALUES));
        }
    }
    for(auto mat:{*a,part}) {
        PetscCall(MatAssemblyBegin(mat,MAT_FINAL_ASSEMBLY));
        PetscCall(MatAssemblyEnd(mat,MAT_FINAL_ASSEMBLY));
        // Constant isotropic small-strain material, positive dt and mass.
        PetscCall(MatSetOption(mat,MAT_SPD,PETSC_TRUE));
    }
    ISLocalToGlobalMapping map;
    PetscCall(ISLocalToGlobalMappingCreate(comm,1,*local,ids.data(),PETSC_COPY_VALUES,&map));
    PetscCall(MatCreateIS(comm,1,nowned,nowned,n,n,map,map,p));
    PetscCall(ISLocalToGlobalMappingDestroy(&map));
    PetscCall(MatISSetLocalMat(*p,part));
    PetscCall(MatDestroy(&part));
    PetscCall(MatAssemblyBegin(*p,MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(*p,MAT_FINAL_ASSEMBLY));
    PetscCall(MatSetOption(*p,MAT_SPD,PETSC_TRUE));

    Mat diff;
    PetscReal norm;
    PetscCall(MatConvert(*p,MATAIJ,MAT_INITIAL_MATRIX,&diff));
    PetscCall(MatAXPY(diff,-1.,*a,DIFFERENT_NONZERO_PATTERN));
    PetscCall(MatNorm(diff,NORM_FROBENIUS,error));
    PetscCall(MatNorm(*a,NORM_FROBENIUS,&norm));
    *error/=norm;
    PetscCheck(*error<1.e-12,comm,PETSC_ERR_PLIB,"MATIS does not recover original AIJ");
    PetscCall(MatDestroy(&diff));

    // The restricted translations and rotations are near modes, never exact
    // null vectors of this clamped dynamic operator.
    Vec coordinates;
    PetscCall(MatCreateVecs(*a,&coordinates,nullptr));
    PetscCall(VecSetBlockSize(coordinates,3));
    PetscInt lo,hi;
    PetscCall(VecGetOwnershipRange(coordinates,&lo,&hi));
    PetscScalar *data;
    PetscCall(VecGetArray(coordinates,&data));
    for(PetscInt row=lo;row<hi;row+=3) {
        const auto q=row/3,ij=q/(m.nz+1);
        const auto pt=m.point(1+ij/(m.ny+1),ij%(m.ny+1),q%(m.nz+1));
        for(int c=0;c<3;++c)data[row-lo+c]=pt[c];
    }
    PetscCall(VecRestoreArray(coordinates,&data));
    MatNullSpace near;
    PetscCall(MatNullSpaceCreateRigidBody(coordinates,&near));
    PetscCall(MatSetNearNullSpace(*p,near));
    PetscCall(MatSetNearNullSpace(*a,near));
    PetscCall(MatNullSpaceDestroy(&near));
    PetscCall(VecDestroy(&coordinates));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode run()
{
    PetscFunctionBeginUser;
    MPI_Comm comm=PETSC_COMM_WORLD;
    PetscMPIInt ranks;
    PetscCallMPI(MPI_Comm_size(comm,&ranks));
    Mesh m;
    PetscInt count=3;
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-wall_nx",&m.nx,nullptr));
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-wall_ny",&m.ny,nullptr));
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-wall_nz",&m.nz,nullptr));
    PetscCall(PetscOptionsGetReal(nullptr,nullptr,"-wall_contrast",&m.contrast,nullptr));
    PetscCall(PetscOptionsGetReal(nullptr,nullptr,"-wall_thickness",&m.thickness,nullptr));
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-wall_loads",&count,nullptr));
    PetscCheck(m.nx>=2&&m.nx<=1024&&m.ny>=2&&m.ny<=1024&&m.nz>=1&&m.nz<=64&&
               m.contrast>=1.&&m.contrast<=1.e8&&m.thickness>0.&&m.thickness<=1.&&count>0&&count<=1000,
               comm,PETSC_ERR_ARG_OUTOFRANGE,"Invalid wall benchmark settings");
    Mat a,p;
    PetscInt local,min_local,max_local;
    PetscReal delta;
    PetscCall(assemble(m,&a,&p,&local,&delta));
    PetscCallMPI(MPI_Allreduce(&local,&min_local,1,MPIU_INT,MPI_MIN,comm));
    PetscCallMPI(MPI_Allreduce(&local,&max_local,1,MPIU_INT,MPI_MAX,comm));
    PetscCall(PetscPrintf(comm,"wall ranks=%d dofs=%" PetscInt_FMT " local_min=%" PetscInt_FMT
        " local_max=%" PetscInt_FMT " reconstruction=%.12g contrast=%.9g thickness=%.9g\n",
        ranks,m.unknowns(),min_local,max_local,delta,m.contrast,m.thickness));
    KSP ksp;
    PC pc;
    PetscCall(KSPCreate(comm,&ksp));
    PetscCall(KSPSetType(ksp,KSPFGMRES));
    PetscCall(KSPSetPCSide(ksp,PC_RIGHT));
    PetscCall(KSPSetNormType(ksp,KSP_NORM_UNPRECONDITIONED));
    PetscCall(KSPSetTolerances(ksp,1.e-9,1.e-50,PETSC_CURRENT,500));
    PetscCall(KSPGetPC(ksp,&pc));
    PetscCall(PCSetType(pc,PCBDDC));
    PetscCall(KSPSetFromOptions(ksp));
    PetscBool bddc;
    PetscCall(PetscObjectTypeCompare((PetscObject)pc,PCBDDC,&bddc));
    PetscCall(KSPSetOperators(ksp,a,bddc?p:a));
    Vec truth,b,x,r;
    PetscCall(MatCreateVecs(a,&truth,&b));
    PetscCall(VecDuplicate(b,&x));
    PetscCall(VecDuplicate(b,&r));
    PetscInt lo,hi;
    PetscCall(VecGetOwnershipRange(truth,&lo,&hi));
    PetscReal local_time[2]={},time[2],peak;
    PetscCallMPI(MPI_Barrier(comm));
    auto t=MPI_Wtime();
    PetscCall(KSPSetUp(ksp));
    PetscCall(KSPSetUpOnBlocks(ksp));
    local_time[0]=MPI_Wtime()-t;
    PetscCall(PCViewFromOptions(pc,nullptr,"-pc_view"));
    for(PetscInt round=0;round<count;++round) {
        PetscScalar *u;
        PetscCall(VecGetArray(truth,&u));
        for(PetscInt row=lo;row<hi;++row)
            u[row-lo]=std::sin(.13*row+.37*round)+.1*std::cos(.031*row-.27*round);
        PetscCall(VecRestoreArray(truth,&u));
        PetscCall(MatMult(a,truth,b));
        PetscCall(VecSet(x,0.));
        t=MPI_Wtime();
        PetscCall(KSPSolve(ksp,b,x));
        local_time[1]+=MPI_Wtime()-t;
        PetscReal residual,scale,error,norm;
        PetscInt its;
        KSPConvergedReason reason;
        PetscCall(KSPGetConvergedReason(ksp,&reason));
        PetscCall(KSPGetIterationNumber(ksp,&its));
        PetscCall(MatMult(a,x,r));
        PetscCall(VecAXPY(r,-1.,b));
        PetscCall(VecNorm(b,NORM_2,&scale));
        PetscCall(VecNorm(r,NORM_2,&residual));
        PetscCall(VecAXPY(x,-1.,truth));
        PetscCall(VecNorm(x,NORM_2,&error));
        PetscCall(VecNorm(truth,NORM_2,&norm));
        const bool pass=reason>0&&residual<=1.e-9*scale&&std::isfinite(error/norm);
        PetscCall(PetscPrintf(comm,"load index=%" PetscInt_FMT " its=%" PetscInt_FMT
            " reason=%d true_residual=%.12g solution_difference=%.12g accepted=%d\n",
            round,its,int(reason),residual/scale,error/norm,int(pass)));
        PetscCheck(pass,comm,PETSC_ERR_NOT_CONVERGED,"Original tangent residual check failed");
    }
    PetscCallMPI(MPI_Allreduce(local_time,time,2,MPIU_REAL,MPI_MAX,comm));
    PetscLogDouble rss;
    PetscCall(PetscMemoryGetMaximumUsage(&rss));
    PetscCallMPI(MPI_Allreduce(&rss,&peak,1,MPIU_REAL,MPI_MAX,comm));
    PetscCall(PetscPrintf(comm,"cost setup_s=%.9g solve_s=%.9g loads=%" PetscInt_FMT " peak_rank_mib=%.9g\n",
                         time[0],time[1],count,peak/1048576.));
    PetscCall(VecDestroy(&truth));
    PetscCall(VecDestroy(&x));
    PetscCall(VecDestroy(&r));
    PetscCall(VecDestroy(&b));
    PetscCall(KSPDestroy(&ksp));
    PetscCall(MatDestroy(&p));
    PetscCall(MatDestroy(&a));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace
int main(int argc,char **argv)
{
    PetscCall(PetscInitialize(&argc,&argv,nullptr,nullptr));
    PetscCall(PetscMemorySetGetMaximumUsage());
    PetscCall(run());
    PetscCall(PetscFinalize());
    return 0;
}
