// Distributed least-squares replay of one frozen MG parent level.
// Arguments: capture directory, parent level, new output file, iteration limit.
#include <petscksp.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include "eonsim/linear_system.hpp"

namespace {
using namespace eonsim;
using Vector=PetscOwner<Vec,VecDestroy>;
using Matrix=PetscOwner<Mat,MatDestroy>;
using Viewer=PetscOwner<PetscViewer,PetscViewerDestroy>;

struct Layout {
    PetscInt count=0,begin=0;
    std::vector<double> mask;
};
PetscErrorCode read_layout(const std::string& stem,Layout& layout) {
    PetscFunctionBeginUser;
    MPI_Comm comm=PETSC_COMM_WORLD;
    int rank=0; PetscCallMPI(MPI_Comm_rank(comm,&rank));
    std::ifstream in(stem+"-rank"+std::to_string(rank)+".tsv");
    std::string line;
    bool valid=bool(std::getline(in,line))&&line.find("row\towner\tactive\t")==0;
    PetscInt first=0;
    while(std::getline(in,line)) {
        std::istringstream row(line);
        PetscInt index=-1; int owner=-1,free=-1;
        row>>index>>owner>>free;
        if(layout.mask.empty()) first=index;
        valid=valid&&bool(row)&&owner==rank&&(free==0||free==1)&&index==first+layout.count;
        layout.mask.push_back(free);
        ++layout.count;
    }
    PetscCallMPI(MPI_Exscan(&layout.count,&layout.begin,1,MPIU_INT,MPI_SUM,comm));
    if(!rank) layout.begin=0;
    int ok=valid&&(!layout.count||layout.begin==first),all=0;
    PetscCallMPI(MPI_Allreduce(&ok,&all,1,MPI_INT,MPI_MIN,comm));
    PetscCheck(all,comm,PETSC_ERR_FILE_UNEXPECTED,"Incorrect captured ownership or free-row mask");
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode viewer(const std::string& name,PetscFileMode mode,Viewer& file) {
    PetscFunctionBeginUser;
    PetscCall(PetscViewerCreate(PETSC_COMM_WORLD,file.put()));
    PetscCall(PetscViewerSetType(file.get(),PETSCVIEWERBINARY));
    PetscCall(PetscViewerBinarySetUseMPIIO(file.get(),PETSC_TRUE));
    PetscCall(PetscViewerFileSetMode(file.get(),mode));
    PetscCall(PetscViewerFileSetName(file.get(),name.c_str()));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode load_matrix(PetscViewer file,PetscInt m,PetscInt n,Matrix& matrix) {
    PetscFunctionBeginUser;
    PetscCall(MatCreate(PETSC_COMM_WORLD,matrix.put()));
    PetscCall(MatSetType(matrix.get(),MATAIJ));
    PetscCall(MatSetSizes(matrix.get(),m,n,PETSC_DETERMINE,PETSC_DETERMINE));
    PetscCall(MatLoad(matrix.get(),file));
    PetscFunctionReturn(PETSC_SUCCESS);
}
struct Product {
    Mat a,p;
    Vec mask,scratch,second;
};
PetscErrorCode forward(Mat op,Vec y,Vec q) {
    Product* c=nullptr; PetscFunctionBeginUser;
    PetscCall(MatShellGetContext(op,&c));
    PetscCall(MatMult(c->p,y,c->scratch));
    PetscCall(MatMult(c->a,c->scratch,q));
    PetscCall(VecPointwiseMult(q,q,c->mask));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode transpose(Mat op,Vec q,Vec y) {
    Product* c=nullptr; PetscFunctionBeginUser;
    PetscCall(MatShellGetContext(op,&c));
    PetscCall(VecPointwiseMult(c->second,q,c->mask));
    PetscCall(MatMultTranspose(c->a,c->second,c->scratch));
    PetscCall(MatMultTranspose(c->p,c->scratch,y));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode solve(const std::string& directory,int parent,const std::string& output,int limit) {
    PetscFunctionBeginUser;
    MPI_Comm comm=PETSC_COMM_WORLD;
    const auto stem=directory+"/rcr_bulk_mg-app1-level";
    Layout fine,coarse;
    PetscCall(read_layout(stem+std::to_string(parent),fine));
    PetscCall(read_layout(stem+std::to_string(parent+1),coarse));
    Matrix a,p,t;
    Viewer init,pre;
    PetscCall(viewer(stem+std::to_string(parent)+"-initial.bin",FILE_MODE_READ,init));
    PetscCall(load_matrix(init.get(),fine.count,fine.count,a));
    PetscCall(load_matrix(init.get(),fine.count,coarse.count,p));
    Vector r,mask,tmp,other,y,z,q,grad;
    PetscCall(MatCreateVecs(p.get(),y.put(),r.put()));
    PetscCall(VecDuplicate(r.get(),mask.put()));
    PetscCall(VecDuplicate(r.get(),tmp.put()));
    PetscCall(VecDuplicate(r.get(),other.put()));
    PetscCall(VecDuplicate(r.get(),q.put()));
    PetscCall(VecDuplicate(y.get(),z.put()));
    PetscCall(VecDuplicate(y.get(),grad.put()));
    PetscScalar* local=nullptr;
    PetscCall(VecGetArray(mask.get(),&local));
    std::copy(fine.mask.begin(),fine.mask.end(),local);
    PetscCall(VecRestoreArray(mask.get(),&local));
    PetscCall(viewer(stem+std::to_string(parent)+"-presmoothed.bin",FILE_MODE_READ,pre));
    PetscCall(VecLoad(tmp.get(),pre.get())); // Presmoothed iterate.
    PetscCall(VecLoad(r.get(),pre.get()));
    PetscCall(VecPointwiseMult(r.get(),r.get(),mask.get()));
    Product product{a.get(),p.get(),mask.get(),tmp.get(),other.get()};
    PetscInt m=0,n=0;
    PetscCall(MatGetSize(p.get(),&m,&n));
    PetscCall(MatCreateShell(comm,fine.count,coarse.count,m,n,&product,t.put()));
    PetscCall(MatShellSetOperation(t.get(),MATOP_MULT,(void(*)(void))forward));
    PetscCall(MatShellSetOperation(t.get(),MATOP_MULT_TRANSPOSE,(void(*)(void))transpose));
    // Every normalized test vector yields a lower bound on ||T||_2.
    // The defect using this bound is conservative, including after early power termination.
    PetscScalar* vals=nullptr;
    PetscCall(VecGetArray(z.get(),&vals));
    for(PetscInt i=0;i<coarse.count;++i) vals[i]=std::sin(0.754877666*(1.+coarse.begin+i));
    PetscCall(VecRestoreArray(z.get(),&vals));
    PetscReal lower=0.;
    for(int k=0;k<16;++k) {
        PetscReal length=0.,image=0.;
        PetscCall(VecNormalize(z.get(),&length));
        if(!length) break;
        PetscCall(MatMult(t.get(),z.get(),q.get()));
        PetscCall(VecNorm(q.get(),NORM_2,&image));
        lower=std::max(lower,image);
        PetscCall(MatMultTranspose(t.get(),q.get(),z.get()));
    }
    PetscReal rhs=0.;
    PetscCall(VecNorm(r.get(),NORM_2,&rhs));
    PetscCheck(rhs>0.&&lower>0.&&std::isfinite(rhs)&&std::isfinite(lower),comm,PETSC_ERR_FP,
               "Degenerate or nonfinite least-squares scale");
    PetscCall(VecCopy(r.get(),q.get()));
    PetscCall(VecScale(q.get(),1./rhs));
    PetscOwner<KSP,KSPDestroy> solver;
    PetscCall(KSPCreate(comm,solver.put()));
    PetscCall(KSPSetType(solver.get(),KSPLSQR));
    PetscCall(KSPSetOperators(solver.get(),t.get(),t.get()));
    PC pc=nullptr; PetscCall(KSPGetPC(solver.get(),&pc)); PetscCall(PCSetType(pc,PCNONE));
    PetscCall(KSPSetTolerances(solver.get(),1e-12,1e-15,1e12,limit));
    PetscCall(VecSet(y.get(),0.));
    PetscCall(KSPSolve(solver.get(),q.get(),y.get()));
    PetscCall(VecScale(y.get(),rhs));
    PetscCall(MatMult(t.get(),y.get(),q.get()));
    PetscCall(VecAYPX(q.get(),-1.,r.get()));
    PetscCall(MatMultTranspose(t.get(),q.get(),grad.get()));
    PetscReal residual=0.,stationarity=0.;
    PetscCall(VecNorm(q.get(),NORM_2,&residual));
    PetscCall(VecNorm(grad.get(),NORM_2,&stationarity));
    PetscReal defect=residual>0.?stationarity/(lower*residual):stationarity;
    KSPConvergedReason reason; PetscInt its;
    PetscCall(KSPGetConvergedReason(solver.get(),&reason));
    PetscCall(KSPGetIterationNumber(solver.get(),&its));
    const bool qualified=reason>0&&std::isfinite(residual)&&std::isfinite(defect)&&defect<=1e-8;
    PetscCall(PetscPrintf(comm,"space_lsqr level=%d iterations=%" PetscInt_FMT
        " reason=%d rhs=%.17g q=%.17g gradient=%.17g operator_lower=%.17g defect=%.17g qualified=%d\n",
        parent,its,int(reason),double(rhs),double(residual),double(stationarity),double(lower),double(defect),int(qualified)));
    Viewer file;
    PetscCall(viewer(output,FILE_MODE_WRITE,file));
    PetscCall(VecView(y.get(),file.get()));
    PetscCall(VecView(q.get(),file.get()));
    PetscCall(PetscViewerDestroy(file.put()));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace

int main(int argc,char** argv) {
    if(argc!=5) return 2;
    PetscCall(PetscInitialize(&argc,&argv,nullptr,nullptr));
    const auto status=solve(argv[1],std::stoi(argv[2]),argv[3],std::stoi(argv[4]));
    PetscCall(PetscFinalize());
    return status;
}
