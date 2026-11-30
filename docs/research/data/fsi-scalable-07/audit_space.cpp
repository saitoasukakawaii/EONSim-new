// Independent audit of a saved finest-level LSQR vector using an assembled sparse M*A*P.
#include <petscksp.h>
#include <array>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include "eonsim/linear_system.hpp"

namespace {
using Matrix=eonsim::PetscOwner<Mat,MatDestroy>;
using Vector=eonsim::PetscOwner<Vec,VecDestroy>;
using Viewer=eonsim::PetscOwner<PetscViewer,PetscViewerDestroy>;
struct Rows {
    std::vector<int> field,active;
};

PetscErrorCode load_rows(const std::string& stem, Rows& rows) {
    PetscFunctionBeginUser;
    int rank=0;
    PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&rank));
    std::ifstream input(stem+"-rank"+std::to_string(rank)+".tsv");
    std::string line;
    bool valid=bool(std::getline(input,line)) && line=="row\towner\tactive\tdomain\tquantity\tkind\tentity\tcomponent\tmode\tspace\tfield";
    PetscInt first=-1;
    while(std::getline(input,line)) {
        std::istringstream in(line);
        std::array<long long,11> row{};
        for(auto& v:row) in>>v;
        valid=valid && bool(in) && row[1]==rank && (row[2]==0||row[2]==1) && row[10]>=0 && row[10]<7;
        if(first<0) first=row[0];
        valid=valid && row[0]==first+static_cast<PetscInt>(rows.field.size());
        rows.active.push_back(row[2]); rows.field.push_back(row[10]);
    }
    PetscInt count=rows.field.size(),begin=0;
    PetscCallMPI(MPI_Exscan(&count,&begin,1,MPIU_INT,MPI_SUM,PETSC_COMM_WORLD));
    if(!rank) begin=0;
    int local=valid && (count==0||first==begin),all=0;
    PetscCallMPI(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,PETSC_COMM_WORLD));
    PetscCheck(all,PETSC_COMM_WORLD,PETSC_ERR_FILE_UNEXPECTED,"Invalid frozen row semantics");
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode open_stream(const std::string& path,Viewer& viewer) {
    PetscFunctionBeginUser;
    PetscCall(PetscViewerCreate(PETSC_COMM_WORLD,viewer.put()));
    PetscCall(PetscViewerSetType(viewer.get(),PETSCVIEWERBINARY));
    PetscCall(PetscViewerBinarySetUseMPIIO(viewer.get(),PETSC_TRUE));
    PetscCall(PetscViewerFileSetMode(viewer.get(),FILE_MODE_READ));
    PetscCall(PetscViewerFileSetName(viewer.get(),path.c_str()));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode matrix(PetscViewer viewer,PetscInt local_rows,PetscInt local_cols,Matrix& a) {
    PetscFunctionBeginUser;
    PetscCall(MatCreate(PETSC_COMM_WORLD,a.put()));
    PetscCall(MatSetType(a.get(),MATAIJ));
    PetscCall(MatSetSizes(a.get(),local_rows,local_cols,PETSC_DETERMINE,PETSC_DETERMINE));
    PetscCall(MatLoad(a.get(),viewer));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode fields(const char* name,Vec r,Vec left,const Rows& rows) {
    PetscFunctionBeginUser;
    const PetscScalar *v=nullptr,*d=nullptr;
    PetscCall(VecGetArrayRead(r,&v)); PetscCall(VecGetArrayRead(left,&d));
    std::array<long double,14> local{},global{};
    for(std::size_t i=0;i<rows.field.size();++i) {
        if(!rows.active[i]) continue;
        const auto f=rows.field[i];
        const long double x=v[i],physical=x/d[i];
        local[f]+=x*x; local[7+f]+=physical*physical;
    }
    PetscCall(VecRestoreArrayRead(r,&v)); PetscCall(VecRestoreArrayRead(left,&d));
    PetscCallMPI(MPI_Allreduce(local.data(),global.data(),14,MPI_LONG_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
    for(int f=0;f<7;++f) {
        PetscCall(PetscPrintf(PETSC_COMM_WORLD,"space_field stage=%s field=%d scaled=%.17g physical=%.17g\n",
            name,f,double(std::sqrt(global[f])),double(std::sqrt(global[7+f]))));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode audit(const std::string& folder,const std::string& solution) {
    PetscFunctionBeginUser;
    const std::string stem=folder+"/rcr_bulk_mg-app1-level";
    Rows fine,coarse;
    PetscCall(load_rows(stem+"0",fine)); PetscCall(load_rows(stem+"1",coarse));
    Viewer initial,pre,corrected,observed;
    PetscCall(open_stream(stem+"0-initial.bin",initial));
    Matrix a,p,t;
    PetscCall(matrix(initial.get(),fine.field.size(),fine.field.size(),a));
    PetscCall(matrix(initial.get(),fine.field.size(),coarse.field.size(),p));
    Vector y,raw,weights,left,right,mask,xpre,rpre,xgal,rgal,q,saved,gradient,test,tmp;
    PetscCall(MatCreateVecs(p.get(),y.put(),raw.put()));
    for(auto v:{&weights,&left,&right,&mask,&xpre,&rpre,&xgal,&rgal,&q,&saved,&tmp})
        PetscCall(VecDuplicate(raw.get(),v->put()));
    for(auto v:{&gradient,&test}) PetscCall(VecDuplicate(y.get(),v->put()));
    for(auto v:{&raw,&weights,&left,&right}) PetscCall(VecLoad(v->get(),initial.get()));
    PetscScalar* m=nullptr; PetscCall(VecGetArray(mask.get(),&m));
    for(std::size_t i=0;i<fine.active.size();++i) m[i]=fine.active[i];
    PetscCall(VecRestoreArray(mask.get(),&m));
    PetscReal min_left=0.; PetscCall(VecMin(left.get(),nullptr,&min_left));
    PetscCheck(min_left>0.,PETSC_COMM_WORLD,PETSC_ERR_FP,"Nonpositive fine left scaling");
    PetscCall(open_stream(stem+"0-presmoothed.bin",pre));
    PetscCall(VecLoad(xpre.get(),pre.get())); PetscCall(VecLoad(rpre.get(),pre.get()));
    PetscCall(open_stream(stem+"0-corrected.bin",corrected));
    PetscCall(VecLoad(xgal.get(),corrected.get())); PetscCall(VecLoad(rgal.get(),corrected.get()));
    PetscCall(open_stream(solution,observed));
    PetscCall(VecLoad(y.get(),observed.get())); PetscCall(VecLoad(saved.get(),observed.get()));
    PetscCall(MatMatMult(a.get(),p.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,t.put()));
    PetscCall(MatDiagonalScale(t.get(),mask.get(),nullptr));
    // Use the actual equation at each saved iterate. The original recursive gradient
    // uses P^T (A^T M q); here the assembled sparse product supplies its own transpose.
    auto residual=[&](Vec x,Vec dest)->PetscErrorCode {
        PetscFunctionBeginUser;
        PetscCall(MatMult(a.get(),x,dest)); PetscCall(VecAYPX(dest,-1.,raw.get()));
        PetscCall(VecPointwiseMult(dest,dest,mask.get())); PetscFunctionReturn(PETSC_SUCCESS);
    };
    auto discrepancy=[&](Vec first,Vec second,PetscReal* error)->PetscErrorCode {
        PetscFunctionBeginUser;
        PetscCall(VecWAXPY(tmp.get(),-1.,second,first));
        PetscCall(VecNorm(tmp.get(),NORM_2,error)); PetscFunctionReturn(PETSC_SUCCESS);
    };
    PetscReal pre_error,gal_error,q_error,qn,gn,rn,galn;
    PetscCall(residual(xpre.get(),q.get()));
    PetscCall(VecPointwiseMult(rpre.get(),rpre.get(),mask.get()));
    PetscCall(discrepancy(q.get(),rpre.get(),&pre_error));
    PetscCall(VecCopy(q.get(),rpre.get()));
    PetscCall(fields("presmoothed",rpre.get(),left.get(),fine));
    PetscCall(residual(xgal.get(),q.get()));
    PetscCall(VecPointwiseMult(rgal.get(),rgal.get(),mask.get()));
    PetscCall(discrepancy(q.get(),rgal.get(),&gal_error));
    PetscCall(VecNorm(q.get(),NORM_2,&galn)); PetscCall(fields("galerkin",q.get(),left.get(),fine));
    PetscCall(MatMult(t.get(),y.get(),q.get())); PetscCall(VecAYPX(q.get(),-1.,rpre.get()));
    PetscCall(discrepancy(q.get(),saved.get(),&q_error));
    PetscCall(MatMultTranspose(t.get(),q.get(),gradient.get()));
    PetscCall(VecNorm(q.get(),NORM_2,&qn)); PetscCall(VecNorm(gradient.get(),NORM_2,&gn));
    PetscCall(VecNorm(rpre.get(),NORM_2,&rn)); PetscCall(fields("lsqr",q.get(),left.get(),fine));
    // Deterministic adjoint identity, independent of the particular Krylov iterate.
    auto fill=[](Vec v,double phase)->PetscErrorCode {
        PetscFunctionBeginUser;
        PetscInt b,e; PetscScalar* data=nullptr;
        PetscCall(VecGetOwnershipRange(v,&b,&e)); PetscCall(VecGetArray(v,&data));
        for(PetscInt i=b;i<e;++i) data[i-b]=std::sin(phase*(1.+i));
        PetscCall(VecRestoreArray(v,&data)); PetscFunctionReturn(PETSC_SUCCESS);
    };
    PetscCall(fill(test.get(),.754877666));
    PetscReal lower=0.;
    for(int i=0;i<16;++i) {
        PetscReal norm=0.,image=0.;
        PetscCall(VecNormalize(test.get(),&norm));
        if(!norm) break;
        PetscCall(MatMult(t.get(),test.get(),q.get())); PetscCall(VecNorm(q.get(),NORM_2,&image));
        lower=PetscMax(lower,image);
        PetscCall(MatMultTranspose(t.get(),q.get(),test.get()));
    }
    PetscCall(fill(test.get(),.713)); PetscCall(fill(saved.get(),.327));
    PetscCall(MatMult(t.get(),test.get(),q.get()));
    PetscCall(MatMultTranspose(t.get(),saved.get(),gradient.get()));
    PetscScalar lhs,rhs; PetscReal n1,n2;
    PetscCall(VecDot(q.get(),saved.get(),&lhs)); PetscCall(VecDot(test.get(),gradient.get(),&rhs));
    PetscCall(VecNorm(q.get(),NORM_2,&n1)); PetscCall(VecNorm(saved.get(),NORM_2,&n2));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"space_audit rhs=%.17g galerkin=%.17g q=%.17g gradient=%.17g operator_lower=%.17g"
        " pre_error=%.17g gal_error=%.17g q_error=%.17g dot_left=%.17g dot_right=%.17g dot_scale=%.17g\n",
        double(rn),double(galn),double(qn),double(gn),double(lower),double(pre_error),double(gal_error),double(q_error),
        double(lhs),double(rhs),double(n1*n2)));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace

int main(int argc,char** argv) {
    if(argc!=3) return 2;
    PetscCall(PetscInitialize(&argc,&argv,nullptr,nullptr));
    const auto status=audit(argv[1],argv[2]);
    PetscCall(PetscFinalize());
    return status;
}
