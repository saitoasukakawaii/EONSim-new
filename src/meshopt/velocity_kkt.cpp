#include "eonsim/meshopt_kkt.hpp"
#include "eonsim/linear_system.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace eonsim::meshopt {
namespace {
constexpr PetscInt max_dofs=350000, max_entries=5000000;
using eonsim::collective::check;
using eonsim::collective::local_stage;
void require(bool ok,const char* what){if(!ok)throw std::invalid_argument(what);}
void sizes(PetscInt n,PetscInt m){
    require(n>0&&m>0&&n<=max_dofs&&m<=max_dofs-n,"Invalid KKT dimensions");
}
void read_coo(std::istream& in,KktCoo& a,PetscInt count){
    require(count>=0&&count<=max_entries,"Invalid KKT entry count");
    a.row.resize(count);a.column.resize(count);a.value.resize(count);
    for(PetscInt k=0;k<count;++k)
        require(static_cast<bool>(in>>a.row[k]>>a.column[k]>>a.value[k]),"Truncated KKT entries");
}
void check_coo(const KktCoo& a,PetscInt nr,PetscInt nc){
    require(a.value.size()<=static_cast<std::size_t>(max_entries)&&a.row.size()==a.value.size()&&
            a.column.size()==a.value.size(),"Invalid KKT sparse array sizes");
    std::pair<PetscInt,PetscInt> previous{-1,-1};
    for(std::size_t k=0;k<a.value.size();++k){
        const auto r=a.row[k],c=a.column[k];const std::pair<PetscInt,PetscInt> key{r,c};
        require(r>=0&&r<nr&&c>=0&&c<nc&&key>previous&&std::isfinite(a.value[k])&&
                a.value[k]!=0.,"Invalid or noncanonical KKT entry");
        previous=key;
    }
}
std::vector<double> validate(const VelocityKktProblem& p){
    const auto n=p.velocity_dofs,m=p.constraints;
    sizes(n,m);check_coo(p.mass,n,n);check_coo(p.constraint,m,n);
    require(p.rhs.size()==static_cast<std::size_t>(m),"Invalid KKT RHS size");
    for(double v:p.rhs)require(std::isfinite(v),"Nonfinite KKT RHS");
    std::vector<double> diag(n,0.);
    std::vector<std::size_t> start(static_cast<std::size_t>(n)+1,0);
    for(auto r:p.mass.row)++start[static_cast<std::size_t>(r)+1];
    for(PetscInt i=0;i<n;++i)start[i+1]+=start[i];
    for(std::size_t k=0;k<p.mass.value.size();++k){
        const auto r=p.mass.row[k],c=p.mass.column[k];const double v=p.mass.value[k];
        if(r==c){diag[r]=v;continue;}
        const auto b=p.mass.column.begin()+start[c],e=p.mass.column.begin()+start[c+1];
        const auto it=std::lower_bound(b,e,r);
        require(it!=e&&*it==r,"KKT mass must be symmetric");
        require(p.mass.value[static_cast<std::size_t>(it-p.mass.column.begin())]==v,
                "KKT mass entries must be exactly symmetric");
    }
    for(double v:diag)require(v>0.&&std::isfinite(v),"KKT mass diagonal must be positive");
    return diag;
}
void broadcast(MPI_Comm comm,VelocityKktProblem& p,int rank){
    PetscInt h[4]{};
    local_stage(comm,"KKT input validation",[&]{
        if(rank==0){
            validate(p);h[0]=p.velocity_dofs;h[1]=p.constraints;
            h[2]=static_cast<PetscInt>(p.mass.value.size());
            h[3]=static_cast<PetscInt>(p.constraint.value.size());
        }
    });
    check(comm,MPI_Bcast(h,4,MPIU_INT,0,comm));
    local_stage(comm,"KKT input allocation",[&]{
        if(rank==0)return;
        p.velocity_dofs=h[0];p.constraints=h[1];p.rhs.resize(h[1]);
        p.mass.row.resize(h[2]);p.mass.column.resize(h[2]);p.mass.value.resize(h[2]);
        p.constraint.row.resize(h[3]);p.constraint.column.resize(h[3]);p.constraint.value.resize(h[3]);
    });
    for(auto* a:{&p.mass,&p.constraint}){
        const int count=static_cast<int>(a->value.size());
        check(comm,MPI_Bcast(a->row.data(),count,MPIU_INT,0,comm));
        check(comm,MPI_Bcast(a->column.data(),count,MPIU_INT,0,comm));
        check(comm,MPI_Bcast(a->value.data(),count,MPI_DOUBLE,0,comm));
    }
    check(comm,MPI_Bcast(p.rhs.data(),static_cast<int>(p.rhs.size()),MPI_DOUBLE,0,comm));
}
template<class Work>void entries(const VelocityKktProblem& p,Work&& f){
    for(std::size_t k=0;k<p.mass.value.size();++k)
        f(p.mass.row[k],p.mass.column[k],p.mass.value[k]);
    for(std::size_t k=0;k<p.constraint.value.size();++k){
        const auto i=p.constraint.row[k]+p.velocity_dofs,j=p.constraint.column[k];
        const auto v=p.constraint.value[k];f(i,j,v);f(j,i,v);
    }
}
void audit(const VelocityKktProblem& p,const std::vector<double>& z,VelocityKktResult& result){
    const auto n=p.velocity_dofs,N=n+p.constraints;
    std::vector<double> residual(N,0.),scale(N,0.);
    entries(p,[&](PetscInt i,PetscInt j,double v){
        const double q=v*z[j];residual[i]+=q;scale[i]+=std::abs(q);
    });
    for(PetscInt j=0;j<p.constraints;++j){
        residual[n+j]-=p.rhs[j];scale[n+j]+=std::abs(p.rhs[j]);
    }
    const double ms=*std::max_element(scale.begin(),scale.begin()+n);
    const double cs=*std::max_element(scale.begin()+n,scale.end());
    for(PetscInt i=0;i<N;++i){
        const double err=std::abs(residual[i]);
        if(!std::isfinite(err)||!std::isfinite(scale[i])||
           err>(i<n?5e-9:5e-10)*scale[i]+1e-13*(i<n?ms:cs))
            throw std::runtime_error("KKT original-system feasibility or stationarity audit failed");
        if(i<n)result.stationarity_max=std::max(result.stationarity_max,err);
        else result.feasibility_max=std::max(result.feasibility_max,err);
    }
}
}
VelocityKktProblem read_velocity_kkt(std::istream& in){
    VelocityKktProblem p;std::string magic;int version=0;PetscInt na=0,nc=0;
    require(static_cast<bool>(in>>magic>>version>>p.velocity_dofs>>p.constraints>>na>>nc)&&
            magic=="EONKKT"&&version==1,"Invalid KKT deck header");
    sizes(p.velocity_dofs,p.constraints);read_coo(in,p.mass,na);read_coo(in,p.constraint,nc);
    p.rhs.resize(p.constraints);
    for(double& v:p.rhs)require(static_cast<bool>(in>>v),"Truncated KKT RHS");
    std::string extra;require(!(in>>extra)&&in.eof(),"Unexpected trailing KKT input");
    validate(p);return p;
}
VelocityKktResult solve_velocity_kkt(MPI_Comm comm,VelocityKktProblem p,bool scaled){
    int rank=0;check(comm,MPI_Comm_rank(comm,&rank));
    // The root decides the scaling mode for all ranks.
    int mode=scaled?1:0;check(comm,MPI_Bcast(&mode,1,MPI_INT,0,comm));
    scaled=mode!=0;
    broadcast(comm,p,rank);
    const auto n=p.velocity_dofs,m=p.constraints,N=n+m;
    std::vector<double> s;
    local_stage(comm,"KKT diagonal Schur scaling",[&]{
        const auto diag=validate(p);
        s.assign(N,1.);
        std::vector<double> norm(m,0.);
        for(std::size_t k=0;k<p.constraint.value.size();++k){
            const auto i=p.constraint.row[k],j=p.constraint.column[k];
            norm[i]=std::hypot(norm[i],p.constraint.value[k]/std::sqrt(diag[j]));
        }
        for(PetscInt i=0;i<m;++i){
            require(std::isfinite(norm[i]),"Nonfinite KKT Schur diagonal");
            require(norm[i]>0.||p.rhs[i]==0.,"Infeasible zero KKT constraint row");
            if(scaled&&norm[i]>0.)s[n+i]=1./norm[i];
        }
        if(scaled)for(PetscInt j=0;j<n;++j)s[j]=1./std::sqrt(diag[j]);
        for(double v:s)require(v>0.&&std::isfinite(v),"Nonfinite KKT scaling");
    });
    PetscOwner<Vec,VecDestroy> b,x,all;
    PetscOwner<Mat,MatDestroy> K;
    PetscOwner<KSP,KSPDestroy> ksp;
    PetscOwner<VecScatter,VecScatterDestroy> scatter;
    EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,N,b.put()));
    EONSIM_PETSC(VecDuplicate(b.get(),x.put()));
    PetscInt lo=0,hi=0;EONSIM_PETSC(VecGetOwnershipRange(b.get(),&lo,&hi));
    std::vector<PetscInt> dn,on;
    local_stage(comm,"KKT owned sparsity",[&]{
        dn.assign(hi-lo,0);on.assign(hi-lo,0);
        entries(p,[&](PetscInt i,PetscInt j,double v){
            require(std::isfinite((s[i]*v)*s[j]),"Nonfinite scaled KKT entry");
            if(i>=lo&&i<hi){if(j>=lo&&j<hi)++dn[i-lo];else ++on[i-lo];}
        });
        for(PetscInt j=0;j<m;++j)require(std::isfinite(s[n+j]*p.rhs[j]),"Nonfinite scaled RHS");
    });
    EONSIM_PETSC(MatCreateAIJ(comm,hi-lo,hi-lo,N,N,0,dn.data(),0,on.data(),K.put()));
    EONSIM_PETSC(MatSetOption(K.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    local_stage(comm,"KKT owned assembly",[&]{
        entries(p,[&](PetscInt i,PetscInt j,double v){
            if(i>=lo&&i<hi)EONSIM_PETSC(MatSetValue(K.get(),i,j,(s[i]*v)*s[j],INSERT_VALUES));
        });
        for(PetscInt i=lo;i<hi;++i)
            EONSIM_PETSC(VecSetValue(b.get(),i,i<n?0.:s[i]*p.rhs[i-n],INSERT_VALUES));
    });
    EONSIM_PETSC(MatAssemblyBegin(K.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(K.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatSetOption(K.get(),MAT_SYMMETRIC,PETSC_TRUE));
    EONSIM_PETSC(VecAssemblyBegin(b.get()));EONSIM_PETSC(VecAssemblyEnd(b.get()));
    EONSIM_PETSC(VecSet(x.get(),0.));
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),K.get(),K.get()));
    EONSIM_PETSC(KSPSetType(ksp.get(),KSPMINRES));
    PC pc=nullptr;EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));EONSIM_PETSC(PCSetType(pc,PCNONE));
    EONSIM_PETSC(KSPSetTolerances(ksp.get(),1e-13,1e-50,PETSC_DEFAULT,
        std::min<PetscInt>(50000,std::max<PetscInt>(200,10*N))));
    EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
    KSPConvergedReason reason;EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
    if(reason<=0)throw std::runtime_error("Native KKT MINRES did not converge");
    VelocityKktResult result;EONSIM_PETSC(KSPGetIterationNumber(ksp.get(),&result.iterations));
    EONSIM_PETSC(VecScatterCreateToAll(x.get(),scatter.put(),all.put()));
    EONSIM_PETSC(VecScatterBegin(scatter.get(),x.get(),all.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecScatterEnd(scatter.get(),x.get(),all.get(),INSERT_VALUES,SCATTER_FORWARD));
    local_stage(comm,"KKT original residual audit",[&]{
        std::vector<double> z(N);
        const PetscScalar* ptr=nullptr;EONSIM_PETSC(VecGetArrayRead(all.get(),&ptr));
        for(PetscInt i=0;i<N;++i)z[i]=s[i]*ptr[i];
        EONSIM_PETSC(VecRestoreArrayRead(all.get(),&ptr));
        for(double v:z)require(std::isfinite(v),"Nonfinite native KKT solution");
        audit(p,z,result);
        result.correction.assign(z.begin(),z.begin()+n);
        result.multipliers.assign(z.begin()+n,z.end());
    });
    return result;
}
} // namespace eonsim::meshopt
