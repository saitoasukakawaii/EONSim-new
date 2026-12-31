#include "gpu_solver.hpp"
#include "gpu_aij.hpp"
#include "gpu_schur.hpp"
#include <cublas_v2.h>
#include <petsc/private/kspimpl.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <optional>

#if PETSC_VERSION_LT(3,23,0)
#error "EONSIM_ENABLE_CUDA requires PETSc 3.23+ KSP extension headers"
#endif

namespace eonsim::gpu {
namespace {
void blas(cublasStatus_t status,const char* op) {
    if(status!=CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error(std::string(op)+" failed, cuBLAS status "+std::to_string(int(status)));
}

using Vector=PetscOwner<Vec,VecDestroy>;

// Device data belong to one KSP. PETSc remains responsible for the matrix,
// physical acceptance, monitors, tolerances, initial guess and PC lifecycle.
class Krylov {
    const Team team;
    Stream stream;
    std::unique_ptr<DeviceOperator> matrix;
    Handle<cublasHandle_t,cublasDestroy> handle;
    Buffer<double> x,b,r,work,weight,v,z,coeff;
    Vector pc_input,pc_output,answer;
    enum class Preconditioner { none, diagonal, host, schur };
    std::unique_ptr<Schur> schur;
    double schur_error=-1.;
    Preconditioner pc=Preconditioner::none;
    const int m; // zero for CG
    int n=0,ld=0,cols=0;
    std::vector<double> h,g,c,s,y,dots;
    PetscInt applications=0;
    bool active=false;
    std::size_t pc_bytes=0;
    double pc_seconds=0;
    double* basis(int i) const { return v.data()+std::size_t(i)*ld; }
    double* image(int i) const { return z.data()+std::size_t(i)*ld; }

    void read(Vec from,double* dst) {
        const double* a=nullptr;
        EONSIM_PETSC(VecGetArrayRead(from,&a));
        try {
            stream.upload(dst,a,n);
            stream.wait();
        } catch(...) {
            (void)VecRestoreArrayRead(from,&a);
            throw;
        }
        EONSIM_PETSC(VecRestoreArrayRead(from,&a));
    }
    void write(const double* src,Vec to) {
        double* a=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(to,&a));
        try {
            stream.download(a,src,n);
            stream.wait();
        } catch(...) {
            (void)VecRestoreArrayWrite(to,&a);
            throw;
        }
        EONSIM_PETSC(VecRestoreArrayWrite(to,&a));
    }
    bool pc_ok(KSP ksp,PetscErrorCode error) {
        // A shell can return an API error on just one rank. Agree before
        // projecting the nullspace or entering any further collective.
        PCFailedReason reason=PC_NOERROR;
        if(!error) error=PCGetFailedReason(ksp->pc,&reason);
        int status[]={static_cast<int>(error),reason!=PC_NOERROR};
        if(team.size>1) collective::check(team.comm,MPI_Allreduce(MPI_IN_PLACE,status,2,MPI_INT,MPI_MAX,team.comm));
        check_petsc(static_cast<PetscErrorCode>(status[0]),"CUDA host PC application");
        if(status[1]) ksp->reason=KSP_DIVERGED_PC_FAILED;
        return !status[1];
    }
    // Explicit diagnostic only. Compare an independent dense RHS on the
    // actual constrained Newton system before proceeding to the first step.
    void check_schur(KSP ksp) {
        team.local("CUDA Schur probe input",[&] {
            PetscInt lo;
            double* a=nullptr;
            EONSIM_PETSC(VecGetOwnershipRange(pc_input.get(),&lo,nullptr));
            EONSIM_PETSC(VecGetArrayWrite(pc_input.get(),&a));
            for(int i=0;i<n;++i) a[i]=std::sin(.314159265*(double(lo+i)+1.))+std::cos(2.12*double(lo+i));
            EONSIM_PETSC(VecRestoreArrayWrite(pc_input.get(),&a));
            read(pc_input.get(),r.data());
        });
        if(!pc_ok(ksp,PCApply(ksp->pc,pc_input.get(),pc_output.get()))) return;
        schur->apply(r.data(),work.data());
        team.local("CUDA Schur probe result",[&] { write(work.data(),answer.get()); });
        double ref,diff;
        EONSIM_PETSC(VecNorm(pc_output.get(),NORM_2,&ref));
        EONSIM_PETSC(VecAXPY(answer.get(),-1.,pc_output.get()));
        EONSIM_PETSC(VecNorm(answer.get(),NORM_2,&diff));
        const double worst=schur->check_fields(pc_output.get(),answer.get());
        schur_error=ref>0.?diff/ref:diff;
        EONSIM_PETSC(PetscPrintf(team.comm,"gpu_schur_check relative=%.14g reference_norm=%.14g difference_norm=%.14g\n",
                                 schur_error,ref,diff));
        if(!std::isfinite(ref)||!(schur_error<=1.e-8)||!(worst<=1.e-8))
            throw std::runtime_error("CUDA Schur application disagrees with PETSc PCApply");
    }
    void prepare(KSP ksp,const Options& opt) {
        Mat a=nullptr;
        EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
        matrix->prepare(a,ksp->vec_rhs);
        PetscInt local=0;
        EONSIM_PETSC(VecGetLocalSize(ksp->vec_rhs,&local));
        n=static_cast<int>(local);
        ld=std::max(1,n);
        if(!answer.get()) EONSIM_PETSC(VecDuplicate(ksp->vec_rhs,answer.put()));
        // A production device Schur apply has no full-size host PC vectors.
        if(!pc_input.get()&&(!opt.schur||opt.check_schur)) {
            EONSIM_PETSC(VecDuplicate(ksp->vec_rhs,pc_input.put()));
            EONSIM_PETSC(VecDuplicate(ksp->vec_rhs,pc_output.put()));
        }
        PCType type=nullptr;
        EONSIM_PETSC(PCGetType(ksp->pc,&type));
        MatNullSpace space=nullptr;
        EONSIM_PETSC(MatGetNullSpace(a,&space));
        // Left-PC nullspace removal is a projection, not a diagonal action.
        pc=Preconditioner::host;
        if(m||!space) {
            if(type&&!std::strcmp(type,PCNONE)) pc=Preconditioner::none;
            if(type&&!std::strcmp(type,PCJACOBI)) pc=Preconditioner::diagonal;
        }
        if(opt.schur) {
            team.local("CUDA Schur selection",[&] {
                auto* aij=dynamic_cast<Aij*>(matrix.get());
                Mat p=nullptr;
                EONSIM_PETSC(KSPGetOperators(ksp,nullptr,&p));
                if(!m||!aij||p!=a||!type||std::strcmp(type,PCFIELDSPLIT))
                    throw std::runtime_error("-eon_gpu_schur needs FGMRES, FieldSplit and the current assembled Jacobian");
                if(!schur) schur=std::make_unique<Schur>(team,stream,*aij,opt.report);
                pc=Preconditioner::schur;
            });
        }
        int modes=1<<static_cast<int>(pc);
        if(team.size>1) collective::check(team.comm,MPI_Allreduce(MPI_IN_PLACE,&modes,1,MPI_INT,MPI_BOR,team.comm));
        if(modes&(modes-1)) throw std::runtime_error("Different CUDA preconditioner paths on participating ranks");
        if(pc==Preconditioner::schur) {
            if(!pc_ok(ksp,PETSC_SUCCESS)) return;
            schur->prepare(ksp->pc);
        }
        if(pc==Preconditioner::diagonal) {
            // Probe the actual PETSc map once. This also honors row-sum,
            // absolute value, zero pivot and lagged-PC settings.
            EONSIM_PETSC(VecSet(pc_input.get(),1.));
            if(!pc_ok(ksp,PCApply(ksp->pc,pc_input.get(),pc_output.get()))) return;
        }
        team.local("CUDA Krylov preparation",[&] {
            x.reserve(ld); b.reserve(ld); r.reserve(ld); work.reserve(ld);
            v.reserve(std::size_t(ld)*(m+1));
            z.reserve(std::size_t(ld)*std::max(m,1));
            coeff.reserve(m?2*m+1:3);
            if(pc==Preconditioner::diagonal) {
                weight.reserve(ld);
                read(pc_output.get(),weight.data());
            }
            read(ksp->vec_rhs,b.data());
            if(ksp->guess_zero) stream.zero(x.data(),n);
            else read(ksp->vec_sol,x.data());
        });
        if(opt.check_schur) check_schur(ksp);
    }
    bool apply_pc(KSP ksp,double* input,double* output) {
        ++applications;
        if(pc==Preconditioner::schur) {
            schur->apply(input,output);
            return true;
        }
        const double start=pc==Preconditioner::host?MPI_Wtime():0.;
        team.local("CUDA preconditioner",[&] {
            if(pc==Preconditioner::diagonal)
                check(diagonal(stream.queue,n,weight.data(),input,output),"CUDA Jacobi");
            else if(pc==Preconditioner::none) stream.copy(output,input,n);
            else write(input,pc_input.get());
        });
        if(pc==Preconditioner::host) {
            if(!pc_ok(ksp,PCApply(ksp->pc,pc_input.get(),pc_output.get()))) return false;
            const auto projection=KSP_RemoveNullSpace(ksp,pc_output.get());
            team.local("CUDA host PC result",[&] {
                check_petsc(projection,"CUDA host PC nullspace projection");
                read(pc_output.get(),output);
            });
            pc_bytes+=2*std::size_t(n)*sizeof(double);
            pc_seconds+=MPI_Wtime()-start;
        }
        return true;
    }
    double norm(double* values) {
        double local=0.;
        team.local("CUDA norm",[&] {
            if(n) blas(cublasDnrm2(handle,n,values,1,&local),"cublasDnrm2");
            stream.wait();
        });
        if(team.size==1) return local;
        // Scaling prevents loss of a finite norm when a rank's norm squared
        // underflows or overflows. Make NaN visible to all ranks.
        double scale=std::isfinite(local)?local:std::numeric_limits<double>::infinity();
        collective::check(team.comm,MPI_Allreduce(MPI_IN_PLACE,&scale,1,MPI_DOUBLE,MPI_MAX,team.comm));
        if(!std::isfinite(scale)||scale==0.) return scale;
        const double t=local/scale;
        double ssq=t*t;
        collective::check(team.comm,MPI_Allreduce(MPI_IN_PLACE,&ssq,1,MPI_DOUBLE,MPI_SUM,team.comm));
        return scale*std::sqrt(ssq);
    }
    double dot(double* a,double* bvec,double* device_result) {
        if(device_result) {
            blas(cublasDdot(handle,n,a,1,bvec,1,device_result),"cublasDdot");
            return 0.;
        }
        double d=0.;
        team.local("CUDA dot",[&] {
            if(n) blas(cublasDdot(handle,n,a,1,bvec,1,&d),"cublasDdot");
            stream.wait();
        });
        if(team.size>1) collective::check(team.comm,MPI_Allreduce(MPI_IN_PLACE,&d,1,MPI_DOUBLE,MPI_SUM,team.comm));
        return d;
    }
    void convergence(KSP ksp,double residual,bool monitor=true) {
        ksp->rnorm=residual;
        if(monitor) {
            EONSIM_PETSC(KSPLogResidualHistory(ksp,residual));
            EONSIM_PETSC(KSPMonitor(ksp,ksp->its,residual));
        }
        if(!std::isfinite(residual)) ksp->reason=KSP_DIVERGED_NANORINF;
        else EONSIM_PETSC((*ksp->converged)(ksp,ksp->its,residual,&ksp->reason,ksp->cnvP));
    }
    void residual(bool zero) {
        if(!zero) matrix->apply(x.data(),work.data());
        team.local("CUDA residual",[&] {
            stream.copy(r.data(),b.data(),n);
            const double minus=-1.;
            if(!zero&&n) blas(cublasDaxpy(handle,n,&minus,work.data(),1,r.data(),1),"cublasDaxpy");
        });
    }
    void cg(KSP ksp) {
        blas(cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_HOST),"cuBLAS host coefficients");
        residual(ksp->guess_zero);
        convergence(ksp,norm(r.data()));
        // No MPI reduction is needed on one rank. Keep both dot products on
        // the stream and synchronize once, at the PETSc convergence boundary.
        double* scalars=team.size==1&&n?coeff.data():nullptr;
        if(scalars) blas(cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_DEVICE),"cuBLAS CG reductions");
        double previous=0.;
        while(!ksp->reason&&ksp->its<ksp->max_it) {
            if(!apply_pc(ksp,r.data(),z.data())) break;
            CgDots step{scalars};
            step.rho=dot(r.data(),z.data(),scalars);
            team.local("CUDA CG direction",[&] {
                if(!ksp->its) stream.copy(v.data(),z.data(),n);
                else check(direction(stream.queue,n,z.data(),step,previous,v.data()),"CUDA CG direction");
            });
            matrix->apply(v.data(),work.data());
            step.curvature=dot(v.data(),work.data(),scalars?scalars+1:nullptr);
            team.local("CUDA CG update",[&] {
                check(cg_update(stream.queue,n,v.data(),work.data(),step,x.data(),r.data()),"CUDA CG update");
            });
            double residual_norm;
            if(scalars) {
                double measured[3];
                blas(cublasDnrm2(handle,n,r.data(),1,scalars+2),"cuBLAS CG norm");
                stream.download(measured,scalars,3);
                stream.wait();
                step.rho=measured[0];
                step.curvature=measured[1];
                residual_norm=measured[2];
            } else residual_norm=norm(r.data());
            if(!std::isfinite(step.rho)||!std::isfinite(step.curvature)) { ksp->reason=KSP_DIVERGED_NANORINF; break; }
            if(!(step.rho>0.)) { ksp->reason=KSP_DIVERGED_INDEFINITE_PC; break; }
            if(!(step.curvature>0.)) { ksp->reason=KSP_DIVERGED_INDEFINITE_MAT; break; }
            if(!std::isfinite(step.rho/step.curvature)) { ksp->reason=KSP_DIVERGED_NANORINF; break; }
            previous=step.rho;
            ++ksp->its;
            convergence(ksp,residual_norm);
        }
    }
    // Two full classical Gram-Schmidt passes, with a measured norm. On one
    // device both projections stay resident until the small H column is read.
    double project(int count,double* w,double* column) {
        const double one=1.,minus=-1.,zero=0.;
        for(int pass=0;pass<2;++pass) {
            double* weights=coeff.data()+pass*count;
            auto* local=dots.data()+pass*count;
            team.local("CUDA Arnoldi projection",[&] {
                if(n) blas(cublasDgemv(handle,CUBLAS_OP_T,n,count,&one,v.data(),ld,w,1,&zero,weights,1),"cuBLAS Arnoldi dots");
                else stream.zero(weights,count);
                if(team.size>1) {
                    stream.download(local,weights,count);
                    stream.wait();
                }
            });
            if(team.size>1)
                collective::check(team.comm,MPI_Allreduce(MPI_IN_PLACE,local,count,MPI_DOUBLE,MPI_SUM,team.comm));
            team.local("CUDA Arnoldi subtraction",[&] {
                if(team.size>1) stream.upload(weights,local,count);
                if(n) blas(cublasDgemv(handle,CUBLAS_OP_N,n,count,&minus,v.data(),ld,weights,1,&one,w,1),"cuBLAS Arnoldi update");
            });
        }
        double next;
        if(team.size==1&&n) {
            blas(cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_DEVICE),"cuBLAS Arnoldi reduction");
            blas(cublasDnrm2(handle,n,w,1,coeff.data()+2*count),"cuBLAS Arnoldi norm");
            blas(cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_HOST),"cuBLAS host coefficients");
            stream.download(dots.data(),coeff.data(),2*count+1);
            stream.wait();
            next=dots[2*count];
        } else next=norm(w);
        for(int i=0;i<count;++i) column[i]=dots[i]+dots[count+i];
        return next;
    }
    bool rotate(int k,double* column) {
        for(int i=0;i<k;++i) {
            const double a=column[i],d=column[i+1];
            column[i]=c[i]*a+s[i]*d;
            column[i+1]=-s[i]*a+c[i]*d;
        }
        const double diagonal=std::hypot(column[k],column[k+1]);
        if(!std::isfinite(diagonal)||diagonal==0.) return false;
        c[k]=column[k]/diagonal;
        s[k]=column[k+1]/diagonal;
        column[k]=diagonal;
        g[k+1]=-s[k]*g[k];
        g[k]*=c[k];
        cols=k+1;
        return true;
    }
    // Never mutate the restart iterate when a monitor or true-residual test
    // asks for the candidate. The original right-preconditioned Z is retained.
    void update(double* out) {
        if(out!=x.data()) stream.copy(out,x.data(),n);
        if(!cols||!n) return;
        for(int i=cols-1;i>=0;--i) {
            double a=g[i];
            for(int j=i+1;j<cols;++j) a-=h[j*(m+1)+i]*y[j];
            y[i]=a/h[i*(m+1)+i];
        }
        stream.upload(coeff.data(),y.data(),cols);
        const double one=1.;
        blas(cublasDgemv(handle,CUBLAS_OP_N,n,cols,&one,z.data(),ld,coeff.data(),1,&one,out,1),"cuBLAS FGMRES solution");
    }
    void normalize(double* a,double value) {
        team.local("CUDA Arnoldi normalization",[&] {
            const double scale=1./value;
            if(n) blas(cublasDscal(handle,n,&scale,a,1),"cublasDscal");
        });
    }
    void fgmres(KSP ksp) {
        do {
            residual(!ksp->its&&ksp->guess_zero);
            const double beta=norm(r.data());
            convergence(ksp,beta,!ksp->its);
            if(ksp->reason||ksp->its>=ksp->max_it) break;
            if(!(beta>0.)) { ksp->reason=KSP_DIVERGED_BREAKDOWN; break; }
            g[0]=beta;
            team.local("CUDA Arnoldi seed",[&] { stream.copy(v.data(),r.data(),n); });
            normalize(v.data(),beta);
            while(!ksp->reason&&cols<m&&ksp->its<ksp->max_it) {
                const int j=cols;
                if(!apply_pc(ksp,basis(j),image(j))) break;
                double* w=basis(j+1);
                matrix->apply(image(j),w);
                ++ksp->its;
                double* column=h.data()+j*(m+1);
                const double next=project(j+1,w,column);
                column[j+1]=next;
                if(!std::isfinite(next)) { ksp->reason=KSP_DIVERGED_NANORINF; break; }
                if(!rotate(j,column)) { ksp->reason=KSP_DIVERGED_BREAKDOWN; break; }
                convergence(ksp,std::abs(g[cols]));
                // A rejected zero estimate must restart from b-Ax. It cannot
                // supply the next basis vector or grant extra iterations.
                if(ksp->reason||next==0.||cols==m||ksp->its==ksp->max_it) break;
                normalize(w,next);
            }
            team.local("CUDA FGMRES correction",[&] { update(x.data()); });
            cols=0;
        } while(!ksp->reason&&ksp->its<ksp->max_it);
    }

public:
    Krylov(MPI_Comm comm,int restart,OperatorFactory factory,SellOptions format):team(comm,format),
        matrix(factory?factory(team,stream):std::make_unique<Aij>(team,stream)),m(restart),
        h((m+1)*m),g(m+1),c(m),s(m),y(m),dots(2*m+1) {
        blas(cublasCreate(&handle.value),"cublasCreate");
        blas(cublasSetStream(handle,stream.queue),"cublasSetStream");
    }
    Vec solution(KSP ksp,Vec dest) {
        if(!active) {
            if(dest&&dest!=ksp->vec_sol) EONSIM_PETSC(VecCopy(ksp->vec_sol,dest));
            return dest?dest:ksp->vec_sol;
        }
        Vec out=dest?dest:answer.get();
        team.local("CUDA candidate solution",[&] {
            if(cols) update(work.data());
            write(cols?work.data():x.data(),out);
        });
        return out;
    }
    void run(KSP ksp,const Options& opt) {
        const double start=MPI_Wtime();
        ksp->its=0;
        ksp->reason=KSP_CONVERGED_ITERATING;
        cols=0;
        applications=0;
        pc_bytes=stream.h2d=stream.d2h=0;
        pc_seconds=0.;
        prepare(ksp,opt);
        if(ksp->reason) return;
        const double prepared=MPI_Wtime();
        active=true;
        try {
            if(m) fgmres(ksp);
            else cg(ksp);
        } catch(...) { active=false; throw; }
        active=false;
        if(!ksp->reason) ksp->reason=KSP_DIVERGED_ITS;
        team.local("CUDA solution transfer",[&] { write(x.data(),ksp->vec_sol); });
        if(opt.report) {
            const double total=MPI_Wtime()-start;
            if(schur) schur->report(schur_error);
            const auto bytes=matrix->bytes()+x.bytes()+b.bytes()+r.bytes()+work.bytes()+weight.bytes()+v.bytes()+z.bytes()+coeff.bytes()
                            +(schur?schur->bytes():0);
            const auto halo=matrix->halo_bytes+(schur?schur->halo_bytes():0);
            int rank;
            collective::check(team.comm,MPI_Comm_rank(team.comm,&rank));
            PCType type=nullptr;
            EONSIM_PETSC(PCGetType(ksp->pc,&type));
            if(const auto* aij=dynamic_cast<const Aij*>(matrix.get())) {
                const auto root=aij->storage(),blocks=schur?schur->storage():SparseStorage{};
                EONSIM_PETSC(PetscSynchronizedPrintf(team.comm,
                    "gpu_sparse rank=%d format=%s c=%d sigma=%d nnz=%llu slots=%llu permuted_rows=%llu blocks=%llu "
                    "pc_nnz=%llu pc_slots=%llu pc_permuted_rows=%llu pc_blocks=%llu "
                    "narrow_slots=%llu column_bytes=%llu pc_narrow_slots=%llu pc_column_bytes=%llu "
                    "share_columns=%d column_slots=%llu shared_blocks=%llu pc_column_slots=%llu pc_shared_blocks=%llu\n",
                    rank,team.sell.height?"sell_c_sigma":"csr",team.sell.height,team.sell.sigma,
                    static_cast<unsigned long long>(root.nnz),static_cast<unsigned long long>(root.slots),
                    static_cast<unsigned long long>(root.permuted),static_cast<unsigned long long>(root.blocks),
                    static_cast<unsigned long long>(blocks.nnz),static_cast<unsigned long long>(blocks.slots),
                    static_cast<unsigned long long>(blocks.permuted),static_cast<unsigned long long>(blocks.blocks),
                    static_cast<unsigned long long>(root.narrow_slots),static_cast<unsigned long long>(root.column_bytes),
                    static_cast<unsigned long long>(blocks.narrow_slots),static_cast<unsigned long long>(blocks.column_bytes),
                    int(team.sell.share),static_cast<unsigned long long>(root.column_slots),
                    static_cast<unsigned long long>(root.shared_blocks),static_cast<unsigned long long>(blocks.column_slots),
                    static_cast<unsigned long long>(blocks.shared_blocks)));
            }
            EONSIM_PETSC(PetscSynchronizedPrintf(team.comm,
                "gpu_solve rank=%d device=%d method=%s operator=%s restart=%d pc=%s pc_path=%s rows=%d "
                "iterations=%lld matvec=%lld spmv=%lld pc_calls=%lld "
                "graph_upload=%d values_upload=%d buffer_bytes=%llu h2d_bytes=%llu d2h_bytes=%llu "
                "halo_bytes=%llu host_pc_bytes=%llu prepare_s=%.9g host_pc_s=%.9g total_s=%.9g reason=%d\n",
                rank,opt.device,m?"fgmres":"cg",matrix->name(),m,type?type:"unknown",
                schur?"schur":pc==Preconditioner::host?"host":pc==Preconditioner::none?"none":"jacobi",n,
                static_cast<long long>(ksp->its),static_cast<long long>(matrix->products),
                static_cast<long long>(!std::strcmp(matrix->name(),"aij")?matrix->products:0),static_cast<long long>(applications),
                int(matrix->rebuilt),int(matrix->refreshed),static_cast<unsigned long long>(bytes),
                static_cast<unsigned long long>(stream.h2d),static_cast<unsigned long long>(stream.d2h),
                static_cast<unsigned long long>(halo),static_cast<unsigned long long>(pc_bytes),
                prepared-start,pc_seconds,total,int(ksp->reason)));
            EONSIM_PETSC(PetscSynchronizedFlush(team.comm,PETSC_STDOUT));
        }
    }
};

struct State {
    Options options;
    int restart=0;
    OperatorFactory factory=nullptr;
    std::unique_ptr<Krylov> engine;
};
State& state(KSP ksp) { return *static_cast<State*>(ksp->data); }

PetscErrorCode solve(KSP ksp) {
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(ksp));
    PetscCheck(!ksp->transpose_solve,comm,PETSC_ERR_SUP,"CUDA Krylov supports forward solves only");
    auto& ctx=state(ksp);
    try {
        std::optional<DeviceScope> device;
        collective::local_stage(comm,"CUDA solver initialization",[&] {
            device.emplace(ctx.options.device);
            if(!ctx.engine) ctx.engine=std::make_unique<Krylov>(comm,ctx.restart,ctx.factory,ctx.options.sell);
        });
        ctx.engine->run(ksp,ctx.options);
    } catch(const std::exception& error) {
        // The application uses PetscReturnErrorHandler. Preserve the device
        // diagnostic even when the caller translates PETSC_ERR_LIB.
        (void)PetscFPrintf(comm,PETSC_STDERR,"CUDA solve failed: %s\n",error.what());
        SETERRQ(comm,PETSC_ERR_LIB,"%s",error.what());
    }
    return PETSC_SUCCESS;
}

PetscErrorCode build(KSP ksp,Vec dest,Vec* out) {
    auto& ctx=state(ksp);
    if(!ctx.engine) return KSPBuildSolutionDefault(ksp,dest,out);
    try {
        DeviceScope device(ctx.options.device);
        *out=ctx.engine->solution(ksp,dest);
    } catch(const std::exception& error) {
        SETERRQ(PetscObjectComm(reinterpret_cast<PetscObject>(ksp)),PETSC_ERR_LIB,"%s",error.what());
    }
    return PETSC_SUCCESS;
}

PetscErrorCode reset(KSP ksp) {
    auto& ctx=state(ksp);
    if(ctx.engine) {
        try {
            DeviceScope device(ctx.options.device);
            ctx.engine.reset();
        } catch(...) { return PETSC_ERR_LIB; }
    }
    return PETSC_SUCCESS;
}

template<bool CG> PetscErrorCode create(KSP ksp) {
    PetscCall(KSPSetSupportedNorm(ksp,KSP_NORM_UNPRECONDITIONED,CG?PC_LEFT:PC_RIGHT,3));
    auto* context=new(std::nothrow) State;
    PetscCheck(context,PETSC_COMM_SELF,PETSC_ERR_MEM,"CUDA KSP state allocation failed");
    ksp->data=context;
    ksp->ops->setup=[](KSP solver)->PetscErrorCode {
        PetscCheck(state(solver).options.enabled,PetscObjectComm(reinterpret_cast<PetscObject>(solver)),
            PETSC_ERR_ARG_WRONGSTATE,"Use -eon_gpu to select the CUDA solver");
        return PETSC_SUCCESS;
    };
    ksp->ops->solve=solve;
    ksp->ops->buildsolution=build;
    ksp->ops->buildresidual=KSPBuildResidualDefault;
    ksp->ops->reset=reset;
    ksp->ops->destroy=[](KSP solver)->PetscErrorCode {
        const auto error=reset(solver);
        delete static_cast<State*>(solver->data);
        solver->data=nullptr;
        return error;
    };
    return PETSC_SUCCESS;
}
} // namespace

void install(KSP solver,const Options& opt,bool cg,int restart,OperatorFactory factory) {
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(solver));
    const int device=select_device(comm,opt,cg?"eon_cuda_cg":"eon_cuda_fgmres");
    const char* name=cg?"eon_cuda_cg":"eon_cuda_fgmres";
    EONSIM_PETSC(KSPRegister(name,cg?create<true>:create<false>));
    EONSIM_PETSC(KSPSetType(solver,name));
    EONSIM_PETSC(KSPSetPCSide(solver,cg?PC_LEFT:PC_RIGHT));
    EONSIM_PETSC(KSPSetNormType(solver,KSP_NORM_UNPRECONDITIONED));
    auto& ctx=state(solver);
    ctx.options=opt;
    ctx.options.device=device;
    ctx.restart=restart;
    ctx.factory=factory;
}
} // namespace eonsim::gpu
