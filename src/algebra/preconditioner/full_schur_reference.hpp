#pragma once
// Included inside eonsim::pc_detail by schur_reference.hpp. All expensive
// objects live for one probe only. The original tangent is read-only.
struct FullSchurReference {
    using Vector=PetscOwner<Vec,VecDestroy>;
    using Matrix=PetscOwner<Mat,MatDestroy>;
    struct Result {
        const char* status="layout";
        PetscInt iterations=0;
        int reason=0;
        double true_rel=-1.,reference=0.,schur_rel=-1.,target_gap_rel=-1.,two_solve_gap_rel=-1.;
        bool valid=false;
    };

    PetscInt audits=0,interval=0;
    PetscBool scale=PETSC_TRUE;
    Mat current=nullptr; // borrowed only until this TraceAudit::inspect returns

    void begin(MPI_Comm comm,Mat root) {
        current=nullptr;
        if(!audits) {
            bool ok=!PetscOptionsGetInt(nullptr,nullptr,"-eon_full_schur_interval",&interval,nullptr);
            ok&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_full_schur_scale",&scale,nullptr);
            PetscInt in[2]={ok?interval:-1,static_cast<PetscInt>(scale)},lo[2],hi[2];
            EONSIM_PETSC(MPI_Allreduce(in,lo,2,MPIU_INT,MPI_MIN,comm));
            EONSIM_PETSC(MPI_Allreduce(in,hi,2,MPIU_INT,MPI_MAX,comm));
            if(lo[0]<0||lo[0]!=hi[0]||lo[1]!=hi[1]) {
                interval=0;
                EONSIM_PETSC(PetscPrintf(comm,"full_schur_audit valid=0 status=invalid_options\n"));
            }
        }
        if(interval&&audits%interval==0) current=root;
        ++audits;
    }

    // Pick the previous correction's actual pressure RHS whenever available.
    // holdout precedes residual in TraceAudit. Do not run on both.
    bool select(MPI_Comm comm,const char* label,bool have,Vec measured) {
        if(!current) return false;
        const std::string name=label;
        if(name=="residual") return true;
        if(name!="holdout") return false;
        int all=0,local=int(have);
        EONSIM_PETSC(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm));
        if(!all) return true;
        PetscReal norm=0.;
        EONSIM_PETSC(VecNorm(measured,NORM_2,&norm));
        return norm<=1.e-30;
    }

    static Result evaluate(MPI_Comm comm,Mat root,IS pressure,Mat d,Vec q,Vec approx,Vec target,
                           Vec two_solve,bool scale,Vec action=nullptr) {
        Result result;
        // Keep rank-local API errors from making only a subset enter the
        // next collective. A rejected reference never drives a PC update.
        auto check=[&](PetscErrorCode code) {
            common_check(comm,!code,"full Schur reference API error");
        };
        auto norm=[&](Vec x) {
            PetscReal value=0.;
            check(VecNorm(x,NORM_2,&value));
            return value;
        };
        try {
            PetscOwner<IS,ISDestroy> other;
            PetscInt begin,end,n;
            check(MatGetOwnershipRange(root,&begin,&end));
            check(ISGetLocalSize(pressure,&n));
            const PetscInt* rows=nullptr;
            check(ISGetIndices(pressure,&rows));
            bool sorted=true;
            for(PetscInt i=0;i<n;++i)
                sorted&=rows[i]>=begin&&rows[i]<end&&(!i||rows[i-1]<rows[i]);
            check(ISRestoreIndices(pressure,&rows));
            common_check(comm,sorted,"invalid pressure indices");
            check(ISComplement(pressure,begin,end,other.put()));

            result.status="extract";
            Matrix a,up,pu;
            check(MatCreateSubMatrix(root,other.get(),other.get(),MAT_INITIAL_MATRIX,a.put()));
            check(MatCreateSubMatrix(root,other.get(),pressure,MAT_INITIAL_MATRIX,up.put()));
            check(MatCreateSubMatrix(root,pressure,other.get(),MAT_INITIAL_MATRIX,pu.put()));
            Vector x,rhs,r,diagonal;
            check(MatCreateVecs(a.get(),x.put(),rhs.put()));
            check(VecDuplicate(rhs.get(),r.put()));
            check(MatMult(up.get(),q,rhs.get()));
            const double rhs_norm=norm(rhs.get());
            if(!std::isfinite(rhs_norm)) return result;
            check(VecCopy(rhs.get(),r.get()));
            if(scale) {
                // L A L z = L B q, x = L z. Apply L only to copies.
                result.status="diagonal";
                check(VecDuplicate(rhs.get(),diagonal.put()));
                check(MatGetDiagonal(a.get(),diagonal.get()));
                check(VecSqrtAbs(diagonal.get()));
                PetscReal smallest=0.;
                check(VecMin(diagonal.get(),nullptr,&smallest));
                if(!(smallest>0.)||!std::isfinite(norm(diagonal.get()))) return result;
                check(VecReciprocal(diagonal.get()));
                check(MatDiagonalScale(a.get(),diagonal.get(),diagonal.get()));
                check(VecPointwiseMult(r.get(),diagonal.get(),rhs.get()));
            }

            result.status="setup";
            PetscOwner<KSP,KSPDestroy> solver;
            check(KSPCreate(comm,solver.put()));
            KSP ksp=solver.get();
            check(KSPSetOptionsPrefix(ksp,"full_schur_"));
            check(KSPSetOperators(ksp,a.get(),a.get()));
            check(KSPSetType(ksp,KSPGMRES));
            check(KSPGMRESSetRestart(ksp,60));
            check(KSPSetPCSide(ksp,PC_RIGHT));
            check(KSPSetNormType(ksp,KSP_NORM_UNPRECONDITIONED));
            check(KSPSetTolerances(ksp,1.e-12,1.e-30,PETSC_DEFAULT,1000));
            PC pc=nullptr;
            check(KSPGetPC(ksp,&pc));
            check(PCSetType(pc,PCASM));
            check(KSPSetFromOptions(ksp));
            check(KSPSetErrorIfNotConverged(ksp,PETSC_FALSE));
            check(VecSet(x.get(),0.));
            result.status="solve";
            check(KSPSolve(ksp,r.get(),x.get()));
            KSPConvergedReason reason;
            check(KSPGetConvergedReason(ksp,&reason));
            check(KSPGetIterationNumber(ksp,&result.iterations));
            int local=int(reason);
            EONSIM_PETSC(MPI_Allreduce(&local,&result.reason,1,MPI_INT,MPI_MIN,comm));
            if(scale) check(VecPointwiseMult(x.get(),diagonal.get(),x.get()));

            // Independent physical residual from J [x,0]^T. Neither KSP's
            // recursive norm nor the scaled system is the acceptance test.
            result.status="residual";
            Vector lifted,product;
            check(MatCreateVecs(root,lifted.put(),product.put()));
            check(VecSet(lifted.get(),0.));
            check(VecISCopy(lifted.get(),other.get(),SCATTER_FORWARD,x.get()));
            check(MatMult(root,lifted.get(),product.get()));
            check(VecISCopy(product.get(),other.get(),SCATTER_REVERSE,r.get()));
            check(VecAXPY(r.get(),-1.,rhs.get()));
            result.true_rel=norm(r.get())/std::max(rhs_norm,1.e-30);
            if(result.reason<=0) { result.status="diverged"; return result; }
            if(!(result.true_rel<=1.e-8)) return result;

            result.status="action";
            Vector exact,tmp;
            check(VecDuplicate(q,exact.put()));
            check(VecDuplicate(q,tmp.put()));
            check(MatMult(d,q,exact.get()));
            check(MatMult(pu.get(),x.get(),tmp.get()));
            check(VecAXPY(exact.get(),-1.,tmp.get()));
            result.reference=norm(exact.get());
            if(!(result.reference>1.e-30)||!std::isfinite(result.reference)) return result;
            auto gap=[&](Vec z) {
                check(VecWAXPY(tmp.get(),-1.,exact.get(),z));
                return norm(tmp.get())/result.reference;
            };
            result.schur_rel=gap(approx);
            if(target) result.target_gap_rel=gap(target);
            if(two_solve) result.two_solve_gap_rel=gap(two_solve);
            if(!std::isfinite(result.schur_rel+result.target_gap_rel+result.two_solve_gap_rel)) return result;
            // A matched audit scores many candidates against this one solve.
            // Never expose an action that failed the physical residual gate.
            if(action) check(VecCopy(exact.get(),action));
            result.status="ok";
            result.valid=true;
        } catch(const std::runtime_error&) {
            // Preserve the failing stage. The temporary KSP and all copies
            // have been destroyed on every rank before reporting failure.
        }
        return result;
    }

    void probe(MPI_Comm comm,PetscInt id,const char* label,bool have,Vec measured,
               IS pressure,Mat d,Vec q,Vec approx,Vec target,Vec two_solve) {
        if(!select(comm,label,have,measured)) return;
        const double start=MPI_Wtime();
        auto out=evaluate(comm,current,pressure,d,q,approx,target,two_solve,scale);
        current=nullptr;
        const double elapsed=MPI_Wtime()-start;
        double seconds=0.;
        EONSIM_PETSC(MPI_Allreduce(&elapsed,&seconds,1,MPI_DOUBLE,MPI_MAX,comm));
        EONSIM_PETSC(PetscPrintf(comm,"full_schur_audit correction=%" PetscInt_FMT
            " probe=%s valid=%d status=%s reason=%d iterations=%" PetscInt_FMT
            " scaled=%d true_rel=%.12g reference=%.12g schur_rel=%.12g target_gap_rel=%.12g"
            " two_solve_gap_rel=%.12g seconds=%.12g\n",id,label,int(out.valid),out.status,
            out.reason,out.iterations,int(scale),out.true_rel,out.reference,out.schur_rel,
            out.target_gap_rel,out.two_solve_gap_rel,seconds));
    }
};
