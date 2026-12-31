#pragma once
#include "full_schur_reference.hpp"
#include "joint_schur_audit.hpp"
// Diagnostic for the frozen block elimination. No coupling between the
// interiors of the structure and velocity blocks is eliminated here. The
// independent velocity solve replaces H_v only. No change to production P.
struct SchurReference {
    FullSchurReference coupled;
    JointSchurAudit joint;
    using Vector=TraceResponse::Vector;
    PetscOwner<KSP,KSPDestroy> solver;
    PetscOwner<Mat,MatDestroy> velocity;
    Vector rhs,x,r,p,y,t,wall;
    static double norm(Vec x) { return TraceResponse::length(x); }
    void update(Mat root,NodalSchur& fresh) {
        coupled.begin(fresh.comm,root);
        const bool first=!velocity.get();
        if(coupled.audits==1) joint.read(fresh,coupled);
        if(joint.enabled()&&(!coupled.current||joint.lumped())) return;
        auto rows=fresh.first_block.get();
        EONSIM_PETSC(MatCreateSubMatrix(root,rows,rows,first?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX,velocity.put()));
        if(joint.enabled()) return;
        if(first) {
            EONSIM_PETSC(MatCreateVecs(velocity.get(),x.put(),rhs.put()));
            EONSIM_PETSC(VecDuplicate(x.get(),r.put()));
            EONSIM_PETSC(MatCreateVecs(fresh.p.get(),p.put(),y.put()));
            EONSIM_PETSC(VecDuplicate(p.get(),t.put()));
            EONSIM_PETSC(MatCreateVecs(fresh.trace->h.get(),wall.put(),nullptr));
            EONSIM_PETSC(KSPCreate(fresh.comm,solver.put()));
            EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),"trace_velocity_"));
            EONSIM_PETSC(KSPSetType(solver.get(),KSPGMRES));
            EONSIM_PETSC(KSPSetPCSide(solver.get(),PC_RIGHT));
            EONSIM_PETSC(KSPSetNormType(solver.get(),KSP_NORM_UNPRECONDITIONED));
            EONSIM_PETSC(KSPSetTolerances(solver.get(),1.e-10,1.e-30,PETSC_DEFAULT,500));
            PC pc;
            EONSIM_PETSC(KSPGetPC(solver.get(),&pc));
            EONSIM_PETSC(PCSetType(pc,PCBJACOBI));
            EONSIM_PETSC(KSPSetFromOptions(solver.get()));
        }
        EONSIM_PETSC(KSPSetOperators(solver.get(),velocity.get(),velocity.get()));
    }
    void probe(PetscInt id,const char* name,NodalSchur& old,NodalSchur& fresh,
               TraceResponse& reference,Vec approx,Vec target,Vec exact_term,double scale) {
        Vec q=reference.probe.get();
        auto difference=[&](Mat a,Mat b) {
            EONSIM_PETSC(MatMult(a,q,p.get()));
            EONSIM_PETSC(MatMult(b,q,y.get()));
            EONSIM_PETSC(VecAXPY(p.get(),-1.,y.get()));
            return norm(p.get())/scale;
        };
        const auto pressure=difference(old.d.get(),fresh.d.get());
        const auto velocity_part=difference(old.chb.get(),fresh.chb.get());
        // Freeze just the old local interface inverse; let B,C move together.
        EONSIM_PETSC(MatMult(old.trace->h.get(),reference.load.get(),wall.get()));
        EONSIM_PETSC(MatMult(fresh.trace->c.get(),wall.get(),p.get()));
        EONSIM_PETSC(MatMult(old.trace->chb.get(),q,y.get()));
        EONSIM_PETSC(VecAXPY(y.get(),-1.,p.get()));
        const double coupling=norm(y.get())/scale;
        EONSIM_PETSC(VecAXPY(p.get(),-1.,exact_term));
        const double inverse=norm(p.get())/scale;
        EONSIM_PETSC(VecAXPY(wall.get(),-1.,reference.exact.get()));
        const double response=norm(wall.get())/std::max(norm(reference.exact.get()),1.e-30);
        // Residual of one base pressure PC application on this RHS.
        PC pc;
        EONSIM_PETSC(KSPGetPC(old.response->delta.pressure,&pc));
        const auto status=PCApply(pc,q,y.get());
        PCFailedReason failed=PC_NOERROR;
        const auto check=PCGetFailedReason(pc,&failed);
        common_check(old.comm,!status&&!check&&failed==PC_NOERROR,"pressure audit PC failure");
        EONSIM_PETSC(MatMult(old.p.get(),y.get(),p.get()));
        EONSIM_PETSC(VecAXPY(p.get(),-1.,q));
        const double pc_res=norm(p.get());
        EONSIM_PETSC(MatMult(fresh.b.get(),q,rhs.get()));
        EONSIM_PETSC(KSPSolve(solver.get(),rhs.get(),x.get()));
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetConvergedReason(solver.get(),&reason));
        EONSIM_PETSC(MatMult(velocity.get(),x.get(),r.get()));
        EONSIM_PETSC(VecAXPY(r.get(),-1.,rhs.get()));
        const auto relative=norm(r.get())/std::max(norm(rhs.get()),1.e-30);
        common_check(old.comm,reason>0&&relative<=1.e-8,"velocity reference failed actual residual check");
        EONSIM_PETSC(MatMult(fresh.d.get(),q,t.get()));
        EONSIM_PETSC(MatMult(fresh.c.get(),x.get(),p.get()));
        EONSIM_PETSC(VecAXPY(t.get(),-1.,p.get()));
        EONSIM_PETSC(VecAXPY(t.get(),-1.,exact_term));
        const auto full=std::max(norm(t.get()),1.e-30);
        EONSIM_PETSC(VecWAXPY(p.get(),-1.,t.get(),target));
        EONSIM_PETSC(VecWAXPY(y.get(),-1.,t.get(),approx));
        const auto nodal=norm(p.get())/full,combined=norm(y.get())/full;
        coupled.probe(old.comm,id,name,old.response->have_load,old.response->measured_load.get(),
                      fresh.second_block.get(),fresh.d.get(),q,approx,target,t.get());
        common_check(old.comm,std::isfinite(pressure+velocity_part+coupling+inverse+response+pc_res+nodal+combined),
                     "nonfinite Schur reference");
        EONSIM_PETSC(PetscPrintf(old.comm,"pressure_audit correction=%" PetscInt_FMT
            " probe=%s d_rel=%.12g chb_rel=%.12g coupling_rel=%.12g local_inverse_rel=%.12g"
            " wall_rel=%.12g base_pc_res=%.12g velocity_true=%.12g nodal_rel=%.12g two_solve_rel=%.12g\n",
            id,name,pressure,velocity_part,coupling,inverse,response,pc_res,relative,nodal,combined));
    }
};
