#pragma once
#include "pc_internal.hpp"
#include "trace_model.hpp"
#include "schur_delta.hpp"
#include "schur_wall.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

// For nodal_trace, B and C are the two independent interface/pressure
// couplings. S is the whole structural block, not just its interface rows.
// None of these probe solves modifies the physical tangent or its RHS.
namespace eonsim::pc_detail {
struct TraceResponse {
    using Handle=std::shared_ptr<TraceResponse>;
    using Vector=PetscOwner<Vec,VecDestroy>;
    std::unique_ptr<TraceModel> model;
    SchurDelta delta;
    std::unique_ptr<TraceWoodbury> shared;
    bool shared_ready=false;
    std::function<void(Mat)> after_projection;
    Mat shared_b=nullptr,shared_c=nullptr,shared_h=nullptr;
    std::function<void(Mat,bool)> refresh_children;
    PcSchurUpdates::BlockSource native_block;
    MPI_Comm comm=MPI_COMM_NULL;
    bool coarse=false,report=false,active=false,prepared=false;
    PetscReal impedance=1.;
    PetscInt generation=0;
    PetscInt audit_interval=0;
    bool request_load=false,have_load=false;
    Vector measured_load,measured_output;
    WallOptions wall;
    std::vector<std::vector<PetscInt>> wall_groups;
    PetscOwner<IS,ISDestroy> solid;
    std::vector<PetscInt> offsets;
    PetscOwner<Mat,MatDestroy> structure;
    // This experiment is restricted to the M0 compact LOWER path.
    PetscInt predict_level=0;
    PetscOwner<Mat,MatDestroy> restricted_L;
    PetscOwner<KSP,KSPDestroy> auxiliary;
    // Entries local to one solid/trace/pressure ownership partition.
    Vector rhs,solution,residual,probe,load,exact,error;
    Vector u,t,d,v,qd;
    PetscScalar local_force=0.,denominator=1.;
    PetscErrorCode force_status=PETSC_SUCCESS;

    static Handle create(MPI_Comm comm,const PcBlock& plan) {
        char name[24]{};
        PetscBool supplied=PETSC_FALSE,scale_set=PETSC_FALSE,report=PETSC_FALSE,projection=PETSC_FALSE;
        PetscReal factor=1.;
        bool ok=!PetscOptionsGetString(nullptr,nullptr,"-pc_trace_response",name,sizeof(name),&supplied);
        ok&=!PetscOptionsGetReal(nullptr,nullptr,"-pc_trace_impedance",&factor,&scale_set);
        ok&=!PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_response_report",&report,nullptr);
        const std::string mode=supplied?name:"nodal";
        int choice=mode=="nodal"?0:mode=="impedance"?1:mode=="coarse"?2:mode=="adaptive"?3:mode=="subspace"?4:-1;
        if(!scale_set&&choice==1) factor=2.;
        TraceModel::Options config;
        config.read(comm,choice,report);
        RefreshPolicy policy;
        policy.read(comm);
        const bool share=policy.share;
        PetscInt interval=0,predict=0;
        ok&=!PetscOptionsGetInt(nullptr,nullptr,"-pc_trace_predict_level",&predict,nullptr);
        ok&=!PetscOptionsGetInt(nullptr,nullptr,"-pc_trace_audit_interval",&interval,nullptr);
        common_check(comm,!policy.errors||interval>0,"-eon_pressure_error_report requires -pc_trace_audit_interval");
        WallOptions wall;
        PetscBool joint=PETSC_FALSE;
        ok&=wall.read();
        ok&=!PetscOptionsHasName(nullptr,nullptr,"-eon_joint_audit",&joint);
        if(choice==2||config.enabled||interval||policy.enabled()||share||wall.steps||predict) ok&=!PetscOptionsGetBool(nullptr,nullptr,"-nodal_pressure_projection",&projection,nullptr);
        if(share) {
            const bool compact=compact_trace_requested(comm);
            common_check(comm,plan.nodal_trace&&plan.children.size()==3&&plan.child("solid").solid_modes==7&&
                         compact&&!projection&&choice!=2&&!config.keep&&!policy.enabled(),
                         "shared trace requires compact coarse solid without another pressure correction or local refresh");
        }
        if(policy.enabled()) {
            const bool compact=compact_trace_requested(comm);
            common_check(comm,plan.nodal_trace&&choice!=2&&!projection&&!config.keep&&compact,
                         "independent refresh needs compact nodal_trace without projection or interface low-rank correction");
        }
        ok=ok&&interval>=0&&(!interval||(choice!=2&&plan.nodal_trace&&!projection));
        ok=ok&&choice>=0&&std::isfinite(factor)&&factor>=std::numeric_limits<PetscReal>::min()&&
            (!scale_set||choice>0)&&
            (!projection||(choice!=2&&!config.enabled))&&(!(choice||supplied||report)||plan.nodal_trace);
        const double local[9]={ok?static_cast<double>(choice):-1.,ok?factor:0.,static_cast<double>(report),double(interval),
                               double(wall.steps),double(wall.omega),double(wall.weight),double(joint),double(predict)};
        double lo[9]{},hi[9]{};
        if(MPI_Allreduce(local,lo,9,MPI_DOUBLE,MPI_MIN,comm)!=MPI_SUCCESS||
           MPI_Allreduce(local,hi,9,MPI_DOUBLE,MPI_MAX,comm)!=MPI_SUCCESS)
            throw std::runtime_error("trace response option communication failed");
        if(lo[0]<0||!std::equal(lo,lo+9,hi))
            throw std::runtime_error("PC plan: -pc_trace_response requires nodal_trace and unanimous nodal, "
                "impedance, coarse, adaptive or subspace with positive impedance, "
                "no competing pressure projection for coarse, and unanimous nonnegative "
                "-pc_trace_audit_interval (positive requires nodal_trace without coarse/projection), "
                "unanimous -pc_trace_predict_level and -eon_schur_wall_steps 0/1/2/4, omega in (0,1] and weight in [0,1]");
        if(policy.live_audit) common_check(comm,!joint&&!config.keep&&!share&&choice!=2&&plan.nodal_trace,
                  "live Schur audit requires nodal_trace without joint replay or secondary corrections");
        if(joint) common_check(comm,policy.errors&&!wall.steps,
                               "-eon_joint_audit requires -eon_pressure_error_report and baseline wall response");
        if(wall.steps) {
            const bool compact=compact_trace_requested(comm);
            common_check(comm,compact&&plan.nodal_trace&&choice!=2&&!config.keep&&!projection&&!share,
                         "wall iterations require compact nodal_trace without secondary interface correction");
        }
        if(!choice&&!report&&!interval&&!policy.enabled()&&!share&&!wall.enabled()&&!predict) return {};
        auto s=std::make_shared<TraceResponse>();
        s->wall=wall;
        if(wall.steps>1||joint) s->wall_groups=plan.child("fluid").wall_groups;
        s->predict_level=predict;
        if(s->predict_level) {
            const bool compact=compact_trace_requested(comm);
            common_check(comm,s->predict_level>=1&&s->predict_level<=2&&plan.nodal_trace&&
                         (choice==1||choice==3||choice==4)&&!interval&&!policy.enabled()&&
                         !share&&!projection&&!config.history&&compact,
                         "predictor requires fixed-generation compact M0 with no competing pressure hooks");
        }
        s->delta.policy=policy;
        if(share) s->shared=std::make_unique<TraceWoodbury>();
        s->comm=comm;
        s->audit_interval=interval;
        s->impedance=factor;
        s->coarse=choice==2;
        s->report=report;
        if(config.enabled) {
            s->model=std::make_unique<TraceModel>();
            s->model->opt=config;
            s->model->setup(comm,plan.child("fluid"),factor,report);
        }
        if(!s->coarse&&!s->report&&!s->model&&!interval&&!share&&wall.steps<2) return s;
        const auto& rows=plan.child("solid").root_rows;
        bool valid=std::is_sorted(rows.begin(),rows.end())&&
            std::adjacent_find(rows.begin(),rows.end())==rows.end();
        if(valid) for(const auto row:plan.child("fluid").trace_rows) {
            const auto pos=std::lower_bound(rows.begin(),rows.end(),row);
            valid=valid&&pos!=rows.end()&&*pos==row;
            s->offsets.push_back(static_cast<PetscInt>(pos-rows.begin()));
        }
        common_check(comm,valid,"interface load is not a restriction of the solid rows");
        EONSIM_PETSC(ISCreateGeneral(comm,rows.size(),rows.data(),PETSC_COPY_VALUES,s->solid.put()));
        return s;
    }

    void start(Mat root,Mat b) {
        const bool first=!structure.get();
        active=prepared=false;
        local_force=0.;
        force_status=PETSC_SUCCESS;
        ++generation;
        PetscBool split=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare((PetscObject)root,MATNEST,&split));
        if(split) {
            Mat block;
            EONSIM_PETSC(MatNestGetSubMat(root,2,2,&block));
            if(first) EONSIM_PETSC(MatDuplicate(block,MAT_COPY_VALUES,structure.put()));
            else EONSIM_PETSC(MatCopy(block,structure.get(),SAME_NONZERO_PATTERN));
        } else EONSIM_PETSC(MatCreateSubMatrix(root,solid.get(),solid.get(),first?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX,
                                               structure.put()));
        if(first) {
            EONSIM_PETSC(MatCreateVecs(structure.get(),solution.put(),rhs.put()));
            EONSIM_PETSC(VecDuplicate(rhs.get(),residual.put()));
            EONSIM_PETSC(MatCreateVecs(b,probe.put(),load.put()));
            PetscInt count=0;
            EONSIM_PETSC(VecGetLocalSize(load.get(),&count));
            common_check(comm,count==static_cast<PetscInt>(offsets.size()),
                         "trace response load ownership mismatch");
            for(auto* field:{&exact,&error,&u,&t}) EONSIM_PETSC(VecDuplicate(load.get(),field->put()));
            for(auto* field:{&d,&v,&qd}) EONSIM_PETSC(VecDuplicate(probe.get(),field->put()));
            EONSIM_PETSC(KSPCreate(comm,auxiliary.put()));
            EONSIM_PETSC(KSPSetOptionsPrefix(auxiliary.get(),"trace_response_"));
            EONSIM_PETSC(KSPSetType(auxiliary.get(),KSPGMRES));
            EONSIM_PETSC(KSPSetNormType(auxiliary.get(),KSP_NORM_UNPRECONDITIONED));
            EONSIM_PETSC(KSPSetPCSide(auxiliary.get(),PC_RIGHT));
            EONSIM_PETSC(KSPSetTolerances(auxiliary.get(),report?1.e-9:1.e-4,1.e-30,
                                          PETSC_DEFAULT,report?300:100));
            PC pc=nullptr;
            EONSIM_PETSC(KSPGetPC(auxiliary.get(),&pc));
            EONSIM_PETSC(PCSetType(pc,PCASM));
            EONSIM_PETSC(KSPSetFromOptions(auxiliary.get()));
            PetscBool scaled=PETSC_FALSE;
            EONSIM_PETSC(KSPGetDiagonalScale(auxiliary.get(),&scaled));
            common_check(comm,!scaled,"the trace response requires an unscaled structural operator");
        }
        EONSIM_PETSC(KSPSetOperators(auxiliary.get(),structure.get(),structure.get()));
    }
    void scale(Mat root,Mat b,Mat c,Mat h) {
        if(!model) {
            if(impedance!=1.) EONSIM_PETSC(MatScale(h,1./impedance));
            return;
        }
        if(model->needs_training(b,load.get())||report) start(root,b);
        model->prepare(b,c,h,probe.get(),load.get(),exact.get(),[&]{return solve_response(false);});
    }
    void refresh(Mat root,Mat b,Mat c,Mat h,Mat p) {
        if(shared) {
            shared_ready=false;
            shared->reset(comm);
            shared_b=b; shared_c=c; shared_h=h;
        }
        if(model) {
            model->validate(b,c,h,p,probe.get(),load.get(),exact.get(),error.get(),[&]{return solve_response();});
            return;
        }
        if(!coarse&&!report) return;
        start(root,b);
        EONSIM_PETSC(VecSet(probe.get(),1.));
        sample(b,c,h,p,true);
        if(report) {
            // Independent pressure pattern. The constant direction alone
            // would make the trained rank-one model look exact by design.
            PetscInt begin,end;
            EONSIM_PETSC(VecGetOwnershipRange(probe.get(),&begin,&end));
            PetscScalar* x=nullptr;
            EONSIM_PETSC(VecGetArrayWrite(probe.get(),&x));
            for(PetscInt i=begin;i<end;++i) x[i-begin]=std::sin(.731*(i+1));
            EONSIM_PETSC(VecRestoreArrayWrite(probe.get(),&x));
            sample(b,c,h,p,false);
        }
    }

    static PetscReal length(Vec x) {
        PetscReal n;
        EONSIM_PETSC(VecNorm(x,NORM_2,&n));
        if(!std::isfinite(n)) throw std::runtime_error("nonfinite trace response probe");
        return n;
    }
    std::pair<KSPConvergedReason,double> solve_response(bool reference=true) {
        const auto size=length(load.get());
        EONSIM_PETSC(VecSet(rhs.get(),0.));
        const PetscScalar* src=nullptr;
        PetscScalar* dst=nullptr;
        EONSIM_PETSC(VecGetArrayRead(load.get(),&src));
        EONSIM_PETSC(VecGetArray(rhs.get(),&dst));
        for(std::size_t i=0;i<offsets.size();++i) dst[offsets[i]]=src[i];
        EONSIM_PETSC(VecRestoreArray(rhs.get(),&dst));
        EONSIM_PETSC(VecRestoreArrayRead(load.get(),&src));
        EONSIM_PETSC(VecSet(solution.get(),0.));
        // The diagnostic reference must not change the production fit. Only
        // tighten rtol for the independent check, then restore the user's KSP.
        PetscReal tol=0.,atol=0.,dtol=0.;
        PetscInt maxit=0;
        EONSIM_PETSC(KSPGetTolerances(auxiliary.get(),&tol,&atol,&dtol,&maxit));
        const bool tighten=(model||audit_interval)&&reference&&tol>1.e-9;
        if(tighten) EONSIM_PETSC(KSPSetTolerances(auxiliary.get(),1.e-9,atol,dtol,maxit));
        EONSIM_PETSC(KSPSolve(auxiliary.get(),rhs.get(),solution.get()));
        if(tighten) EONSIM_PETSC(KSPSetTolerances(auxiliary.get(),tol,atol,dtol,maxit));
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetConvergedReason(auxiliary.get(),&reason));
        EONSIM_PETSC(MatMult(structure.get(),solution.get(),residual.get()));
        EONSIM_PETSC(VecAXPY(residual.get(),-1.,rhs.get()));
        const auto relative=length(residual.get())/std::max(size,1.e-30);
        // Neither a small projected residual nor reaching the iteration limit
        // guarantees a useful structural response. Refuse unverified probes.
        const auto gate=report&&reference?1.e-8:std::clamp(10.*static_cast<double>(tol),1.e-10,1.e-3);
        common_check(comm,reason>0&&relative<=gate,
                     "inaccurate structural inverse for the interface response; check -trace_response_ settings");
        EONSIM_PETSC(VecGetArrayRead(solution.get(),&src));
        EONSIM_PETSC(VecGetArrayWrite(exact.get(),&dst));
        for(std::size_t i=0;i<offsets.size();++i) dst[i]=src[offsets[i]];
        EONSIM_PETSC(VecRestoreArrayWrite(exact.get(),&dst));
        EONSIM_PETSC(VecRestoreArrayRead(solution.get(),&src));
        return {reason,relative};
    }
    void sample(Mat b,Mat c,Mat h,Mat p,bool train) {
        EONSIM_PETSC(MatMult(b,probe.get(),load.get()));
        const auto size=length(load.get());
        const auto [reason,relative]=solve_response();
        EONSIM_PETSC(MatMult(h,load.get(),error.get()));
        EONSIM_PETSC(VecAYPX(error.get(),-1.,exact.get()));
        if(train&&coarse&&size>1.e-30) {
            // H = H0 + t u^T matches R S^-1 R^T on u = B 1 / ||B 1||.
            // The corresponding pressure matrix is P0 - d v^T.
            EONSIM_PETSC(VecCopy(load.get(),u.get()));
            EONSIM_PETSC(VecScale(u.get(),1./size));
            EONSIM_PETSC(VecCopy(error.get(),t.get()));
            EONSIM_PETSC(VecScale(t.get(),1./size));
            EONSIM_PETSC(MatMult(c,t.get(),d.get()));
            EONSIM_PETSC(MatMultTranspose(b,u.get(),v.get()));
            active=true;
        }
        if(!report) return;
        Vector ref,tmp;
        EONSIM_PETSC(VecDuplicate(probe.get(),ref.put()));
        EONSIM_PETSC(VecDuplicate(probe.get(),tmp.put()));
        EONSIM_PETSC(MatMult(p,probe.get(),ref.get()));
        EONSIM_PETSC(MatMult(c,error.get(),tmp.get()));
        EONSIM_PETSC(VecAXPY(ref.get(),-1.,tmp.get()));
        const auto initial=length(tmp.get());
        if(active) {
            PetscScalar dot;
            EONSIM_PETSC(VecDot(u.get(),load.get(),&dot));
            EONSIM_PETSC(VecAXPY(error.get(),-dot,t.get()));
            EONSIM_PETSC(MatMult(c,error.get(),tmp.get()));
        }
        const auto diff=length(tmp.get()),pressure=std::max(length(ref.get()),1.e-30);
        EONSIM_PETSC(MatMult(c,exact.get(),tmp.get()));
        const auto interface=std::max(length(tmp.get()),1.e-30);
        // Diagnostic only. Fit a positive scalar impedance to the *unscaled*
        // nodal interface term on this probe. Keep the out-of-sample response
        // separate: per-direction fits cannot be used as a fixed linear PC.
        Vector nodal;
        EONSIM_PETSC(VecDuplicate(load.get(),nodal.put()));
        EONSIM_PETSC(MatMult(h,load.get(),nodal.get()));
        EONSIM_PETSC(MatMult(c,nodal.get(),ref.get()));
        EONSIM_PETSC(VecScale(ref.get(),impedance));
        PetscScalar xy=0.,xx=0.;
        EONSIM_PETSC(VecDot(ref.get(),tmp.get(),&xy));
        EONSIM_PETSC(VecDot(ref.get(),ref.get(),&xx));
        const bool fit=xx>0.&&xy>0.&&std::isfinite(xx/xy)&&std::isfinite(xy/xx);
        if(fit) EONSIM_PETSC(VecAXPY(tmp.get(),-xy/xx,ref.get()));
        const auto fit_error=fit?length(tmp.get())/interface:-1.;
        const auto wall=length(error.get())/std::max(length(exact.get()),1.e-30);
        EONSIM_PETSC(PetscPrintf(comm,"trace_response generation=%" PetscInt_FMT
            " probe=%s impedance=%.12g active=%d reason=%d solve_rel=%.12g h_rel=%.12g"
            " interface_rel=%.12g initial_schur_rel=%.12g schur_rel=%.12g"
            " fit_impedance=%.12g fit_interface_rel=%.12g\n",
            generation,train?"constant":"independent",impedance,int(active),int(reason),relative,
            wall,diff/interface,initial/pressure,diff/pressure,fit?xx/xy:-1.,fit_error));
    }

    static PetscErrorCode local_dot(Vec a,Vec b,PetscScalar& result) {
        const PetscScalar *x=nullptr,*y=nullptr;
        PetscInt n=0,m=0;
        result=0.;
        if(VecGetLocalSize(a,&n)||VecGetLocalSize(b,&m)||n!=m) return PETSC_ERR_ARG_SIZ;
        auto status=VecGetArrayRead(a,&x);
        if(status) return status;
        status=VecGetArrayRead(b,&y);
        if(!status) {
            for(PetscInt i=0;i<n;++i) result+=x[i]*y[i];
            status=VecRestoreArrayRead(b,&y);
        }
        const auto restore=VecRestoreArrayRead(a,&x);
        return status?status:restore;
    }
    // PCApply may return success and flag a failure on just one owner.
    // Include the failure vote in the moment reduction so no peer will
    // accept a partial pressure response or enter the next solve alone.
    PetscErrorCode moment(PC pc,Vec y,PetscErrorCode status,PetscScalar shift,PetscScalar& result) {
        PetscFunctionBeginUser;
        PCFailedReason failure=PC_NOERROR;
        PetscScalar local[2]{},global[2]{};
        if(status||PCGetFailedReason(pc,&failure)||failure!=PC_NOERROR||
           local_dot(v.get(),y,local[0])) local[1]=1.;
        local[0]-=shift;
        PetscCallMPI(MPI_Allreduce(local,global,2,MPIU_SCALAR,MPI_SUM,comm));
        PetscCheck(global[1]==0.,comm,PETSC_ERR_LIB,"Failed pressure PC or invalid trace response vectors");
        PetscCheck(std::isfinite(global[0]),comm,PETSC_ERR_FP,"nonfinite pressure response");
        result=global[0];
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    static PetscErrorCode correct(KSP pressure,Vec rhs,Vec y,void* raw) {
        PetscFunctionBeginUser;
        auto& s=*static_cast<TraceResponse*>(raw);
        if(s.delta.policy.pressure) PetscCall(s.delta.apply(rhs,y));
        if(s.shared&&s.shared->dim) {
            PC pc=nullptr;
            PetscCall(KSPGetPC(pressure,&pc));
            PetscCall(s.shared->correct(pc,y,true));
        }
        if(s.request_load) {
            // The solver can converge in fewer corrections than the
            // history size. Do not score a load about to enter training.
            const bool in_training=s.model&&s.model->opt.history&&s.model->collected>0&&
                s.model->collected<static_cast<int>(s.model->previous.size());
            if(!in_training) {
                PetscCall(VecCopy(rhs,s.measured_load.get()));
                if(s.measured_output.get()) PetscCall(VecCopy(y,s.measured_output.get()));
            }
            s.request_load=false;
            s.have_load=!in_training;
        }
        if(s.model) {
            PetscCall(s.model->observe(rhs));
            PC pressure_pc=nullptr;
            PetscCall(KSPGetPC(pressure,&pressure_pc));
            PetscCall(s.model->wood.correct(pressure_pc,y));
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        if(!s.active) PetscFunctionReturn(PETSC_SUCCESS);
        PC pc=nullptr;
        PetscCall(KSPGetPC(pressure,&pc));
        // y=Q b0, b=b0-d u^T r_s. Fuse v^T y and u^T r_s into one
        // collective. C is independent of B^T even for a single trace DOF.
        PetscScalar delta=0.;
        PetscCall(s.moment(pc,y,s.force_status,s.local_force,delta));
        s.local_force=0.;
        s.force_status=PETSC_SUCCESS;
        // Q is the existing USER preconditioner. Build Qd once after its
        // first physical solve on the updated matrix, never form a dense P.
        if(!s.prepared) {
            const auto status=PCApply(pc,s.d.get(),s.qd.get());
            PetscScalar dot;
            PetscCall(s.moment(pc,s.qd.get(),status,0.,dot));
            s.denominator=1.-dot;
            PetscCheck(std::abs(s.denominator)>std::sqrt(std::numeric_limits<PetscReal>::epsilon()),
                       s.comm,PETSC_ERR_FP,"unstable pressure response denominator");
            s.prepared=true;
        }
        PetscCall(VecAXPY(y,delta/s.denominator,s.qd.get()));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    static void bind(KSP sub,const Handle& owner) {
        if(!owner||(!owner->shared&&!owner->delta.policy.pressure&&!owner->audit_interval&&!owner->coarse&&(!owner->model||(!owner->model->opt.keep&&!owner->model->opt.history&&!owner->report)))) return;
        if(owner->delta.policy.pressure||owner->delta.policy.errors) owner->delta.pressure=sub;
        PetscOwner<PetscContainer,PetscContainerDestroy> holder;
        EONSIM_PETSC(PetscContainerCreate(owner->comm,holder.put()));
        auto ref=std::make_unique<Handle>(owner);
        EONSIM_PETSC(PetscContainerSetPointer(holder.get(),ref.get()));
        EONSIM_PETSC(PetscContainerSetUserDestroy(holder.get(),[](void* p)->PetscErrorCode {
            delete static_cast<Handle*>(p);
            return PETSC_SUCCESS;
        }));
        ref.release();
        EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(sub),"EONSimTraceResponse",
                                     reinterpret_cast<PetscObject>(holder.get())));
        EONSIM_PETSC(KSPSetPostSolve(sub,correct,owner.get()));
    }
};
} // namespace eonsim::pc_detail
