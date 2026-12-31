#pragma once
// Included by pc_workspace.cpp after its private NodalSchur definition.
// The retained velocity, pressure and interface matrices stay untouched
// until an update is accepted. Never modify a preconditioner inside Arnoldi.
struct SelectiveRefresh {
    using Vector=TraceResponse::Vector;
    std::shared_ptr<NodalSchur> old;
    NodalSchur probe;
    Vector bq,hbq,tmp,current,change;
    PetscInt index=0,age=0,since_probe=0;
    PetscObjectState pattern=0;
    PetscObjectId id=0;

    SelectiveRefresh(const PcBlock& node,const std::shared_ptr<NodalSchur>& state,Mat root)
        :old(state),probe(state->comm,node,nullptr) {
        probe.native=old->native;
        EONSIM_PETSC(MatGetNonzeroState(root,&pattern));
        EONSIM_PETSC(PetscObjectGetId((PetscObject)root,&id));
        auto& delta=old->response->delta;
        if(!delta.policy.pressure) return;
        if(delta.policy.output_monitor)
            common_check(state->comm,!state->low_order.scale&&!state->native&&!state->velocity.adaptive,
                         "output monitoring needs the full AIJ nodal pressure approximation");
        delta.allocate(state->p.get());
        EONSIM_PETSC(MatCreateVecs(state->b.get(),tmp.put(),bq.put()));
        EONSIM_PETSC(VecDuplicate(bq.get(),hbq.put()));
        EONSIM_PETSC(VecDuplicate(tmp.get(),current.put()));
        EONSIM_PETSC(VecDuplicate(tmp.get(),change.put()));
    }

    // Evaluate D-C H B at the current velocity nodes. Keep the old trace
    // contribution in both actions; C and B are extracted independently.
    void difference(Vec q,Vec diff) {
        if(probe.velocity.defect) EONSIM_PETSC(MatMult(probe.hb.get(),q,hbq.get()));
        else {
            EONSIM_PETSC(MatMult(probe.b.get(),q,bq.get()));
            EONSIM_PETSC(MatMult(probe.h.get(),bq.get(),hbq.get()));
        }
        EONSIM_PETSC(MatMult(probe.c.get(),hbq.get(),tmp.get()));
        EONSIM_PETSC(MatMult(probe.d.get(),q,current.get()));
        EONSIM_PETSC(VecAXPY(current.get(),-1.,tmp.get()));
        EONSIM_PETSC(MatMult(old->trace->chb.get(),q,tmp.get()));
        EONSIM_PETSC(VecAXPY(current.get(),-1.,tmp.get()));
        EONSIM_PETSC(MatMult(old->p.get(),q,diff));
        EONSIM_PETSC(VecAYPX(diff,-1.,current.get()));
    }

    double monitored_drift(const SchurDelta& delta) {
        difference(delta.monitor.get(),change.get());
        EONSIM_PETSC(VecSet(tmp.get(),0.));
        delta.action(delta.monitor.get(),tmp.get());
        EONSIM_PETSC(VecAXPY(change.get(),-1.,tmp.get()));
        const double scale=TraceResponse::length(current.get());
        return scale>1.e-30?TraceResponse::length(change.get())/scale:-1.;
    }

    // Both trees extract the same immutable graph. Preserve the original
    // PETSc objects, including the borrowed HB used in back substitution.
    void commit_probe() {
        EONSIM_PETSC(MatCopy(probe.b.get(),old->b.get(),SAME_NONZERO_PATTERN));
        EONSIM_PETSC(MatCopy(probe.c.get(),old->c.get(),SAME_NONZERO_PATTERN));
        EONSIM_PETSC(MatCopy(probe.d.get(),old->d.get(),SAME_NONZERO_PATTERN));
        EONSIM_PETSC(MatCopy(probe.h.get(),old->h.get(),SAME_NONZERO_PATTERN));
        if(probe.velocity.defect)
            EONSIM_PETSC(MatCopy(probe.hb.get(),old->hb.get(),SAME_NONZERO_PATTERN));
        else old->update_backsolve();
        EONSIM_PETSC(MatMatMult(old->c.get(),old->hb.get(),MAT_REUSE_MATRIX,PETSC_DEFAULT,old->chb.put()));
        old->compose(false);
    }

    void advance(Mat j,bool full) {
        auto& response=*old->response;
        auto& delta=response.delta;
        const auto& opt=delta.policy;
        delta.used_monitor=false;
        ++index;
        if(full) {
            delta.dim=delta.seen=delta.count=delta.next=0;
            age=since_probe=0;
            if(response.refresh_children) response.refresh_children(j,true);
            if(opt.report) EONSIM_PETSC(PetscPrintf(old->comm,
                "selective_refresh correction=%" PetscInt_FMT " kind=parent pressure_interval=%" PetscInt_FMT
                " solid_interval=%" PetscInt_FMT " ale_interval=%" PetscInt_FMT " rank_limit=%" PetscInt_FMT
                " velocity_interval=%" PetscInt_FMT "\n",
                index,opt.pressure,opt.solid,opt.mesh,opt.rank,opt.velocity));
            return;
        }
        PetscObjectState graph;
        PetscObjectId object;
        EONSIM_PETSC(MatGetNonzeroState(j,&graph));
        EONSIM_PETSC(PetscObjectGetId((PetscObject)j,&object));
        common_check(old->comm,graph==pattern&&object==id&&(!opt.pressure||delta.pressure),
                     "independent update requires a stable tangent graph and the original pressure solver");
        if(response.refresh_children) response.refresh_children(j,false);
        const bool sample=delta.seen>0;
        delta.seen=0;
        if(!opt.pressure) return;
        ++age;
        ++since_probe;
        const bool forced=opt.limit&&age>=opt.limit;
        if(!forced&&since_probe<opt.pressure) return;
        since_probe=0;
        const auto start=MPI_Wtime();
        PC pc;
        EONSIM_PETSC(KSPGetPC(delta.pressure,&pc));
        Mat pre=nullptr;
        EONSIM_PETSC(PCGetOperators(pc,nullptr,&pre));
        common_check(old->comm,pre==old->p.get(),"pressure solver lost its USER matrix");
        double drift=-1.,after_fit=-1.,inverse_seconds=0.;
        bool rebuild=true,failed=false;
        const auto previous=age;
        if(!forced&&(opt.tolerance||opt.rank)) {
            probe.extract_inverse(j,!probe.b.get(),false,&inverse_seconds);
            if(probe.velocity.defect) probe.update_backsolve();
            if(sample&&opt.tolerance) {
                delta.used_monitor=true;
                drift=monitored_drift(delta);
                if(std::isfinite(drift)&&drift>=0.&&drift<=opt.tolerance) rebuild=false;
            }
            if(rebuild&&opt.rank&&(!opt.tolerance||drift>opt.tolerance)) {
                const int ok=delta.fit(pc,[&](Vec q,Vec y){difference(q,y);});
                int all=0;
                EONSIM_PETSC(MPI_Allreduce(&ok,&all,1,MPI_INT,MPI_MIN,old->comm));
                failed=!all;
                // A well-conditioned fit can still miss the direction that
                // triggered it. Test the held-out RHS before accepting Z.
                if(!failed&&opt.tolerance) {
                    after_fit=monitored_drift(delta);
                    failed=!(after_fit>=0.&&after_fit<=opt.tolerance);
                }
                rebuild=failed;
            }
        }
        const double checked=MPI_Wtime();
        double assembled=checked;
        const bool reuse_probe=rebuild&&!forced&&opt.output_monitor;
        if(rebuild) {
            delta.dim=0;
            if(reuse_probe) commit_probe();
            else old->update_matrix(j,false,true,false,&inverse_seconds);
            assembled=MPI_Wtime();
            ++old->revision;
            EONSIM_PETSC(PCSetReusePreconditioner(pc,PETSC_FALSE));
            EONSIM_PETSC(PCSetUp(pc));
            age=0;
        }
        if(opt.report) EONSIM_PETSC(PetscPrintf(old->comm,
            "selective_refresh correction=%" PetscInt_FMT " age=%" PetscInt_FMT
            " kind=%s drift=%.10g rank=%d rcond=%.10g fallback=%d seconds=%.10g after_fit=%.10g"
            " output_monitor=%d forced=%d reuse_probe=%d probe_s=%.10g numeric_s=%.10g pressure_pc_s=%.10g inverse_s=%.10g\n",
            index,previous,rebuild?"pressure":(opt.tolerance&&drift>=0.&&drift<=opt.tolerance?"retain":"delta"),
            drift,delta.dim,delta.dim?delta.rcond:0.,int(failed),MPI_Wtime()-start,after_fit,
            int(opt.output_monitor),int(forced),int(reuse_probe),checked-start,assembled-checked,
            rebuild?MPI_Wtime()-assembled:0.,inverse_seconds));
    }
};
