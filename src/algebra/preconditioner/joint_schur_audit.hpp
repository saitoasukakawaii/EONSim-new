#pragma once
// Included inside eonsim::pc_detail after NodalSchur and FullSchurReference.
// Dedicated PackSolo replay. No candidate matrix or solution enters the live
// pressure KSP. The retained gains G, the current tangent J and q are common
// to all candidates. In particular G is not re-fitted on a Wj trajectory.
struct JointSchurAudit {
    using Vector=TraceResponse::Vector;
    using Matrix=FullSchurReference::Matrix;
    using Actions=std::array<Vector,5>;
    static constexpr double omega=.4;
    int mode=0;
    bool enabled() const { return mode!=0; }
    bool lumped() const { return mode==2; }

    void read(const NodalSchur& fresh,const FullSchurReference& ref) {
        char option[32]{};
        PetscBool present=PETSC_FALSE;
        const bool ok=!PetscOptionsGetString(nullptr,nullptr,"-eon_joint_audit",option,sizeof(option),&present);
        const std::string choice=option;
        mode=!ok?-1:!present?0:choice=="defect"?1:choice=="lump"?2:-1;
        int lo,hi;
        EONSIM_PETSC(MPI_Allreduce(&mode,&lo,1,MPI_INT,MPI_MIN,fresh.comm));
        EONSIM_PETSC(MPI_Allreduce(&mode,&hi,1,MPI_INT,MPI_MAX,fresh.comm));
        if(lo<0||lo!=hi) throw std::runtime_error("-eon_joint_audit requires unanimous defect or lump");
        if(enabled()) common_check(fresh.comm,ref.interval>0&&!fresh.native&&!fresh.velocity.lump&&
            !fresh.velocity.defect&&!fresh.low_order.scale,
            "Joint audit requires a positive full Schur interval, AIJ and baseline nodal velocity");
    }

    // Return C_v X q for unmodified, full and half velocity weights. Use
    // the same stencil restriction and row clipping as production. Halve
    // the lump parameter before inversion, not the resulting correction.
    void velocities(Mat root,NodalSchur& fresh,Mat velocity,Vec q,Actions& result) const {
        for(int k=0;k<3;++k) EONSIM_PETSC(VecDuplicate(q,result[k].put()));
        EONSIM_PETSC(MatMult(fresh.chb.get(),q,result[0].get()));
        Vector x;
        EONSIM_PETSC(MatCreateVecs(fresh.h.get(),x.put(),nullptr));
        if(lumped()) {
            Vector bq;
            EONSIM_PETSC(VecDuplicate(x.get(),bq.put()));
            EONSIM_PETSC(MatMult(fresh.b.get(),q,bq.get()));
            // Only the private audit tree is writable. Restore its baseline
            // inverse before returning, including explicitly stored zeros.
            for(int k=1;k<=2;++k) {
                fresh.velocity.lump=.25/k;
                fresh.update_inverse(root);
                EONSIM_PETSC(MatMult(fresh.h.get(),bq.get(),x.get()));
                EONSIM_PETSC(MatMult(fresh.c.get(),x.get(),result[k].get()));
            }
            fresh.velocity.lump=0.;
            fresh.update_inverse(root);
        } else {
            SchurVelocity masked;
            EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(velocity)));
            *masked.a.put()=velocity;
            Matrix hb;
            EONSIM_PETSC(MatDuplicate(fresh.hb.get(),MAT_DO_NOT_COPY_VALUES,hb.put()));
            for(int k=1;k<=2;++k) {
                masked.defect=masked.omega=.5/k;
                EONSIM_PETSC(MatCopy(fresh.hb.get(),hb.get(),SAME_NONZERO_PATTERN));
                masked.correct(fresh.h.get(),hb.get());
                EONSIM_PETSC(MatMult(hb.get(),q,x.get()));
                EONSIM_PETSC(MatMult(fresh.c.get(),x.get(),result[k].get()));
            }
        }
    }

    // Matrix-free evaluation of C_g G D_g R p_j(I-omega K D) R^T B_g q.
    // Lifting the load to the whole structure keeps all interior paths.
    static void walls(const TraceResponse& live,NodalSchur& fresh,TraceResponse& audit,
                      Vec q,Actions& result) {
        auto& trace=*fresh.trace;
        Mat k=audit.structure.get();
        WallInverse inverse;
        Mat d=inverse.update(k,live.wall_groups);
        Matrix h;
        EONSIM_PETSC(MatDuplicate(trace.h.get(),MAT_COPY_VALUES,h.put()));
        if(live.model) live.model->groups.apply(h.get(),live.model->gains);
        else EONSIM_PETSC(MatScale(h.get(),1./live.impedance));

        PetscInt first;
        EONSIM_PETSC(VecGetOwnershipRange(audit.rhs.get(),&first,nullptr));
        auto rows=live.offsets;
        for(auto& i:rows) i+=first;
        PetscOwner<IS,ISDestroy> restriction;
        EONSIM_PETSC(ISCreateGeneral(live.comm,static_cast<PetscInt>(rows.size()),rows.data(),
                                    PETSC_COPY_VALUES,restriction.put()));
        EONSIM_PETSC(MatMult(trace.b.get(),q,audit.load.get()));
        Vec rhs=audit.rhs.get(),z=audit.solution.get(),r=audit.residual.get();
        Vector dz;
        EONSIM_PETSC(VecDuplicate(z,dz.put()));
        EONSIM_PETSC(VecSet(rhs,0.));
        EONSIM_PETSC(VecISCopy(rhs,restriction.get(),SCATTER_FORWARD,audit.load.get()));
        EONSIM_PETSC(VecCopy(rhs,z));
        auto project=[&](int j,Vec load) {
            EONSIM_PETSC(MatMult(h.get(),load,audit.error.get()));
            EONSIM_PETSC(VecDuplicate(q,result[j].put()));
            EONSIM_PETSC(MatMult(trace.c.get(),audit.error.get(),result[j].get()));
        };
        project(0,audit.load.get());
        // Production W1 uses K_gg D_g. Apply that restriction explicitly
        // even if only a subset of a node's components is on the trace.
        EONSIM_PETSC(MatMult(trace.h.get(),audit.load.get(),audit.t.get()));
        EONSIM_PETSC(VecSet(dz.get(),0.));
        EONSIM_PETSC(VecISCopy(dz.get(),restriction.get(),SCATTER_FORWARD,audit.t.get()));
        EONSIM_PETSC(MatMult(k,dz.get(),r));
        EONSIM_PETSC(VecISCopy(r,restriction.get(),SCATTER_REVERSE,audit.u.get()));
        EONSIM_PETSC(VecAXPBY(audit.u.get(),1.+omega,-omega,audit.load.get()));
        project(1,audit.u.get());
        for(int j=1;j<=4;++j) {
            EONSIM_PETSC(MatMult(d,z,dz.get()));
            EONSIM_PETSC(MatMult(k,dz.get(),r));
            EONSIM_PETSC(VecAYPX(r,-1.,rhs));
            EONSIM_PETSC(VecAXPY(z,omega,r));
            if(j%2) continue;
            EONSIM_PETSC(VecISCopy(z,restriction.get(),SCATTER_REVERSE,audit.load.get()));
            project(j,audit.load.get());
        }
    }

    void sample(PetscInt id,PetscInt age,NodalSchur& retained,NodalSchur& fresh,
                TraceResponse& audit,FullSchurReference& coupled,Mat velocity) const {
        auto& live=*retained.response;
        MPI_Comm comm=live.comm;
        Vec q=audit.probe.get(); // already populated with deterministic mode 13
        if(!live.measured_output.get()) {
            common_check(comm,!live.shared&&!live.coarse&&!live.delta.policy.enabled()&&
                (!live.model||!live.model->opt.keep),
                "Joint audit needs a PackSolo baseline without low-rank or selective corrections");
            EONSIM_PETSC(VecDuplicate(q,live.measured_output.put()));
        }
        Mat root=coupled.current;
        coupled.current=nullptr;
        if(!root) return;
        const double start=MPI_Wtime();
        int have=int(live.have_load);
        EONSIM_PETSC(MPI_Allreduce(MPI_IN_PLACE,&have,1,MPI_INT,MPI_MIN,comm));
        const double output_norm=have?TraceResponse::length(live.measured_output.get()):0.;
        common_check(comm,std::isfinite(output_norm),"nonfinite pressure output in joint audit");
        const bool output=output_norm>1.e-30;
        if(output) EONSIM_PETSC(VecCopy(live.measured_output.get(),q));
        const char* probe=output?"output":"holdout";
        const double norm=TraceResponse::length(q);
        common_check(comm,norm>1.e-30&&std::isfinite(norm),"invalid joint Schur probe");
        EONSIM_PETSC(VecScale(q,1./norm));

        Vector held,exact;
        EONSIM_PETSC(VecDuplicate(q,held.put()));
        EONSIM_PETSC(VecDuplicate(q,exact.put()));
        EONSIM_PETSC(MatMult(retained.p.get(),q,held.get()));
        const auto ref=FullSchurReference::evaluate(comm,root,fresh.second_block.get(),
            fresh.d.get(),q,held.get(),nullptr,nullptr,coupled.scale,exact.get());
        double seconds=MPI_Wtime()-start;
        EONSIM_PETSC(MPI_Allreduce(MPI_IN_PLACE,&seconds,1,MPI_DOUBLE,MPI_MAX,comm));
        EONSIM_PETSC(PetscPrintf(comm,"joint_reference correction=%" PetscInt_FMT
            " probe=%s valid=%d status=%s reason=%d iterations=%" PetscInt_FMT
            " true_rel=%.15g reference=%.15g held_rel=%.15g seconds=%.12g"
            " source_correction=%" PetscInt_FMT " age=%" PetscInt_FMT " generation=%" PetscInt_FMT
            " output_norm=%.15g scaled=%d velocity=%s\n",id,probe,int(ref.valid),ref.status,
            ref.reason,ref.iterations,ref.true_rel,ref.reference,ref.schur_rel,seconds,
            output?id-1:0,age,retained.revision,output_norm,int(coupled.scale),lumped()?"lump":"defect"));
        if(!ref.valid) return; // no fallback reference and no unverified scores
        const auto& model=live.model;
        const int count=model?model->groups.count():1;
        for(int i=0;i<count;++i)
            EONSIM_PETSC(PetscPrintf(comm,"joint_impedance correction=%" PetscInt_FMT
                " component=%d gain=%.15g\n",id,i,model?model->gains.at(i):1./live.impedance));

        Actions v,w;
        velocities(root,fresh,velocity,q,v);
        walls(live,fresh,audit,q,w);
        Vector d,error;
        EONSIM_PETSC(VecDuplicate(q,d.put()));
        EONSIM_PETSC(VecDuplicate(q,error.put()));
        EONSIM_PETSC(MatMult(fresh.d.get(),q,d.get()));
        EONSIM_PETSC(VecAXPY(d.get(),-1.,exact.get()));
        double baseline=0.;
        auto compare=[&](const char* method,int k,int j,double blend) {
            EONSIM_PETSC(VecWAXPY(error.get(),-1.,v[k].get(),d.get()));
            EONSIM_PETSC(VecAXPY(error.get(),-blend,w[j].get()));
            if(blend!=1.) EONSIM_PETSC(VecAXPY(error.get(),blend-1.,w[0].get()));
            const double rel=TraceResponse::length(error.get())/ref.reference;
            if(!j&&!k) baseline=rel;
            const double gain=(baseline-rel)*(baseline+rel);
            common_check(comm,std::isfinite(rel)&&std::isfinite(gain),"nonfinite joint Schur score");
            EONSIM_PETSC(PetscPrintf(comm,"joint_schur correction=%" PetscInt_FMT
                " probe=%s method=%s valid=1 schur_rel=%.15g gain=%.15g"
                " velocity_weight=%.12g wall_steps=%d wall_weight=%.12g omega=%.12g\n",
                id,probe,method,rel,gain,k?(lumped()?.25:.5)/k:0.,j,j?blend:0.,omega));
        };
        compare("PackSolo",0,0,1.);
        compare("V",1,0,1.);
        compare("W1",0,1,1.);
        compare("W2",0,2,1.);
        compare("W4",0,4,1.);
        compare("VW1",1,1,1.);
        compare("VW2",1,2,1.);
        compare("VW4",1,4,1.);
        compare("VW1half",2,1,.5);
    }
};
