#pragma once
// Included after NodalSchur inside eonsim::pc_detail. M5 owns the physical
// sweep instead of asking multiplicative FieldSplit for complete block rows.
#include "split_products.hpp"
#include "split_coupling_halo.hpp"
#include "pressure_gmg.hpp"
#include "ale_components.hpp"
struct SplitSweep {
    using Matrix=PetscOwner<Mat,MatDestroy>;
    using Vector=PetscOwner<Vec,VecDestroy>;
    using Solver=PetscOwner<KSP,KSPDestroy>;
    static constexpr int inverse=16,pressure=17,count=18;
    static constexpr const char* names[count]={
        "velocity","up","us","ua","pu","pp","ps","pa",
        "su","sp","solid","sa","au","ap","as","ale","velocity_inverse","pressure"};
    struct Clock {
        PetscInt interval=0,limit=0,age=0;
        PetscReal tolerance=0;
        bool forced() const { return limit&&age>=limit; }
        bool due() const { return forced()||(interval&&age%interval==0); }
        bool accept(double drift) const { return forced()||!tolerance||drift>tolerance; }
    } clocks[count];
    MPI_Comm comm;
    Mat a[16]{},p[16]{},pre=nullptr;
    Matrix inverse_source;
    VelocityBlockIlu velocity_ilu;
    AleComponentsPC ale;
    PetscInt accel=0;
    LowerRow coupled[2];
    bool pair_halos=false;
    CouplingHalo pressure_rhs,pressure_columns;
    Vector trace_action,solid_pressure;
    SplitProbes probes;
    std::vector<PetscScalar> coupling_buffer;
    nonlinear_detail::FineJacobi smoother[4];
    unsigned long long fused_calls=0,probe_calls=0,smooth_calls[4]{};
    void prepare_probes(nonlinear_detail::NestProduct& graph) {
        unsigned due=0;
        for(int k=0;k<pressure;++k) {
            auto c=clocks[k];
            ++c.age;
            if(c.due()) due|=1u<<k;
        }
        if(due) ++probe_calls;
        probes.prepare(graph,due,p,inverse_source.get(),load_policy&&has_load);
    }
    // The pressure factor can outlive several separate updates of H, B, C,
    // D or the wall response. Keep exactly the inputs it last accepted.
    static constexpr int inputs[]={1,4,5,6,9,10,-1};
    Matrix snapshot[7];
    std::unique_ptr<NodalSchur> schur;
    TraceResponse::Handle response;
    Solver solve[4];
    Vector rhs[4],x[4],tmp[4],wall,work,previous;
    std::vector<PetscInt> rows[4],wall_offsets;
    PetscBool report=PETSC_FALSE;
    PetscInt sweeps=1;
    PetscBool load_policy=PETSC_FALSE;
    bool has_load=false,growth=false;
    PetscInt previous_its=0;
    Vector load[4],action[4];
    unsigned dirty=0,nonempty=0;
    PetscInt lag[4]{},held[4]{};
    double setup[4]{},apply_time[4]{},coupling_time=0;
    unsigned long long calls=0;
    void observe(Vec v,PetscInt its,double ratio) {
        const PetscScalar* src;
        EONSIM_PETSC(VecGetArrayRead(v,&src));
        if(accel&64) {
            std::copy_n(src,probes.load.size(),probes.load.data());
            probes.ready=0;
        }
        for(int i=0;i<4;++i) EONSIM_PETSC(gather(src,rows[i],load[i].get()));
        EONSIM_PETSC(VecRestoreArrayRead(v,&src));
        has_load=true;
        growth=previous_its>0&&(its>std::max(double(previous_its)+4,1.6*previous_its)||(ratio>=.9&&ratio<1.));
        previous_its=its;
    }
    std::uint64_t step=0;

    void policy() {
        PetscInt common=0;
        PetscReal tolerance=0.;
        bool valid=true;
        auto integer=[&](const std::string& name,PetscInt& value) {
            valid&=!PetscOptionsGetInt(nullptr,nullptr,name.c_str(),&value,nullptr)&&value>=0;
        };
        auto real=[&](const std::string& name,PetscReal& value) {
            valid&=!PetscOptionsGetReal(nullptr,nullptr,name.c_str(),&value,nullptr)&&std::isfinite(value)&&value>=0;
        };
        integer("-eon_nest_sweeps",sweeps);
        integer("-eon_coupling_refresh_interval",common);
        real("-eon_coupling_refresh_tolerance",tolerance);
        PetscInt cap=0;
        integer("-eon_coupling_max_age",cap);
        valid&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_refresh_report",&report,nullptr);
        valid&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_load_refresh",&load_policy,nullptr);
        double local[3*count+7]{},lo[3*count+7],hi[3*count+7];
        local[3*count+2]=load_policy;
        for(int i=0;i<4;++i) {
            integer(std::string("-eon_")+(i==1?"pressure":names[5*i])+"_factor_lag",lag[i]);
            local[3*count+3+i]=lag[i];
        }
        for(int i=0;i<count;++i) {
            auto& c=clocks[i];
            if(i<16&&i%5) { c.interval=common; c.limit=cap; c.tolerance=tolerance; }
            const auto key=std::string("-eon_")+names[i];
            integer(key+"_refresh_interval",c.interval);
            integer(key+"_max_age",c.limit);
            real(key+"_refresh_tolerance",c.tolerance);
            valid&=(!c.tolerance||c.interval)&&(!c.limit||c.limit>=c.interval);
            local[3*i]=c.interval;
            local[3*i+1]=c.limit;
            local[3*i+2]=c.tolerance;
        }
        PetscBool adaptive=PETSC_FALSE;
        valid&=!PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_adaptive_pc",&adaptive,nullptr);
        for(const auto& c:clocks) valid&=adaptive||(!c.interval&&!c.limit);
        local[3*count]=report;
        local[3*count+1]=valid?sweeps:-1;
        collective::check(comm,MPI_Allreduce(local,lo,3*count+7,MPI_DOUBLE,MPI_MIN,comm));
        collective::check(comm,MPI_Allreduce(local,hi,3*count+7,MPI_DOUBLE,MPI_MAX,comm));
        common_check(comm,std::equal(std::begin(lo),std::end(lo),hi)&&lo[3*count+1]>=1&&sweeps<=2,
            "M5 requires consistent refresh periods, adaptive PC for local updates, nonnegative tolerances with intervals, max_age >= interval or 0, and 1 or 2 sweeps");
    }

    // AIJ duplicates preserve the compressed column order and off-rank map.
    // Compare retained coefficients themselves, including sign changes.
    static void distance(Mat live,Mat old,double* pair) {
        auto sum=[&](Mat left,Mat right) {
            const PetscScalar *v,*w;
            MatInfo info{};
            EONSIM_PETSC(MatGetInfo(left,MAT_LOCAL,&info));
            EONSIM_PETSC(MatSeqAIJGetArrayRead(left,&v));
            EONSIM_PETSC(MatSeqAIJGetArrayRead(right,&w));
            for(std::size_t j=0;j<static_cast<std::size_t>(info.nz_used);++j) {
                const double diff=v[j]-w[j];
                pair[0]+=diff*diff;
                pair[1]+=v[j]*v[j];
            }
            EONSIM_PETSC(MatSeqAIJRestoreArrayRead(right,&w));
            EONSIM_PETSC(MatSeqAIJRestoreArrayRead(left,&v));
        };
        PetscBool dist;
        EONSIM_PETSC(PetscObjectTypeCompare((PetscObject)live,MATMPIAIJ,&dist));
        if(!dist) return sum(live,old);
        Mat l,r,gl,gr;
        EONSIM_PETSC(MatMPIAIJGetSeqAIJ(live,&l,&gl,nullptr));
        EONSIM_PETSC(MatMPIAIJGetSeqAIJ(old,&r,&gr,nullptr));
        sum(l,r);
        sum(gl,gr);
    }
    static double relative(const double* pair) {
        if(!std::isfinite(pair[0])||!std::isfinite(pair[1]))
            throw std::runtime_error("Nonfinite M5 refresh statistic");
        return std::sqrt(pair[0]/std::max(1.e-60,pair[1]));
    }
    Mat input(int index) const {
        return inputs[index]<0?schur->h.get():p[inputs[index]];
    }
    static constexpr unsigned input_bit(int k) {
        return 1u<<(inputs[k]<0?inverse:inputs[k]);
    }
    void remember() {
        if(!clocks[pressure].tolerance) return;
        for(int k=0;k<7;++k) {
            if(!snapshot[k].get()) EONSIM_PETSC(MatDuplicate(input(k),MAT_COPY_VALUES,snapshot[k].put()));
            else if(dirty&input_bit(k))
                EONSIM_PETSC(MatCopy(input(k),snapshot[k].get(),SAME_NONZERO_PATTERN));
        }
    }
    void rebuild(int field) {
        const auto start=MPI_Wtime();
        auto child=solve[field].get();
        Mat op=field==1?schur->p.get():p[5*field];
        if(field==0) velocity_ilu.rebuild();
        if(field==3) ale.rebuild();
        EONSIM_PETSC(KSPSetReusePreconditioner(child,PETSC_FALSE));
        EONSIM_PETSC(KSPSetOperators(child,op,op));
        EONSIM_PETSC(KSPSetUp(child));
        held[field]=0;
        smoother[field].active=false;
        setup[field]=MPI_Wtime()-start;
    }
    void advance(bool full,bool startup) {
        ++step;
        const auto start=report?MPI_Wtime():0.;
        double metrics[4*pressure+4]{};
        for(int i=0;i<4;++i) metrics[4*pressure+i]=setup[i];
        bool sample=false;
        constexpr unsigned all=(1u<<count)-1;
        if(startup&&step==1) {
            // The exact same tangent already initialized all block snapshots.
            for(int i=0;i<4;++i) rebuild(i);
            if(report) EONSIM_PETSC(PetscPrintf(comm,
                "nest_refresh correction=%llu parent=1 probed=%u mask=%u pressure_drift=0 seconds=%.12g\n",
                static_cast<unsigned long long>(step),all,all,MPI_Wtime()-start));
            return;
        }
        unsigned mask=0,probed=0,changed=0,forced=0,rebuilt=0;
        for(auto& c:clocks) ++c.age;
        for(int k=0;k<pressure;++k) if(full||clocks[k].due()) {
            sample=true;
            Mat live=k==inverse?a[0]:a[k],old=k==inverse?inverse_source.get():p[k];
            if(probes.ready&(1u<<k)) {
                std::copy_n(probes.result[k],full?2:4,metrics+4*k);
                continue;
            }
            distance(live,old,metrics+4*k);
            if(load_policy&&has_load&&!full&&(nonempty&(1u<<(k%16)))) {
                const int row=(k%16)/4;
                Vec w=action[row].get(),d=tmp[row].get(),v=load[k%4].get();
                EONSIM_PETSC(MatMult(live,v,w));
                EONSIM_PETSC(MatMult(old,v,d));
                const PetscScalar *l,*r;
                PetscInt n;
                EONSIM_PETSC(VecGetLocalSize(w,&n));
                EONSIM_PETSC(VecGetArrayRead(w,&l));
                EONSIM_PETSC(VecGetArrayRead(d,&r));
                for(PetscInt i=0;i<n;++i) {
                    const double diff=l[i]-r[i];
                    metrics[4*k+2]+=diff*diff;
                    metrics[4*k+3]+=l[i]*l[i];
                }
                EONSIM_PETSC(VecRestoreArrayRead(d,&r));
                EONSIM_PETSC(VecRestoreArrayRead(w,&l));
            }
        }
        probes.ready=0;
        if(sample) collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,metrics,4*pressure+4,MPI_DOUBLE,MPI_SUM,comm));
        for(int k=0;k<pressure;++k) {
            auto& c=clocks[k];
            if(!full&&!c.due()) continue;
            probed|=1u<<k;
            if(c.forced()) forced|=1u<<k;
            const double drift=relative(metrics+4*k),action_drift=relative(metrics+4*k+2);
            const double* costs=metrics+4*pressure;
            const bool expensive=k<16&&!(k%5)&&costs[k/5]>.45*(costs[0]+costs[1]+costs[2]+costs[3]);
            const double factor=!load_policy?1.:growth?2.:expensive?.75:1.;
            if(report&&c.tolerance) EONSIM_PETSC(PetscPrintf(comm,
                "nest_probe item=%d age=%d drift=%.10g load=%.10g multiplier=%.3g\n",
                k,int(c.age),drift,action_drift,factor));
            if(!full&&!c.accept(factor*std::max(drift,action_drift))) continue;
            c.age=0;
            mask|=1u<<k;
            // A scheduled check may accept the current snapshot unchanged.
            if(metrics[4*k]==0.) continue;
            changed|=1u<<k;
            if(k==inverse) {
                EONSIM_PETSC(MatCopy(a[0],inverse_source.get(),SAME_NONZERO_PATTERN));
                schur->update_inverse(a[0]);
            } else EONSIM_PETSC(MatCopy(a[k],p[k],SAME_NONZERO_PATTERN));
            if(k==15) ale.updated();
        }
        // MatCopy completes each affected leaf. Reassembling the parent walks
        // all sixteen leaves and spuriously invalidates retained child factors.
        if(accel&16) for(auto& row:coupled) row.refresh(changed);
        dirty|=changed;
        auto& c=clocks[pressure];
        double drift=0.;
        if(full||c.due()) {
            probed|=1u<<pressure;
            if(!full&&c.tolerance&&!c.forced()) {
                double diff[14]{};
                // dirty is collective and accumulates across rejected probes.
                // Preserve independent scales, but never rescan a clean leaf.
                int used=0;
                for(int k=0;k<7;++k) if(dirty&input_bit(k)) {
                    distance(input(k),snapshot[k].get(),diff+used);
                    used+=2;
                }
                if(used) collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,diff,used,MPI_DOUBLE,MPI_SUM,comm));
                // Separate scales keep a small pressure stabilization term
                // visible even beside a stiff structural tangent.
                for(int k=0;k<used;k+=2) drift=std::max(drift,relative(diff+k));
            }
            if(c.forced()) forced|=1u<<pressure;
            if(full||c.accept(drift*(load_policy&&growth?2.:1.))) {
                c.age=0;
                mask|=1u<<pressure;
                constexpr unsigned sources=(1u<<1)|(1u<<4)|(1u<<5)|(1u<<6)|(1u<<9)|(1u<<10)|(1u<<inverse);
                if((dirty&sources)||(full&&response)) {
                    schur->update_matrix(pre,false,false,true);
                    remember();
                    changed|=1u<<pressure;
                }
                dirty=0;
            }
        }
        if(pair_halos) {
            if(changed&((1u<<pressure)|(1u<<4))) pressure_rhs.refresh(comm,schur->trace->ch.get(),p[4]);
            if(changed&((1u<<1)|(1u<<9))) pressure_columns.refresh(comm,p[1],p[9]);
        }
        for(int field=0;field<4;++field) {
            const bool change=changed&(1u<<(field==1?pressure:5*field));
            // With startup tangent reuse disabled the first published matrix
            // can equal the snapshot even though no factor has been built.
            if(step==1||((change||held[field])&&(full||growth||++held[field]>lag[field]))) {
                rebuild(field);
                rebuilt|=1u<<field;
            }
            else {
                EONSIM_PETSC(KSPSetReusePreconditioner(solve[field].get(),PETSC_TRUE));
                if(change&&(accel&128)&&(field==1||field==3))
                    smoother[field].update(field==1?schur->p.get():p[15],x[field].get());
            }
        }
        if(report) EONSIM_PETSC(PetscPrintf(comm,
            "nest_refresh correction=%llu parent=%d probed=%u mask=%u pressure_drift=%.12g seconds=%.12g changed=%u factors=%u forced=%u growth=%d\n",
            static_cast<unsigned long long>(step),int(full),probed,mask,drift,MPI_Wtime()-start,changed,rebuilt,forced,int(growth)));
    }

    void initialize(MPI_Comm communicator,Mat exact,Mat retained,const PcBlock& plan,const SplitLeafSetup& configure) {
        comm=communicator;
        pre=retained;
        accel=nonlinear_detail::collective_kernels(comm);
        auto* graph=nonlinear_detail::NestProduct::find(exact);
        if(!graph) accel&=~(16|64);
        policy();
        const auto& fluid=plan.child("fluid");
        const auto& solid=plan.child("solid");
        const auto& pressure_field=fluid.child("pressure");
        const PcBlock* fields[]={&fluid.child("velocity"),&pressure_field,&solid,&plan.child("mesh")};
        const char* prefix[]={"fieldsplit_fluid_fieldsplit_velocity_","fieldsplit_fluid_fieldsplit_pressure_",
                              "fieldsplit_solid_","fieldsplit_mesh_"};
        response=TraceResponse::create(comm,plan);
        PetscBool projection=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nodal_pressure_projection",&projection,nullptr));
        common_check(comm,!projection&&!fluid.apply_nodal_velocity_inverse&&
            (!response||(!response->shared&&!response->audit_interval&&!response->delta.policy.rank)),
            "M5 requires separate velocity PC, no whole-matrix audit, shared basis, pressure projection or Schur delta rank");
        // The split controller owns the Schur clock and compares accepted
        // matrix snapshots. Do not attach the old AIJ sample recorder.
        if(response) response->delta.policy.pressure=0;
        for(int k=0;k<16;++k) {
            EONSIM_PETSC(MatNestGetSubMat(exact,k/4,k%4,&a[k]));
            EONSIM_PETSC(MatNestGetSubMat(pre,k/4,k%4,&p[k]));
            EONSIM_PETSC(MatCopy(a[k],p[k],SAME_NONZERO_PATTERN));
        }
        EONSIM_PETSC(MatAssemblyBegin(pre,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(pre,MAT_FINAL_ASSEMBLY));
        unsigned bits=0;
        for(int k=0;k<16;++k) {
            MatInfo info{};
            EONSIM_PETSC(MatGetInfo(a[k],MAT_LOCAL,&info));
            if(info.nz_used) bits|=1u<<k;
        }
        collective::check(comm,MPI_Allreduce(&bits,&nonempty,1,MPI_UNSIGNED,MPI_BOR,comm));
        EONSIM_PETSC(MatDuplicate(a[0],MAT_COPY_VALUES,inverse_source.put()));
        schur=std::make_unique<NodalSchur>(comm,fluid,response);
        // The native sweep applies H and B separately and only snapshots H for drift.
        common_check(comm,!schur->velocity.defect,"velocity defect requires the assembled HB path");
        schur->native=[this](PcSchurUpdates::Leaf leaf) {
            constexpr int location[]={0,1,4,5,10,15};
            return p[location[static_cast<int>(leaf)]];
        };
        auto& trace=*schur->trace;
        trace.split_trace=true;
        std::vector<PetscInt> restriction;
        bool valid=true;
        for(auto row:fluid.trace_rows) {
            const auto it=std::lower_bound(solid.root_rows.begin(),solid.root_rows.end(),row);
            if(it==solid.root_rows.end()||*it!=row) { valid=false; continue; }
            restriction.push_back(solid.begin+(it-solid.root_rows.begin()));
            wall_offsets.push_back(row-plan.begin);
        }
        common_check(comm,valid,"M5 interface is not a subset of solid rows");
        trace.first_block={};
        trace.second_block={};
        EONSIM_PETSC(ISCreateGeneral(comm,restriction.size(),restriction.data(),PETSC_COPY_VALUES,trace.first_block.put()));
        EONSIM_PETSC(ISCreateStride(comm,pressure_field.root_rows.size(),pressure_field.begin,1,trace.second_block.put()));
        schur->update(pre);
        remember();
        EONSIM_PETSC(MatCreateVecs(trace.h.get(),wall.put(),nullptr));
        for(int i=0;i<4;++i) {
            for(auto id:fields[i]->root_rows) rows[i].push_back(id-plan.begin);
            EONSIM_PETSC(MatCreateVecs(p[5*i],x[i].put(),rhs[i].put()));
            EONSIM_PETSC(VecDuplicate(rhs[i].get(),tmp[i].put()));
            if(load_policy) {
                EONSIM_PETSC(VecDuplicate(x[i].get(),load[i].put()));
                EONSIM_PETSC(VecDuplicate(rhs[i].get(),action[i].put()));
            }
            EONSIM_PETSC(KSPCreate(comm,solve[i].put()));
            EONSIM_PETSC(KSPSetOptionsPrefix(solve[i].get(),prefix[i]));
            if(i==3&&ale.configure(comm,solve[i].get(),p[15],report)) {
                check_child_options(prefix[i],true);
                continue;
            }
            Mat op=i==1?schur->p.get():p[5*i];
            EONSIM_PETSC(KSPSetOperators(solve[i].get(),op,op));
            if(i==0&&velocity_ilu.configure(comm,solve[i].get(),op,report)) {
                check_child_options(prefix[i],false);
                continue;
            }
            if(i!=1||!pressure_gmg::configure(comm,solve[i].get(),a[5],fluid,report))
                configure(solve[i].get(),*fields[i]);
            if(i==1) TraceResponse::bind(solve[i].get(),response);
        }
        PetscBool paired=PETSC_FALSE;
        const auto err=PetscOptionsGetBool(nullptr,nullptr,"-eon_coupling_halo",&paired,nullptr);
        int vote=err?4:(paired?2:1);
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&vote,1,MPI_INT,MPI_BOR,comm));
        if(vote!=1&&vote!=2) throw std::runtime_error("-eon_coupling_halo must be a collective boolean");
        if(paired) {
            if(accel&16) throw std::runtime_error("-eon_coupling_halo conflicts with -eon_fsi_accel bit 16");
            int size;
            collective::check(comm,MPI_Comm_size(comm,&size));
            pair_halos=size>1;
            if(pair_halos) {
                EONSIM_PETSC(VecDuplicate(rhs[1].get(),trace_action.put()));
                EONSIM_PETSC(VecDuplicate(rhs[2].get(),solid_pressure.put()));
                pressure_rhs.build(comm,schur->trace->ch.get(),p[4],false);
                pressure_columns.build(comm,p[1],p[9],true);
                pressure_rhs.verify();
                pressure_columns.verify();
                EONSIM_PETSC(PetscPrintf(comm,"nest_coupling_halo enabled=1 pairs=2 products=4 verified=4\n"));
            } else EONSIM_PETSC(PetscPrintf(comm,"nest_coupling_halo enabled=0 reason=single_rank\n"));
        }
        if(accel&16) {
            coupling_buffer.resize(graph->order.size());
            for(int i=2;i<4;++i) coupled[i-2].build(comm,i,*graph,p);
        }
        if(accel&64) {
            probes.load.resize(graph->order.size());
            probes.delta.resize(probes.load.size());
            probes.action.resize(probes.load.size());
        }
        if(sweeps==2) EONSIM_PETSC(MatCreateVecs(pre,previous.put(),work.put()));
    }

    // A specialized solver replaces the generic child. Diagnose conflicting
    // settings instead of silently ignoring an explicit factor or ordering.
    void check_child_options(const char* prefix,bool mesh) const {
        collective::local_stage(comm,"M5 block options",[&] {
            auto require=[&](const char* key,const char* expected) {
                char value[64]{};
                PetscBool found=PETSC_FALSE;
                EONSIM_PETSC(PetscOptionsGetString(nullptr,prefix,key,value,sizeof(value),&found));
                if(found&&std::string(value)!=expected)
                    throw std::runtime_error(std::string(mesh?"-eon_ale_components":"-eon_velocity_block_ilu")+
                        " requires -"+prefix+(key+1)+" "+expected);
            };
            require("-ksp_type","preonly");
            require("-pc_type",mesh?"asm":"bjacobi");
            require("-sub_ksp_type","preonly");
            require("-sub_pc_type",mesh?"icc":"ilu");
            require("-sub_pc_factor_levels",mesh?"1":"0");
            require("-sub_pc_factor_mat_ordering_type",mesh?"rcm":"natural");
            require("-sub_pc_factor_mat_solver_type","petsc");
            if(mesh) {
                require("-pc_asm_overlap","1");
                require("-pc_asm_type","restrict");
            }
        });
    }

    static PetscErrorCode gather(const PetscScalar* src,const std::vector<PetscInt>& ids,Vec v) {
        PetscScalar* dst;
        PetscCall(VecGetArrayWrite(v,&dst));
        for(std::size_t i=0;i<ids.size();++i) dst[i]=src[ids[i]];
        PetscCall(VecRestoreArrayWrite(v,&dst));
        return PETSC_SUCCESS;
    }
    PetscErrorCode sweep(PC pc,Vec b,Vec y) {
        PetscFunctionBeginUser;
        double last=report?MPI_Wtime():0.;
        ++calls;
        const PetscScalar* src;
        PetscCall(VecGetArrayRead(b,&src));
        for(int i=0;i<4;++i) PetscCall(gather(src,rows[i],rhs[i].get()));
        PetscCall(gather(src,wall_offsets,wall.get()));
        PetscCall(VecRestoreArrayRead(b,&src));
        if(!pair_halos) {
            PetscCall(MatMult(schur->trace->ch.get(),wall.get(),tmp[1].get()));
            PetscCall(VecAXPY(rhs[1].get(),-1.,tmp[1].get()));
        }
        if(response&&response->model&&response->model->wood.dim)
            PetscCall(response->model->wood.force(wall.get()));
        if(response&&response->active)
            response->force_status=TraceResponse::local_dot(response->u.get(),wall.get(),response->local_force);
        PetscScalar* dst=nullptr;
        PetscCall(VecGetArrayWrite(y,&dst));
        for(int i=0;i<4;++i) {
            if(pair_halos&&i==1) {
                // The preliminary velocity is independent of the pressure
                // load. Keep the two original subtractions in their order.
                PetscCall(pressure_rhs.apply(wall.get(),x[0].get(),trace_action.get(),tmp[1].get()));
                PetscCall(VecAXPY(rhs[1].get(),-1.,trace_action.get()));
                if(nonempty&(1u<<4)) PetscCall(VecAXPY(rhs[1].get(),-1.,tmp[1].get()));
            } else if((accel&16)&&i>=2) {
                ++fused_calls;
                // The pressure solve has now also corrected the velocity.
                for(int j=i==2?0:2;j<i;++j) {
                    PetscCall(VecGetArrayRead(x[j].get(),&src));
                    for(std::size_t r=0;r<rows[j].size();++r) dst[rows[j][r]]=src[r];
                    PetscCall(VecRestoreArrayRead(x[j].get(),&src));
                }
                PetscCall(coupled[i-2].subtract(dst,coupling_buffer.data(),rows[i],rhs[i].get()));
            } else for(int j=0;j<i;++j) {
                if(!(nonempty&(1u<<(4*i+j)))) continue;
                if(pair_halos&&i==2&&j==1) PetscCall(VecAXPY(rhs[2].get(),-1.,solid_pressure.get()));
                else {
                    PetscCall(MatMult(p[4*i+j],x[j].get(),tmp[i].get()));
                    PetscCall(VecAXPY(rhs[i].get(),-1.,tmp[i].get()));
                }
            }
            if(report) { const double now=MPI_Wtime(); coupling_time+=now-last; last=now; }
            PetscCall(KSPSolve(solve[i].get(),rhs[i].get(),x[i].get()));
            PetscCall(KSPCheckSolve(solve[i].get(),pc,x[i].get()));
            if(smoother[i].active) {
                ++smooth_calls[i];
                PetscCall(smoother[i].correct(i==1?schur->p.get():p[15],rhs[i].get(),x[i].get(),tmp[i].get()));
            }
            if(report) { const double now=MPI_Wtime(); apply_time[i]+=now-last; last=now; }
            if(i==1) {
                // H and B use their own generations even if the pressure
                // factor still holds the previous D-C*H*B approximation.
                if(pair_halos) PetscCall(pressure_columns.apply(x[1].get(),x[1].get(),rhs[0].get(),solid_pressure.get()));
                else PetscCall(MatMult(p[1],x[1].get(),rhs[0].get()));
                PetscCall(MatMult(schur->h.get(),rhs[0].get(),tmp[0].get()));
                PetscCall(VecAXPY(x[0].get(),-1.,tmp[0].get()));
            }
        }
        // Fused rows have already scattered the corrected u,p and solid
        // solution in physical order. Only ALE still needs scattering.
        for(int i=(accel&16)?3:0;i<4;++i) {
            PetscCall(VecGetArrayRead(x[i].get(),&src));
            for(std::size_t j=0;j<rows[i].size();++j) dst[rows[i][j]]=src[j];
            PetscCall(VecRestoreArrayRead(x[i].get(),&src));
        }
        PetscCall(VecRestoreArrayWrite(y,&dst));
        if(report) coupling_time+=MPI_Wtime()-last;
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    static PetscErrorCode apply(PC pc,Vec b,Vec y) {
        PetscFunctionBeginUser;
        SplitSweep* state=nullptr;
        PetscCall(PCShellGetContext(pc,&state));
        PetscCall(PCSetFailedReason(pc,PC_NOERROR));
        PetscCall(state->sweep(pc,b,y));
        if(state->sweeps==2) {
            // One optional defect correction consumes the upper couplings as
            // well, always through the frozen P generation, never through A.
            PetscCall(VecCopy(y,state->previous.get()));
            PetscCall(MatMult(state->pre,y,state->work.get()));
            PetscCall(VecAYPX(state->work.get(),-1.,b));
            PetscCall(state->sweep(pc,state->work.get(),y));
            PetscCall(VecAXPY(y,1.,state->previous.get()));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

void bind_split_sweep(MPI_Comm comm,KSP solver,Mat a,Mat p,const PcBlock& plan,PcSchurUpdates& updates,
                      const SplitLeafSetup& configure) {
    auto state=std::make_shared<SplitSweep>();
    state->initialize(comm,a,p,plan,configure);
    if(state->accel&64) {
        auto* graph=nonlinear_detail::NestProduct::find(a);
        std::weak_ptr<SplitSweep> weak=state;
        graph->after_publish=[weak](nonlinear_detail::NestProduct& g) {
            if(auto current=weak.lock()) current->prepare_probes(g);
        };
    }
    PetscOwner<PC,PCDestroy> pc;
    EONSIM_PETSC(PCCreate(comm,pc.put()));
    EONSIM_PETSC(PCSetType(pc.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(pc.get(),a,p));
    EONSIM_PETSC(PCShellSetContext(pc.get(),state.get()));
    EONSIM_PETSC(PCShellSetName(pc.get(),"Native four-field FSI sweep"));
    EONSIM_PETSC(PCShellSetApply(pc.get(),SplitSweep::apply));
    EONSIM_PETSC(KSPSetPC(solver,pc.get()));
    // The workspace destroys SNES and its PC before releasing this capture.
    if(state->report) updates.split_statistics=[state] {
        double t[]={state->apply_time[0],state->apply_time[1],state->apply_time[2],state->apply_time[3],
            state->coupling_time,double(state->calls)};
        collective::check(state->comm,MPI_Allreduce(MPI_IN_PLACE,t,6,MPI_DOUBLE,MPI_MAX,state->comm));
        EONSIM_PETSC(PetscPrintf(state->comm,
            "nest_apply aggregation=max_rank velocity=%.12g pressure=%.12g solid=%.12g ale=%.12g coupling=%.12g calls=%.0f\n",
            t[0],t[1],t[2],t[3],t[4],t[5]));
        if(state->accel) EONSIM_PETSC(PetscPrintf(state->comm,
            "nest_acceleration lower=%llu probes=%llu pressure_post=%llu ale_post=%llu\n",
            state->fused_calls,state->probe_calls,state->smooth_calls[1],state->smooth_calls[3]));
        for(auto& a:state->apply_time) a=0;
        state->coupling_time=0; state->calls=0;
    };
    if(state->load_policy) updates.accepted_load=[state](Vec v,PetscInt its,double ratio){state->observe(v,its,ratio);};
    updates.advance_split=[state](bool full,bool startup){ state->advance(full,startup); };
}
