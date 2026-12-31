#pragma once
// Included by split_sweep.hpp in eonsim::pc_detail.
// Restricted ASM(1) for an interleaved ALE block A = L (x) I_3. Use one
// scalar ICC factor per rank and one halo exchange for all three RHS.
struct AleComponentsPC {
    using Vector=PetscOwner<Vec,VecDestroy>;
    MPI_Comm comm=MPI_COMM_NULL;
    Mat source=nullptr;
    PetscObjectState graph=0;
    PetscInt begin=0,end=0,offset=0,n=0;
    PetscOwner<IS,ISDestroy> domain;
    PetscOwner<VecScatter,VecScatterDestroy> scatter;
    Vector halo,b,x;
    PetscOwner<PC,PCDestroy> factor;
    Mat* local=nullptr;
    bool pending=false,diagnostics=false;
    PetscBool fused_rhs=PETSC_FALSE;
    bool fused=false;
    double probe_error=-1.;
    std::vector<PetscInt> order,start,column;
    std::vector<double> value;
    std::vector<std::array<double,4>> work;
    static constexpr double tolerance=32.*std::numeric_limits<double>::epsilon();
    ~AleComponentsPC() {
        if(local) (void)MatDestroySubMatrices(1,&local);
    }

    // A structural cross-component zero is harmless. Every nonzero must
    // belong to its own component, including remote columns. Compare the
    // union of scalar columns, allowing only row-scaled roundoff from
    // different MPI COO reduction orders. Never modify the physical rows.
    void updated(std::vector<PetscInt>* overlap=nullptr) {
        if(!source) return;
        PetscObjectState state;
        EONSIM_PETSC(MatGetNonzeroState(source,&state));
        common_check(comm,state==graph,"ALE component graph changed; rebuild the sweep");
        double maximum=0.;
        collective::local_stage(comm,"ALE component validation",[&] {
            using Entry=std::pair<PetscInt,PetscScalar>;
            std::array<std::vector<Entry>,3> component;
            for(PetscInt row=begin;row<end;row+=3) {
                double scale=0.;
                PetscInt bad_row=-1,bad_col=-1;
                double bad_value=0.;
                auto reject=[&](const char* reason,PetscInt r,PetscInt c,double expected,double actual) {
                    const auto difference=std::abs(actual-expected);
                    char detail[512];
                    std::snprintf(detail,sizeof(detail),
                        "-eon_ale_components requires identical uncoupled xyz rows: %s row=%" PetscInt_FMT
                        " col=%" PetscInt_FMT " x=%.17g actual=%.17g difference=%.17g row_max=%.17g relative=%.17g tolerance=%.17g",
                        reason,r,c,expected,actual,difference,scale,
                        scale>0.?difference/scale:std::numeric_limits<double>::infinity(),tolerance);
                    throw std::runtime_error(detail);
                };
                if(overlap) overlap->push_back(row);
                for(int d=0;d<3;++d) {
                    auto& entries=component[d];
                    entries.clear();
                    PetscInt count;
                    const PetscInt* columns;
                    const PetscScalar* values;
                    EONSIM_PETSC(MatGetRow(source,row+d,&count,&columns,&values));
                    for(PetscInt j=0;j<count;++j) {
                        const auto col=columns[j];
                        const auto value=values[j];
                        if(!std::isfinite(value)||(col%3!=d&&value!=0.)) {
                            bad_row=row+d;
                            bad_col=col;
                            bad_value=value;
                            continue;
                        }
                        if(col%3!=d) continue;
                        if(overlap&&!d) overlap->push_back(col);
                        scale=std::max(scale,std::abs(value));
                        if(value!=0.) entries.emplace_back(col-d,value);
                    }
                    EONSIM_PETSC(MatRestoreRow(source,row+d,&count,&columns,&values));
                    if(!std::is_sorted(entries.begin(),entries.end())) std::sort(entries.begin(),entries.end());
                }
                if(bad_row>=0) reject(std::isfinite(bad_value)?"cross-component":"nonfinite",bad_row,bad_col,0.,bad_value);
                if(!(scale>0.)) reject("zero row",row,row,0.,0.);
                for(int d=1;d<3;++d) {
                    const auto& ref=component[0];
                    const auto& other=component[d];
                    std::size_t i=0,j=0;
                    while(i<ref.size()||j<other.size()) {
                        const auto absent=std::numeric_limits<PetscInt>::max();
                        const auto a=i<ref.size()?ref[i].first:absent;
                        const auto bcol=j<other.size()?other[j].first:absent;
                        const auto c=std::min(a,bcol);
                        const double u=a==c?ref[i++].second:0.;
                        const double v=bcol==c?other[j++].second:0.;
                        const double difference=std::abs(u-v);
                        if(difference>tolerance*scale) reject("coefficient",row+d,c+d,u,v);
                        maximum=std::max(maximum,difference/scale);
                    }
                }
            }
            if(overlap) {
                std::sort(overlap->begin(),overlap->end());
                overlap->erase(std::unique(overlap->begin(),overlap->end()),overlap->end());
            }
        });
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&maximum,1,MPI_DOUBLE,MPI_MAX,comm));
        if(diagnostics) EONSIM_PETSC(PetscPrintf(comm,
            "ale_components_check max_relative_difference=%.17g tolerance=%.17g\n",maximum,tolerance));
        pending=true;
    }

    // U^T D U in SeqSBAIJ stores signed upper coefficients followed by a
    // reciprocal pivot. One padded FP64 lane permits contiguous xyz updates
    // without loading past the last PETSc vector entry.
    void solve_three(const double* rhs) {
        for(PetscInt i=0;i<n;++i) {
            const auto* v=rhs+3*order[i];
            work[i]={v[0],v[1],v[2],0.};
        }
        for(PetscInt i=0;i<n;++i) {
            const auto pivot=start[i+1]-1;
            const auto t=work[i];
            for(auto j=start[i];j<pivot;++j) {
                auto& next=work[column[j]];
                for(int d=0;d<4;++d) next[d]+=value[j]*t[d];
            }
            for(int d=0;d<4;++d) work[i][d]=value[pivot]*t[d];
        }
        for(PetscInt i=n-1;i>=0;--i) {
            auto t=work[i];
            // PETSc's scalar back substitution reads the upper row backwards.
            // Preserving that order matters for the subsequent Krylov solve.
            for(auto j=start[i+1]-2;j>=start[i];--j) {
                const auto& next=work[column[j]];
                for(int d=0;d<4;++d) t[d]+=value[j]*next[d];
            }
            work[i]=t;
        }
    }

    // A different PETSc layout or arithmetic keeps the native solve.
    bool prepare_three() {
        probe_error=-1.;
        Mat f;
        PetscBool supported=PETSC_FALSE,done=PETSC_FALSE;
        PetscInt size,bs;
        EONSIM_PETSC(PCFactorGetMatrix(factor.get(),&f));
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(f),MATSEQSBAIJ,&supported));
        EONSIM_PETSC(MatGetBlockSize(f,&bs));
        if(!supported||bs!=1) return false;
        if(order.empty()) {
            PetscOwner<IS,ISDestroy> rows,cols;
            EONSIM_PETSC(MatGetOrdering(local[0],MATORDERINGRCM,rows.put(),cols.put()));
            EONSIM_PETSC(ISGetLocalSize(rows.get(),&size));
            if(size!=n) return false;
            order.resize(n);
            const PetscInt* indices;
            EONSIM_PETSC(ISGetIndices(rows.get(),&indices));
            std::copy_n(indices,n,order.data());
            EONSIM_PETSC(ISRestoreIndices(rows.get(),&indices));
        }
        const PetscInt *ia,*ja;
        EONSIM_PETSC(MatGetRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&size,&ia,&ja,&done));
        if(!done) return false;
        bool valid=size==n&&ia[0]==0;
        for(PetscInt i=0;i<n&&valid;++i) {
            valid=order[i]>=0&&order[i]<n&&ia[i+1]>ia[i]&&ja[ia[i+1]-1]==i;
            for(auto j=ia[i];j<ia[i+1]-1&&valid;++j) valid=ja[j]>i&&ja[j]<n;
        }
        if(valid) try {
            start.assign(ia,ia+n+1);
            column.assign(ja,ja+ia[n]);
        } catch(...) {
            (void)MatRestoreRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&size,&ia,&ja,&done);
            throw;
        }
        EONSIM_PETSC(MatRestoreRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&size,&ia,&ja,&done));
        if(!valid) return false;
        value.resize(column.size());
        work.resize(n);
        double* coefficients;
        EONSIM_PETSC(MatSeqSBAIJGetArray(f,&coefficients));
        std::copy_n(coefficients,value.size(),value.data());
        EONSIM_PETSC(MatSeqSBAIJRestoreArray(f,&coefficients));
        std::vector<double> probe(3*n);
        for(PetscInt j=0;j<3*n;++j) probe[j]=std::sin(j+1.31);
        solve_three(probe.data());
        double scale=0.,diff=0.;
        for(int d=0;d<3;++d) {
            double* input;
            EONSIM_PETSC(VecGetArrayWrite(b.get(),&input));
            for(PetscInt j=0;j<n;++j) input[j]=probe[3*j+d];
            EONSIM_PETSC(VecRestoreArrayWrite(b.get(),&input));
            EONSIM_PETSC(PCApply(factor.get(),b.get(),x.get()));
            const double* output;
            EONSIM_PETSC(VecGetArrayRead(x.get(),&output));
            for(PetscInt i=0;i<n;++i) {
                const auto expected=output[order[i]];
                valid=valid&&std::isfinite(work[i][d])&&work[i][d]==expected;
                scale=std::max(scale,std::abs(expected));
                diff=std::max(diff,std::abs(work[i][d]-expected));
            }
            EONSIM_PETSC(VecRestoreArrayRead(x.get(),&output));
        }
        if(scale>0.) probe_error=diff/scale;
        return valid;
    }

    // SplitSweep may deliberately lag a factor. Validate every publication
    // in updated(), then refactor only at the controller's rebuild point.
    void rebuild() {
        if(!pending) return;
        fused=false;
        IS is=domain.get();
        EONSIM_PETSC(MatCreateSubMatrices(source,1,&is,&is,local?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX,&local));
        collective::local_stage(comm,"ALE scalar ICC",[&] {
            if(!n) return;
            if(!factor.get()) {
                EONSIM_PETSC(PCCreate(PETSC_COMM_SELF,factor.put()));
                EONSIM_PETSC(PCSetType(factor.get(),PCICC));
                EONSIM_PETSC(PCFactorSetLevels(factor.get(),1));
                EONSIM_PETSC(PCFactorSetMatOrderingType(factor.get(),MATORDERINGRCM));
            }
            EONSIM_PETSC(PCSetOperators(factor.get(),local[0],local[0]));
            EONSIM_PETSC(PCSetUp(factor.get()));
            PCFailedReason reason=PC_NOERROR;
            EONSIM_PETSC(PCGetFailedReason(factor.get(),&reason));
            if(reason!=PC_NOERROR) throw std::runtime_error("ICC factorization failed");
            if(fused_rhs) fused=prepare_three();
        });
        if(fused_rhs) {
            int votes[]={int(fused),int(n>0)};
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,votes,2,MPI_INT,MPI_SUM,comm));
            EONSIM_PETSC(PetscPrintf(comm,"ale_fused_rhs active=%d owners=%d native=%d rank0_probe_relative=%.12g\n",
                votes[0],votes[1],votes[1]-votes[0],probe_error));
        }
        pending=false;
    }

    static PetscErrorCode apply(PC pc,Vec rhs,Vec result) {
        PetscFunctionBeginUser;
        AleComponentsPC* state=nullptr;
        PetscCall(PCShellGetContext(pc,&state));
        auto& s=*state;
        PetscCheck(!s.n||s.factor.get(),PETSC_COMM_SELF,PETSC_ERR_ARG_WRONGSTATE,"ALE component factor not built");
        PetscCall(VecScatterBegin(s.scatter.get(),rhs,s.halo.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(VecScatterEnd(s.scatter.get(),rhs,s.halo.get(),INSERT_VALUES,SCATTER_FORWARD));
        if(!s.n) PetscFunctionReturn(PETSC_SUCCESS);
        const PetscScalar* input;
        PetscScalar* output;
        PetscCall(VecGetArrayRead(s.halo.get(),&input));
        PetscCall(VecGetArrayWrite(result,&output));
        if(s.fused) {
            s.solve_three(input);
            const auto len=(s.end-s.begin)/3;
            for(PetscInt j=0;j<s.n;++j) {
                const auto i=s.order[j]-s.offset;
                if(i>=0&&i<len) std::copy_n(s.work[j].data(),3,output+3*i);
            }
        } else for(int d=0;d<3;++d) {
            PetscScalar* column;
            PetscCall(VecGetArrayWrite(s.b.get(),&column));
            for(PetscInt j=0;j<s.n;++j) column[j]=input[3*j+d];
            PetscCall(VecRestoreArrayWrite(s.b.get(),&column));
            PetscCall(PCApply(s.factor.get(),s.b.get(),s.x.get()));
            const PetscScalar* solution;
            PetscCall(VecGetArrayRead(s.x.get(),&solution));
            // Restrict to the owned rows. No contributions are added from
            // outside this rank's nonoverlapping part of the subdomain.
            for(PetscInt j=0;j<(s.end-s.begin)/3;++j) output[3*j+d]=solution[s.offset+j];
            PetscCall(VecRestoreArrayRead(s.x.get(),&solution));
        }
        PetscCall(VecRestoreArrayWrite(result,&output));
        PetscCall(VecRestoreArrayRead(s.halo.get(),&input));
        PCFailedReason reason;
        PetscCall(PCGetFailedReason(s.factor.get(),&reason));
        PetscCall(PCSetFailedReason(pc,reason));
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    bool configure(MPI_Comm communicator,KSP solver,Mat op,bool report) {
        comm=communicator;
        PetscBool enabled=PETSC_FALSE;
        const auto err=PetscOptionsGetBool(nullptr,nullptr,"-eon_ale_components",&enabled,nullptr);
        const auto fuse_error=PetscOptionsGetBool(nullptr,nullptr,"-eon_ale_fused_rhs",&fused_rhs,nullptr);
        int vote=err||fuse_error||(!enabled&&fused_rhs)?8:(fused_rhs?4:(enabled?2:1));
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&vote,1,MPI_INT,MPI_BOR,comm));
        if(vote==1) return false;
        if(vote!=2&&vote!=4) throw std::runtime_error(
            "-eon_ale_fused_rhs requires -eon_ale_components and collective boolean options");
        source=op;
        diagnostics=report;
        PetscInt left,right,rows;
        EONSIM_PETSC(MatGetOwnershipRange(source,&begin,&end));
        EONSIM_PETSC(MatGetOwnershipRangeColumn(source,&left,&right));
        EONSIM_PETSC(MatGetSize(source,&rows,nullptr));
        common_check(comm,rows>0&&left==begin&&right==end&&begin%3==0&&end%3==0,
            "-eon_ale_components requires complete owned xyz triples");
        EONSIM_PETSC(MatGetNonzeroState(source,&graph));
        // All own rows plus their directly adjacent x columns are precisely
        // one graph layer of overlap for the scalar mesh Laplacian.
        std::vector<PetscInt> ids;
        updated(&ids);
        n=static_cast<PetscInt>(ids.size());
        offset=static_cast<PetscInt>(std::lower_bound(ids.begin(),ids.end(),begin)-ids.begin());
        EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,n,ids.data(),PETSC_COPY_VALUES,domain.put()));
        for(auto& i:ids) i/=3;
        PetscOwner<IS,ISDestroy> blocks;
        EONSIM_PETSC(ISCreateBlock(PETSC_COMM_SELF,3,n,ids.data(),PETSC_COPY_VALUES,blocks.put()));
        Vector prototype;
        EONSIM_PETSC(MatCreateVecs(source,prototype.put(),nullptr));
        EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,3*n,halo.put()));
        EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,n,b.put()));
        EONSIM_PETSC(VecDuplicate(b.get(),x.put()));
        EONSIM_PETSC(VecScatterCreate(prototype.get(),blocks.get(),halo.get(),nullptr,scatter.put()));
        EONSIM_PETSC(KSPSetOperators(solver,op,op));
        EONSIM_PETSC(KSPSetType(solver,KSPPREONLY));
        PC pc;
        EONSIM_PETSC(KSPGetPC(solver,&pc));
        EONSIM_PETSC(PCSetType(pc,PCSHELL));
        EONSIM_PETSC(PCShellSetName(pc,"ALE xyz shared scalar RAS(1) ICC(1) RCM"));
        EONSIM_PETSC(PCShellSetContext(pc,this));
        EONSIM_PETSC(PCShellSetApply(pc,apply));
        if(report) EONSIM_PETSC(PetscPrintf(comm,
            "ale_components rows=%" PetscInt_FMT " scalar_rows=%" PetscInt_FMT " overlap=1 icc=1 ordering=rcm\n",rows,rows/3));
        return true;
    }
};
