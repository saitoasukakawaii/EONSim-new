#include "hierarchy.hpp"
#include "transfer.hpp"
#include "coarse_space.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::fsi_mg_detail {
Hierarchy::Hierarchy(MPI_Comm communicator,Mat matrix,const std::vector<DofKey>& semantics,
    const std::vector<std::array<double,3>>& coordinates,
    const std::vector<unsigned char>& trace,const Options& selected,const std::string& options_prefix,
    bool emit_report,bool keep_coordinates):
    comm(communicator),configuration(selected),prefix(options_prefix),
    reference_coordinates(keep_coordinates?coordinates:std::vector<std::array<double,3>>{}) {
    Level fine;
    EONSIM_PETSC(MatGetNonzeroState(matrix,&graph));
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(matrix)));*source_reference.put()=matrix;
    fine.data=fine_data(comm,matrix,semantics,coordinates,trace,configuration.fsi_candidates);
    if(configuration.field_scaling) {
        EONSIM_PETSC(MatDuplicate(matrix,MAT_COPY_VALUES,fine.matrix.put()));
        equilibrate(fine.matrix.get(),fine.data);
    } else {
        EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(matrix)));*fine.matrix.put()=matrix;
    }
    levels.push_back(std::move(fine));
    MatInfo fine_info{};EONSIM_PETSC(MatGetInfo(matrix,MAT_GLOBAL_SUM,&fine_info));
    const double fine_nnz=std::max(1.,static_cast<double>(fine_info.nz_used));
    double hierarchy_nnz=fine_nnz;
    double level_nnz=fine_info.nz_used;
    for(PetscInt depth=1;depth<configuration.max_levels;++depth) {
        PetscInt global=0; EONSIM_PETSC(MatGetSize(levels.back().matrix.get(),&global,nullptr));
        if(global<=configuration.coarse_limit) break;
        if(depth==1&&configuration.field_scaling&&(configuration.pressure_supremizers||
           configuration.divergence_preserving||configuration.pressure_image_modes))
            prepare_restriction_weights(levels.back());
        auto transfer=tentative_transfer(comm,levels.back().matrix.get(),levels.back().data,configuration,
                                         levels.back().restriction_weights.get());
        for(int retry=0;configuration.adaptive_hierarchy&&retry<2&&transfer.matrix.get()&&
            static_cast<double>(transfer.stats.coarse_rows)>configuration.max_coarse_ratio*global&&
            configuration.aggregate_nodes<128;++retry) {
            configuration.aggregate_nodes=std::min<PetscInt>(128,2*configuration.aggregate_nodes);
            transfer=tentative_transfer(comm,levels.back().matrix.get(),levels.back().data,configuration,
                levels.back().restriction_weights.get());
        }
        if(!transfer.matrix.get()) break;
        if(static_cast<double>(transfer.stats.coarse_rows)>
           configuration.max_coarse_ratio*static_cast<double>(global)) {
            stats.weak_coarsening_stop_rows=global;
            stats.weak_coarsening_proposed_rows=transfer.stats.coarse_rows;
            break;
        }
        if(!transfer.energy_completed)
            minimize_transfer_energy(comm,levels.back().matrix.get(),levels.back().data,transfer,configuration.energy_steps,configuration.saddle_point);
        Level next;
        if(depth==1&&configuration.field_scaling) {
            // P interpolates scaled unknowns y, x=R*y. Retain the original
            // physical Galerkin test space R*P: Q^T=P^T*R*L^-1 and
            // Q^T*(L*A*R)*P=(R*P)^T*A*(R*P). Using plain P^T here would
            // change the test space whenever independent field row/column
            // scales differ, and can destroy mixed coarse stability.
            auto& parent=levels.back();
            prepare_restriction_weights(parent);
            EONSIM_PETSC(VecDuplicate(left_scale.get(),parent.restriction_input.put()));
            EONSIM_PETSC(MatDuplicate(parent.matrix.get(),MAT_COPY_VALUES,parent.restriction_form.put()));
            EONSIM_PETSC(MatDiagonalScale(parent.restriction_form.get(),parent.restriction_weights.get(),nullptr));
            EONSIM_PETSC(MatPtAP(parent.restriction_form.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,next.matrix.put()));
            if(!configuration.reuse_hierarchy) {
                EONSIM_PETSC(MatProductClear(next.matrix.get()));
                parent.restriction_form=PetscOwner<Mat,MatDestroy>{};
            }
        } else {
            EONSIM_PETSC(MatPtAP(levels.back().matrix.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,next.matrix.put()));
        }
        MatInfo next_info{},transfer_info{};
        EONSIM_PETSC(MatGetInfo(next.matrix.get(),MAT_LOCAL,&next_info));
        EONSIM_PETSC(MatGetInfo(transfer.matrix.get(),MAT_LOCAL,&transfer_info));
        const double local_nnz[]={next_info.nz_used,transfer_info.nz_used};
        double global_nnz[2]{};
        EONSIM_PETSC(MPI_Allreduce(local_nnz,global_nnz,2,MPI_DOUBLE,MPI_SUM,comm));
        const double proposed=hierarchy_nnz+global_nnz[0];
        if(configuration.adaptive_hierarchy&&proposed>configuration.maximum_complexity*fine_nnz) {
            stats.complexity_stop_rows=global;break;
        }
        hierarchy_nnz=proposed;stats.operator_complexity=hierarchy_nnz/fine_nnz;
        stats.interpolation_complexity+=global_nnz[1]/fine_nnz;
        transfer.stats.operator_nnz=level_nnz;
        transfer.stats.coarse_operator_nnz=level_nnz=global_nnz[0];
        transfer.stats.interpolation_nnz=global_nnz[1];
        audit_pressure_pairs(comm,next.matrix.get(),transfer);
        levels.back().prolongation=std::move(transfer.matrix);
        next.data=std::move(transfer.coarse); stats.transfers.push_back(transfer.stats);
        levels.push_back(std::move(next));
    }
    stats.levels=static_cast<PetscInt>(levels.size()); stats.single_precision=configuration.single_precision;
    stats.native_fp32=configuration.native_fp32;stats.field_scaling=configuration.field_scaling;
    stats.fsi_candidates=configuration.fsi_candidates;stats.w_cycle=configuration.w_cycle;stats.k_cycle=configuration.k_cycle;
    stats.pressure_supremizers=configuration.pressure_supremizers;
    stats.saddle_point=configuration.saddle_point;stats.divergence_preserving=configuration.divergence_preserving;stats.divergence_commuting=configuration.divergence_commuting;
    stats.distributed_aggregation=configuration.distributed_aggregation;
    stats.adaptive_hierarchy=configuration.adaptive_hierarchy;stats.reuse_hierarchy=configuration.reuse_hierarchy;
    stats.matrix_free_fine=configuration.matrix_free_fine;
    for(std::size_t level=0;level<levels.size();++level) {
        auto& data=levels[level];
        if(configuration.profile_levels) {
            const std::string name="FSI_L"+std::to_string(level)+"_";
            auto register_event=[&](const char* suffix,PetscLogEvent& event) {
                EONSIM_PETSC(PetscLogEventRegister((name+suffix).c_str(),PC_CLASSID,&event));
            };
            if(level+1==levels.size()) register_event("Coarse",data.coarse_event);
            else {
                if(level==0&&configuration.solid_block_return) {
                    register_event("SolidExtract",data.solid_extract_event);
                    register_event("SolidUpdate",data.solid_update_event);
                    register_event("SolidSetup",data.solid_setup_event);
                    register_event("SolidApply",data.solid_apply_event);
                }
                register_event("Smooth",data.smooth_event);
                register_event("Schur",data.schur_event);
                register_event("Restrict",data.restrict_event);
                register_event("Prolong",data.prolong_event);
            }
        }
        EONSIM_PETSC(MatCreateVecs(data.matrix.get(),data.solution.put(),data.rhs.put()));
        EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.residual.put()));
        if(configuration.minimize_prolongation&&level+1<levels.size())
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.prolongated_action.put()));
        if(configuration.probe_first_cycle) EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.probe_residual.put()));
        EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.correction.put()));
        if((configuration.w_cycle||configuration.k_cycle)&&level>0&&level+1<levels.size()) {
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.second_rhs.put()));
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.second_solution.put()));
        }
        if(configuration.k_cycle&&level>0&&level+1<levels.size()) {
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.krylov_scale.put()));
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.first_action.put()));
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.second_action.put()));
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.metric_residual.put()));
            update_krylov_scale(data);
        }
        if(level+1<levels.size()) {
            auto smoother_options=configuration.smoother;
            smoother_options.schur_event=data.schur_event;
            // A coarse semantic entity is already a complete mixed
            // aggregate basis, including its spectral columns. Growing it
            // through a filled Galerkin graph can turn a bounded patch into
            // most of the level. Keep whole aggregate blocks by default;
            // inter-aggregate couplings remain in every full level matvec.
            if(level>0) smoother_options.patches.overlap=configuration.coarse_patch_overlap;
            data.smoother=make_fsi_level_smoother(comm,data.matrix.get(),data.data.semantics,data.data.trace,smoother_options);
            if(configuration.single_precision) {
                if(level>0||!configuration.matrix_free_fine) data.float_matrix.update(data.matrix.get());
                data.float_transfer.update(data.prolongation.get());
                stats.fp32_value_bytes+=(data.float_matrix.values.size()+data.float_transfer.values.size())*sizeof(float);
            }
        }
    }
    if(configuration.matrix_free_fine) EONSIM_PETSC(VecDuplicate(levels.front().rhs.get(),exact_input.put()));
    if(configuration.adaptive_hierarchy) EONSIM_PETSC(VecDuplicate(levels.front().rhs.get(),adaptive_action.put()));
    if(configuration.reuse_hierarchy) {
        hierarchy_reference=numeric_signature(matrix);
        if(configuration.divergence_commuting) prepare_divergence_reference(matrix);
    }
    if(configuration.solid_block_return&&levels.size()>1) setup_solid_return();
    configure_coarse();
    update_storage_stats();
    if(configuration.native_fp32) release_native_setup();
    EONSIM_PETSC(MatGetState(matrix,&numeric_state));
    ready=true; stats.refreshes=1; stats.hierarchy_rebuilds=1;
    if(emit_report) report();
}

std::vector<std::array<double,2>> Hierarchy::numeric_signature(Mat matrix) const {
    PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    std::vector<std::array<double,2>> signature(end-begin);
    for(PetscInt row=begin;row<end;++row) {
        PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
        long double norm=0.;
        for(PetscInt j=0;j<count;++j) {norm+=std::abs(static_cast<long double>(values[j]));if(columns[j]==row) signature[row-begin][0]=values[j];}
        signature[row-begin][1]=static_cast<double>(norm);
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
    }
    return signature;
}

void Hierarchy::prepare_divergence_reference(Mat matrix) {
    PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    const auto& data=levels.front().data;
    std::vector<PetscInt> columns;
    for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]&&is_pressure(data.semantics[row-begin])) {
        PetscInt count=0;const PetscInt* indices=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&indices,&values));
        if(count) columns.insert(columns.end(),indices,indices+count);
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&indices,&values));
    }
    std::sort(columns.begin(),columns.end());columns.erase(std::unique(columns.begin(),columns.end()),columns.end());
    PetscOwner<Vec,VecDestroy> mask,halo;
    EONSIM_PETSC(MatCreateVecs(matrix,mask.put(),nullptr));
    PetscScalar* entries=nullptr;EONSIM_PETSC(VecGetArray(mask.get(),&entries));
    for(PetscInt i=0;i<end-begin;++i) entries[i]=data.active[i]&&!is_pressure(data.semantics[i])?1.:0.;
    EONSIM_PETSC(VecRestoreArray(mask.get(),&entries));
    EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,static_cast<PetscInt>(columns.size()),halo.put()));
    PetscOwner<IS,ISDestroy> selected;
    EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,static_cast<PetscInt>(columns.size()),columns.data(),PETSC_COPY_VALUES,selected.put()));
    PetscOwner<VecScatter,VecScatterDestroy> scatter;
    EONSIM_PETSC(VecScatterCreate(mask.get(),selected.get(),halo.get(),nullptr,scatter.put()));
    EONSIM_PETSC(VecScatterBegin(scatter.get(),mask.get(),halo.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecScatterEnd(scatter.get(),mask.get(),halo.get(),INSERT_VALUES,SCATTER_FORWARD));
    const PetscScalar* flags=nullptr;EONSIM_PETSC(VecGetArrayRead(halo.get(),&flags));
    divergence_entries.clear();divergence_reference.clear();
    for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]&&is_pressure(data.semantics[row-begin])) {
        PetscInt count=0;const PetscInt* indices=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&indices,&values));
        for(PetscInt j=0;j<count;++j) {
            const auto slot=std::lower_bound(columns.begin(),columns.end(),indices[j])-columns.begin();
            const bool primal=flags[slot]!=0.;divergence_entries.push_back(primal);
            if(primal) divergence_reference.push_back(values[j]);
        }
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&indices,&values));
    }
    EONSIM_PETSC(VecRestoreArrayRead(halo.get(),&flags));
}

bool Hierarchy::unchanged_divergence(Mat matrix) const {
    PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    const auto& data=levels.front().data;
    std::size_t entry=0,value=0;bool same=true;
    for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]&&is_pressure(data.semantics[row-begin])) {
        PetscInt count=0;const PetscInt* indices=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&indices,&values));
        for(PetscInt j=0;j<count;++j,++entry) {
            if(entry>=divergence_entries.size()) {same=false;continue;}
            if(divergence_entries[entry]) {
                same=same&&value<divergence_reference.size()&&values[j]==divergence_reference[value];++value;
            }
        }
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&indices,&values));
    }
    same=same&&entry==divergence_entries.size()&&value==divergence_reference.size();
    int changed=!same,any=0;EONSIM_PETSC(MPI_Allreduce(&changed,&any,1,MPI_INT,MPI_MAX,comm));return any==0;
}

double Hierarchy::signature_drift(Mat matrix) const {
    const auto current=numeric_signature(matrix);double local=0.,global=0.;
    for(std::size_t i=0;i<current.size();++i) for(int k=0;k<2;++k) {
        const auto denominator=std::max({std::abs(current[i][k]),std::abs(hierarchy_reference[i][k]),
            current[i][1]*64.*std::numeric_limits<double>::epsilon(),std::numeric_limits<double>::min()});
        local=std::max(local,std::abs(current[i][k]-hierarchy_reference[i][k])/denominator);
    }
    EONSIM_PETSC(MPI_Allreduce(&local,&global,1,MPI_DOUBLE,MPI_MAX,comm));return global;
}

void Hierarchy::bind_exact(Mat matrix) {
    PetscInt m=0,n=0,lm=0,ln=0,expected_m=0,expected_n=0,expected_lm=0,expected_ln=0;
    EONSIM_PETSC(MatGetSize(matrix,&m,&n));EONSIM_PETSC(MatGetLocalSize(matrix,&lm,&ln));
    EONSIM_PETSC(MatGetSize(source_reference.get(),&expected_m,&expected_n));
    EONSIM_PETSC(MatGetLocalSize(source_reference.get(),&expected_lm,&expected_ln));
    check(comm,m==expected_m&&n==expected_n&&lm==expected_lm&&ln==expected_ln,
          "exact fine operator has incompatible ownership or dimensions");
    PetscBool shell=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(matrix),MATSHELL,&shell));
    exact_is_shell=shell;
    if(matrix!=exact_fine.get()) {
        EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(matrix)));
        PetscOwner<Mat,MatDestroy> replacement;*replacement.put()=matrix;exact_fine=std::move(replacement);
    }
}

void Hierarchy::update_krylov_scale(Level& level) {
    PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(level.matrix.get(),&begin,&end));
    PetscScalar* scale=nullptr;bool valid=true;
    EONSIM_PETSC(VecGetArray(level.krylov_scale.get(),&scale));
    for(PetscInt row=begin;row<end;++row) {
        PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(level.matrix.get(),row,&count,&columns,&values));
        double maximum=0.;
        for(PetscInt j=0;j<count;++j) {
            valid=valid&&std::isfinite(values[j]);maximum=std::max(maximum,std::abs(values[j]));
        }
        EONSIM_PETSC(MatRestoreRow(level.matrix.get(),row,&count,&columns,&values));
        scale[row-begin]=maximum>0?1./maximum:0.;
        valid=valid&&scale[row-begin]>0&&std::isfinite(scale[row-begin]);
    }
    EONSIM_PETSC(VecRestoreArray(level.krylov_scale.get(),&scale));
    check(comm,valid,"K-cycle cannot equilibrate a zero/nonfinite coarse row");
}

int Hierarchy::field(const DofKey& key) {
    if(key.kind==DofEntity::body) return 4;
    if(key.kind==DofEntity::boundary) return 5;
    if(key.quantity==DofQuantity::pressure) return 1;
    if(key.domain==DofDomain::solid) return 2;
    if(key.domain==DofDomain::mesh) return 3;
    return key.domain==DofDomain::fluid?0:6;
}

void Hierarchy::equilibrate(Mat matrix,LevelData& data) {
    PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    EONSIM_PETSC(MatCreateVecs(matrix,right_scale.put(),left_scale.put()));
    EONSIM_PETSC(VecDuplicate(left_scale.get(),scaled_input.put()));
    EONSIM_PETSC(VecDuplicate(right_scale.get(),scaled_output.put()));
    double local[7]{},maximum[7]{};
    for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]) {
        PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
        auto& largest=local[field(data.semantics[row-begin])];
        for(PetscInt j=0;j<count;++j) largest=std::max(largest,std::abs(values[j]));
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
    }
    EONSIM_PETSC(MPI_Allreduce(local,maximum,7,MPI_DOUBLE,MPI_MAX,comm));
    PetscScalar* scale=nullptr;bool valid=true;
    EONSIM_PETSC(VecGetArray(left_scale.get(),&scale));
    for(PetscInt i=0;i<end-begin;++i) {
        const auto magnitude=maximum[field(data.semantics[i])];
        scale[i]=data.active[i]&&magnitude>0?1./magnitude:1.;
        valid=valid&&scale[i]>0&&std::isfinite(scale[i]);
    }
    EONSIM_PETSC(VecRestoreArray(left_scale.get(),&scale));
    check(comm,valid,"field row scaling is outside representable precision");
    EONSIM_PETSC(MatDiagonalScale(matrix,left_scale.get(),nullptr));
    PetscOwner<Mat,MatDestroy> transpose;
    EONSIM_PETSC(MatTranspose(matrix,MAT_INITIAL_MATRIX,transpose.put()));
    std::fill(std::begin(local),std::end(local),0.);
    for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]) {
        PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(transpose.get(),row,&count,&columns,&values));
        auto& largest=local[field(data.semantics[row-begin])];
        for(PetscInt j=0;j<count;++j) largest=std::max(largest,std::abs(values[j]));
        EONSIM_PETSC(MatRestoreRow(transpose.get(),row,&count,&columns,&values));
    }
    EONSIM_PETSC(MPI_Allreduce(local,maximum,7,MPI_DOUBLE,MPI_MAX,comm));
    EONSIM_PETSC(VecGetArray(right_scale.get(),&scale));
    for(PetscInt i=0;i<end-begin;++i) {
        const auto magnitude=maximum[field(data.semantics[i])];
        scale[i]=data.active[i]&&magnitude>0?1./magnitude:1.;
        valid=valid&&scale[i]>0&&std::isfinite(scale[i]);
        // x=R*y: coarse candidates must be R^-1 times physical modes.
        for(auto& candidate:data.candidates[i]) candidate/=scale[i];
    }
    EONSIM_PETSC(VecRestoreArray(right_scale.get(),&scale));
    check(comm,valid,"field column scaling is outside representable precision");
    EONSIM_PETSC(MatDiagonalScale(matrix,nullptr,right_scale.get()));
}

void Hierarchy::prepare_restriction_weights(Level& parent) {
    if(parent.restriction_weights.get()) return;
    EONSIM_PETSC(VecDuplicate(left_scale.get(),parent.restriction_weights.put()));
    EONSIM_PETSC(VecPointwiseDivide(parent.restriction_weights.get(),right_scale.get(),left_scale.get()));
    const PetscScalar* weights=nullptr;bool valid=true;
    EONSIM_PETSC(VecGetArrayRead(parent.restriction_weights.get(),&weights));
    for(std::size_t row=0;row<parent.data.active.size();++row)
        valid=valid&&weights[row]>0&&std::isfinite(weights[row]);
    EONSIM_PETSC(VecRestoreArrayRead(parent.restriction_weights.get(),&weights));
    check(comm,valid,"physical restriction weights are outside representable precision");
}

std::size_t Hierarchy::coefficient_bytes(Mat matrix) {
    if(!matrix) return 0;
    MatInfo info{};EONSIM_PETSC(MatGetInfo(matrix,MAT_LOCAL,&info));
    return static_cast<std::size_t>(info.nz_allocated)*sizeof(PetscScalar);
}

void Hierarchy::update_storage_stats() {
    stats.retained_fp64_operator_bytes=0;
    for(std::size_t i=0;i<levels.size();++i) {
        // The original fine P belongs to the outer nonlinear solver and
        // is not duplicated by this hierarchy. Count only owned extras.
        if(i>0||configuration.field_scaling)
            stats.retained_fp64_operator_bytes+=coefficient_bytes(levels[i].matrix.get());
        stats.retained_fp64_operator_bytes+=coefficient_bytes(levels[i].prolongation.get());
    }
}

void Hierarchy::release_native_setup() {
    const auto before=stats.retained_fp64_operator_bytes;
    // PETSc Galerkin product metadata retains references to its operands.
    // Native refresh rebuilds setup, so symbolic product contexts can go.
    for(std::size_t i=1;i<levels.size();++i) EONSIM_PETSC(MatProductClear(levels[i].matrix.get()));
    for(std::size_t i=0;i+1<levels.size();++i) {
        release_native_fsi_smoother_setup(levels[i].smoother);
        const auto patch=query_fsi_level_smoother_stats(levels[i].smoother);
        stats.fp32_value_bytes+=patch.patches.fp32_matrix_bytes;
        levels[i].matrix=PetscOwner<Mat,MatDestroy>{};
        levels[i].prolongation=PetscOwner<Mat,MatDestroy>{};
    }
    for(std::size_t i=0;i<levels.size();++i) {
        std::vector<Candidate>().swap(levels[i].data.candidates);
        std::vector<std::vector<PetscInt>>().swap(levels[i].data.blocks);
        if(i>0) {
            std::vector<DofKey>().swap(levels[i].data.semantics);
            std::vector<unsigned char>().swap(levels[i].data.trace);
        }
    }
    update_storage_stats();
    stats.released_fp64_operator_bytes=before-stats.retained_fp64_operator_bytes;
}

void Hierarchy::release_native_before_rebuild() {
    // The old numeric generation is already invalid. Retain only the fine
    // metadata needed to validate/retry refresh, and release old compact
    // matrices, patch factors, transfers and work vectors before allocating
    // replacement FP64 setup plus new FP32 storage. A construction failure
    // leaves ready=false and this metadata-only level; a later refresh can
    // safely rebuild it instead of dereferencing an empty level list.
    LevelData metadata=std::move(levels.front().data);
    coarse=PetscOwner<KSP,KSPDestroy>{};
    levels.clear();levels.emplace_back();levels.front().data=std::move(metadata);
    left_scale=PetscOwner<Vec,VecDestroy>{};right_scale=PetscOwner<Vec,VecDestroy>{};
    scaled_input=PetscOwner<Vec,VecDestroy>{};scaled_output=PetscOwner<Vec,VecDestroy>{};
    stats.levels=0;stats.transfers.clear();
    stats.fp32_value_bytes=stats.retained_fp64_operator_bytes=stats.released_fp64_operator_bytes=0;
}

void Hierarchy::refresh(Mat matrix) {
    ready=false;
    PetscInt begin=0,end=0,old_begin=0,old_end=0,n=0,old_n=0;
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    EONSIM_PETSC(MatGetOwnershipRange(source_reference.get(),&old_begin,&old_end));
    EONSIM_PETSC(MatGetSize(matrix,&n,nullptr)); EONSIM_PETSC(MatGetSize(source_reference.get(),&old_n,nullptr));
    PetscObjectState current_graph=0; EONSIM_PETSC(MatGetNonzeroState(matrix,&current_graph));
    check(comm,matrix==source_reference.get()&&begin==old_begin&&end==old_end&&n==old_n&&current_graph==graph,
        "refresh changed hierarchy matrix identity, graph, ownership or dimension");
    bool same_constraints=true;
    for(PetscInt row=begin;row<end;++row) {
        PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
        EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
        bool identity=true,diagonal=false;
        for(PetscInt j=0;j<count;++j) {
            same_constraints=same_constraints&&std::isfinite(values[j]);
            if(columns[j]==row) { diagonal=true; identity=identity&&values[j]==1.; }
            else identity=identity&&values[j]==0.;
        }
        EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
        same_constraints=same_constraints&&(levels.front().data.active[row-begin]!=(identity&&diagonal));
    }
    check(comm,same_constraints,"refresh changed fine constraints or supplied nonfinite coefficients");
    PetscObjectState current_numeric_state=0;
    EONSIM_PETSC(MatGetState(matrix,&current_numeric_state));
    int local_changed=current_numeric_state!=numeric_state,changed=0;
    EONSIM_PETSC(MPI_Allreduce(&local_changed,&changed,1,MPI_INT,MPI_MAX,comm));
    bool reusable=false,unchanged_coupling_reuse=false,divergence_rebuild=false;
    bool drift_rebuild=false,age_rebuild=false;
    if(configuration.reuse_hierarchy&&changed) {
        stats.hierarchy_numeric_drift=signature_drift(matrix);
        drift_rebuild=stats.hierarchy_numeric_drift>configuration.hierarchy_drift;
        age_rebuild=hierarchy_age>=configuration.hierarchy_max_age;
        reusable=!age_rebuild&&!drift_rebuild&&!adaptation_pending;
        if(configuration.divergence_commuting) {
            bool full_pressure_span=true;
            for(const auto& level:stats.transfers)
                full_pressure_span=full_pressure_span&&level.pressure_rows==level.coarse_pressure_rows;
            if(!full_pressure_span) {
                // With fixed L/R and typed block-diagonal transfers,
                // unchanged fine B implies every Galerkin B is unchanged.
                // Exact comparison includes all remote primal couplings;
                // diagonal F/C changes alone do not invalidate closure.
                const bool same_B=unchanged_divergence(matrix);
                unchanged_coupling_reuse=reusable&&same_B;
                divergence_rebuild=!same_B;
                reusable=reusable&&same_B;
            }
        }
    }
    const bool periodic=configuration.spectral_refresh_period>0&&stats.refreshes%configuration.spectral_refresh_period==0;
    const bool must_rebuild=adaptation_pending||periodic||
        (changed&&((configuration.reuse_hierarchy&&!reusable)||
         (!reusable&&(configuration.native_fp32||configuration.field_scaling||configuration.smoother.patches.adaptive||
                      configuration.pressure_supremizers||configuration.divergence_preserving))));
    if(must_rebuild) {
        const bool adapted=adaptation_pending;
        if(adapted) {
            configuration.energy_steps=std::min<PetscInt>(3,configuration.energy_steps+1);
            configuration.spectral_modes=std::min<PetscInt>(8,configuration.spectral_modes+1);
        }
        if(configuration.native_fp32) release_native_before_rebuild();
        Hierarchy rebuilt(comm,matrix,levels.front().data.semantics,reference_coordinates,
            levels.front().data.trace,configuration,prefix,false,false);
        rebuilt.stats.solid_near_null_builds+=stats.solid_near_null_builds;
        rebuilt.stats.applications=stats.applications;
        rebuilt.stats.level_matvecs=stats.level_matvecs;
        rebuilt.stats.zero_start_skips=stats.zero_start_skips;
        rebuilt.stats.coarse_revisits=stats.coarse_revisits;
        rebuilt.stats.coarse_solves=stats.coarse_solves;
        rebuilt.stats.coarse_iterations=stats.coarse_iterations;
        rebuilt.stats.smoother_applications=stats.smoother_applications;
        rebuilt.stats.coarse_krylov_directions=stats.coarse_krylov_directions;
        rebuilt.stats.coarse_krylov_rank_drops=stats.coarse_krylov_rank_drops;
        rebuilt.stats.coarse_krylov_rejections=stats.coarse_krylov_rejections;
        rebuilt.stats.coarse_krylov_reductions=stats.coarse_krylov_reductions;
        rebuilt.stats.coarse_krylov_max_residual_ratio=stats.coarse_krylov_max_residual_ratio;
        rebuilt.stats.matrix_free_fine_actions=stats.matrix_free_fine_actions;
        rebuilt.stats.fine_bootstrap_actions=stats.fine_bootstrap_actions;
        rebuilt.stats.hierarchy_reuses=stats.hierarchy_reuses;
        rebuilt.stats.divergence_rebuilds=stats.divergence_rebuilds+(divergence_rebuild?1:0);
        rebuilt.stats.drift_rebuilds=stats.drift_rebuilds+(drift_rebuild?1:0);
        rebuilt.stats.age_rebuilds=stats.age_rebuilds+(age_rebuild?1:0);
        rebuilt.stats.unchanged_divergence_reuses=stats.unchanged_divergence_reuses;
        rebuilt.stats.symbolic_reuses=stats.symbolic_reuses;
        rebuilt.stats.adaptive_rebuilds=stats.adaptive_rebuilds+(adapted?1:0);
        rebuilt.stats.adaptive_probes=stats.adaptive_probes;
        rebuilt.stats.batched_reduction_groups=stats.batched_reduction_groups;
        rebuilt.stats.adaptive_residual_ratio=stats.adaptive_residual_ratio;
        rebuilt.stats.hierarchy_numeric_drift=stats.hierarchy_numeric_drift;
        rebuilt.stats.refreshes=stats.refreshes+1;
        rebuilt.stats.hierarchy_rebuilds=stats.hierarchy_rebuilds+1;
        coarse=std::move(rebuilt.coarse); levels=std::move(rebuilt.levels); stats=std::move(rebuilt.stats);
        left_scale=std::move(rebuilt.left_scale);right_scale=std::move(rebuilt.right_scale);
        scaled_input=std::move(rebuilt.scaled_input);scaled_output=std::move(rebuilt.scaled_output);
        hierarchy_reference=std::move(rebuilt.hierarchy_reference);
        divergence_entries=std::move(rebuilt.divergence_entries);divergence_reference=std::move(rebuilt.divergence_reference);
        configuration=rebuilt.configuration;hierarchy_age=0;adaptation_pending=false;
        numeric_state=current_numeric_state;
        if(owner) EONSIM_PETSC(PCSetFailedReason(owner,PC_NOERROR));
        ready=true; report(); return;
    }
    if(configuration.native_fp32) {
        // An unchanged numeric generation has no FP64 setup to refresh.
        // Its compact coefficients/factors are already the exact cache.
        if(owner) EONSIM_PETSC(PCSetFailedReason(owner,PC_NOERROR));
        ready=true;++stats.refreshes;return;
    }
    if(changed&&configuration.field_scaling) {
        EONSIM_PETSC(MatCopy(matrix,levels.front().matrix.get(),SAME_NONZERO_PATTERN));
        EONSIM_PETSC(MatDiagonalScale(levels.front().matrix.get(),left_scale.get(),right_scale.get()));
        if(levels.front().restriction_form.get()) {
            EONSIM_PETSC(MatCopy(levels.front().matrix.get(),levels.front().restriction_form.get(),SAME_NONZERO_PATTERN));
            EONSIM_PETSC(MatDiagonalScale(levels.front().restriction_form.get(),levels.front().restriction_weights.get(),nullptr));
        }
    }
    for(std::size_t i=0;i+1<levels.size();++i) {
        // Re-evaluating an unchanged distributed PtAP can reorder sums at
        // deeper levels. Avoid both that roundoff churn and needless exact
        // factor-cache misses by retaining a truly unchanged generation.
        if(changed) {
            Mat next=levels[i+1].matrix.get();
            Mat form=levels[i].restriction_form.get()?levels[i].restriction_form.get():levels[i].matrix.get();
            EONSIM_PETSC(MatPtAP(form,levels[i].prolongation.get(),MAT_REUSE_MATRIX,PETSC_DEFAULT,&next));
            ++stats.symbolic_reuses;
            if(configuration.k_cycle&&i>0) update_krylov_scale(levels[i]);
        }
        refresh_fsi_level_smoother(levels[i].smoother,levels[i].matrix.get());
        if(changed&&configuration.single_precision&&(i>0||!configuration.matrix_free_fine))
            levels[i].float_matrix.update(levels[i].matrix.get());
    }
    if(changed) {
        if(configuration.solid_block_return&&levels.size()>1) setup_solid_return();
        EONSIM_PETSC(KSPSetOperators(coarse.get(),levels.back().matrix.get(),levels.back().matrix.get()));
        EONSIM_PETSC(KSPSetReusePreconditioner(coarse.get(),PETSC_FALSE));
        EONSIM_PETSC(KSPSetUp(coarse.get()));
    }
    // Numerical freshness is controlled only by the caller's refresh
    // registry. A later J change must not silently rebuild coarse factors.
    EONSIM_PETSC(KSPSetReusePreconditioner(coarse.get(),PETSC_TRUE));
    if(owner) EONSIM_PETSC(PCSetFailedReason(owner,PC_NOERROR));
    if(reusable) {++stats.hierarchy_reuses;++hierarchy_age;
        if(unchanged_coupling_reuse) ++stats.unchanged_divergence_reuses;
    }
    numeric_state=current_numeric_state; ready=true; ++stats.refreshes;
}
} // namespace eonsim::fsi_mg_detail
