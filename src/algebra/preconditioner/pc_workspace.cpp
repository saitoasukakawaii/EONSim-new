#include "../linear/nest_product.hpp"
#include "pc_internal.hpp"
#include "schur_velocity.hpp"
#include "pressure_low_order.hpp"
#include "velocity_block_ilu.hpp"
#include "trace_response.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace eonsim::pc_detail {
namespace {
using SmallBlock=std::array<PetscScalar,16>;
// Invert only a 1--4 component local block, using pivoted elimination.
// The inverse is needed for sparse matrix products, never for the physical solve.
template<int n>
bool invert_block(SmallBlock& a,SmallBlock& h,bool equilibrate) {
    double scale=0;
    for(PetscInt i=0;i<n*n;++i) {
        if(!std::isfinite(a[i])) return false;
        scale=std::max(scale,std::abs(a[i]));
    }
    if(!(scale>0)) return false;
    std::array<double,4> rows{},columns{};
    if(equilibrate) {
        // Mixed velocity/pressure entries have different units. Invert R*A*C
        // after two-sided max equilibration, then return C*(R*A*C)^-1*R.
        // This changes only the local inverse calculation, never J or its RHS.
        for(PetscInt i=0;i<n;++i) {
            for(PetscInt j=0;j<n;++j) rows[i]=std::max(rows[i],std::abs(a[i*n+j]));
            if(!(rows[i]>0)) return false;
            for(PetscInt j=0;j<n;++j) a[i*n+j]/=rows[i];
        }
        for(PetscInt j=0;j<n;++j) {
            for(PetscInt i=0;i<n;++i) columns[j]=std::max(columns[j],std::abs(a[i*n+j]));
            if(!(columns[j]>0)) return false;
            for(PetscInt i=0;i<n;++i) a[i*n+j]/=columns[j];
        }
        scale=1.;
    }
    h.fill(0);
    for(PetscInt i=0;i<n;++i) h[i*n+i]=1.;
    for(PetscInt k=0;k<n;++k) {
        PetscInt pivot=k;
        for(PetscInt i=k+1;i<n;++i) if(std::abs(a[i*n+k])>std::abs(a[pivot*n+k])) pivot=i;
        if(std::abs(a[pivot*n+k])<=32*std::numeric_limits<double>::epsilon()*scale) return false;
        // In [A | H], future pivots read only the trailing columns of A.
        // Column k supplies the elimination factors once. Earlier columns
        // are dead scratch. Keep every column of H and its arithmetic order.
        if(k!=pivot) {
            for(PetscInt j=k;j<n;++j) std::swap(a[k*n+j],a[pivot*n+j]);
            for(PetscInt j=0;j<n;++j) std::swap(h[k*n+j],h[pivot*n+j]);
        }
        const double diagonal=a[k*n+k];
        for(PetscInt j=k+1;j<n;++j) a[k*n+j]/=diagonal;
        for(PetscInt j=0;j<n;++j) h[k*n+j]/=diagonal;
        for(PetscInt i=0;i<n;++i) if(i!=k) {
            const double factor=a[i*n+k];
            for(PetscInt j=k+1;j<n;++j) a[i*n+j]-=factor*a[k*n+j];
            for(PetscInt j=0;j<n;++j) h[i*n+j]-=factor*h[k*n+j];
        }
    }
    if(equilibrate) for(PetscInt i=0;i<n;++i) for(PetscInt j=0;j<n;++j) {
        // Wider intermediates avoid overflow when the two scale factors cancel.
        h[i*n+j]=static_cast<PetscScalar>(static_cast<long double>(h[i*n+j])/columns[i]/rows[j]);
    }
    return std::all_of(h.begin(),h.begin()+n*n,[](double v){return std::isfinite(v);});
}
bool invert_small(PetscInt n,SmallBlock& a,SmallBlock& h,bool equilibrate) {
    switch(n) {
        case 1: return invert_block<1>(a,h,equilibrate);
        case 2: return invert_block<2>(a,h,equilibrate);
        case 3: return invert_block<3>(a,h,equilibrate);
        case 4: return invert_block<4>(a,h,equilibrate);
        default: return false;
    }
}
} // namespace

Mat WallInverse::update(Mat k,const std::vector<std::vector<PetscInt>>& groups) {
    MPI_Comm comm=PetscObjectComm((PetscObject)k);
    if(!diagonal.get()) {
        PetscInt begin,end,global;
        EONSIM_PETSC(MatGetOwnershipRange(k,&begin,&end));
        EONSIM_PETSC(MatGetSize(k,&global,nullptr));
        std::vector<char> seen(end-begin,0);
        std::vector<PetscInt> rows,cols;
        rows.reserve(3*seen.size());
        cols.reserve(3*seen.size());
        bool valid=true;
        for(const auto& block:groups) {
            valid=valid&&!block.empty()&&block.size()<=3;
            for(auto row:block) {
                if(row<begin||row>=end||seen[row-begin]) {valid=false; continue;}
                seen[row-begin]=1;
                for(auto col:block) {rows.push_back(row);cols.push_back(col);}
            }
        }
        common_check(comm,valid&&std::find(seen.begin(),seen.end(),0)==seen.end(),
                     "wall response needs all solid components grouped by node");
        values.resize(rows.size());
        EONSIM_PETSC(MatCreate(comm,diagonal.put()));
        EONSIM_PETSC(MatSetSizes(diagonal.get(),end-begin,end-begin,global,global));
        EONSIM_PETSC(MatSetType(diagonal.get(),MATAIJ));
        EONSIM_PETSC(MatSetPreallocationCOO(diagonal.get(),static_cast<PetscCount>(rows.size()),
                                            rows.data(),cols.data()));
    }
    std::size_t offset=0;
    bool valid=true;
    for(const auto& block:groups) {
        const auto n=static_cast<PetscInt>(block.size());
        SmallBlock data{},inv{};
        EONSIM_PETSC(MatGetValues(k,n,block.data(),n,block.data(),data.data()));
        valid&=invert_small(n,data,inv,false);
        std::copy_n(inv.data(),n*n,values.data()+offset);
        offset+=static_cast<std::size_t>(n*n);
    }
    common_check(comm,valid,"singular or nonfinite solid node in wall response");
    EONSIM_PETSC(MatSetValuesCOO(diagonal.get(),values.data(),INSERT_VALUES));
    return diagonal.get();
}

// The root graph and index sets are immutable for a NonlinearSystem. Retain
// the same USER preconditioning Mat for PETSc and reuse symbolic products.
// PETSc records rank-local events. Balance the stack on exceptions too.
struct NodalEvents {
    PetscLogEvent build=-1,refresh=-1,extract=-1,pattern=-1,invert=-1,hb=-1,chb=-1,compose=-1;
    void enable(bool structure) {
        const std::string prefix=structure?"EonSolid":"EonPress";
        auto add=[&](const char* name,PetscLogEvent& event) {
            EONSIM_PETSC(PetscLogEventRegister((prefix+name).c_str(),PC_CLASSID,&event));
        };
        add("Build",build); add("Refresh",refresh); add("Extract",extract);
        add("Pattern",pattern); add("Inverse",invert); add("HB",hb);
        add("CHB",chb); add("Compose",compose);
    }
    template<class F> static void measure(PetscLogEvent event,F operation) {
        if(event<0) { operation(); return; }
        EONSIM_PETSC(PetscLogEventBegin(event,nullptr,nullptr,nullptr,nullptr));
        try { operation(); }
        catch(...) {
            (void)PetscLogEventEnd(event,nullptr,nullptr,nullptr,nullptr);
            throw;
        }
        EONSIM_PETSC(PetscLogEventEnd(event,nullptr,nullptr,nullptr,nullptr));
    }
};

struct NodalSchur {
    PcSchurUpdates::BlockSource native;
    NodalEvents events;
    MPI_Comm comm;
    bool mixed_fluid;
    PetscOwner<IS,ISDestroy> first_block,second_block;
    PetscOwner<Mat,MatDestroy> b,c,d,h,hb,chb,p,ch;
    SchurVelocity velocity;
    LowOrderPressure low_order;
    bool trace_only=false,split_trace=false;
    PetscOwner<Mat,MatDestroy> link_Q, predicted_B;
    Mat trace_Q=nullptr; // parent-owned H_u B
    Mat forcing() const {return predicted_B.get()?predicted_B.get():b.get();}
    PetscInt revision=0;
    TraceResponse::Handle response;
    std::unique_ptr<SchurWall> wall_response;
    std::unique_ptr<NodalSchur> trace;
    // The plan owns compact indices. Keep one packed private copy for
    // translation to root rows, without a heap allocation per node.
    struct ReadBlock {
        std::array<PetscInt,4> rows{};
        PetscInt count=0;
    };
    std::vector<ReadBlock> groups;
    std::vector<PetscScalar> inverse_values;
    NodalSchur(MPI_Comm communicator,const PcBlock& node,TraceResponse::Handle correction,bool wall=false):
        comm(communicator),mixed_fluid(node.nodal_structure_schur),trace_only(wall),
        response(std::move(correction)) {
        if(wall&&response&&response->wall.enabled()) wall_response=std::make_unique<SchurWall>();
        if(!wall&&!mixed_fluid) velocity.read(comm);
        const auto& child=node.split(0);
        const auto& compact=wall?node.trace_groups:(mixed_fluid?child.fluid_groups:child.velocity_groups);
        groups.reserve(compact.size());
        for(const auto& indices:compact) {
            auto& block=groups.emplace_back();
            // Leave malformed entries empty for the collective check below.
            if(indices.size()>block.rows.size()) continue;
            block.count=static_cast<PetscInt>(indices.size());
            std::copy(indices.begin(),indices.end(),block.rows.begin());
        }
        PetscBool profile=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_nodal_events",&profile,nullptr));
        if(profile) events.enable(mixed_fluid);
        const auto& first=wall?node.trace_rows:child.root_rows;
        const auto& second=node.split(1).root_rows;
        EONSIM_PETSC(ISCreateGeneral(comm,first.size(),first.data(),PETSC_COPY_VALUES,first_block.put()));
        EONSIM_PETSC(ISCreateGeneral(comm,second.size(),second.data(),PETSC_COPY_VALUES,second_block.put()));
        // A flag on the plan makes this collective even on empty trace owners.
        if(!wall&&node.nodal_trace) trace=std::make_unique<NodalSchur>(comm,node,response,true);
    }
    void prepare_inverse_pattern(Mat root) {
        // B has the same row ownership as A. Only the local diagonal nodal
        // blocks of A enter H, so avoid extracting a distributed A submatrix.
        PetscInt begin,end,global,local_rows,root_begin,root_end;
        EONSIM_PETSC(MatGetOwnershipRange(b.get(),&begin,&end));
        EONSIM_PETSC(MatGetSize(b.get(),&global,nullptr));
        EONSIM_PETSC(MatGetOwnershipRange(root,&root_begin,&root_end));
        EONSIM_PETSC(ISGetLocalSize(first_block.get(),&local_rows));
        std::vector<char> covered(end-begin,0);
        std::vector<PetscInt> rows,cols;
        bool valid=local_rows==end-begin;
        std::size_t entries=0;
        for(const auto& group:groups) {
            const auto n=group.count;
            if(n<1||n>(mixed_fluid?4:3)) { valid=false; continue; }
            entries+=static_cast<std::size_t>(n*n);
            for(PetscInt i=0;i<n;++i) {
                const auto row=group.rows[i];
                if(row<begin||row>=end||covered[row-begin]) { valid=false; continue; }
                covered[row-begin]=1;
            }
        }
        if(valid) {
            rows.reserve(entries);
            cols.reserve(entries);
            for(const auto& group:groups)
                for(PetscInt i=0;i<group.count;++i)
                    for(PetscInt j=0;j<group.count;++j) {
                        rows.push_back(group.rows[i]);
                        cols.push_back(group.rows[j]);
                    }
        }
        valid=valid&&std::all_of(covered.begin(),covered.end(),[](char value){return value!=0;});
        // The native velocity matrix already uses the nodal group numbering.
        if(!native) {
            // COO uses compact field rows. Translate only our private read map,
            // once, into the root of this solver (possibly an RCR bulk matrix).
            const PetscInt* indices=nullptr;
            EONSIM_PETSC(ISGetIndices(first_block.get(),&indices));
            if(valid) for(auto& group:groups) for(PetscInt i=0;i<group.count;++i) {
                auto& row=group.rows[i];
                row=indices[row-begin];
                valid=valid&&row>=root_begin&&row<root_end;
            }
            EONSIM_PETSC(ISRestoreIndices(first_block.get(),&indices));
        } else valid=valid&&begin==root_begin&&end==root_end;
        common_check(comm,valid,mixed_fluid?"incomplete nodal fluid block ownership":
                                          "incomplete nodal velocity block ownership");
        inverse_values.resize(rows.size());
        auto& local=wall_response?wall_response->nodal:h;
        EONSIM_PETSC(MatCreate(comm,local.put()));
        EONSIM_PETSC(MatSetSizes(local.get(),end-begin,end-begin,global,global));
        EONSIM_PETSC(MatSetType(local.get(),MATAIJ));
        // Every inverse is a full local 1--4 component block, including zeros.
        // COO owns its permutation after preparation; retain values in this
        // original group/row/column order. Empty owners participate with zero
        // entries, and no off-owner contribution or reverse exchange is needed.
        EONSIM_PETSC(MatSetPreallocationCOO(local.get(),static_cast<PetscCount>(rows.size()),rows.data(),cols.data()));
        EONSIM_PETSC(MatSetOption(local.get(),MAT_NEW_NONZERO_LOCATION_ERR,PETSC_TRUE));
    }
    void update(Mat root) {
        const bool first=!b.get();
        events.measure(first?events.build:events.refresh,[&]{update_matrix(root,first);});
        ++revision;
    }
    void extract_inverse(Mat root,bool first,bool keep_inverse=false,double* inverse_seconds=nullptr) {
        Mat source=root;
        const MatReuse reuse=first?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX;
        events.measure(events.extract,[&]{
            if(split_trace) {
                Mat sp,ps;
                EONSIM_PETSC(MatNestGetSubMat(source,2,1,&sp));
                EONSIM_PETSC(MatNestGetSubMat(source,1,2,&ps));
                EONSIM_PETSC(MatNestGetSubMat(source,2,2,&root));
                EONSIM_PETSC(MatCreateSubMatrix(sp,first_block.get(),second_block.get(),reuse,b.put()));
                EONSIM_PETSC(MatCreateSubMatrix(ps,second_block.get(),first_block.get(),reuse,c.put()));
                return;
            }
            if(native) {
                // A trial drift probe must not change the last accepted B/C/D
                // snapshot, even when probe and commit share a COO generation.
                using Leaf=PcSchurUpdates::Leaf;
                auto snapshot=[&](Leaf k,PetscOwner<Mat,MatDestroy>& matrix) {
                    Mat current=native(k);
                    if(first) EONSIM_PETSC(MatDuplicate(current,MAT_COPY_VALUES,matrix.put()));
                    else EONSIM_PETSC(MatCopy(current,matrix.get(),SAME_NONZERO_PATTERN));
                };
                snapshot(Leaf::Gradient,b);
                snapshot(Leaf::Divergence,c);
                snapshot(Leaf::Pressure,d);
                root=native(Leaf::Velocity);
                return;
            }
            EONSIM_PETSC(MatCreateSubMatrix(root,first_block.get(),second_block.get(),reuse,b.put()));
            EONSIM_PETSC(MatCreateSubMatrix(root,second_block.get(),first_block.get(),reuse,c.put()));
            if(!trace_only) EONSIM_PETSC(MatCreateSubMatrix(root,second_block.get(),second_block.get(),reuse,d.put()));
        });
        // Group membership, ownership and graph are fixed for this PC plan.
        // Validate and prepare the inverse scatter once, but extract/invert the
        // current nodal values on every requested numerical refresh.
        if(first) events.measure(events.pattern,[&]{prepare_inverse_pattern(root);});
        // Keep the extracted B_Gamma untouched for MatCreateSubMatrix reuse.
        // This same effective B trains the global model and forms Woodbury V.
        if(trace_only&&trace_Q) {
            EONSIM_PETSC(MatMatMult(response->restricted_L.get(),trace_Q,reuse,PETSC_DEFAULT,link_Q.put()));
            if(first) EONSIM_PETSC(MatDuplicate(b.get(),MAT_COPY_VALUES,predicted_B.put()));
            else {
                EONSIM_PETSC(MatZeroEntries(predicted_B.get()));
                EONSIM_PETSC(MatAXPY(predicted_B.get(),1.,b.get(),SUBSET_NONZERO_PATTERN));
            }
            EONSIM_PETSC(MatAXPY(predicted_B.get(),-1.,link_Q.get(),
                                 first?DIFFERENT_NONZERO_PATTERN:SUBSET_NONZERO_PATTERN));
        }
        const auto start=inverse_seconds?MPI_Wtime():0.;
        if(!keep_inverse) events.measure(events.invert,[&]{update_inverse(root,source);});
        if(inverse_seconds) *inverse_seconds+=MPI_Wtime()-start;
    }
    void update_backsolve() {
        const auto reuse=hb.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        EONSIM_PETSC(MatMatMult(h.get(),b.get(),reuse,PETSC_DEFAULT,hb.put()));
        if(velocity.defect) {
            velocity.correct(h.get(),hb.get());
            EONSIM_PETSC(PetscPrintf(comm,"schur_sweep order=%d omega=%.17g sweeps=%d\n",
                int(velocity.order),double(velocity.omega),velocity.omega?int(velocity.order):0));
        }
    }
    void update_matrix(Mat root,bool first,bool keep_trace=false,bool keep_inverse=false,
                       double* inverse_seconds=nullptr) {
        const MatReuse reuse=first?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX;
        extract_inverse(root,first,keep_inverse,inverse_seconds);
        if(trace_only) {
            // L = D_gamma H_gamma is also needed to project the pressure load.
            // Do not infer D_gamma from the transpose of the traction block.
            EONSIM_PETSC(MatMatMult(c.get(),h.get(),reuse,PETSC_DEFAULT,ch.put()));
            EONSIM_PETSC(MatMatMult(ch.get(),forcing(),reuse,PETSC_DEFAULT,chb.put()));
            return;
        }
        const bool predict=trace&&response&&response->predict_level;
        if(predict)
            common_check(comm,!keep_trace&&!keep_inverse&&!native&&!trace->split_trace,
                         "predictor requires one common M0 numeric generation");
        if(trace&&!keep_trace&&!predict) trace->update_matrix(root,first);
        if(first&&trace&&trace->split_trace) low_order.read(comm);
        if(!low_order.scale) {
            events.measure(events.hb,[&]{update_backsolve();});
            if(predict) {
                EONSIM_PETSC(MatCreateSubMatrix(root,trace->first_block.get(),first_block.get(),reuse,
                                               response->restricted_L.put()));
                if(response->predict_level==2) trace->trace_Q=hb.get();
                trace->update_matrix(root,first);
            }
            events.measure(events.chb,[&]{
                EONSIM_PETSC(MatMatMult(c.get(),hb.get(),reuse,PETSC_DEFAULT,chb.put()));
            });
        }
        events.measure(events.compose,[&]{compose(first);});
        if(trace&&response&&!keep_trace) response->refresh(root,trace->forcing(),trace->c.get(),trace->h.get(),p.get());
        if(first&&(velocity.lump||velocity.defect))
            EONSIM_PETSC(PetscPrintf(comm,"schur_velocity lump=%.12g defect=%.12g\n",
                                     double(velocity.lump),double(velocity.defect)));
    }
    void update_inverse(Mat root,Mat source=nullptr) {
        bool valid=true;
        const PetscScalar* sums=nullptr;
        PetscInt begin=0;
        PetscInt adjusted=0;
        if(velocity.defect) velocity.snapshot(root,first_block.get(),bool(native));
        if(velocity.lump) {
            if(velocity.adaptive) velocity.off_node.clear();
            velocity.row_sums(root,first_block.get(),bool(native));
            EONSIM_PETSC(VecGetOwnershipRange(velocity.sum.get(),&begin,nullptr));
            EONSIM_PETSC(VecGetArrayRead(velocity.sum.get(),&sums));
        }
        std::size_t offset=0;
        for(const auto& group:groups) {
            const auto& rows=group.rows;
            const PetscInt n=group.count;
            SmallBlock values{},inverse{};
            EONSIM_PETSC(MatGetValues(root,n,rows.data(),n,rows.data(),values.data()));
            if(velocity.lump) {
                // Scale the whole local block, preserving directional ratios.
                // The consistent P1 tetrahedral mass row sums to 2.5 times
                // its diagonal. Bound the blend by that ratio and suppress
                // negative off-node sums (e.g. diffusion-dominated rows).
                double extra=0.,diag=0.;
                for(PetscInt i=0;i<n;++i) {
                    extra+=sums[rows[i]-begin];
                    diag+=std::abs(values[i*n+i]);
                    for(PetscInt j=0;j<n;++j) extra-=values[i*n+j];
                }
                valid&=std::isfinite(extra)&&std::isfinite(diag);
                const double ratio=diag>0.?std::clamp(extra/diag,0.,1.5):0.;
                const double weight=1.+velocity.lump*ratio;
                adjusted+=weight>1.;
                if(velocity.adaptive) velocity.off_node.push_back(ratio);
                else for(PetscInt k=0;k<n*n;++k) values[k]*=weight;
            }
            if(!invert_small(n,values,inverse,mixed_fluid)) valid=false;
            std::copy_n(inverse.data(),n*n,inverse_values.data()+offset);
            offset+=static_cast<std::size_t>(n*n);
        }
        if(velocity.lump) {
            EONSIM_PETSC(VecRestoreArrayRead(velocity.sum.get(),&sums));
            // Piggyback coverage on the existing validity vote. A diffusion
            // dominated mesh can legitimately clip every weight back to one.
            PetscInt sums_global[3]={!valid,adjusted,static_cast<PetscInt>(groups.size())};
            EONSIM_PETSC(MPI_Allreduce(MPI_IN_PLACE,sums_global,3,MPIU_INT,MPI_SUM,comm));
            if(sums_global[0]) throw std::runtime_error("invalid lumped nodal velocity block");
            if(velocity.adaptive) {
                const double theta=velocity.blend(sums_global[1],sums_global[2]);
                std::size_t pos=0,i=0;
                for(const auto& group:groups) {
                    const double scale=1./(1.+theta*velocity.off_node[i++]);
                    for(PetscInt k=0;k<group.count*group.count;++k) inverse_values[pos++]*=scale;
                }
                EONSIM_PETSC(PetscPrintf(comm,"schur_adaptive theta=%.17g omega=%.17g\n",
                                         theta,double(velocity.omega)));
            }
            EONSIM_PETSC(PetscPrintf(comm,"schur_lump adjusted=%" PetscInt_FMT " total=%" PetscInt_FMT "\n",
                                     sums_global[1],sums_global[2]));
        } else common_check(comm,valid,trace_only?"singular, nonfinite or incomplete interface node block":
                               mixed_fluid?"singular, nonfinite or incomplete nodal fluid block":
                                          "singular, nonfinite or incomplete nodal velocity block");
        // INSERT_VALUES overwrites every prepared slot, so a newly zero
        // off-diagonal cannot retain an inverse from the preceding Jacobian.
        // Publish only after every rank has passed the current inverse checks.
        const Mat local=wall_response?wall_response->nodal.get():h.get();
        EONSIM_PETSC(MatSetValuesCOO(local,inverse_values.data(),INSERT_VALUES));
        if(trace_only&&response) {
            Mat polynomial=nullptr;
            if(wall_response)
                polynomial=wall_response->iterate(response->wall,root,first_block.get(),response->solid.get(),
                                                   split_trace,response->offsets,response->wall_groups);
            response->scale(source?source:root,forcing(),c.get(),local);
            // Publish the same effective H to C H B, C H r and the audit.
            if(wall_response) {
                const bool first=!h.get();
                SchurWall::product(local,polynomial,h);
                if(first) {
                    MatInfo info{};
                    EONSIM_PETSC(MatGetInfo(h.get(),MAT_GLOBAL_SUM,&info));
                    EONSIM_PETSC(PetscPrintf(comm,"schur_wall steps=%" PetscInt_FMT
                        " omega=%.17g weight=%.17g nnz=%.0f\n",response->wall.steps,
                        double(response->wall.omega),double(response->wall.weight),double(info.nz_used)));
                }
            }
        }
    }
    void compose(bool first) {
        if(low_order.scale) {
            low_order.update(d.get(),c.get(),h.get(),b.get(),p,first);
        } else if(first) {
            EONSIM_PETSC(MatDuplicate(chb.get(),MAT_COPY_VALUES,p.put()));
            EONSIM_PETSC(MatScale(p.get(),-1.));
            EONSIM_PETSC(MatAXPY(p.get(),1.,d.get(),DIFFERENT_NONZERO_PATTERN));
        } else {
            EONSIM_PETSC(MatZeroEntries(p.get()));
            EONSIM_PETSC(MatAXPY(p.get(),-1.,chb.get(),SUBSET_NONZERO_PATTERN));
            EONSIM_PETSC(MatAXPY(p.get(),1.,d.get(),SUBSET_NONZERO_PATTERN));
        }
        if(trace) EONSIM_PETSC(MatAXPY(p.get(),-1.,trace->chb.get(),
            first?DIFFERENT_NONZERO_PATTERN:SUBSET_NONZERO_PATTERN));
        if(first&&trace&&trace->split_trace) {
            MatInfo info{};
            EONSIM_PETSC(MatGetInfo(p.get(),MAT_GLOBAL_SUM,&info));
            EONSIM_PETSC(PetscPrintf(comm,"nest_pressure low_order=%.12g nnz=%.0f\n",
                                     double(low_order.scale),double(info.nz_used)));
        }
        if(mixed_fluid||trace||velocity.lump||velocity.defect) {
            bool finite=true;
            PetscInt begin,end;
            EONSIM_PETSC(MatGetOwnershipRange(p.get(),&begin,&end));
            for(PetscInt row=begin;row<end;++row) {
                PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
                EONSIM_PETSC(MatGetRow(p.get(),row,&count,&columns,&values));
                for(PetscInt j=0;j<count;++j) finite=finite&&std::isfinite(values[j]);
                EONSIM_PETSC(MatRestoreRow(p.get(),row,&count,&columns,&values));
            }
            common_check(comm,finite,trace?"nonfinite trace Schur approximation":"nonfinite nodal structure Schur approximation");
        }
    }
};

#include "split_sweep.hpp"
#include "selective_refresh.hpp"
#include "schur_reference.hpp"

// Diagnostic only. Compare the actual retained pressure matrix (including
// the frozen low-rank term) to a second, current nodal Schur approximation
// with an independently verified full structural solve. The two matrix
// trees, auxiliary KSP and pressure RHS sample are disjoint from training.
struct TraceAudit {
    using Vector=TraceResponse::Vector;
    std::shared_ptr<NodalSchur> retained;
    NodalSchur fresh;
    TraceResponse reference;
    SchurReference detailed;
    TraceRegions directions;
    Vector target,approx,actual,delta,frozen_load,correction;
    PetscInt correction_id=0,age=0,last_generation=0;

    TraceAudit(const PcBlock& node,const std::shared_ptr<NodalSchur>& state):
        retained(state),fresh(state->comm,node,nullptr) {
        auto& response=*state->response;
        reference.comm=state->comm;
        reference.report=true;
        reference.audit_interval=response.audit_interval;
        reference.offsets=response.offsets;
        EONSIM_PETSC(ISDuplicate(response.solid.get(),reference.solid.put()));
        Mat b=state->trace->b.get();
        directions.setup(state->comm,node,b,1,false);
        if(response.delta.policy.live_audit) {
            common_check(state->comm,!state->native&&!state->low_order.scale,
                         "live Schur audit requires AIJ and full order pressure");
            EONSIM_PETSC(MatCreateVecs(b,response.measured_output.put(),nullptr));
            EONSIM_PETSC(VecDuplicate(response.measured_output.get(),reference.probe.put()));
        }
        EONSIM_PETSC(MatCreateVecs(b,response.measured_load.put(),frozen_load.put()));
        for(auto* field:{&target,&approx,&actual,&delta,&correction})
            EONSIM_PETSC(VecDuplicate(response.measured_load.get(),field->put()));
    }

    void sample(const char* label) {
        auto& audit=reference;
        const auto q=audit.probe.get();
        const auto scale=TraceResponse::length(q);
        if(scale<=1.e-30) return;
        EONSIM_PETSC(VecScale(q,1./scale));
        auto& live=*fresh.trace;
        auto& old=*retained->trace;
        EONSIM_PETSC(MatMult(live.b.get(),q,audit.load.get()));
        const bool empty=TraceResponse::length(audit.load.get())<=1.e-30;
        if(empty&&!retained->response->delta.policy.errors) return;
        if(empty) EONSIM_PETSC(VecSet(audit.exact.get(),0.));
        const auto [reason,rel]=empty?std::make_pair(KSP_CONVERGED_ATOL,0.):audit.solve_response();

        // target = (P0_now - C_now H*_now B_now) q
        EONSIM_PETSC(MatMult(live.c.get(),audit.exact.get(),actual.get()));
        EONSIM_PETSC(MatMult(fresh.p.get(),q,target.get()));
        EONSIM_PETSC(MatMult(live.chb.get(),q,delta.get()));
        EONSIM_PETSC(VecAXPY(target.get(),1.,delta.get()));
        EONSIM_PETSC(VecAXPY(target.get(),-1.,actual.get()));
        const double denom=std::max(TraceResponse::length(target.get()),1.e-30);

        EONSIM_PETSC(MatMult(retained->p.get(),q,approx.get()));
        retained->response->delta.action(q,approx.get());
        EONSIM_PETSC(MatMult(old.chb.get(),q,delta.get()));
        const auto* model=retained->response->model.get();
        const auto* wood=retained->response->shared?retained->response->shared.get():(model?&model->wood:nullptr);
        if(wood&&wood->dim) {
            EONSIM_PETSC(MatMult(old.b.get(),q,frozen_load.get()));
            EONSIM_PETSC(VecSet(audit.error.get(),0.));
            for(int i=0;i<wood->dim;++i) {
                PetscScalar dot;
                EONSIM_PETSC(VecDot(wood->basis(i),frozen_load.get(),&dot));
                EONSIM_PETSC(VecAXPY(audit.error.get(),dot,wood->difference(i)));
            }
            EONSIM_PETSC(MatMult(old.c.get(),audit.error.get(),correction.get()));
            EONSIM_PETSC(VecAXPY(delta.get(),1.,correction.get()));
            EONSIM_PETSC(VecAXPY(approx.get(),-1.,correction.get()));
        }
        EONSIM_PETSC(VecAXPY(delta.get(),-1.,actual.get()));
        if(retained->response->delta.policy.errors)
            detailed.probe(correction_id,label,*retained,fresh,audit,approx.get(),target.get(),actual.get(),denom);
        EONSIM_PETSC(VecAXPY(approx.get(),-1.,target.get()));
        const double wall=TraceResponse::length(delta.get())/denom;
        const double total=TraceResponse::length(approx.get())/denom;
        common_check(audit.comm,std::isfinite(wall)&&std::isfinite(total),"invalid retained trace error");
        EONSIM_PETSC(PetscPrintf(audit.comm,"trace_drift correction=%" PetscInt_FMT
            " generation=%" PetscInt_FMT " age=%" PetscInt_FMT
            " probe=%s rank=%d reason=%d solve_rel=%.12g interface_schur_rel=%.12g"
            " schur_rel=%.12g reference=%.12g zero_load=%d decision_probe=%d\n",correction_id,last_generation,age,
            label,wood?wood->dim:0,int(reason),rel,wall,total,denom,int(empty),
            int(retained->response->delta.used_monitor&&std::string(label)=="residual")));
    }

    // Separate diagnostic trajectories only. The current velocity response
    // is computed in a private tree. The held interface term stays fixed.
    void live_probe(Mat root) {
        auto& s=*retained->response;
        auto& ref=detailed.coupled;
        ref.begin(s.comm,root);
        common_check(s.comm,ref.interval==1&&ref.current==root,
                     "live audit requires -eon_full_schur_interval 1");
        ref.current=nullptr;
        Vec q=reference.probe.get();
        int have=int(s.have_load);
        EONSIM_PETSC(MPI_Allreduce(MPI_IN_PLACE,&have,1,MPI_INT,MPI_MIN,s.comm));
        const double qnorm=have?TraceResponse::length(s.measured_output.get()):0.;
        common_check(s.comm,std::isfinite(qnorm),"nonfinite pressure monitor");
        const bool output=qnorm>1.e-30;
        if(output) EONSIM_PETSC(VecCopy(s.measured_output.get(),q));
        else directions.pressure(q,13);
        const double norm=TraceResponse::length(q);
        common_check(s.comm,norm>1.e-30&&std::isfinite(norm),"invalid pressure direction");
        EONSIM_PETSC(VecScale(q,1./norm));
        const double start=MPI_Wtime();
        fresh.extract_inverse(root,!fresh.b.get());
        fresh.update_backsolve();
        const auto reuse=fresh.chb.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        EONSIM_PETSC(MatMatMult(fresh.c.get(),fresh.hb.get(),reuse,PETSC_DEFAULT,fresh.chb.put()));
        EONSIM_PETSC(MatMult(retained->p.get(),q,actual.get()));
        EONSIM_PETSC(MatMult(fresh.d.get(),q,target.get()));
        EONSIM_PETSC(MatMult(fresh.chb.get(),q,delta.get()));
        EONSIM_PETSC(VecAXPY(target.get(),-1.,delta.get()));
        EONSIM_PETSC(MatMult(retained->trace->chb.get(),q,delta.get()));
        EONSIM_PETSC(VecAXPY(target.get(),-1.,delta.get()));
        auto result=FullSchurReference::evaluate(s.comm,root,fresh.second_block.get(),fresh.d.get(),
                                               q,actual.get(),target.get(),nullptr,ref.scale);
        EONSIM_PETSC(PetscPrintf(s.comm,"live_schur correction=%" PetscInt_FMT
            " source=%" PetscInt_FMT " probe=%s age=%" PetscInt_FMT " generation=%" PetscInt_FMT
            " valid=%d status=%s reason=%d iterations=%" PetscInt_FMT
            " true_rel=%.15g reference=%.15g held_rel=%.15g refreshed_rel=%.15g seconds=%.10g\n",
            correction_id,output?correction_id-1:0,output?"output":"holdout",age,retained->revision,
            int(result.valid),result.status,result.reason,result.iterations,result.true_rel,result.reference,
            result.schur_rel,result.target_gap_rel,MPI_Wtime()-start));
        s.have_load=false;
    }

    void inspect(Mat root) {
        auto& s=*retained->response;
        ++correction_id;
        age=last_generation==retained->revision?age+1:0;
        last_generation=retained->revision;
        // Reserve the first pressure RHS of the immediately preceding
        // correction. Never reset the history used by production fitting.
        s.request_load=correction_id%s.audit_interval==0;
        if((correction_id-1)%s.audit_interval==0) {
            if(s.delta.policy.live_audit) { live_probe(root); return; }
            fresh.update(root);
            if(s.delta.policy.errors) detailed.update(root,fresh);
            reference.start(root,fresh.trace->b.get());
            Vec q=reference.probe.get();
            if(s.delta.policy.errors&&detailed.joint.enabled()) {
                directions.pressure(q,13);
                detailed.joint.sample(correction_id,age,*retained,fresh,reference,
                                      detailed.coupled,detailed.velocity.get());
                s.have_load=false;
                return;
            }
            directions.pressure(q,0);
            sample("constant");
            directions.pressure(q,13);
            sample("holdout");
            if(s.delta.policy.errors) {
                directions.pressure(q,2);
                sample("smooth");
                directions.pressure(q,41);
                sample("high");
            }
            PetscInt begin,end;
            PetscScalar* out=nullptr;
            EONSIM_PETSC(VecGetOwnershipRange(q,&begin,&end));
            EONSIM_PETSC(VecGetArrayWrite(q,&out));
            for(PetscInt i=begin;i<end;++i) out[i-begin]=std::sin(.731*(i+1));
            EONSIM_PETSC(VecRestoreArrayWrite(q,&out));
            sample("independent");
            int has=int(s.have_load),all=0;
            EONSIM_PETSC(MPI_Allreduce(&has,&all,1,MPI_INT,MPI_MIN,s.comm));
            if(all) {
                EONSIM_PETSC(VecCopy(s.measured_load.get(),q));
                sample("residual");
            }
        }
        s.have_load=false;
    }
};

Mat SchurCache::nodal_inverse(const PcBlock& node) const { return nodal.at(&node)->h.get(); }
Mat SchurCache::nodal_backsolve(const PcBlock& node) const { return nodal.at(&node)->hb.get(); }
Mat SchurCache::trace_load(const PcBlock& node) const { return nodal.at(&node)->trace->ch.get(); }
Mat SchurCache::trace_pressure(const PcBlock& node) const { return nodal.at(&node)->trace->b.get(); }

void SchurCache::set_preconditioner(MPI_Comm comm,PC pc,const PcBlock& node,Mat root_matrix,PcSchurUpdates* updates) {
    if(node.pressure_schur) {
        common_check(comm,updates!=nullptr,"pressure Schur requires live numeric refresh state");
        auto& state=pressure[&node];
        if(!state) {
            const auto kind=node.pressure_schur==3?PressureSchurKind::lsc:
                node.pressure_schur==4?PressureSchurKind::bfbt:
                node.pressure_schur==6?PressureSchurKind::added_mass:PressureSchurKind::pcd;
            PressureComplianceLayout compliance;
            compliance.fluid_groups=node.pressure_fluid_groups;
            compliance.structure_groups=node.pressure_structure_groups;
            state=make_pressure_schur_state(comm,root_matrix,node.split(0).root_rows,
                node.split(1).root_rows,kind,compliance);
            updates->refreshers.push_back([state](Mat matrix){refresh_pressure_schur(state,matrix);});
        }
        EONSIM_PETSC(PCFieldSplitSetSchurPre(pc,PC_FIELDSPLIT_SCHUR_PRE_USER,pressure_schur_matrix(state)));
    } else if(node.nodal_schur||node.nodal_structure_schur) {
        common_check(comm,updates!=nullptr,"nodal Schur requires live numeric refresh state");
        // Independent main/inner/upper KSPs use the same numerical block.
        // Share its USER matrix and refresh it once per Jacobian assembly.
        // Structure P is K-G*H_F*E. Its implicit A keeps the full fluid
        // blocks and applies the configured approximate fluid response;
        // the root Jacobian is unchanged.
        auto& state=nodal[&node];
        if(!state) {
            state=std::make_shared<NodalSchur>(comm,node,response);
            if(updates->native_block) {
                common_check(comm,node.name=="fluid"&&state->trace&&!state->mixed_fluid,
                             "native FSI blocks require nodal_trace on the physical fluid split");
                state->native=updates->native_block;
                if(response) response->native_block=state->native;
            }
            state->update(root_matrix);
            if(state->trace&&response&&response->delta.policy.enabled()) {
                auto local=std::make_shared<SelectiveRefresh>(node,state,root_matrix);
                updates->advance=[local](Mat j,bool full){ local->advance(j,full); };
            }
            if(state->trace&&response&&response->audit_interval) {
                auto audit=std::make_shared<TraceAudit>(node,state);
                updates->inspect=[audit](Mat matrix){
                    auto& r=*audit->retained->response;
                    if(r.shared&&!r.shared_ready) {
                        // The solver creates the structure basis only during
                        // FieldSplit setup. Observe that basis, not the empty
                        // Woodbury state preceding setup. Avoid an owner cycle.
                        std::weak_ptr<TraceAudit> observer=audit;
                        r.after_projection=[observer](Mat current){
                            if(auto active=observer.lock()) active->inspect(current);
                        };
                    } else audit->inspect(matrix);
                };
            }
            updates->refreshers.push_back([state](Mat matrix){state->update(matrix);});
        }
        EONSIM_PETSC(PCFieldSplitSetSchurPre(pc,PC_FIELDSPLIT_SCHUR_PRE_USER,state->p.get()));
    } else EONSIM_PETSC(PCFieldSplitSetSchurPre(pc,
        node.added_mass_schur?PC_FIELDSPLIT_SCHUR_PRE_A11:PC_FIELDSPLIT_SCHUR_PRE_SELFP,nullptr));
}
} // namespace eonsim::pc_detail
