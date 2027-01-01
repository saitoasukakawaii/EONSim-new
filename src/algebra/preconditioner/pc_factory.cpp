#include "pc_internal.hpp"
#include "../../core/collective_stage.hpp"
#include "packed_icc.hpp"
#include "solid_balanced.hpp"
#include "solid_bddc.hpp"
#include "solid_coarse.hpp"
#include "trace_load.hpp"
#include "rev_feedback.hpp"
#include "eonsim/coupled_velocity_pc.hpp"
#include "eonsim/rcr_port_pc.hpp"
#include "eonsim/schur_solver.hpp"
#include "eonsim/monolithic_fsi_mg.hpp"
#include <petscblaslapack.h>
#include <cmath>
#include <memory>
#include <limits>
#include <cstdio>

namespace eonsim {
namespace {
using namespace pc_detail;
// Adaptive BDDC needs a positive definite symmetric subdomain operator.
// Measure the actual unmodified solid block, independently of any SPD hints
// attached by the local ICC solver. A small skew is not a proof of positivity.
void bind_solid_audit(MPI_Comm comm,Mat matrix,const PcBlock& plan,PcSchurUpdates* updates) {
    common_check(comm,plan.nodal_trace&&plan.children.size()==3&&updates,
                 "-pc_trace_solid_audit requires nodal_trace and numeric updates");
    auto audit=[comm,indices=plan.child("solid").root_rows,first=true](Mat p) mutable {
        PetscOwner<IS,ISDestroy> solid;
        PetscOwner<Mat,MatDestroy> s,skew;
        EONSIM_PETSC(ISCreateGeneral(comm,indices.size(),indices.data(),PETSC_COPY_VALUES,solid.put()));
        EONSIM_PETSC(MatCreateSubMatrix(p,solid.get(),solid.get(),MAT_INITIAL_MATRIX,s.put()));
        if(first) {
            EONSIM_PETSC(MatViewFromOptions(s.get(),nullptr,"-pc_trace_solid_view"));
            first=false;
        }
        PetscInt n=0;
        PetscReal norm=0.,delta=0.;
        EONSIM_PETSC(MatGetSize(s.get(),&n,nullptr));
        EONSIM_PETSC(MatNorm(s.get(),NORM_FROBENIUS,&norm));
        EONSIM_PETSC(MatTranspose(s.get(),MAT_INITIAL_MATRIX,skew.put()));
        EONSIM_PETSC(MatAXPY(skew.get(),-1.,s.get(),DIFFERENT_NONZERO_PATTERN));
        EONSIM_PETSC(MatNorm(skew.get(),NORM_FROBENIUS,&delta));
        common_check(comm,norm>0.&&std::isfinite(norm)&&std::isfinite(delta),"invalid solid audit matrix");
        EONSIM_PETSC(PetscPrintf(comm,"solid_audit rows=%" PetscInt_FMT " frobenius=%.12e relative_skew=%.12e\n",
                                  n,static_cast<double>(norm),static_cast<double>(delta/norm)));
    };
    audit(matrix);
    updates->refreshers.emplace_back(std::move(audit));
}
void option_default(const std::string& name,const char* value) {
    PetscBool found=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,name.c_str(),&found));
    if(!found) EONSIM_PETSC(PetscOptionsSetValue(nullptr,name.c_str(),value));
}
PetscErrorCode apply_nodal_velocity(PC pc,Vec rhs,Vec solution) {
    Mat inverse=nullptr;
    PetscCall(PCShellGetContext(pc,&inverse));
    return MatMult(inverse,rhs,solution);
}
// The Schur Amat is implicit. Project only the USER approximation D-C H B.
// One indicator per pressure owner, independent of the number of local ASM blocks.
struct PressureProjection {
    static constexpr int cap=16;
    PetscOwner<Vec,VecDestroy> columns[cap],work;
    Vec basis[cap]{};
    int owners=0;
    PetscBLASInt pivots[cap]{},dim=0;
    PetscScalar lu[cap*cap]{},rhs[cap]{};
    int rank=0;
    bool dirty=true,adjoint=false,report=false;
    PetscInt generation=0,applications=0;
    PetscOwner<Vec,VecDestroy> dual[cap];
    PetscInt rows=0;
    MPI_Comm comm=MPI_COMM_NULL;

    // Use only owned entries. Fold read errors into the same reduction
    // as the moments so no peer proceeds with a partial local product.
    PetscErrorCode dot(Vec a,Vec b,PetscScalar& sum) const {
        PetscInt m=0,n=0;
        if(VecGetLocalSize(a,&m)||VecGetLocalSize(b,&n)||m!=rows||n!=rows)
            return PETSC_ERR_ARG_SIZ;
        const PetscScalar *x=nullptr,*y=nullptr;
        PetscErrorCode err=VecGetArrayRead(a,&x);
        if(err) return err;
        err=VecGetArrayRead(b,&y);
        if(!err) {
            // Compensate the signed products before the two moments cancel.
            PetscScalar lost=0.;
            for(PetscInt k=0;k<rows;++k) {
                const auto term=x[k]*y[k]-lost;
                const auto next=sum+term;
                lost=(next-sum)-term;
                sum=next;
            }
            err=VecRestoreArrayRead(b,&y);
        }
        const auto restore=VecRestoreArrayRead(a,&x);
        return err?err:restore;
    }
    PetscErrorCode moments(Vec b,Vec y,PetscScalar* result,PC pc) {
        PetscFunctionBeginUser;
        const int count=b?dim:dim*dim;
        PetscScalar local[cap*cap+1]{},global[cap*cap+1]{};
        PCFailedReason failure=PC_NOERROR;
        if(PCGetFailedReason(pc,&failure)||failure!=PC_NOERROR) local[count]=1.;
        for(int k=0;k<count;++k) {
            const int i=k%dim;
            PetscScalar value=0.,subtract=0.;
            const auto err=b?dot(basis[i],b,value):dot(dual[i].get(),basis[k/dim],value);
            if(err||(b&&dot(dual[i].get(),y,subtract))) local[count]=1.;
            local[k]=value-subtract;
        }
        PetscCallMPI(MPI_Allreduce(local,global,count+1,MPIU_SCALAR,MPI_SUM,comm));
        PetscCheck(global[count]==0.,comm,PETSC_ERR_LIB,"Failed pressure PC or invalid pressure vectors");
        for(int k=0;k<count;++k) {
            PetscCheck(!PetscIsInfOrNanScalar(global[k]),comm,PETSC_ERR_FP,"Invalid adjoint moment");
            result[k]=global[k];
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode project(Vec v,PetscScalar* dst) {
        PetscFunctionBeginUser;
        PetscCall(VecMDot(v,dim,basis,dst));
        for(int i=0;i<dim;++i)
            PetscCheck(!PetscIsInfOrNanScalar(dst[i]),PETSC_COMM_SELF,PETSC_ERR_FP,"nonfinite pressure moment");
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // Small pivots alone miss nearly parallel columns. Measure the induced
    // one-norm with one streamed solve per direction, without storing an inverse.
    PetscReal column_norm(const PetscScalar* values) const {
        PetscReal sum=0.;
        for(int i=0;i<dim;++i) sum+=PetscAbsScalar(values[i]);
        return sum;
    }
    PetscErrorCode check_condition(PetscReal norm) {
        PetscFunctionBeginUser;
        PetscReal response=0.;
        for(int j=0;j<dim;++j) {
            PetscScalar probe[cap]{};
            probe[j]=1.;
            PetscBLASInt one=1,info=0;
            LAPACKgetrs_("N",&dim,&one,lu,&dim,pivots,probe,&dim,&info);
            const auto length=column_norm(probe);
            PetscCheck(!info&&!PetscIsInfOrNanReal(length),comm,PETSC_ERR_FP,
                       "Invalid pressure condition probe");
            response=PetscMax(response,length);
        }
        // This is a roundoff risk screen, not an error guarantee for Q or P.
        const auto risk=dim*PETSC_MACHINE_EPSILON*norm*response;
        if(report) PetscCall(PetscPrintf(comm,
            "pressure_adjoint refresh=%" PetscInt_FMT " dim=%d transpose=%d risk=%g accepted=%d\n",
            generation+1,int(dim),int(dim),double(risk),int(risk<=1.e-10)));
        PetscCheck(!PetscIsInfOrNanReal(risk)&&risk<=1.e-10,comm,PETSC_ERR_MAT_LU_ZRPVT,
                   "Ill-conditioned adjoint pressure projection");
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode factor(Mat p,PC pc) {
        PetscFunctionBeginUser;
        // Form the complete current basis before any dot product reads it.
        for(int j=0;j<owners;++j) {
            PetscCall(VecSet(basis[j],rank==j?1.:0.));
            if(dim>owners) {
                PetscCall(MatMult(p,basis[j],work.get()));
                const auto error=PCApply(pc,work.get(),basis[j+owners]);
                if(adjoint) {
                    // A subsequent column may enter a neighbor exchange.
                    PCFailedReason reason=PC_NOERROR;
                    const int bad=error||PCGetFailedReason(pc,&reason)||reason!=PC_NOERROR;
                    int any=0;
                    PetscCallMPI(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm));
                    PetscCheck(!any,comm,PETSC_ERR_LIB,"Pressure enrichment PC failed");
                } else PetscCall(error);
                PetscCall(VecAYPX(basis[j+owners],-1.,basis[j]));
            }
        }
        if(adjoint) {
            // P need not be symmetric. T^T Q is stored column-major for LAPACK.
            for(int j=0;j<dim;++j)
                PetscCall(MatMultTranspose(p,basis[j],dual[j].get()));
            PetscCall(moments(nullptr,nullptr,lu,pc));
        } else for(int j=0;j<dim;++j) {
            PetscCall(MatMult(p,basis[j],work.get()));
            PetscCall(project(work.get(),lu+j*dim));
        }

        PetscReal scale=0.,norm=0.;
        if(adjoint) for(int j=0;j<dim;++j) {
            const auto length=column_norm(lu+j*dim);
            PetscCheck(!PetscIsInfOrNanReal(length),comm,PETSC_ERR_FP,"Invalid pressure column norm");
            norm=PetscMax(norm,length);
        }
        for(int i=0;i<dim*dim;++i) scale=PetscMax(scale,PetscAbsScalar(lu[i]));
        PetscBLASInt info=0;
        LAPACKgetrf_(&dim,&dim,lu,&dim,pivots,&info);
        PetscCheck(!info,PETSC_COMM_SELF,PETSC_ERR_MAT_LU_ZRPVT,"singular pressure coarse matrix");
        for(int i=0;i<dim;++i)
            PetscCheck(PetscAbsScalar(lu[i*(dim+1)])>dim*PETSC_MACHINE_EPSILON*scale,
                       PETSC_COMM_SELF,PETSC_ERR_MAT_LU_ZRPVT,"degenerate pressure coarse pivot");
        if(adjoint) PetscCall(check_condition(norm));
        if(report) { ++generation; applications=0; }
        dirty=false;
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};
using ProjectionHandle=std::shared_ptr<PressureProjection>;
PetscErrorCode destroy_projection(void* raw) {
    delete static_cast<ProjectionHandle*>(raw);
    return PETSC_SUCCESS;
}
PetscErrorCode correct_pressure(KSP ksp,Vec b,Vec y,void* raw) {
    PetscFunctionBeginUser;
    auto& s=*static_cast<PressureProjection*>(raw);
    Mat p=nullptr;
    PetscCall(KSPGetOperators(ksp,nullptr,&p));
    if(s.dirty) {
        PC pc;
        PetscCall(KSPGetPC(ksp,&pc));
        PetscCall(s.factor(p,pc));
    }
    if(s.adjoint) {
        PC pc=nullptr;
        PetscCall(KSPGetPC(ksp,&pc));
        PetscCall(s.moments(b,y,s.rhs,pc));
    } else {
        PetscCall(MatMult(p,y,s.work.get()));
        PetscCall(VecAYPX(s.work.get(),-1.,b));
        PetscCall(s.project(s.work.get(),s.rhs));
    }
    PetscBLASInt one=1,info=0;
    LAPACKgetrs_("N",&s.dim,&one,s.lu,&s.dim,s.pivots,s.rhs,&s.dim,&info);
    PetscCheck(!info,PETSC_COMM_SELF,PETSC_ERR_LIB,"pressure coarse solve failed");
    for(int i=0;i<s.dim;++i)
        PetscCheck(!PetscIsInfOrNanScalar(s.rhs[i]),PETSC_COMM_SELF,PETSC_ERR_FP,"nonfinite pressure correction");
    PetscCall(VecMAXPY(y,s.dim,s.rhs,s.basis));
    if(s.report) {
        ++s.applications;
        PetscCall(PetscPrintf(s.comm,"pressure_adjoint generation=%" PetscInt_FMT
            " apply=%" PetscInt_FMT " explicit_recomputes=0\n",s.generation,s.applications));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
}
void pc_detail::bind_pressure_projection(MPI_Comm comm,KSP sub,PcSchurUpdates& updates) {
    PetscBool enabled=PETSC_FALSE;
    PetscBool enrich=PETSC_FALSE,adjoint=PETSC_FALSE;
    const auto a=PetscOptionsGetBool(nullptr,nullptr,"-nodal_pressure_projection",&enabled,nullptr);
    const auto b=PetscOptionsGetBool(nullptr,nullptr,"-nodal_pressure_enrich",&enrich,nullptr);
    const auto c=PetscOptionsGetBool(nullptr,nullptr,"-nodal_pressure_adjoint_projection",&adjoint,nullptr);
    PetscBool report=PETSC_FALSE;
    const auto d=PetscOptionsGetBool(nullptr,nullptr,"-nodal_pressure_adjoint_report",&report,nullptr);
    int local=(a||b||c||d)?16:enabled+2*enrich+4*adjoint+8*report,votes=0,size=0;
    MPI_Comm_size(comm,&size);
    if(MPI_Allreduce(&local,&votes,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("pressure projection option vote failed");
    if(!votes) return;
    common_check(comm,votes<16&&local==votes&&(!report||adjoint)&&enabled&&size*(1+enrich)<=PressureProjection::cap,
                 "pressure projection requires unanimous enable and at most 16 columns");
    PetscBool single=PETSC_FALSE,asmpc=PETSC_FALSE;
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(sub,&pc));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(sub),KSPPREONLY,&single));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCASM,&asmpc));
    common_check(comm,single&&asmpc,"pressure projection requires PREONLY ASM");
    Mat p=nullptr;
    EONSIM_PETSC(KSPGetOperators(sub,nullptr,&p));
    PetscInt m,n;
    EONSIM_PETSC(MatGetLocalSize(p,&m,&n));
    common_check(comm,m==n&&m>0,"pressure projection requires nonempty matching ownership");
    auto state=std::make_shared<PressureProjection>();
#if defined(PETSC_USE_COMPLEX) || !defined(PETSC_USE_REAL_DOUBLE)
    if(adjoint) throw std::runtime_error("adjoint projection requires real double precision");
#endif
    if(adjoint) {
        PetscBool supported=PETSC_FALSE;
        EONSIM_PETSC(MatHasOperation(p,MATOP_MULT_TRANSPOSE,&supported));
        common_check(comm,supported,"pressure transpose operation unavailable");
    }
    state->comm=PetscObjectComm(reinterpret_cast<PetscObject>(sub));
    state->adjoint=adjoint;
    state->report=report;
    if(report) EONSIM_PETSC(PetscPrintf(comm,"pressure_adjoint setup owners=%d rows=%" PetscInt_FMT "\n",size,m));
    state->rows=m;
    state->owners=size;
    state->dim=size*(1+enrich);
    MPI_Comm_rank(comm,&state->rank);
    EONSIM_PETSC(MatCreateVecs(p,nullptr,state->work.put()));
    for(int j=0;j<state->dim;++j) {
        EONSIM_PETSC(VecDuplicate(state->work.get(),state->columns[j].put()));
        if(adjoint) EONSIM_PETSC(VecDuplicate(state->work.get(),state->dual[j].put()));
        state->basis[j]=state->columns[j].get();
    }
    PetscOwner<PetscContainer,PetscContainerDestroy> holder;
    EONSIM_PETSC(PetscContainerCreate(comm,holder.put()));
    auto ref=std::make_unique<ProjectionHandle>(state);
    EONSIM_PETSC(PetscContainerSetPointer(holder.get(),ref.get()));
    EONSIM_PETSC(PetscContainerSetUserDestroy(holder.get(),destroy_projection));
    ref.release();
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(sub),"EONSimPressureProjection",
                                  reinterpret_cast<PetscObject>(holder.get())));
    updates.refreshers.push_back([state](Mat){state->dirty=true;});
    EONSIM_PETSC(KSPSetPostSolve(sub,correct_pressure,state.get()));
}
namespace {
// The LOWER factor has already computed u0 and p. Finish u=u0-H*B*p
// without another solve of the unmodified velocity right-hand side.
struct NodalCorrection {
    PetscOwner<Vec,VecDestroy> pressure,delta;
    PetscOwner<Mat,MatDestroy> hb;
};
PetscErrorCode destroy_nodal_correction(void* raw) {
    delete static_cast<NodalCorrection*>(raw);
    return PETSC_SUCCESS;
}
PetscErrorCode finish_nodal_correction(KSP solver,Vec,Vec x,void* raw) {
    PetscFunctionBeginUser;
    auto& state=*static_cast<NodalCorrection*>(raw);
    PC pc;
    IS velocity=nullptr,pressure=nullptr;
    PetscCall(KSPGetPC(solver,&pc));
    PetscCall(PCFieldSplitGetISByIndex(pc,0,&velocity));
    PetscCall(PCFieldSplitGetISByIndex(pc,1,&pressure));
    PetscCall(VecISCopy(x,pressure,SCATTER_REVERSE,state.pressure.get()));
    // The same H*B is refreshed in place to construct the USER Schur matrix.
    PetscCall(MatMult(state.hb.get(),state.pressure.get(),state.delta.get()));
    PetscCall(VecISAXPY(x,velocity,-1.,state.delta.get()));
    PetscFunctionReturn(PETSC_SUCCESS);
}
void bind_nodal_correction(MPI_Comm comm,KSP ksp,Mat hb) {
    PetscBool single=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp),KSPPREONLY,&single));
    common_check(comm,single,"nodal_correction requires PREONLY fluid solve");
    auto state=std::make_unique<NodalCorrection>();
    EONSIM_PETSC(MatCreateVecs(hb,state->pressure.put(),state->delta.put()));
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(hb)));
    *state->hb.put()=hb;
    PetscOwner<PetscContainer,PetscContainerDestroy> holder;
    EONSIM_PETSC(PetscContainerCreate(comm,holder.put()));
    EONSIM_PETSC(PetscContainerSetPointer(holder.get(),state.get()));
    EONSIM_PETSC(PetscContainerSetUserDestroy(holder.get(),destroy_nodal_correction));
    auto* context=state.release();
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(ksp),"EONSimNodalCorrection",
                                  reinterpret_cast<PetscObject>(holder.get())));
    EONSIM_PETSC(KSPSetPostSolve(ksp,finish_nodal_correction,context));
}
void check_nodal_parent(MPI_Comm comm,KSP solver) {
    PetscBool scaled=PETSC_FALSE;
    const char* prefix=nullptr;
    EONSIM_PETSC(KSPGetDiagonalScale(solver,&scaled));
    EONSIM_PETSC(KSPGetOptionsPrefix(solver,&prefix));
    check_nodal_parent_scale(comm,prefix?prefix:"",scaled);
}
template<class Fill>
PetscOwner<MatNullSpace,MatNullSpaceDestroy> orthogonal_space(MPI_Comm comm,Mat matrix,int count,Fill fill) {
    std::vector<PetscOwner<Vec,VecDestroy>> basis;
    for(int j=0;j<count;++j) {
        PetscOwner<Vec,VecDestroy> mode;
        EONSIM_PETSC(MatCreateVecs(matrix,mode.put(),nullptr));
        PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArray(mode.get(),&values));
        fill(values,j);
        EONSIM_PETSC(VecRestoreArray(mode.get(),&values));
        // Same two-pass distributed MGS and rank threshold as solid_return.cpp.
        PetscReal original_norm=0.;
        EONSIM_PETSC(VecNorm(mode.get(),NORM_2,&original_norm));
        common_check(comm,std::isfinite(original_norm),"nonfinite near-nullspace candidate");
        if(original_norm==0.) continue;

        // Two-pass distributed modified Gram-Schmidt removes modes made
        // dependent by ragged components, constraints, or degenerate geometry.
        for(int pass=0;pass<2;++pass) for(const auto& q:basis) {
            PetscScalar coefficient=0.;
            EONSIM_PETSC(VecDot(q.get(),mode.get(),&coefficient));
            EONSIM_PETSC(VecAXPY(mode.get(),-coefficient,q.get()));
        }
        PetscReal norm=0.;
        EONSIM_PETSC(VecNorm(mode.get(),NORM_2,&norm));
        common_check(comm,std::isfinite(norm),"nonfinite orthogonalized near-nullspace candidate");
        if(norm<=256.*std::numeric_limits<double>::epsilon()*original_norm) continue;
        EONSIM_PETSC(VecScale(mode.get(),1./norm));
        basis.push_back(std::move(mode));
    }

    if(basis.empty()) return {};

    bool orthonormal=true;
    for(std::size_t i=0;i<basis.size();++i) {
        PetscReal norm=0.;
        EONSIM_PETSC(VecNorm(basis[i].get(),NORM_2,&norm));
        orthonormal=orthonormal&&std::isfinite(norm)&&std::abs(norm-1.)<=1e-12;
        for(std::size_t j=0;j<i;++j) {
            PetscScalar product=0.;
            EONSIM_PETSC(VecDot(basis[i].get(),basis[j].get(),&product));
            orthonormal=orthonormal&&std::isfinite(PetscRealPart(product))&&
                std::abs(PetscRealPart(product))<=1e-12;
        }
    }
    common_check(comm,orthonormal,"near-nullspace basis is not globally orthonormal");

    std::vector<Vec> vectors;
    vectors.reserve(basis.size());
    for(const auto& mode:basis) vectors.push_back(mode.get());
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> near_nullspace;
    EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_FALSE,static_cast<PetscInt>(vectors.size()),
        vectors.data(),near_nullspace.put()));
    return near_nullspace;
}
PetscOwner<MatNullSpace,MatNullSpaceDestroy> solid_space(MPI_Comm comm,Mat matrix,const PcBlock& node) {
    return orthogonal_space(comm,matrix,6,[&](PetscScalar* values,int j) {
        for(std::size_t i=0;i<node.solid_candidates.size();++i) values[i]=node.solid_candidates[i][j];
    });
}

// FieldSplit SELFP replaces its explicit P when the tangent changes. PETSc
// 3.23 transfers exact kernels to that matrix, but omits interpolation hints.
// Decorate P at construction time, before PCSetUpOnBlocks can build GAMG.
constexpr char schur_build_key[]="MatSchurComplementGetPmat_C";
PetscErrorCode field_schur_pmat(Mat schur,MatReuse reuse,Mat* p) {
    PetscFunctionBeginUser;
    if(reuse==MAT_IGNORE_MATRIX) PetscFunctionReturn(PETSC_SUCCESS);
    auto object=reinterpret_cast<PetscObject>(schur);
    // Delegate to the public PETSc implementation with our hook temporarily
    // removed. Restore it even on errors. Do not change the inverse policy.
    PetscCall(PetscObjectComposeFunction(object,schur_build_key,nullptr));
    const auto error=MatSchurComplementGetPmat(schur,reuse,p);
    PetscCall(PetscObjectComposeFunction(object,schur_build_key,field_schur_pmat));
    PetscCall(error);
    MatNullSpace space=nullptr;
    PetscCall(MatGetNearNullSpace(schur,&space));
    PetscCall(MatSetNearNullSpace(*p,space));
    PetscFunctionReturn(PETSC_SUCCESS);
}

void attach_field_space(MPI_Comm comm,KSP ksp,const PcBlock& node,bool report) {
    if(!node.near_modes) return;
    check_nodal_parent(comm,ksp);
    Mat a=nullptr,p=nullptr;
    EONSIM_PETSC(KSPGetOperators(ksp,&a,&p));
    PetscInt rows,cols,begin,end,col_begin,col_end;
    EONSIM_PETSC(MatGetSize(p,&rows,&cols));
    EONSIM_PETSC(MatGetOwnershipRange(p,&begin,&end));
    EONSIM_PETSC(MatGetOwnershipRangeColumn(p,&col_begin,&col_end));
    const auto n=node.near_components.size();
    common_check(comm,rows==node.global&&cols==rows&&begin==node.begin&&begin==col_begin&&
        end==col_end&&static_cast<std::size_t>(end-begin)==n&&
        (node.near_modes!=6||node.near_coordinates.size()==n),
        "near-nullspace row/column ownership mismatch at "+node.name);

    // A global origin preserves the rigid span on partition boundaries. Use
    // the reference positions of active rows, including partially fixed nodes.
    std::array<double,3> center{};
    if(node.near_modes==6) {
        std::array<double,3> local{};
        for(const auto& x:node.near_coordinates)
            for(int k=0;k<3;++k) local[k]+=x[k];
        collective::check(comm,MPI_Allreduce(local.data(),center.data(),3,MPI_DOUBLE,MPI_SUM,comm));
        for(auto& x:center) x/=static_cast<double>(rows);
    }
    auto space=orthogonal_space(comm,p,node.near_modes,[&](PetscScalar* values,int j) {
        for(std::size_t i=0;i<n;++i) {
            const int c=node.near_components[i];
            if(j<3) values[i]=c==j?1.:0.; // port c=3 is never a pressure vertex
            else {
                const auto& x=node.near_coordinates[i];
                const int a=(c+1)%3,b=(c+2)%3;
                values[i]=j-3==a?x[b]-center[b]:j-3==b?center[a]-x[a]:0.;
            }
        }
    });
    // Near modes are interpolation hints only, including for the pressure
    // Schur P. Never project the RHS, pin pressure, or alter the exact kernel.
    EONSIM_PETSC(MatSetNearNullSpace(p,space.get()));
    // PETSc 3.23 HYPRE queries pc->mat. For a Schur leaf A can be implicit
    // while GAMG and the auxiliary pressure solver operate on the assembled P.
    if(a!=p) {
        PetscInt first,last;
        EONSIM_PETSC(MatGetOwnershipRangeColumn(a,&first,&last));
        common_check(comm,first==col_begin&&last==col_end,"different A/P near-space layouts");
        EONSIM_PETSC(MatSetNearNullSpace(a,space.get()));
    }
    MatNullSpace attached=nullptr;
    EONSIM_PETSC(MatGetNearNullSpace(p,&attached));
    common_check(comm,attached==space.get(),"near-nullspace attachment failed at "+node.name);
    if(report) {
        PetscInt kept=0;
        if(attached) EONSIM_PETSC(MatNullSpaceGetVecs(attached,nullptr,&kept,nullptr));
        EONSIM_PETSC(PetscPrintf(comm,"fsi_near_nullspace field=%s requested=%d retained=%" PetscInt_FMT "\n",
            node.name.c_str(),node.near_modes,kept));
    }
}

// PETSc HPDDM on the assembled structure P. Harmonic extension builds the
// auxiliary spectral problems algebraically without a fictitious Neumann Mat.
void set_structural_hpddm(MPI_Comm comm,PC pc,const std::string& prefix,bool report) {
#if defined(PETSC_HAVE_HPDDM)
    int ranks=0;
    EONSIM_PETSC(MPI_Comm_size(comm,&ranks));
    const std::string stem="-"+prefix+"pc_hpddm_";
    if(ranks>1) {
        option_default(stem+"harmonic_overlap","1");
        option_default(stem+"levels_1_eps_nev","4");
        option_default(stem+"levels_1_st_pc_type","lu");
        option_default(stem+"levels_1_eps_pc_type","lu");
        option_default(stem+"levels_1_pc_type","asm");
        option_default(stem+"levels_1_sub_pc_type","lu");
        option_default(stem+"coarse_mat_type","aij");
    }
    EONSIM_PETSC(PCSetType(pc,PCHPDDM));
    EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
    EONSIM_PETSC(PCHPDDMSetCoarseCorrectionType(pc,PC_HPDDM_COARSE_CORRECTION_BALANCED));
    if(report) EONSIM_PETSC(PetscPrintf(comm,"solid_hpddm prefix=%s ranks=%d harmonic=%d\n",
        prefix.c_str(),ranks,int(ranks>1)));
#else
    (void)pc; (void)prefix; (void)report;
    common_check(comm,false,"PETSc HPDDM support is required");
#endif
}

void configure_solid_hpddm(MPI_Comm comm,KSP ksp,PC pc,bool report) {
    const char* prefix=nullptr;
    EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&prefix));
    EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
    set_structural_hpddm(comm,pc,prefix?prefix:"",report);
    EONSIM_PETSC(KSPSetFromOptions(ksp));
    check_nodal_parent(comm,ksp);
    PetscBool hpddm=PETSC_FALSE,single=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCHPDDM,&hpddm));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp),KSPPREONLY,&single));
    common_check(comm,hpddm&&single,"HPDDM structure requires PREONLY/HPDDM");
}

void configure_solid_balanced(MPI_Comm comm,KSP ksp,PC pc,const PcBlock& node,bool report) {
    const char* raw=nullptr;
    EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&raw));
    const std::string prefix=raw?raw:"";
    const auto settings=balanced_options(comm,prefix);
    EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
    EONSIM_PETSC(PCSetType(pc,PCNONE));
    EONSIM_PETSC(PCSetType(pc,PCSHELL));
    EONSIM_PETSC(KSPSetFromOptions(ksp));
    check_nodal_parent(comm,ksp);
    PetscBool shell=PETSC_FALSE,single=PETSC_FALSE,reuse=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCSHELL,&shell));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp),KSPPREONLY,&single));
    EONSIM_PETSC(KSPGetReusePreconditioner(ksp,&reuse));
    Mat a=nullptr;
    EONSIM_PETSC(KSPGetOperators(ksp,nullptr,&a));
    PetscInt begin,end,cols,n,m;
    EONSIM_PETSC(MatGetOwnershipRange(a,&begin,&end));
    EONSIM_PETSC(MatGetSize(a,&m,&n));
    EONSIM_PETSC(MatGetLocalSize(a,nullptr,&cols));
    common_check(comm,shell&&single&&!reuse&&m==n&&n==node.global&&begin==node.begin&&
        cols==end-begin&&static_cast<std::size_t>(cols)==node.solid_candidates.size(),
        "balanced solid needs matching PREONLY/SHELL rows with numerical refresh enabled");
    auto state=std::make_unique<balanced::State>();
    state->options=settings;
    state->report=report;
    if(report) {
        EONSIM_PETSC(PetscLogEventRegister("EonBalBuild",PC_CLASSID,&state->build_event));
        EONSIM_PETSC(PetscLogEventRegister("EonBalBase",PC_CLASSID,&state->base_event));
        EONSIM_PETSC(PetscLogEventRegister("EonBalLocal",PC_CLASSID,&state->local_event));
        EONSIM_PETSC(PetscLogEventRegister("EonBalReduce",PC_CLASSID,&state->reduce_event));
        EONSIM_PETSC(PetscLogEventRegister("EonBalUpdate",PC_CLASSID,&state->update_event));
    }
    state->rows=cols;
    state->begin=begin;
    state->global=n;
    state->seeds=solid_space(comm,a,node);
    common_check(comm,state->seeds.get()!=nullptr,"empty balanced solid rigid space");
    PetscInt seeds=0;
    EONSIM_PETSC(MatNullSpaceGetVecs(state->seeds.get(),nullptr,&seeds,nullptr));
    common_check(comm,seeds>0&&seeds<=settings.limit&&seeds<n,
        "balanced_max_modes must fit the independent rigid space and leave a proper complement");
    EONSIM_PETSC(MatCreateVecs(a,state->work.put(),nullptr));
    EONSIM_PETSC(PCCreate(comm,state->base.put()));
    const auto base=state->base.get();
    const std::string inner=prefix+"balanced_";
    EONSIM_PETSC(PCSetOptionsPrefix(base,inner.c_str()));
    if(settings.hpddm) set_structural_hpddm(comm,base,inner,report);
    else if(settings.asm_lu||settings.asm_cholesky) EONSIM_PETSC(PCSetType(base,PCASM));
    else if(settings.hypre) {
#if defined(PETSC_HAVE_HYPRE)
        EONSIM_PETSC(PCSetType(base,PCHYPRE));
        EONSIM_PETSC(PCHYPRESetType(base,"boomeramg"));
        // PETSc 3.23.7 BoomerAMG defaults to one fixed cycle at zero tolerance.
        // Do not inject defaults into the process-wide options database.
#endif
    } else EONSIM_PETSC(PCSetType(base,PCJACOBI));
    EONSIM_PETSC(PCSetFromOptions(base));
    EONSIM_PETSC(PCSetErrorIfFailure(base,PETSC_TRUE));
    PetscBool expected=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(base),
        settings.hpddm?PCHPDDM:(settings.asm_lu||settings.asm_cholesky)?PCASM:settings.hypre?PCHYPRE:PCJACOBI,&expected));
    common_check(comm,expected,"unexpected balanced solid base preconditioner");
#if defined(PETSC_HAVE_HYPRE)
    if(settings.hypre) {
        const char* type=nullptr;
        EONSIM_PETSC(PCHYPREGetType(base,&type));
        common_check(comm,type&&std::string(type)=="boomeramg","balanced solid requires BoomerAMG");
    }
#endif
    EONSIM_PETSC(PCShellSetContext(pc,state.get()));
    EONSIM_PETSC(PCShellSetDestroy(pc,balanced::destroy));
    state.release();
    EONSIM_PETSC(PCShellSetName(pc,"Balanced solid"));
    EONSIM_PETSC(PCShellSetSetUp(pc,balanced::setup));
    EONSIM_PETSC(PCShellSetApply(pc,balanced::apply));
}

// Two local corrections separated by a projected rigid-mode solve.
// The owner follows the field split generation, including its row map.
struct SolidRas {
    struct Scratch {
        PetscOwner<Vec,VecDestroy> mode;
        std::array<PetscOwner<Vec,VecDestroy>,24> trial;
    } scratch;
    PetscBool retain=PETSC_FALSE;
    PetscInt setups=0;
    PetscBool audit=PETSC_FALSE;
    PetscOwner<PC,PCDestroy> local;
    PetscOwner<KSP,KSPDestroy> coarse;
    PetscOwner<Mat,MatDestroy> seeds,basis;
    PetscOwner<Vec,VecDestroy> residual,post,small_rhs,small_solution;
};

PetscErrorCode solid_ras_destroy(PC pc) {
    PetscFunctionBeginUser;
    SolidRas* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    delete state;
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode solid_ras_setup(PC pc) {
    PetscFunctionBeginUser;
    SolidRas* s=nullptr;
    Mat a=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(PCGetOperators(pc,nullptr,&a));
    PetscCall(PCSetOperators(s->local.get(),a,a));
    PetscCall(PCSetUp(s->local.get()));
    // Block Krylov space E Q,...,E^4 Q for the error propagator E=I-BA.
    // Reject dependent directions after two batched projection passes.
    const auto comm=PetscObjectComm((PetscObject)pc);
    PetscInt begin,end,n,global;
    PetscCall(MatGetOwnershipRange(a,&begin,&end));
    PetscCall(MatGetSize(s->seeds.get(),&global,&n));
    PetscInt patches=0;
    Mat* blocks=nullptr;
    PetscCall(PCASMGetLocalSubmatrices(s->local.get(),&patches,&blocks));
    PetscInt largest=0;
    for(PetscInt i=0;i<patches;++i) {
        PetscInt rows;
        PetscCall(MatGetSize(blocks[i],&rows,nullptr));
        largest=PetscMax(largest,rows);
    }
    bool retain=s->retain==PETSC_TRUE;
    PetscCall(ras_setup_vote(comm,largest,retain));
    PetscCheck(largest<global,comm,PETSC_ERR_ARG_INCOMP,"RAS patch covers the entire structure");
    // Only storage survives setup. The owning shell fixes the row layout.
    // All seeds, trials and projections below overwrite their previous data.
    SolidRas::Scratch transient;
    auto& work=retain?s->scratch:transient;
    std::array<Vec,24> vectors{};
    std::array<PetscScalar,24> dots{};
    PetscInt count=0,trials=0;
    auto& mode=work.mode;
    PetscInt created=0;
    if(!mode.get()) {
        PetscCall(VecDuplicate(s->post.get(),mode.put()));
        ++created;
    }
    for(PetscInt j=0;j<n;++j) {
        PetscCall(MatGetColumnVector(s->seeds.get(),mode.get(),j));
        for(int degree=1;degree<=4&&count<global-1;++degree) {
            PetscCall(MatMult(a,mode.get(),s->residual.get()));
            PetscCall(PCApply(s->local.get(),s->residual.get(),s->post.get()));
            PetscCall(VecAXPY(mode.get(),-1.,s->post.get()));
            PetscReal length;
            PetscCall(VecNormalize(mode.get(),&length));
            PetscCheck(!PetscIsInfOrNanReal(length),comm,PETSC_ERR_FP,"Invalid RAS mode");
            if(length<=256.*PETSC_MACHINE_EPSILON) break;
            // A rejected direction does not consume a slot. VecCopy resets
            // that same slot before any projection in the next attempt.
            auto& trial=work.trial[count];
            if(!trial.get()) {
                PetscCall(VecDuplicate(mode.get(),trial.put()));
                ++created;
            }
            ++trials;
            PetscCall(VecCopy(mode.get(),trial.get()));
            for(int pass=0;count&&pass<2;++pass) {
                PetscCall(VecMDot(trial.get(),count,vectors.data(),dots.data()));
                for(PetscInt k=0;k<count;++k) dots[k]=-dots[k];
                PetscCall(VecMAXPY(trial.get(),count,dots.data(),vectors.data()));
            }
            PetscCall(VecNormalize(trial.get(),&length));
            PetscCheck(!PetscIsInfOrNanReal(length),comm,PETSC_ERR_FP,"Invalid RAS projection");
            if(length<=1e-12) {
                if(!retain) trial={};
                continue;
            }
            vectors[count++]=trial.get();
        }
    }
    PetscCheck(count>0,comm,PETSC_ERR_ARG_WRONGSTATE,"Empty RAS error space");
    PetscOwner<Mat,MatDestroy> filtered;
    PetscCall(MatCreateAIJ(comm,end-begin,PETSC_DECIDE,global,count,count,nullptr,count,nullptr,filtered.put()));
    for(PetscInt j=0;j<count;++j) {
        const PetscScalar* values=nullptr;
        PetscCall(VecGetArrayRead(vectors[j],&values));
        for(PetscInt i=begin;i<end;++i)
            PetscCall(MatSetValue(filtered.get(),i,j,values[i-begin],INSERT_VALUES));
        PetscCall(VecRestoreArrayRead(vectors[j],&values));
    }
    PetscCall(MatAssemblyBegin(filtered.get(),MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(filtered.get(),MAT_FINAL_ASSEMBLY));
    s->basis=std::move(filtered);
    s->small_rhs={};
    s->small_solution={};
    PetscCall(MatCreateVecs(s->basis.get(),s->small_rhs.put(),nullptr));
    PetscCall(VecDuplicate(s->small_rhs.get(),s->small_solution.put()));
    PetscCall(KSPReset(s->coarse.get()));

    // A numerical refresh must never retain the previous coarse factors.
    PetscOwner<Mat,MatDestroy> projected;
    PetscCall(MatPtAP(a,s->basis.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,projected.put()));
    PetscCall(KSPSetOperators(s->coarse.get(),projected.get(),projected.get()));
    PetscCall(KSPSetUp(s->coarse.get()));
    if(s->audit) {
        PetscMPIInt rank;
        PetscCallMPI(MPI_Comm_rank(comm,&rank));
        PetscObjectId id;
        PetscCall(PetscObjectGetId((PetscObject)pc,&id));
        std::printf("ras_setup rank=%d pc=%llu setup=%lld rows=%lld seeds=%lld columns=%lld trials=%lld created=%lld retain=%d\n",
            int(rank),static_cast<unsigned long long>(id),static_cast<long long>(++s->setups),
            static_cast<long long>(end-begin),static_cast<long long>(n),
            static_cast<long long>(count),static_cast<long long>(trials),
            static_cast<long long>(created),int(retain));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode solid_ras_apply(PC pc,Vec rhs,Vec solution) {
    PetscFunctionBeginUser;
    SolidRas* s=nullptr;
    Mat a=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(PCGetOperators(pc,nullptr,&a));
    PetscCall(PCApply(s->local.get(),rhs,solution));
    PetscCall(MatMult(a,solution,s->residual.get()));
    PetscCall(VecAYPX(s->residual.get(),-1.,rhs));
    PetscCall(MatMultTranspose(s->basis.get(),s->residual.get(),s->small_rhs.get()));
    PetscCall(KSPSolve(s->coarse.get(),s->small_rhs.get(),s->small_solution.get()));
    PetscCall(KSPCheckSolve(s->coarse.get(),pc,s->small_solution.get()));
    PetscCall(MatMultAdd(s->basis.get(),s->small_solution.get(),solution,solution));
    PetscCall(MatMult(a,solution,s->residual.get()));
    PetscCall(VecAYPX(s->residual.get(),-1.,rhs));
    PetscCall(PCApply(s->local.get(),s->residual.get(),s->post.get()));
    PetscCall(VecAXPY(solution,1.,s->post.get()));
    PetscFunctionReturn(PETSC_SUCCESS);
}

void configure_solid_ras(MPI_Comm comm,KSP ksp,PC pc,const PcBlock& node) {
    EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
    EONSIM_PETSC(PCSetType(pc,PCNONE));
    EONSIM_PETSC(PCSetType(pc,PCSHELL));
    EONSIM_PETSC(KSPSetFromOptions(ksp));
    check_nodal_parent(comm,ksp);
    PetscBool shell=PETSC_FALSE,single=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCSHELL,&shell));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp),KSPPREONLY,&single));
    Mat a=nullptr;
    PetscInt begin,end,local;
    EONSIM_PETSC(KSPGetOperators(ksp,nullptr,&a));
    EONSIM_PETSC(MatGetOwnershipRange(a,&begin,&end));
    EONSIM_PETSC(MatGetLocalSize(a,nullptr,&local));
    common_check(comm,shell&&single&&begin==node.begin&&local==end-begin&&
        static_cast<std::size_t>(local)==node.solid_candidates.size(),
        "rigid RAS requires matching unscaled PREONLY/SHELL structure rows");
    auto modes=solid_space(comm,a,node);
    common_check(comm,modes.get()!=nullptr,"empty solid coarse basis");
    PetscInt n=0;
    const Vec* vectors=nullptr;
    EONSIM_PETSC(MatNullSpaceGetVecs(modes.get(),nullptr,&n,&vectors));
    common_check(comm,n>0&&n<=6&&n<node.global,"rigid RAS needs a proper coarse space");
    auto state=std::make_unique<SolidRas>();
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-solid_ras_retain_vectors",&state->retain,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-solid_ras_audit",&state->audit,nullptr));
    EONSIM_PETSC(MatCreateAIJ(comm,local,PETSC_DECIDE,node.global,n,n,nullptr,n,nullptr,state->seeds.put()));
    for(PetscInt j=0;j<n;++j) {
        const PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArrayRead(vectors[j],&values));
        for(PetscInt i=0;i<local;++i)
            EONSIM_PETSC(MatSetValue(state->seeds.get(),begin+i,j,values[i],INSERT_VALUES));
        EONSIM_PETSC(VecRestoreArrayRead(vectors[j],&values));
    }
    EONSIM_PETSC(MatAssemblyBegin(state->seeds.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(state->seeds.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatCreateVecs(a,state->post.put(),state->residual.put()));
    const char* prefix=nullptr;
    EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&prefix));
    EONSIM_PETSC(PCCreate(comm,state->local.put()));
    EONSIM_PETSC(PCSetOptionsPrefix(state->local.get(),prefix));
    EONSIM_PETSC(PCAppendOptionsPrefix(state->local.get(),"ras_"));
    EONSIM_PETSC(PCSetType(state->local.get(),PCASM));
    EONSIM_PETSC(PCASMSetType(state->local.get(),PC_ASM_RESTRICT));
    EONSIM_PETSC(PCSetFromOptions(state->local.get()));
    PetscBool is_asm=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(state->local.get()),PCASM,&is_asm));
    common_check(comm,is_asm,"rigid RAS requires ASM local solves");
    PCASMType variant;
    EONSIM_PETSC(PCASMGetType(state->local.get(),&variant));
    common_check(comm,variant==PC_ASM_RESTRICT,"rigid RAS requires restricted corrections");
    EONSIM_PETSC(KSPCreate(comm,state->coarse.put()));
    EONSIM_PETSC(KSPSetType(state->coarse.get(),KSPPREONLY));
    PC factor=nullptr;
    EONSIM_PETSC(KSPGetPC(state->coarse.get(),&factor));
    // At most 24 rows. Replicate just this operator with sequential LU.
    PetscMPIInt ranks;
    EONSIM_PETSC(MPI_Comm_size(comm,&ranks));
    EONSIM_PETSC(PCSetType(factor,PCREDUNDANT));
    EONSIM_PETSC(PCRedundantSetNumber(factor,ranks));
    EONSIM_PETSC(PCShellSetContext(pc,state.get()));
    EONSIM_PETSC(PCShellSetDestroy(pc,solid_ras_destroy));
    state.release();
    EONSIM_PETSC(PCShellSetName(pc,"Rigid RAS"));
    EONSIM_PETSC(PCShellSetSetUp(pc,solid_ras_setup));
    EONSIM_PETSC(PCShellSetApply(pc,solid_ras_apply));
}

void configure_solid_modes(MPI_Comm comm,KSP ksp,PC pc,const PcBlock& node) {
    check_nodal_parent(comm,ksp);
    Mat p=nullptr;
    EONSIM_PETSC(KSPGetOperators(ksp,nullptr,&p));
    PetscInt begin=0,end=0,local=0;
    EONSIM_PETSC(MatGetOwnershipRange(p,&begin,&end));
    EONSIM_PETSC(MatGetLocalSize(p,nullptr,&local));
    PetscBool gamg=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCGAMG,&gamg));
    common_check(comm,gamg&&begin==node.begin&&local==end-begin&&
        static_cast<std::size_t>(local)==node.solid_candidates.size(),
        "solid modes require matching GAMG ownership");
    if(node.solid_modes==1) {
        for(PetscInt i=0;i<local;++i) {
            const auto& q=node.solid_candidates[i];
            EONSIM_PETSC(PetscSynchronizedPrintf(comm,
                "solid_probe %" PetscInt_FMT " %" PetscInt_FMT " %d %.17g %.17g %.17g %.17g %.17g %.17g\n",
                begin+i,node.root_rows[i],int(node.solid_interface[i]),q[0],q[1],q[2],q[3],q[4],q[5]));
        }
        EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
        return;
    }
    auto space=solid_space(comm,p,node);
    EONSIM_PETSC(MatSetNearNullSpace(p,space.get()));
    MatNullSpace attached=nullptr;
    EONSIM_PETSC(MatGetNearNullSpace(p,&attached));
    common_check(comm,attached&&attached==space.get(),"solid near-nullspace attachment failed");
    PetscInt count=0;
    EONSIM_PETSC(MatNullSpaceGetVecs(attached,nullptr,&count,nullptr));
    EONSIM_PETSC(PetscPrintf(comm,"solid_near_modes=%" PetscInt_FMT "\n",count));
}
void configure_nodal_velocity(MPI_Comm comm,KSP solver,Mat inverse) {
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(solver,&pc));
    EONSIM_PETSC(KSPSetType(solver,KSPPREONLY));
    EONSIM_PETSC(PCSetType(pc,PCSHELL));
    EONSIM_PETSC(KSPSetFromOptions(solver));
    PetscBool single=PETSC_FALSE,shell=PETSC_FALSE,scaled=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(solver),KSPPREONLY,&single));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCSHELL,&shell));
    EONSIM_PETSC(KSPGetDiagonalScale(solver,&scaled));
    common_check(comm,single&&shell&&!scaled,"nodal_local_velocity requires unscaled PREONLY/SHELL velocity subsolvers");
    // The fieldsplit may rebind A/P during setup. Keep H separately; its
    // COO entries are refreshed in place together with the USER Schur matrix.
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(pc),"EONSimNodalVelocityH",
        reinterpret_cast<PetscObject>(inverse)));
    EONSIM_PETSC(PCShellSetContext(pc,inverse));
    EONSIM_PETSC(PCShellSetApply(pc,apply_nodal_velocity));
    EONSIM_PETSC(PCShellSetName(pc,"nodal_local_velocity"));
}
// Keep the full fluid/solid momentum block, including off-diagonal interface terms.
// Flexible outer GMRES accommodates an inexact inner GMRES with bounded work.
void coupled_velocity_defaults(KSP ksp) {
    PC pc; EONSIM_PETSC(KSPGetPC(ksp,&pc));
    EONSIM_PETSC(KSPSetType(ksp,KSPGMRES));
    EONSIM_PETSC(KSPSetTolerances(ksp,1e-4,PETSC_DEFAULT,PETSC_DEFAULT,20));
    EONSIM_PETSC(PCSetType(pc,PCASM));
    EONSIM_PETSC(PCASMSetOverlap(pc,1));
    const char* prefix=nullptr; EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&prefix));
    const std::string base="-"+std::string(prefix?prefix:"");
    option_default(base+"sub_ksp_type","preonly");
    option_default(base+"sub_pc_type","ilu");
    option_default(base+"sub_pc_factor_levels","1");
    option_default(base+"sub_pc_factor_mat_ordering_type","rcm");
    EONSIM_PETSC(KSPSetFromOptions(ksp));
}
struct SubSolvers { KSP* values=nullptr; ~SubSolvers(){ PetscFree(values); } };
void configure(MPI_Comm comm,KSP ksp,const PcBlock& node,Mat root_matrix,PcSchurUpdates* updates,
               SchurCache& schur_cache,bool report,bool root,bool schur_parent=false) {
    detach_coarse_monitor(ksp);
    Mat a=nullptr; EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
    PetscInt m=0,n=0,begin=0,end=0;
    EONSIM_PETSC(MatGetSize(a,&m,&n)); EONSIM_PETSC(MatGetOwnershipRange(a,&begin,&end));
    common_check(comm,m==node.global&&n==m&&begin==node.begin&&end-begin==static_cast<PetscInt>(node.root_rows.size()),
                 "submatrix ownership does not match provenance at "+node.name);
    if(report) {
        int rank=0; MPI_Comm_rank(comm,&rank);
        const char* prefix=nullptr; EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&prefix));
        EONSIM_PETSC(PetscSynchronizedPrintf(comm,"pc_block rank=%d name=%s prefix=%s global=%" PetscInt_FMT " begin=%" PetscInt_FMT " owned=%zu children=%zu structure_approx=%s\n",
            rank,node.name.c_str(),prefix?prefix:"-",node.global,node.begin,node.root_rows.size(),node.children.size(),
            node.added_mass_schur?(node.nodal_structure_schur?"nodal":"a11"):"none"));
        EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    }
    PC pc; EONSIM_PETSC(KSPGetPC(ksp,&pc));
    if(node.monolithic_mg) {
        configure_monolithic_fsi_mg(comm,ksp,root_matrix,node.monolithic_semantics,
            node.monolithic_coordinates,node.monolithic_interface,updates);
        return;
    }
    if(node.requires_unscaled_parent&&(node.rcr_ports||node.interface_patch)) check_nodal_parent(comm,ksp);
    if(node.rcr_ports) {
        // The child uses its own compact root numbering, not original J rows.
        // Its refreshers live in the shell and run before new port responses.
        configure_rcr_port_pc(comm,ksp,root_matrix,node.rcr_port_rows,
            [comm,report,bulk_plan=node.split(0)](KSP bulk,Mat matrix,PcSchurUpdates* bulk_updates) {
                SchurCache bulk_cache;
                if(bulk_plan.monolithic_mg) {
                    // The RCR shell creates this KSP itself. Read its scoped
                    // viewers before the MG shell attaches its context.
                    EONSIM_PETSC(KSPSetFromOptions(bulk));
                    PetscBool scales_matrix=PETSC_FALSE;
                    EONSIM_PETSC(KSPGetDiagonalScale(bulk,&scales_matrix));
                    common_check(comm,!scales_matrix,
                        "RCR bulk monolithic MG requires the original matrix; use monolithic_mg_field_scaling inside MG");
                }
                configure(comm,bulk,bulk_plan,matrix,bulk_updates,bulk_cache,report,true);
                if(bulk_plan.nodal_trace&&rev::requested(comm)!=rev::Mode::off)
                    rev::bind(comm,bulk,matrix,bulk_plan,*bulk_updates,rev::requested(comm),bulk_cache);
            },updates);
        return;
    }
    if(node.interface_patch) {
        configure_interface_patch_pc(comm,ksp,root_matrix,node.patch_semantics,node.patch_interface,
            patch_options(node),[comm,report,bulk_plan=node.split(0)](KSP bulk,Mat matrix,PcSchurUpdates* bulk_updates) {
                SchurCache bulk_cache;
                configure(comm,bulk,bulk_plan,matrix,bulk_updates,bulk_cache,report,true);
            },updates);
        return;
    }
    if(node.solid_modes==8) {
        solid_bddc::configure(comm,root_matrix,ksp,pc,node,solid_space(comm,a,node));
        check_nodal_parent(comm,ksp);
        return;
    }
    if(node.solid_modes==7) {
        solid_coarse::configure(comm,ksp,pc,node,report);
        return;
    }
    if(node.solid_modes==6) {
        configure_solid_hpddm(comm,ksp,pc,report);
        return;
    }
    if(node.solid_modes==5) {
        configure_solid_balanced(comm,ksp,pc,node,report);
        return;
    }
    if(node.solid_modes==4) {
        configure_solid_ras(comm,ksp,pc,node);
        return;
    }
    if(node.children.empty()) {
        // Raw stabilized J_pp may have a constant nullspace even when the full
        // traction-coupled system is nonsingular. Do not invert that block with
        // an AMG coarse solve; the quantity recipe uses its diagonal action.
        if(node.field_amg_velocity) configure_coupled_velocity_field_amg(comm,ksp,node.velocity_semantics,
            node.velocity_reference_coordinates,node.rigid_velocity_modes,node.velocity_aggregate_nodes,node.name=="solid");
        else if(node.twolevel_velocity) configure_coupled_velocity_twolevel(comm,ksp,node.velocity_semantics,
            node.velocity_reference_coordinates,node.rigid_velocity_modes,node.velocity_aggregate_nodes);
        else if(node.gamg_velocity) configure_coupled_velocity_gamg(comm,ksp,node.velocity_semantics,
            node.velocity_reference_coordinates,node.rigid_velocity_modes);
        else if(node.boomeramg_velocity) configure_coupled_velocity_boomeramg(comm,ksp,node.velocity_semantics);
        else if(node.global==1 || (node.name=="pressure"&&!schur_parent)) {
            EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY)); EONSIM_PETSC(PCSetType(pc,PCJACOBI));
            EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
            if(node.structure_response) {
                EONSIM_PETSC(KSPSetType(ksp,KSPFGMRES));
                EONSIM_PETSC(KSPSetTolerances(ksp,1e-2,PETSC_DEFAULT,PETSC_DEFAULT,20));
            }
            EONSIM_PETSC(KSPSetFromOptions(ksp));
        } else if(node.coupled_velocity) coupled_velocity_defaults(ksp);
        else configure_leaf_defaults(comm,ksp,node.structure_response);
        if(node.solid_modes) configure_solid_modes(comm,ksp,pc,node);
        else attach_field_space(comm,ksp,node,report);
        return;
    }
    if(!root) EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
    if(node.fluid_response) {
        // One complete velocity/pressure PC application approximates F^-1.
        // Its tolerance-dependent coarse solves still require outer FGMRES.
        // Retain the bounded budget for an explicit FGMRES override. Each
        // main/interior/upper KSP applies its own options after these defaults.
        EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
        EONSIM_PETSC(KSPSetTolerances(ksp,1e-4,PETSC_DEFAULT,PETSC_DEFAULT,20));
    }
    EONSIM_PETSC(PCSetType(pc,PCFIELDSPLIT));
    EONSIM_PETSC(PCFieldSplitSetType(pc,node.schur?PC_COMPOSITE_SCHUR:PC_COMPOSITE_MULTIPLICATIVE));
    if(node.schur) {
        EONSIM_PETSC(PCFieldSplitSetSchurFactType(pc,node.nodal_correction?
            PC_FIELDSPLIT_SCHUR_FACT_LOWER:PC_FIELDSPLIT_SCHUR_FACT_FULL));
        schur_cache.set_preconditioner(comm,pc,node,root_matrix,updates);
    }
    for(std::size_t index=0;index<node.children.size();++index) {
        const auto& child=node.split(index);
        PetscOwner<IS,ISDestroy> is;
        EONSIM_PETSC(ISCreateGeneral(comm,child.parent_rows.size(),child.parent_rows.data(),PETSC_COPY_VALUES,is.put()));
        EONSIM_PETSC(PCFieldSplitSetIS(pc,child.name.c_str(),is.get()));
    }
    // Options are applied after registering IS, before setup. The topology is fixed.
    EONSIM_PETSC(KSPSetFromOptions(ksp));
    if(node.requires_unscaled_parent) check_nodal_parent(comm,ksp);
    PCType type=nullptr; EONSIM_PETSC(PCGetType(pc,&type));
    common_check(comm,type&&std::string(type)==PCFIELDSPLIT,"internal node requires fieldsplit at "+node.name);
    PCCompositeType actual; EONSIM_PETSC(PCFieldSplitGetType(pc,&actual));
    common_check(comm,actual==(node.schur?PC_COMPOSITE_SCHUR:PC_COMPOSITE_MULTIPLICATIVE),
                 "options changed recipe split type at "+node.name);
    EONSIM_PETSC(PCSetUp(pc));
    if(node.schur) {
        std::function<void(KSP)> upper;
        if(node.nodal_upper) upper=[&](KSP sub) {
            configure_nodal_velocity(comm,sub,schur_cache.nodal_inverse(node));
            attach_field_space(comm,sub,node.split(0),report);
        };
        configure_schur_subsolvers(comm,pc,
            [&](KSP sub){
                if(node.apply_nodal_velocity_inverse) {
                    configure_nodal_velocity(comm,sub,schur_cache.nodal_inverse(node));
                    attach_field_space(comm,sub,node.split(0),report);
                }
                else configure(comm,sub,node.split(0),root_matrix,updates,schur_cache,report,false,true);
            },
            [&](KSP sub){
                if(node.pressure_schur) {
                    configure_pressure_schur_pc(comm,sub,schur_cache.pressure.at(&node));
                    attach_field_space(comm,sub,node.split(1),report);
                }
                else configure(comm,sub,node.split(1),root_matrix,updates,schur_cache,report,false,true);
                if(node.split(1).near_modes) {
                    PCFieldSplitSchurPreType kind;
                    EONSIM_PETSC(PCFieldSplitGetSchurPre(pc,&kind,nullptr));
                    if(kind==PC_FIELDSPLIT_SCHUR_PRE_SELFP) {
                        Mat schur=nullptr;
                        EONSIM_PETSC(KSPGetOperators(sub,&schur,nullptr));
                        auto object=reinterpret_cast<PetscObject>(schur);
                        decltype(&field_schur_pmat) previous=nullptr;
                        EONSIM_PETSC(PetscObjectQueryFunction(object,schur_build_key,&previous));
                        common_check(comm,!previous||previous==field_schur_pmat,
                            "FSI near-nullspace cannot replace a custom Schur P builder");
                        EONSIM_PETSC(PetscObjectComposeFunction(object,schur_build_key,field_schur_pmat));
                    }
                }
                if(node.nodal_trace) {
                    PC pressure=nullptr;
                    PetscBool single=PETSC_FALSE,use_a=PETSC_FALSE;
                    EONSIM_PETSC(KSPGetPC(sub,&pressure));
                    EONSIM_PETSC(PCGetUseAmat(pressure,&use_a));
                    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(sub),KSPPREONLY,&single));
                    common_check(comm,single&&!use_a,"trace pressure must use the assembled USER Schur matrix");
                    TraceResponse::bind(sub,schur_cache.response);
                }
                if(node.nodal_correction) bind_pressure_projection(comm,sub,*updates);
            },upper);
        if(node.nodal_correction) bind_nodal_correction(comm,ksp,schur_cache.nodal_backsolve(node));
        return;
    }
    PetscInt count=0; SubSolvers sub;
    EONSIM_PETSC(PCFieldSplitGetSubKSP(pc,&count,&sub.values));
    common_check(comm,count==static_cast<PetscInt>(node.children.size()),"subsolver count changed at "+node.name);
    for(PetscInt i=0;i<count;++i) {
        configure(comm,sub.values[i],node.split(i),root_matrix,updates,schur_cache,report,false,node.schur);
        if(node.split(i).solid_modes==7) solid_coarse::observe(ksp,sub.values[i],node,schur_cache);
    }
}
}
void configure_split_fsi(MPI_Comm comm,KSP solver,Mat a,Mat p,const PcBlock& plan,PcSchurUpdates& updates) {
    using namespace pc_detail;
    EONSIM_PETSC(packed_icc::register_solver());
    validate_pc_plan_options(comm,solver,plan);
    common_check(comm,plan.nodal_trace&&!solid_audit_requested(comm),"M5 requires physical nodal_trace without the AIJ audit");
    EONSIM_PETSC(KSPSetOperators(solver,a,p));
    SchurCache cache;
    const auto report=report_requested(comm);
    bind_split_sweep(comm,solver,a,p,plan,updates,[&](KSP child,const PcBlock& field) {
        configure(comm,child,field,p,&updates,cache,report,false,true);
    });
    measure_outer_orthogonalization(solver);
}
void configure_pc_plan(MPI_Comm comm,KSP solver,Mat matrix,const PcBlock& plan,PcSchurUpdates* updates) {
    using namespace pc_detail;
    EONSIM_PETSC(packed_icc::register_solver());
    validate_pc_plan_options(comm,solver,plan);
    common_check(comm,!updates||updates->refreshers.empty(),"PC plan numeric state must be fresh");
    if(solid_audit_requested(comm)) bind_solid_audit(comm,matrix,plan,updates);
    if(requires_flexible_outer(plan)) {
        KSPType method=nullptr; EONSIM_PETSC(KSPGetType(solver,&method));
        if(!method||std::string(method)!=KSPPIPEFGMRES) EONSIM_PETSC(KSPSetType(solver,KSPFGMRES));
    }
    EONSIM_PETSC(KSPSetOperators(solver,matrix,matrix));
    SchurCache schur_cache;
    schur_cache.response=TraceResponse::create(comm,plan);
    configure(comm,solver,plan,matrix,updates,schur_cache,report_requested(comm),true);
    if(plan.nodal_trace&&rev::requested(comm)!=rev::Mode::off)
        rev::bind(comm,solver,matrix,plan,*updates,rev::requested(comm),schur_cache);
    else if(plan.nodal_trace) trace_load::bind(comm,solver,matrix,plan,schur_cache.trace_load(plan.child("fluid")),
                                         schur_cache.response);
    measure_outer_orthogonalization(solver);
}
} // namespace eonsim
