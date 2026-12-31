#pragma once
// Optional correction of the constrained structure principal block only.
// This shell owns a separate local PC. The FSI tangent and the convergence
// test are untouched. All numbering below is in owned structure row order.
#include "solid_balanced.hpp"
#include "trace_regions.hpp"
#include "../../core/collective_stage.hpp"
#include <cctype>
#include <cstring>
#include <sstream>

namespace eonsim::pc_detail::solid_coarse {
constexpr int cap=64;
using Vector=PetscOwner<Vec,VecDestroy>;
using Matrix=PetscOwner<Mat,MatDestroy>;
enum class Action { off,additive,post,balanced };
enum class Modes { rigid,geometry,trace,history,pressure };
enum class Policy { periodic,frozen,drift,load,growth,work };

// One outer solve can use several restarted or batched FGMRES cycles.
// Count changes in the outer iteration number, not monitor invocations.
struct Window {
    PetscInt solves=0,iterations=0,current=0;
    double last=0.,seconds=0.;
    void sample(PetscInt iteration,double time) {
        // Compact FieldSplit can set up the solid shell *after* the outer
        // iteration-zero monitor. Count a solve when its first panel finishes.
        if(iteration==0) current=0;
        else if(iteration>=current) {
            if(!current) ++solves;
            iterations+=iteration-current;
            current=iteration;
            seconds+=time-last;
        }
        last=time;
    }
};

struct Options {
    Action type=Action::balanced;
    Modes modes=Modes::geometry;
    Policy policy=Policy::periodic;
    PetscInt rank=12,period=1;
    PetscReal energy=1.,threshold=.1;
    PetscReal defect_energy=.90,defect_floor=1.e-7;
    PetscBool adaptive=PETSC_FALSE;
    PetscBool report=PETSC_FALSE,packed=PETSC_TRUE,near=PETSC_FALSE;
    std::string amg="none";
};

inline Options read_options(MPI_Comm comm,const std::string& prefix) {
    // Compare the full option strings including the child setup controls
    // before any rank can choose a different PC or reduction path.
    char* raw=nullptr;
    EONSIM_PETSC(PetscOptionsGetAll(nullptr,&raw));
    std::istringstream input(raw?raw:"");
    EONSIM_PETSC(PetscFree(raw));
    std::string token,signature;
    bool include=false,valid=true;
    while(input>>token) {
        if(token[0]=='-'&&token.size()>1&&std::isalpha(static_cast<unsigned char>(token[1]))) {
            include=token.rfind("-eon_solid_coarse_",0)==0||token.rfind("-eon_solid_global_",0)==0||
                token=="-eon_coarse_report"||token.rfind("-"+prefix,0)==0;
            if(token.rfind("-"+prefix+"frozen_",0)==0) valid=false;
        }
        if(include) signature+=token+"\n";
    }
    int length=static_cast<int>(signature.size());
    collective::check(comm,MPI_Bcast(&length,1,MPI_INT,0,comm));
    std::string reference=signature;
    reference.resize(length);
    collective::check(comm,MPI_Bcast(reference.data(),length,MPI_CHAR,0,comm));
    common_check(comm,valid&&signature==reference,"inconsistent solid coarse or local controls, or conflicting frozen solver");
    auto key=[&](const char* name,const char* initial) {
        char value[64]{};
        PetscBool set=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,name,value,sizeof(value),&set));
        return std::string(set?value:initial);
    };
    Options o;
    const auto action=key("-eon_solid_coarse_type","balanced");
    if(action=="off") o.type=Action::off;
    else if(action=="additive") o.type=Action::additive;
    else if(action=="post") o.type=Action::post;
    else valid&=action=="balanced";
    const auto basis=key("-eon_solid_coarse_modes","geometry");
    if(basis=="rigid") o.modes=Modes::rigid;
    else if(basis=="trace") o.modes=Modes::trace;
    else if(basis=="history") o.modes=Modes::history;
    else if(basis=="pressure") o.modes=Modes::pressure;
    else valid&=basis=="geometry";
    const auto mode=key("-eon_solid_coarse_refresh","periodic");
    if(mode=="frozen") o.policy=Policy::frozen;
    else if(mode=="drift") o.policy=Policy::drift;
    else if(mode=="load") o.policy=Policy::load;
    else if(mode=="growth") o.policy=Policy::growth;
    else if(mode=="work") o.policy=Policy::work;
    else valid&=mode=="periodic";
    o.amg=key("-eon_solid_coarse_amg","none");
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_solid_coarse_rank",&o.rank,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_solid_coarse_period",&o.period,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_solid_coarse_energy",&o.energy,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_solid_coarse_threshold",&o.threshold,nullptr));
    PetscBool has_energy=PETSC_FALSE,has_floor=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_solid_coarse_adaptive",&o.adaptive,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_solid_coarse_defect_energy",&o.defect_energy,&has_energy));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_solid_coarse_defect_floor",&o.defect_floor,&has_floor));
    common_check(comm,o.defect_energy>0.&&o.defect_energy<=1.&&o.defect_floor>=0.&&std::isfinite(o.defect_floor)&&
        (o.adaptive?(o.type!=Action::off&&o.amg=="none"):(!has_energy&&!has_floor)),
        "solid defect selection requires adaptive coarse without global AMG, energy in (0,1] and finite floor >= 0");
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_solid_coarse_packed",&o.packed,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_solid_coarse_near",&o.near,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_coarse_report",&o.report,nullptr));
    common_check(comm,valid&&o.rank>0&&o.rank<=cap&&o.period>0&&o.energy>0.&&o.energy<=1.&&
        o.threshold>=0.&&std::isfinite(o.threshold)&&(o.amg=="none"||o.amg=="gamg"||o.amg=="hypre")&&
        (o.amg!="none"||signature.find("-eon_solid_global_")==std::string::npos)&&
        (!o.near||o.amg!="none")&&(!o.near||o.amg=="gamg"||
          (key("-eon_solid_global_pc_hypre_boomeramg_nodal_coarsen","0")!="0"&&
           key("-eon_solid_global_pc_hypre_boomeramg_vec_interp_variant","0")!="0")),
        "invalid solid coarse controls or missing hypre nodal coarsening / interpolation variant");
    return o;
}

// Borrow the same compact B as the pressure approximation, with a PETSc
// reference for lifetime only. C may not be B^T. Extend R^T B p by zero,
// respecting the exact local map used in the monolithic block plan.
struct PressureSamples {
    Matrix b;
    Vector pressure,load;
    TraceRegions regions;
    PcBlock metadata;
    std::vector<PetscInt> offsets;
    int groups=1;
    double norm=0.;

    void bind(MPI_Comm comm,Mat coupling,const PcBlock& fluid,const PcBlock& structure) {
        PetscInt rows=0;
        EONSIM_PETSC(MatGetLocalSize(coupling,&rows,nullptr));
        bool valid=static_cast<std::size_t>(rows)==fluid.trace_rows.size();
        const auto& ids=structure.root_rows;
        for(PetscInt row:fluid.trace_rows) {
            const auto it=std::lower_bound(ids.begin(),ids.end(),row);
            valid&=it!=ids.end()&&*it==row;
            offsets.push_back(it-ids.begin());
        }
        common_check(comm,valid,"pressure-induced modes require an owned trace restriction");
        EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(coupling)));
        *b.put()=coupling;
        EONSIM_PETSC(MatCreateVecs(coupling,pressure.put(),load.put()));
        metadata.trace_groups=fluid.trace_groups;
        metadata.trace_reference_coordinates=fluid.trace_reference_coordinates;
        metadata.trace_components=fluid.trace_components;
        metadata.trace_pressure_coordinates=fluid.trace_pressure_coordinates;
        metadata.trace_pressure_vertex=fluid.trace_pressure_vertex;
        double span[6]{};
        std::fill_n(span,6,-std::numeric_limits<double>::max());
        for(const auto& x:metadata.trace_reference_coordinates) for(int d=0;d<3;++d) {
            span[d]=std::max(span[d],x[d]);
            span[d+3]=std::max(span[d+3],-x[d]);
        }
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,span,6,MPI_DOUBLE,MPI_MAX,comm));
        for(int d=0;d<3;++d) if(span[d]>-span[d+3]) groups=3;
    }
    PetscErrorCode update(MPI_Comm comm) {
        PetscFunctionBeginUser;
        PetscCall(MatNorm(b.get(),NORM_FROBENIUS,&norm));
        if(norm>0.&&std::isfinite(norm)) PetscCallCXX(regions.setup(comm,metadata,b.get(),groups,true));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode sample(int j,Vec x) {
        PetscFunctionBeginUser;
        // Unit and smooth pressures, then normal/tangential responses on
        // individual geometric slabs. Leave modes 13 and 41 for validation.
        const int parts=regions.count();
        const int split=j-4;
        int mode=split<0?j:split<parts?1+split/2:4+split-parts;
        if(mode>=13) ++mode;
        if(mode>=41) ++mode;
        PetscCallCXX(regions.pressure(pressure.get(),mode));
        PetscCall(MatMult(b.get(),pressure.get(),load.get()));
        if(split>=0&&split<parts) PetscCallCXX(regions.component(load.get(),load.get(),split));
        PetscCall(VecSet(x,0.));
        const double* src=nullptr;
        double* dst=nullptr;
        PetscCall(VecGetArrayRead(load.get(),&src));
        PetscCall(VecGetArray(x,&dst));
        for(std::size_t i=0;i<offsets.size();++i) dst[offsets[i]]=src[i];
        PetscCall(VecRestoreArray(x,&dst));
        PetscCall(VecRestoreArrayRead(load.get(),&src));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

struct State {
    Options options;
    MPI_Comm comm=MPI_COMM_NULL;
    PetscInt begin=0,rows=0,global=0;
    std::vector<std::array<double,3>> coordinates;
    std::vector<unsigned char> component,wall;
    std::array<double,3> center{},half{};
    int axis=0;
    PetscOwner<PC,PCDestroy> local,amg;
    Matrix global_operator;
    Vector residual,post,buffer,first_rhs;
    std::array<Vector,cap> storage,images,transpose,packed,history;
    Vec z[cap]{},az[cap]{},left[cap]{},corr[cap]{};
    PetscBLASInt dim=0,pivots[cap]{};
    PetscScalar lu[cap*cap]{};
    PetscReal condition=0.,coverage=0.,indicator=0.;
    PetscReal defect_max=0.,defect_coverage=0.;
    int pool=0;
    PetscObjectState pattern=0;
    PetscObjectId operator_id=0;
    PetscInt generation=0,builds=0,last_build=0,calls=0,total_calls=0;
    int samples=0;
    bool ready=false,fused=false;
    std::shared_ptr<Window> window;
    std::unique_ptr<PressureSamples> pressure_samples;
    double reference_iterations=0.,debt=0.,rebuild_seconds=0.;
    double local_time=0.,global_time=0.,projection_time=0.,wait_time=0.,update_time=0.;
    const char* reason="initial";

    // LU is replicated. No full-size inverse or rank-global vector is stored.
    PetscErrorCode solve(PetscScalar* rhs,PetscBLASInt nrhs) const {
        PetscFunctionBeginUser;
        PetscBLASInt info=0;
        PetscCheck(dim>0,comm,PETSC_ERR_ARG_WRONGSTATE,"Missing solid coarse factor");
        LAPACKgetrs_("N",&dim,&nrhs,lu,&dim,pivots,rhs,&dim,&info);
        PetscCheck(!info,comm,PETSC_ERR_LIB,"Solid coarse solve failed");
        for(int i=0;i<dim*nrhs;++i)
            PetscCheck(std::isfinite(rhs[i]),comm,PETSC_ERR_FP,"Nonfinite solid coarse solution");
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Longest coordinate extent is an axial surrogate. Each component is
    // evaluated on its own unconstrained row, even for ragged vector nodes.
    double shape(PetscInt i,int j,Modes kind) const {
        const auto& x=coordinates[i];
        const int c=component[i],u=(axis+1)%3,v=(axis+2)%3;
        const auto scaled=[&](int d) { return (x[d]-center[d])/half[axis]; };
        if(j<3) return c==j?1.:0.;
        if(j<6) return j==3+(c+1)%3?scaled((c+2)%3):j==3+(c+2)%3?-scaled((c+1)%3):0.;
        const double t=scaled(axis),a=scaled(u),b=scaled(v),r=std::hypot(a,b);
        const double radial=c==u?a:c==v?b:0.;
        const double tangent=c==u?-b:c==v?a:0.;
        if(kind==Modes::trace) {
            if(!wall[i]) return 0.;
            const int family=(j-6)%3;
            const double f=family==2?double(c==axis):r>0.?(family==0?radial:tangent)/r:0.;
            return f*std::cos(1.5707963267948966*((j-6)/3)*(1.+t));
        }
        switch(j) {
        case 6:return radial;
        case 7:return c==axis?t:0.;
        case 8:return c==u?t*t:c==axis?-2.*a*t:0.;
        case 9:return c==v?t*t:c==axis?-2.*b*t:0.;
        case 10:return t*tangent;
        case 11:return c==u?a:c==v?-b:0.;
        case 12:return c==u?b:c==v?a:0.;
        case 13:return c==axis?std::tanh(5.*a):0.;
        default:{
            const int h=j-14;
            const double f=h%5==0?radial:h%5==1?tangent:double(c==h%5-2);
            return f*std::cos(1.5707963267948966*(1+h/5)*(1.+t));
        }}
    }

    // Diagonalize on one rank so clustered eigenvalues cannot produce
    // different column rotations on different ranks.
    PetscErrorCode spectrum(int width,double* gram,double* lambda) const {
        PetscFunctionBeginUser;
        int rank=0;
        PetscCallMPI(MPI_Comm_rank(comm,&rank));
        if(!rank) {
            PetscBLASInt n=width,work_size=3*width,info=0;
            double work[3*cap]{};
            LAPACKsyev_("V","U",&n,gram,&n,lambda,work,&work_size,&info);
            if(info) lambda[0]=std::numeric_limits<double>::quiet_NaN();
        }
        PetscCallMPI(MPI_Bcast(lambda,width,MPI_DOUBLE,0,comm));
        PetscCallMPI(MPI_Bcast(gram,width*width,MPI_DOUBLE,0,comm));
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Gram POD of owned columns with one batched reduction.
    PetscErrorCode basis(Modes kind,int limit) {
        PetscFunctionBeginUser;
        const bool learned=kind==Modes::history&&samples;
        const int width=learned?samples:kind==Modes::rigid?6:kind==Modes::pressure?limit:std::max(6,limit);
        if(kind==Modes::pressure) {
            PetscCheck(pressure_samples,comm,PETSC_ERR_ARG_WRONGSTATE,"Pressure modes require nodal_trace");
            PetscCall(pressure_samples->update(comm));
            const double norm=pressure_samples->norm;
            if(!(norm>0.)||!std::isfinite(norm)) {
                dim=0;
                coverage=0.;
                reason="invalid_pressure_coupling";
                PetscFunctionReturn(PETSC_SUCCESS);
            }
        }
        std::array<Vector,cap> trial;
        Vec x[cap]{};
        for(int j=0;j<width;++j) {
            if(learned) x[j]=history[j].get();
            else {
                PetscCall(VecDuplicate(buffer.get(),trial[j].put()));
                x[j]=trial[j].get();
                if(kind==Modes::pressure) PetscCall(pressure_samples->sample(j,x[j]));
                else {
                    PetscScalar* data=nullptr;
                    PetscCall(VecGetArrayWrite(x[j],&data));
                    for(PetscInt i=0;i<rows;++i) data[i]=shape(i,j,kind);
                    PetscCall(VecRestoreArrayWrite(x[j],&data));
                }
                if(kind==Modes::pressure||(kind==Modes::trace&&j>=6)) {
                    PetscCall(PCApply(local.get(),x[j],buffer.get()));
                    PetscCall(VecCopy(buffer.get(),x[j]));
                }
            }
        }
        std::vector<double> gram(width*width);
        for(int j=0;j<width;++j) PetscCall(VecMDotBegin(x[j],j+1,x,gram.data()+j*width));
        for(int j=0;j<width;++j) PetscCall(VecMDotEnd(x[j],j+1,x,gram.data()+j*width));
        double scale[cap]{},lambda[cap]{};
        dim=0;
        coverage=0.;
        for(int j=0;j<width;++j) {
            const double v=gram[j+j*width];
            if(v<0.||!std::isfinite(v)) { reason="invalid_gram"; PetscFunctionReturn(PETSC_SUCCESS); }
            scale[j]=learned?1.:v>0.?1./std::sqrt(v):0.;
        }
        for(int j=0;j<width;++j) for(int i=0;i<=j;++i) {
            auto& g=gram[i+j*width];
            g*=scale[i]*scale[j];
            if(!std::isfinite(g)) { reason="invalid_gram"; PetscFunctionReturn(PETSC_SUCCESS); }
        }
        PetscCall(spectrum(width,gram.data(),lambda));
        const double tol=1.e-11*lambda[width-1];
        double total=0.,kept=0.;
        for(int j=0;j<width;++j) {
            if(!std::isfinite(lambda[j])||lambda[j]<-tol) { reason="invalid_spectrum"; PetscFunctionReturn(PETSC_SUCCESS); }
            if(lambda[j]>tol) total+=lambda[j];
        }
        if(!std::isfinite(total)||total<=0.) { reason="empty_basis"; PetscFunctionReturn(PETSC_SUCCESS); }
        for(int j=width-1;j>=0&&dim<limit&&lambda[j]>tol;--j) {
            auto coefficients=gram.data()+j*width;
            for(int i=0;i<width;++i) coefficients[i]*=scale[i]/std::sqrt(lambda[j]);
            if(!storage[dim].get()) PetscCall(VecDuplicate(buffer.get(),storage[dim].put()));
            z[dim]=storage[dim].get();
            PetscCall(VecSet(z[dim],0.));
            PetscCall(VecMAXPY(z[dim],width,coefficients,x));
            ++dim;
            kept+=lambda[j];
            if(kind!=Modes::rigid&&options.energy<1.&&kept>=options.energy*total) break;
        }
        coverage=std::min(1.,kept/total);
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode base_images() {
        PetscFunctionBeginUser;
        for(int i=0;i<dim;++i) {
            if(!packed[i].get()) PetscCall(VecDuplicate(buffer.get(),packed[i].put()));
            corr[i]=packed[i].get();
            PetscCall(PCApply(local.get(),az[i],corr[i]));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Z is already orthonormal. Select right singular vectors of (I-B S) Z:
    // their linear combinations in Z are the modes least resolved by the
    // actual subdomain solves B. The relative target measures squared defect,
    // not the energy norm of S (the constrained operator can be nonsymmetric).
    PetscErrorCode select_defects() {
        PetscFunctionBeginUser;
        bool valid=false;
        PetscCall(fixed_local(valid));
        PetscCheck(valid,comm,PETSC_ERR_SUP,"Adaptive solid modes require a fixed Jacobi or ASM PREONLY local solve");
        PetscCall(base_images());
        // Reuse the left image slots until S^T Z is built. Keep B S Z intact
        // so balanced packing does not perform a second set of ASM solves.
        std::vector<double> gram(pool*pool);
        for(int j=0;j<pool;++j) PetscCall(VecWAXPY(left[j],-1.,corr[j],z[j]));
        for(int j=0;j<pool;++j) PetscCall(VecMDotBegin(left[j],j+1,left,gram.data()+j*pool));
        for(int j=0;j<pool;++j) PetscCall(VecMDotEnd(left[j],j+1,left,gram.data()+j*pool));
        dim=0;
        for(double g:gram) if(!std::isfinite(g)) {
            reason="invalid_defect_gram";
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        double lambda[cap]{};
        PetscCall(spectrum(pool,gram.data(),lambda));
        const double tol=1.e-11*lambda[pool-1];
        double total=0.,kept=0.;
        for(int j=0;j<pool;++j) {
            if(!std::isfinite(lambda[j])||lambda[j]<-tol) {
                reason="invalid_defect_spectrum";
                PetscFunctionReturn(PETSC_SUCCESS);
            }
            if(lambda[j]>tol) total+=lambda[j];
        }
        if(!std::isfinite(total)) { reason="invalid_defect_sum"; PetscFunctionReturn(PETSC_SUCCESS); }
        defect_max=std::sqrt(lambda[pool-1]);
        for(int j=pool-1;j>=0&&lambda[j]>tol&&std::sqrt(lambda[j])>options.defect_floor;--j) {
            ++dim;
            kept+=lambda[j];
            if(options.defect_energy<1.&&kept>=options.defect_energy*total) break;
        }
        if(!dim) { reason="defect_below_floor"; PetscFunctionReturn(PETSC_SUCCESS); }
        defect_coverage=std::min(1.,kept/total);
        if(dim<pool) {
            // B is fixed during this setup. Rotate all three arrays with the
            // same coefficients, avoiding both repeated SpMVs and cancellation.
            for(Vec* columns:{z,az,corr}) {
                for(int j=0;j<dim;++j) {
                    PetscCall(VecSet(left[j],0.));
                    PetscCall(VecMAXPY(left[j],pool,gram.data()+(pool-j-1)*pool,columns));
                }
                for(int j=0;j<dim;++j) PetscCall(VecCopy(left[j],columns[j]));
            }
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Form S Z by one sparse/dense product. S^T Z is separate: boundary
    // elimination and the full time-dependent constitutive tangent need not
    // preserve symmetry. Never substitute S Z for the left images.
    PetscErrorCode factor(Mat a) {
        PetscFunctionBeginUser;
        pool=dim;
        defect_max=defect_coverage=0.;
        if(!dim) PetscFunctionReturn(PETSC_SUCCESS);
        Matrix dense,product;
        PetscCall(MatCreateDense(comm,rows,PETSC_DECIDE,global,dim,nullptr,dense.put()));
        for(int j=0;j<dim;++j) {
            Vec col=nullptr;
            PetscCall(MatDenseGetColumnVecWrite(dense.get(),j,&col));
            PetscCall(VecCopy(z[j],col));
            PetscCall(MatDenseRestoreColumnVecWrite(dense.get(),j,&col));
        }
        PetscCall(MatMatMult(a,dense.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,product.put()));
        for(int j=0;j<dim;++j) {
            if(!images[j].get()) PetscCall(VecDuplicate(buffer.get(),images[j].put()));
            if(!transpose[j].get()) PetscCall(VecDuplicate(buffer.get(),transpose[j].put()));
            az[j]=images[j].get();
            left[j]=transpose[j].get();
            Vec col=nullptr;
            PetscCall(MatDenseGetColumnVecRead(product.get(),j,&col));
            PetscCall(VecCopy(col,az[j]));
            PetscCall(MatDenseRestoreColumnVecRead(product.get(),j,&col));
        }
        if(options.adaptive) PetscCall(select_defects());
        if(!dim) PetscFunctionReturn(PETSC_SUCCESS);
        for(int j=0;j<dim;++j) PetscCall(MatMultTranspose(a,z[j],left[j]));
        for(int j=0;j<dim;++j) PetscCall(VecMDotBegin(az[j],dim,z,lu+j*dim));
        for(int j=0;j<dim;++j) PetscCall(VecMDotEnd(az[j],dim,z,lu+j*dim));
        double norm=0.,response=0.;
        for(int j=0;j<dim;++j) {
            double sum=0.;
            for(int i=0;i<dim;++i) sum+=std::abs(lu[i+j*dim]);
            if(!std::isfinite(sum)) { reason="invalid_operator"; dim=0; PetscFunctionReturn(PETSC_SUCCESS); }
            norm=std::max(norm,sum);
        }
        PetscBLASInt info=0,one=1;
        LAPACKgetrf_(&dim,&dim,lu,&dim,pivots,&info);
        if(!info) for(int j=0;j<dim;++j) {
            double x[cap]{};
            x[j]=1.;
            LAPACKgetrs_("N",&dim,&one,lu,&dim,pivots,x,&dim,&info);
            if(info) break;
            double sum=0.;
            for(int i=0;i<dim;++i) sum+=std::abs(x[i]);
            if(!std::isfinite(sum)) {info=1;break;}
            response=std::max(response,sum);
        }
        condition=norm*response;
        int bad=info||!std::isfinite(condition)||condition<=0.||condition>1.e10;
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) { reason="singular_or_ill_conditioned"; dim=0; }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // The extra AMG cycle operates on the remaining error. Its matrix is a
    // private copy to isolate near-nullspace metadata from the local factors.
    PetscErrorCode setup_amg(Mat a,bool changed) {
        PetscFunctionBeginUser;
        if(!amg.get()) PetscFunctionReturn(PETSC_SUCCESS);
        if(changed) {
            global_operator=Matrix{};
            PetscCall(MatDuplicate(a,MAT_COPY_VALUES,global_operator.put()));
            if(options.near) {
                PetscCall(basis(Modes::rigid,6));
                PetscCheck(dim,comm,PETSC_ERR_ARG_WRONGSTATE,"No independent rigid direction for AMG");
                std::array<Vector,6> copies;
                Vec modes[6]{};
                for(int j=0;j<dim;++j) {
                    PetscCall(VecDuplicate(z[j],copies[j].put()));
                    modes[j]=copies[j].get();
                    PetscCall(VecCopy(z[j],modes[j]));
                }
                if(options.amg=="hypre") PetscCall(MatSetBlockSize(global_operator.get(),3));
                PetscOwner<MatNullSpace,MatNullSpaceDestroy> near;
                PetscCall(MatNullSpaceCreate(comm,PETSC_FALSE,dim,modes,near.put()));
                PetscCall(MatSetNearNullSpace(global_operator.get(),near.get()));
                dim=0;
            }
        } else PetscCall(MatCopy(a,global_operator.get(),SAME_NONZERO_PATTERN));
        PetscCall(PCSetOperators(amg.get(),global_operator.get(),global_operator.get()));
        PetscCall(PCSetUp(amg.get()));
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode refresh_needed(Mat a,bool& refresh) {
        PetscFunctionBeginUser;
        indicator=0.;
        refresh=false;
        reason="reuse";
        if(options.policy==Policy::frozen||generation-last_build<options.period) PetscFunctionReturn(PETSC_SUCCESS);
        if(options.policy==Policy::periodic) { refresh=true; reason="period"; }
        else if(options.policy==Policy::growth||options.policy==Policy::work) {
            // Only compare nonempty windows. Report wall time excludes assembly
            // and includes the work from monitor 0 through the final iteration.
            PetscCheck(window,comm,PETSC_ERR_ARG_WRONGSTATE,"Growth and work require the FSI outer KSP");
            const auto sample=*window;
            *window=Window{0,0,0,MPI_Wtime(),0.};
            if(!sample.solves||!sample.iterations) PetscFunctionReturn(PETSC_SUCCESS);
            const double mean=double(sample.iterations)/sample.solves;
            if(reference_iterations==0.) reference_iterations=mean;
            if(options.policy==Policy::growth) {
                indicator=mean/reference_iterations-1.;
                if(indicator>options.threshold) { refresh=true; reason="iteration_growth"; }
            } else {
                // This is a trigger estimate, not evidence of a causal speedup.
                // Use the critical rank for both iteration and setup costs.
                double times[]={sample.seconds,rebuild_seconds};
                PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,times,2,MPI_DOUBLE,MPI_MAX,comm));
                debt=std::max(0.,debt+(sample.iterations-reference_iterations*sample.solves)*times[0]/sample.iterations);
                indicator=debt/std::max(times[1],1.e-15);
                if(indicator>1.+options.threshold) { refresh=true; reason="work_budget"; }
            }
        } else if(options.policy==Policy::drift) {
            // Monitor one actual retained coarse direction, not ||S_new-S_old||.
            PetscCall(MatMult(a,z[0],buffer.get()));
            PetscCall(VecAXPY(buffer.get(),-1.,az[0]));
            double diff=0.,norm=0.;
            PetscCall(VecNormBegin(buffer.get(),NORM_2,&diff));
            PetscCall(VecNormBegin(az[0],NORM_2,&norm));
            PetscCall(VecNormEnd(buffer.get(),NORM_2,&diff));
            PetscCall(VecNormEnd(az[0],NORM_2,&norm));
            indicator=diff/std::max(norm,1.e-300);
            if(!std::isfinite(indicator)||indicator>options.threshold) { refresh=true; reason="drift"; }
        } else if(calls>0) {
            double norm=0.,m[cap]{};
            PetscCall(VecNormBegin(first_rhs.get(),NORM_2,&norm));
            PetscCall(VecMDotBegin(first_rhs.get(),dim,z,m));
            PetscCall(VecNormEnd(first_rhs.get(),NORM_2,&norm));
            PetscCall(VecMDotEnd(first_rhs.get(),dim,z,m));
            double captured=0.;
            if(norm>0.) for(int i=0;i<dim;++i) captured+=(m[i]/norm)*(m[i]/norm);
            indicator=norm>0.?std::sqrt(std::max(0.,1.-captured)):0.;
            if(!std::isfinite(captured)||indicator>options.threshold) { refresh=true; reason="load"; }
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // One packed balanced step assumes linear B. Only use the optimization
    // for demonstrably fixed component actions. All others use two projections.
    PetscErrorCode fixed_local(bool& fixed) {
        PetscFunctionBeginUser;
        PCType kind=nullptr;
        PetscCall(PCGetType(local.get(),&kind));
        int valid=!std::strcmp(kind,PCJACOBI);
        if(!std::strcmp(kind,PCASM)) {
            valid=1;
            PetscInt n=0;
            KSP* sub=nullptr;
            PetscCall(PCSetUpOnBlocks(local.get()));
            PetscCall(PCASMGetSubKSP(local.get(),&n,nullptr,&sub));
            for(PetscInt i=0;i<n;++i) {
                KSPType type=nullptr;
                PC pc=nullptr;
                PetscBool nonzero=PETSC_FALSE;
                PetscCall(KSPGetInitialGuessNonzero(sub[i],&nonzero));
                PetscCall(KSPGetType(sub[i],&type));
                PetscCall(KSPGetPC(sub[i],&pc));
                PetscCall(PCGetType(pc,&kind));
                valid&=!nonzero&&!std::strcmp(type,KSPPREONLY)&&
                    (!std::strcmp(kind,PCICC)||!std::strcmp(kind,PCILU)||!std::strcmp(kind,PCLU)||
                    !std::strcmp(kind,PCCHOLESKY)||!std::strcmp(kind,PCJACOBI));
            }
        }
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,comm));
        fixed=valid!=0;
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode pack(bool have_images=false) {
        PetscFunctionBeginUser;
        fused=false;
        if(options.type!=Action::balanced||!options.packed||!dim||amg.get()) PetscFunctionReturn(PETSC_SUCCESS);
        // R=(I-QS) B S Z. Recompute on every local refresh, even if S, Z
        // and E for the projection are deliberately frozen. Only a fresh
        // adaptive selection already has B S Z for the current local PC.
        if(!have_images) {
            bool valid=false;
            PetscCall(fixed_local(valid));
            if(!valid) PetscFunctionReturn(PETSC_SUCCESS);
            PetscCall(base_images());
        }
        std::vector<double> m(dim*dim);
        for(int i=0;i<dim;++i) PetscCall(VecMDotBegin(corr[i],dim,left,m.data()+i*dim));
        for(int i=0;i<dim;++i) PetscCall(VecMDotEnd(corr[i],dim,left,m.data()+i*dim));
        PetscCall(solve(m.data(),dim));
        for(auto& x:m) x=-x;
        for(int i=0;i<dim;++i) PetscCall(VecMAXPY(corr[i],dim,m.data()+i*dim,z));
        fused=true;
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Report closed setup intervals and cumulative power-of-two samples.
    // This routine is never called from a destructor (no MPI on unwinding).
    PetscErrorCode report() {
        PetscFunctionBeginUser;
        double sum[]={local_time,global_time,projection_time,wait_time,update_time};
        double maxv[5]{};
        int size=1;
        PetscCallMPI(MPI_Comm_size(comm,&size));
        PetscCallMPI(MPI_Allreduce(sum,maxv,5,MPI_DOUBLE,MPI_MAX,comm));
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,sum,5,MPI_DOUBLE,MPI_SUM,comm));
        for(double& x:sum) x/=size;
        PetscCall(PetscPrintf(comm,"solid_coarse_cost generation=%" PetscInt_FMT
            " calls=%" PetscInt_FMT " local_s=%.9g global_s=%.9g projection_s=%.9g wait_s=%.9g update_s=%.9g"
            " local_max_s=%.9g global_max_s=%.9g projection_max_s=%.9g wait_max_s=%.9g update_max_s=%.9g\n",
            generation,total_calls,sum[0],sum[1],sum[2],sum[3],sum[4],maxv[0],maxv[1],maxv[2],maxv[3],maxv[4]));
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode setup(Mat a) {
        PetscFunctionBeginUser;
        if(ready&&options.report&&calls) PetscCall(report());
        ready=false;
        const double t0=MPI_Wtime();
        PetscInt first,last,n,m,cols;
        PetscObjectId id=0;
        PetscObjectState nz=0;
        PetscCall(MatGetOwnershipRange(a,&first,&last));
        PetscCall(MatGetSize(a,&n,&m));
        PetscCall(MatGetLocalSize(a,nullptr,&cols));
        PetscCall(PetscObjectGetId(reinterpret_cast<PetscObject>(a),&id));
        PetscCall(MatGetNonzeroState(a,&nz));
        int flags=(n!=m||m!=global||begin!=first||last-first!=rows||cols!=rows?1:0)|
                  (!generation||id!=operator_id||pattern!=nz?2:0);
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&flags,1,MPI_INT,MPI_BOR,comm));
        PetscCheck(!(flags&1),comm,PETSC_ERR_ARG_SIZ,"Solid layout changed, rebuild the block plan");
        const bool changed=(flags&2)!=0;
        pattern=nz;
        operator_id=id;
        ++generation;
        if(changed) samples=0;
        PetscCall(PCSetOperators(local.get(),a,a));
        PetscCall(PCSetReusePreconditioner(local.get(),PETSC_FALSE));
        PetscCall(PCSetUp(local.get()));
        PetscCall(PCSetUpOnBlocks(local.get()));
        const double t1=MPI_Wtime();
        PetscCall(setup_amg(a,changed));
        const double t2=MPI_Wtime();
        bool refresh=changed||!dim;
        indicator=0.;
        reason=changed?"new_matrix":"retry";
        if(options.type==Action::off) { refresh=false; reason="disabled"; }
        else if(!refresh) PetscCall(refresh_needed(a,refresh));
        if(refresh) {
            ++builds;
            condition=0.;
            last_build=generation;
            PetscCall(basis(options.modes,static_cast<int>(options.rank)));
        }
        const double t3=MPI_Wtime();
        if(refresh) PetscCall(factor(a));
        const double t4=MPI_Wtime();
        PetscCall(pack(refresh&&options.adaptive));
        if(refresh&&window) {
            *window=Window{0,0,0,MPI_Wtime(),0.};
            reference_iterations=debt=0.;
            rebuild_seconds=MPI_Wtime()-t2;
        }
        samples=0;
        calls=0;
        ready=true;
        if(options.report||(!dim&&options.type!=Action::off)) {
            PetscCall(PetscPrintf(comm,"solid_coarse generation=%" PetscInt_FMT " builds=%" PetscInt_FMT
                " reason=%s rank=%d packed=%d amg=%s coverage=%.10g cond1=%.10g trigger=%.10g coupling_frob=%.9g"
                " base_s=%.9g amg_s=%.9g basis_s=%.9g factor_s=%.9g pack_s=%.9g"
                " adaptive=%d pool=%d defect_max=%.9g defect_coverage=%.9g\n",
                generation,builds,reason,int(dim),int(fused),options.amg.c_str(),coverage,condition,
                indicator,pressure_samples?pressure_samples->norm:0.,t1-t0,t2-t1,t3-t2,t4-t3,MPI_Wtime()-t4,
                int(options.adaptive),pool,defect_max,defect_coverage));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    double now() const { return options.report?MPI_Wtime():0.; }

    PetscErrorCode base(Vec rhs,Vec x) {
        PetscFunctionBeginUser;
        const double t=now();
        PetscCall(PCApply(local.get(),rhs,x));
        local_time+=now()-t;
        if(amg.get()) {
            const double start=now();
            PetscCall(MatMult(global_operator.get(),x,residual.get()));
            PetscCall(VecAYPX(residual.get(),-1.,rhs));
            PetscCall(PCApply(amg.get(),residual.get(),post.get()));
            PetscCall(VecAXPY(x,1.,post.get()));
            global_time+=now()-start;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode apply(Vec rhs,Vec x) {
        PetscFunctionBeginUser;
        PetscCheck(ready,comm,PETSC_ERR_ARG_WRONGSTATE,"Solid coarse shell not set up");
        if(!calls&&first_rhs.get()) PetscCall(VecCopy(rhs,first_rhs.get()));
        double m[2*cap]{};
        const auto k=dim;
        if(!k) PetscCall(base(rhs,x));
        else if(options.type==Action::additive) {
            // Overlap Z^T b with the unmodified local or hybrid block action.
            double partial[cap]{};
            const double start=now();
            const double* data=nullptr;
            PetscCall(VecGetArrayRead(rhs,&data));
            for(int j=0;j<k;++j) {
                const double* col=nullptr;
                PetscCall(VecGetArrayRead(z[j],&col));
                partial[j]=balanced::compensated_dot(col,data,rows);
                PetscCall(VecRestoreArrayRead(z[j],&col));
            }
            PetscCall(VecRestoreArrayRead(rhs,&data));
            MPI_Request request=MPI_REQUEST_NULL;
            PetscCallMPI(MPI_Iallreduce(partial,m,k,MPI_DOUBLE,MPI_SUM,comm,&request));
            projection_time+=now()-start;
            const auto error=base(rhs,x);
            const double pending=now();
            PetscCallMPI(MPI_Wait(&request,MPI_STATUS_IGNORE));
            PetscCall(error);
            wait_time+=now()-pending;
            const double t=now();
            PetscCall(solve(m,1));
            PetscCall(VecMAXPY(x,k,m,z));
            update_time+=now()-t;
        } else if(options.type==Action::post||fused) {
            PetscCall(base(rhs,x));
            const double start=now();
            PetscCall(VecMDotBegin(rhs,k,z,m));
            PetscCall(VecMDotBegin(x,k,left,m+k));
            const double pending=now();
            projection_time+=pending-start;
            PetscCall(VecMDotEnd(rhs,k,z,m));
            PetscCall(VecMDotEnd(x,k,left,m+k));
            wait_time+=now()-pending;
            // Z E^-1 (Z^T b - (S^T Z)^T B b) - R E^-1 Z^T b.
            const double t=now();
            for(int j=0;j<k;++j) { const double b=m[j]; m[j]-=m[j+k]; m[j+k]=-b; }
            PetscCall(solve(m,fused?2:1));
            PetscCall(VecMAXPY(x,k,m,z));
            if(fused) PetscCall(VecMAXPY(x,k,m+k,corr));
            update_time+=now()-t;
        } else {
            // Direct balanced composition for a general base (possibly varying).
            const double t0=now();
            PetscCall(VecMDotBegin(rhs,k,z,m));
            const double t1=now();
            PetscCall(VecMDotEnd(rhs,k,z,m));
            const double t2=now();
            PetscCall(solve(m,1));
            for(int j=0;j<k;++j) m[j]=-m[j];
            PetscCall(VecCopy(rhs,buffer.get()));
            PetscCall(VecMAXPY(buffer.get(),k,m,az));
            const double t3=now();
            PetscCall(base(buffer.get(),x));
            const double t4=now();
            PetscCall(VecMDotBegin(x,k,left,m+k));
            const double t5=now();
            PetscCall(VecMDotEnd(x,k,left,m+k));
            const double t6=now();
            PetscCall(solve(m+k,1));
            for(int j=0;j<k;++j) m[j]=-m[j]-m[k+j];
            PetscCall(VecMAXPY(x,k,m,z));
            projection_time+=(t1-t0)+(t5-t4);
            wait_time+=(t2-t1)+(t6-t5);
            update_time+=(t3-t2)+(now()-t6);
        }
        if(options.modes==Modes::history&&samples<options.rank&&options.type!=Action::off) {
            PetscCall(VecCopy(x,history[samples].get()));
            ++samples;
        }
        ++calls;
        ++total_calls;
        if(options.report&&(total_calls&(total_calls-1))==0) PetscCall(report());
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

constexpr char shell_name[]="EONSim structure coarse correction";
inline State* context(KSP solver) {
    PC pc=nullptr;
    PetscBool shell=PETSC_FALSE;
    EONSIM_PETSC(KSPGetPC(solver,&pc));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCSHELL,&shell));
    if(!shell) return nullptr;
    const char* name=nullptr;
    EONSIM_PETSC(PCShellGetName(pc,&name));
    if(!name||std::strcmp(name,shell_name)) return nullptr;
    State* s=nullptr;
    EONSIM_PETSC(PCShellGetContext(pc,&s));
    return s;
}
inline State* borrow(KSP solver) {
    auto* s=context(solver);
    return s&&s->ready?s:nullptr;
}

// The monitor holds no shell, KSP or Mat reference. Destroying the block PC
// before the outer solver cannot leave a dangling pointer or a reference cycle.
inline void observe(KSP outer,KSP child,const PcBlock& plan,const SchurCache& cache) {
    auto* s=context(child);
    if(s&&s->options.modes==Modes::pressure) {
        common_check(s->comm,plan.nodal_trace,"pressure-induced solid modes require nodal_trace");
        auto& fluid=plan.children.at(0);
        s->pressure_samples=std::make_unique<PressureSamples>();
        s->pressure_samples->bind(s->comm,cache.trace_pressure(fluid),fluid,plan.children.at(1));
    }
    if(!s||s->options.type==Action::off||
       (s->options.policy!=Policy::growth&&s->options.policy!=Policy::work)) return;
    using Link=std::weak_ptr<Window>;
    s->window=std::make_shared<Window>();
    auto link=std::make_unique<Link>(s->window);
    EONSIM_PETSC(KSPMonitorSet(outer,[](KSP,PetscInt i,PetscReal,void* raw)->PetscErrorCode {
        if(auto data=static_cast<Link*>(raw)->lock()) data->sample(i,MPI_Wtime());
        return PETSC_SUCCESS;
    },link.get(),[](void** raw)->PetscErrorCode {
        delete static_cast<Link*>(*raw);
        *raw=nullptr;
        return PETSC_SUCCESS;
    }));
    link.release();
}

inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    Mat a=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(PCGetOperators(pc,nullptr,&a));
    PetscCall(s->setup(a));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode apply(PC pc,Vec rhs,Vec solution) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(s->apply(rhs,solution));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode destroy(PC pc) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    delete s;
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline void configure(MPI_Comm comm,KSP ksp,PC pc,const PcBlock& node,bool report) {
    const char* raw=nullptr;
    EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&raw));
    const std::string prefix=raw?raw:"";
    auto state=std::make_unique<State>();
    auto& s=*state;
    s.comm=comm;
    s.options=read_options(comm,prefix);
    EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
    EONSIM_PETSC(PCSetType(pc,PCASM));
    EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
    EONSIM_PETSC(KSPSetFromOptions(ksp));
    PetscBool single=PETSC_FALSE,reuse=PETSC_FALSE,scaled=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp),KSPPREONLY,&single));
    EONSIM_PETSC(KSPGetReusePreconditioner(ksp,&reuse));
    EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
    PCType type=nullptr;
    EONSIM_PETSC(PCGetType(pc,&type));
    Mat a=nullptr;
    EONSIM_PETSC(KSPGetOperators(ksp,nullptr,&a));
    PetscInt m,n,cols;
    EONSIM_PETSC(MatGetOwnershipRange(a,&s.begin,&n));
    EONSIM_PETSC(MatGetSize(a,&m,&s.global));
    EONSIM_PETSC(MatGetLocalSize(a,&s.rows,&cols));
    s.coordinates=node.velocity_reference_coordinates;
    s.wall=node.solid_interface;
    common_check(comm,single&&!scaled&&!reuse&&type&&(!std::strcmp(type,PCASM)||!std::strcmp(type,PCJACOBI))&&
        s.rows==n-s.begin&&s.rows==cols&&m==s.global&&m==node.global&&s.begin==node.begin&&
        s.coordinates.size()==static_cast<std::size_t>(s.rows)&&s.coordinates.size()==node.solid_candidates.size()&&
        s.coordinates.size()==s.wall.size(),"solid coarse requires matching unscaled PREONLY ASM/Jacobi structure rows");
    s.component.resize(s.rows);
    bool valid=true;
    double bounds[6]{};
    std::fill_n(bounds,6,-std::numeric_limits<double>::max());
    const bool triples=s.options.near&&s.options.amg=="hypre";
    for(PetscInt i=0;i<s.rows;++i) {
        const auto& q=node.solid_candidates[i];
        int index=-1;
        for(int c=0;c<3;++c) {
            if(q[c]==1.) { valid&=index==-1; index=c; }
            else valid&=q[c]==0.;
            const double x=s.coordinates[i][c];
            valid&=std::isfinite(x);
            bounds[c]=std::max(bounds[c],x);
            bounds[c+3]=std::max(bounds[c+3],-x);
        }
        valid&=index>=0&&(s.options.modes!=Modes::trace||s.wall[i]<=1);
        if(triples) valid&=index==i%3&&s.coordinates[i]==s.coordinates[i-i%3];
        s.component[i]=static_cast<unsigned char>(index);
    }
    common_check(comm,valid&&(!triples||s.rows%3==0),"invalid structure geometry, trace mask or hypre block layout");
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,bounds,6,MPI_DOUBLE,MPI_MAX,comm));
    for(int d=0;d<3;++d) {
        s.center[d]=.5*bounds[d]-.5*bounds[d+3];
        s.half[d]=.5*bounds[d]+.5*bounds[d+3];
        if(s.half[d]>s.half[s.axis]) s.axis=d;
    }
    if(!(s.half[s.axis]>0.)) s.half[s.axis]=1.;
    EONSIM_PETSC(MatCreateVecs(a,s.buffer.put(),nullptr));
    if(s.options.policy==Policy::load) EONSIM_PETSC(VecDuplicate(s.buffer.get(),s.first_rhs.put()));
    if(s.options.modes==Modes::history&&s.options.type!=Action::off)
        for(int j=0;j<s.options.rank;++j) EONSIM_PETSC(VecDuplicate(s.buffer.get(),s.history[j].put()));
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(pc)));
    *s.local.put()=pc;
    EONSIM_PETSC(PCSetErrorIfFailure(pc,PETSC_TRUE));
    if(s.options.amg!="none") {
        EONSIM_PETSC(VecDuplicate(s.buffer.get(),s.residual.put()));
        EONSIM_PETSC(VecDuplicate(s.buffer.get(),s.post.put()));
        EONSIM_PETSC(PCCreate(comm,s.amg.put()));
        EONSIM_PETSC(PCSetOptionsPrefix(s.amg.get(),"eon_solid_global_"));
        if(s.options.amg=="gamg") EONSIM_PETSC(PCSetType(s.amg.get(),PCGAMG));
        else {
#if defined(PETSC_HAVE_HYPRE)
            EONSIM_PETSC(PCSetType(s.amg.get(),PCHYPRE));
            EONSIM_PETSC(PCHYPRESetType(s.amg.get(),"boomeramg"));
#else
            throw std::runtime_error("Structure hybrid requires PETSc with hypre");
#endif
        }
        EONSIM_PETSC(PCSetFromOptions(s.amg.get()));
        PetscBool expected=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(s.amg.get()),
            s.options.amg=="gamg"?PCGAMG:PCHYPRE,&expected));
        common_check(comm,expected,"global correction PC type changed by options");
#if defined(PETSC_HAVE_HYPRE)
        if(s.options.amg=="hypre") {
            const char* subtype=nullptr;
            EONSIM_PETSC(PCHYPREGetType(s.amg.get(),&subtype));
            common_check(comm,subtype&&!std::strcmp(subtype,"boomeramg"),"solid global hypre correction requires BoomerAMG");
        }
#endif
        EONSIM_PETSC(PCSetErrorIfFailure(s.amg.get(),PETSC_TRUE));
    }
    if(report||s.options.report) EONSIM_PETSC(PetscPrintf(comm,
        "solid_coarse_config base=%s action=%d modes=%d rank=%" PetscInt_FMT " policy=%d period=%" PetscInt_FMT
        " threshold=%.9g energy=%.9g amg=%s near=%d adaptive=%d defect_energy=%.9g defect_floor=%.9g\n",
        type,int(s.options.type),int(s.options.modes),s.options.rank,int(s.options.policy),s.options.period,
        s.options.threshold,s.options.energy,s.options.amg.c_str(),int(s.options.near),
        int(s.options.adaptive),s.options.defect_energy,s.options.defect_floor));
    PetscOwner<PC,PCDestroy> shell;
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    EONSIM_PETSC(PCSetOptionsPrefix(shell.get(),(prefix+"coarse_").c_str()));
    EONSIM_PETSC(PCSetType(shell.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell.get(),a,a));
    EONSIM_PETSC(PCShellSetName(shell.get(),shell_name));
    EONSIM_PETSC(PCShellSetContext(shell.get(),state.get()));
    EONSIM_PETSC(PCShellSetDestroy(shell.get(),destroy));
    state.release();
    EONSIM_PETSC(PCShellSetSetUp(shell.get(),setup));
    EONSIM_PETSC(PCShellSetApply(shell.get(),apply));
    EONSIM_PETSC(KSPSetPC(ksp,shell.get()));
}
} // namespace eonsim::pc_detail::solid_coarse
