#include "../src/algebra/preconditioner/pc_internal.hpp"
#include "../src/algebra/preconditioner/frozen_space.hpp"
#include "../src/algebra/preconditioner/trace_load.hpp"
#include "../src/algebra/preconditioner/packed_icc.hpp"
#include "../src/algebra/preconditioner/solid_balanced.hpp"
#include "../src/algebra/preconditioner/solid_coarse.hpp"
#include "../src/algebra/solver_diagnostics.hpp"
#include "full_schur_reference_test.hpp"
#include "solid_adaptive_asm_test.hpp"
#include <petscksp.h>
#include <initializer_list>


namespace eonsim::pc_detail {
inline void check_trace_regions(MPI_Comm comm) {
    int rank=0,size=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    const bool first=rank==0,last=rank==size-1;
    // At four ranks, two trace owners are empty and only one rank owns
    // pressures. The first node has permuted active components, the second
    // has zero traction, and node 3 has a normal along its last component.
    const PetscInt m=(first?3:0)+(last?2:0),n=last?4:0;
    PcBlock fluid;
    if(first) {
        fluid.trace_groups={{1,0},{2}};
        fluid.trace_components={0,2,1};
        fluid.trace_reference_coordinates={{{0.,0.,1.}},{{0.,0.,1.}},{{0.,.5,1.5}}};
    }
    if(last) {
        fluid.trace_groups.push_back({3,4});
        fluid.trace_components.insert(fluid.trace_components.end(),{1,0});
        fluid.trace_reference_coordinates.insert(fluid.trace_reference_coordinates.end(),2,{0.,1.,3.});
        fluid.trace_pressure_coordinates={{{0.,1.,1.}},{{0.,.5,2.}},{{0.,0.,3.}},{{0.,0.,0.}}};
        fluid.trace_pressure_vertex={1,1,1,0};
    }
    PetscOwner<Mat,MatDestroy> b,h;
    EONSIM_PETSC(MatCreateAIJ(comm,m,n,5,4,n,nullptr,4-n,nullptr,b.put()));
    EONSIM_PETSC(MatCreateAIJ(comm,m,m,5,5,std::min<PetscInt>(m,2),nullptr,0,nullptr,h.put()));
    if(first) {
        EONSIM_PETSC(MatSetValue(b.get(),0,0,3.,INSERT_VALUES));
        EONSIM_PETSC(MatSetValue(b.get(),1,1,4.,INSERT_VALUES));
        const PetscInt rows[2]={0,1};
        const double a[4]={1.,2.,3.,4.};
        EONSIM_PETSC(MatSetValues(h.get(),2,rows,2,rows,a,INSERT_VALUES));
        EONSIM_PETSC(MatSetValue(h.get(),2,2,5.,INSERT_VALUES));
    }
    if(last) {
        EONSIM_PETSC(MatSetValue(b.get(),4,2,-2.,INSERT_VALUES));
        const PetscInt rows[2]={3,4};
        const double a[4]={6.,7.,8.,9.};
        EONSIM_PETSC(MatSetValues(h.get(),2,rows,2,rows,a,INSERT_VALUES));
    }
    for(Mat mat:{b.get(),h.get()}) {
        EONSIM_PETSC(MatAssemblyBegin(mat,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(mat,MAT_FINAL_ASSEMBLY));
    }
    EONSIM_PETSC(MatSetOption(h.get(),MAT_NEW_NONZERO_LOCATION_ERR,PETSC_TRUE));
    PetscOwner<Vec,VecDestroy> q,x,y,z,sum;
    EONSIM_PETSC(MatCreateVecs(b.get(),q.put(),x.put()));
    for(auto* s:{&y,&z,&sum}) EONSIM_PETSC(VecDuplicate(x.get(),s->put()));
    auto expect=[&](Vec v,std::initializer_list<double> expected) {
        PetscInt lo,hi;
        EONSIM_PETSC(VecGetOwnershipRange(v,&lo,&hi));
        const PetscScalar* a=nullptr;
        EONSIM_PETSC(VecGetArrayRead(v,&a));
        bool ok=hi<=static_cast<PetscInt>(expected.size());
        for(auto i=lo;ok&&i<hi;++i) ok=std::abs(a[i-lo]-expected.begin()[i])<1.e-11;
        EONSIM_PETSC(VecRestoreArrayRead(v,&a));
        common_check(comm,ok,"incorrect regional or directional interface action");
    };
    TraceRegions r;
    r.setup(comm,fluid,b.get(),2,true);
    common_check(comm,r.count()==4&&r.geometric(),"missing geometric pressure modes");
    r.pressure(q.get(),0);
    expect(q.get(),{1,1,1,1});
    r.pressure(q.get(),1);
    expect(q.get(),{1,0,-1,0});
    r.pressure(q.get(),2);
    expect(q.get(),{-1,0,1,0});
    r.pressure(q.get(),3);
    expect(q.get(),{1,-1,1,0});
    PetscInt lo,hi;
    EONSIM_PETSC(VecGetOwnershipRange(x.get(),&lo,&hi));
    for(auto i=lo;i<hi;++i) EONSIM_PETSC(VecSetValue(x.get(),i,i+1.,INSERT_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(x.get()));
    EONSIM_PETSC(VecAssemblyEnd(x.get()));
    EONSIM_PETSC(MatMult(h.get(),x.get(),y.get()));
    EONSIM_PETSC(VecSet(sum.get(),0.));
    const std::vector<double> gains{2.,3.,5.,7.};
    for(int i=0;i<r.count();++i) {
        r.component(y.get(),z.get(),i);
        EONSIM_PETSC(VecAXPY(sum.get(),gains[i],z.get()));
    }
    expect(sum.get(),{7.92,23.56,45,413,385});
    r.component(y.get(),y.get(),0);
    expect(y.get(),{7.08,9.44,0,0,0});
    r.apply(h.get(),gains);
    EONSIM_PETSC(MatMult(h.get(),x.get(),z.get()));
    expect(z.get(),{7.92,23.56,45,413,385});
    if(first) fluid.trace_reference_coordinates.clear();
    bool refused=false;
    try { r.setup(comm,fluid,b.get(),2,true); }
    catch(const std::runtime_error&) { refused=true; }
    common_check(comm,refused,"multi-region fit accepted missing trace geometry");
    r.setup(comm,fluid,b.get(),1,false);
    common_check(comm,!r.geometric()&&r.count()==1,"unexpected algebra-only trace modes");
    r.apply(h.get(),{2.});
    EONSIM_PETSC(MatMult(h.get(),x.get(),z.get()));
    expect(z.get(),{15.84,47.12,90,826,770});
    if(size>1) {
        refused=false;
        try { r.setup(comm,fluid,b.get(),1,first); }
        catch(const std::runtime_error&) { refused=true; }
        common_check(comm,refused,"inconsistent directional projection accepted");
    }
}
} // namespace eonsim::pc_detail

inline void check_trace_spectrum(MPI_Comm comm) {
    using namespace eonsim;
    using pc_detail::common_check;
    pc_detail::TraceSpectrum spectrum;
    PetscOwner<Vec,VecDestroy> column;
    EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,2,column.put()));
    PetscInt first,last;
    EONSIM_PETSC(VecGetOwnershipRange(column.get(),&first,&last));
    // X = [2 1 0; 1 2 0]. Exercise shared scratch input, split rows and
    // owners with no entries at four ranks. Gram must use a common scale.
    for(double scale:{1.,1.e-200,1.e200}) {
        spectrum.clear();
        for(int j=0;j<3;++j) {
            PetscScalar* data=nullptr;
            EONSIM_PETSC(VecGetArrayWrite(column.get(),&data));
            for(PetscInt i=first;i<last;++i) data[i-first]=(j==2?0.:(i==j?2.:1.))*scale;
            EONSIM_PETSC(VecRestoreArrayWrite(column.get(),&data));
            spectrum.add(column.get());
        }
        spectrum.report(comm,1,scale==1.?"check":nullptr);
        const auto a=spectrum.mode(0),b=spectrum.mode(1);
        const auto capped=spectrum.select(1,.99,{});
        const auto measured=spectrum.select(2,.95,{{{1.,-1.}}});
        common_check(comm,capped.modes==std::vector<int>{0}&&std::abs(capped.captured-.9)<1.e-12&&
                     measured.weighted&&measured.modes==std::vector<int>{1}&&
                     std::abs(measured.captured-1.)<1.e-12,"trace energy cap or history order incorrect");
        common_check(comm,spectrum.rank()==2&&std::abs(spectrum.sigma(0)/scale-3.)<1.e-12&&
                     std::abs(spectrum.sigma(1)/scale-1.)<1.e-12&&spectrum.sigma(2)==0.&&
                     std::abs(a[0]*a[1]-.5)<1.e-12&&std::abs(b[0]*b[1]+.5)<1.e-12&&
                     std::abs(a[2])+std::abs(b[2])<1.e-12,"incorrect sampled trace spectrum or right modes");
    }
    spectrum.clear();
    spectrum.add(column.get()); // the last column was zero
    spectrum.report(comm,2,nullptr);
    common_check(comm,spectrum.rank()==0&&spectrum.sigma(0)==0.,"zero trace residual retained a mode");
    PetscScalar* data=nullptr;
    EONSIM_PETSC(VecGetArrayWrite(column.get(),&data));
    for(PetscInt i=first;i<last;++i) data[i-first]=i?0.:std::numeric_limits<double>::quiet_NaN();
    EONSIM_PETSC(VecRestoreArrayWrite(column.get(),&data));
    spectrum.add(column.get());
    bool rejected=false;
    try { spectrum.report(comm,3,nullptr); }
    catch(const std::runtime_error&) { rejected=true; }
    common_check(comm,rejected,"nonfinite trace snapshot was not rejected collectively");
}

namespace eonsim {
inline void verify_trace_history(MPI_Comm comm) {
    using pc_detail::common_check;
    using Model=pc_detail::TraceModel;
    // B=C=H0=I. The exact response defect is diagonal in a known basis
    // with singular values 3,2,1. Four ranks exercise empty ownership.
    PetscOwner<Mat,MatDestroy> b,h;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,3,3,1,nullptr,0,nullptr,b.put()));
    PetscInt begin,end;
    EONSIM_PETSC(MatGetOwnershipRange(b.get(),&begin,&end));
    PcBlock fluid;
    for(PetscInt i=begin;i<end;++i) {
        EONSIM_PETSC(MatSetValue(b.get(),i,i,1.,INSERT_VALUES));
        fluid.trace_groups.push_back({i});
    }
    EONSIM_PETSC(MatAssemblyBegin(b.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(b.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatDuplicate(b.get(),MAT_COPY_VALUES,h.put()));
    Model::Vector q,load,exact;
    EONSIM_PETSC(MatCreateVecs(b.get(),q.put(),load.put()));
    EONSIM_PETSC(VecDuplicate(load.get(),exact.put()));
    Model::Vector frame[3];
    const double x[3][3]={{1,1,1},{1,-1,0},{1,1,-2}};
    for(int j=0;j<3;++j) {
        EONSIM_PETSC(VecDuplicate(load.get(),frame[j].put()));
        PetscScalar* p=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(frame[j].get(),&p));
        for(PetscInt i=begin;i<end;++i) p[i-begin]=x[j][i];
        EONSIM_PETSC(VecRestoreArrayWrite(frame[j].get(),&p));
        EONSIM_PETSC(VecNormalize(frame[j].get(),nullptr));
    }
    Model model;
    model.opt.samples=model.opt.keep=3;
    model.opt.history=PETSC_TRUE;
    model.opt.period=1;
    model.opt.energy=.85;
    model.opt.drift=.6;
    model.setup(comm,fluid,1.,false);
    auto prepare=[&](int expected,int dim) {
        int calls=0;
        const auto rebuild=model.needs_training(b.get(),load.get());
        model.prepare(b.get(),b.get(),h.get(),q.get(),load.get(),exact.get(),[&] {
            ++calls;
            EONSIM_PETSC(VecCopy(load.get(),exact.get()));
            for(int j=0;j<3;++j) {
                PetscScalar dot=0.;
                EONSIM_PETSC(VecDot(load.get(),frame[j].get(),&dot));
                EONSIM_PETSC(VecAXPY(exact.get(),(3-j)*dot,frame[j].get()));
            }
        });
        common_check(comm,calls==expected&&rebuild==(expected>0)&&model.updated==rebuild&&
                     model.wood.dim==dim&&!model.previous_probe(),"wrong demand-driven trace refresh");
    };
    auto observe=[&](int j) { EONSIM_PETSC(model.observe(frame[j].get())); };
    prepare(3,2); // unweighted bootstrap covers 13/14
    common_check(comm,!model.selection.weighted&&std::abs(model.selection.captured-13./14.)<1.e-12,
                 "wrong bootstrap energy");
    observe(2); observe(1); observe(1);
    PetscScalar dot=0.;
    EONSIM_PETSC(VecDot(model.previous_probe(),frame[2].get(),&dot));
    common_check(comm,std::abs(dot-1.)<1.e-12,"missing pressure validation sample");
    prepare(2,1); // first measured history, duplicate observations cost only one extra solve
    EONSIM_PETSC(VecDot(model.wood.basis(0),frame[1].get(),&dot));
    common_check(comm,model.usable==2&&model.selection.weighted&&std::abs(std::abs(dot)-1.)<1.e-12,
                 "constant direction incorrectly selected over the measured load");
    observe(2); observe(1); observe(1);
    prepare(0,1); // held-out orthogonal direction must not force a refresh
    common_check(comm,model.drift<1.e-6,"held-out pressure leaked into the refresh trigger");
    observe(0); observe(1); observe(2);
    prepare(3,2);
    common_check(comm,std::abs(model.drift-std::sqrt(.5))<1.e-12&&model.selection.weighted,
                 "new pressure direction did not trigger retraining and rank growth");
    observe(1);
    prepare(0,2); // validation only, no available training sample
}

inline void verify_trace_woodbury(MPI_Comm comm) {
    using pc_detail::common_check;
    using Matrix=PetscOwner<Mat,MatDestroy>;
    using Vector=PetscOwner<Vec,VecDestroy>;
    // Rectangular B and C are independent. On four ranks there are empty
    // pressure and trace partitions, including a pressure-only owner.
    auto matrix=[&](PetscInt m,PetscInt n,const PetscScalar* a) {
        Matrix result;
        EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,m,n,0,nullptr,0,nullptr,result.put()));
        EONSIM_PETSC(MatSetOption(result.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
        PetscInt begin,end;
        EONSIM_PETSC(MatGetOwnershipRange(result.get(),&begin,&end));
        for(PetscInt i=begin;i<end;++i) for(PetscInt j=0;j<n;++j)
            EONSIM_PETSC(MatSetValue(result.get(),i,j,a[i*n+j],INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(result.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(result.get(),MAT_FINAL_ASSEMBLY));
        return result;
    };
    const PetscScalar B[]={1,-2,1, 3,4,-1},C[]={1,0, 2,1, 2,-1},P[]={2,0,0, 0,2,0, 0,0,2};
    auto b=matrix(2,3,B),c=matrix(3,2,C),p=matrix(3,3,P);
    Vector y,wall,u,t,expected;
    EONSIM_PETSC(MatCreateVecs(b.get(),y.put(),wall.put()));
    EONSIM_PETSC(VecDuplicate(wall.get(),u.put()));
    EONSIM_PETSC(VecDuplicate(wall.get(),t.put()));
    EONSIM_PETSC(VecDuplicate(y.get(),expected.put()));
    auto set=[](Vec x,PetscScalar a,PetscScalar b,PetscScalar c=0.) {
        const PetscScalar values[]={a,b,c};
        PetscInt first,last;
        EONSIM_PETSC(VecGetOwnershipRange(x,&first,&last));
        PetscScalar* data=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(x,&data));
        for(PetscInt i=first;i<last;++i) data[i-first]=values[i];
        EONSIM_PETSC(VecRestoreArrayWrite(x,&data));
    };
    struct Counter {int calls=0,fail=0;} counter;
    PetscOwner<PC,PCDestroy> pc;
    EONSIM_PETSC(PCCreate(comm,pc.put()));
    EONSIM_PETSC(PCSetOperators(pc.get(),p.get(),p.get()));
    EONSIM_PETSC(PCSetType(pc.get(),PCSHELL));
    EONSIM_PETSC(PCShellSetContext(pc.get(),&counter));
    EONSIM_PETSC(PCShellSetApply(pc.get(),[](PC shell,Vec x,Vec z)->PetscErrorCode {
        Counter* state=nullptr;
        PetscCall(PCShellGetContext(shell,&state));
        PetscCall(VecCopy(x,z));
        PetscCall(VecScale(z,.5));
        int rank=0;
        PetscCallMPI(MPI_Comm_rank(PetscObjectComm(reinterpret_cast<PetscObject>(shell)),&rank));
        ++state->calls;
        return PCSetFailedReason(shell,!rank&&state->fail==state->calls?PC_SUBPC_ERROR:PC_NOERROR);
    }));
    EONSIM_PETSC(PCSetUp(pc.get()));

    pc_detail::TraceWoodbury correction;
    correction.reset(comm);
    set(u.get(),.6,.8);
    set(t.get(),.03,.01);
    correction.add(b.get(),c.get(),u.get(),t.get());
    set(u.get(),-.8,.6);
    set(t.get(),-.02,.03);
    correction.add(b.get(),c.get(),u.get(),t.get());
    correction.finish();
    EONSIM_PETSC(VecSet(u.get(),0.));
    EONSIM_PETSC(VecSet(t.get(),0.));
    auto check=[&] {
        EONSIM_PETSC(correction.force(wall.get()));
        EONSIM_PETSC(correction.correct(pc.get(),y.get()));
        EONSIM_PETSC(VecAXPY(y.get(),-1.,expected.get()));
        PetscReal error;
        EONSIM_PETSC(VecNorm(y.get(),NORM_2,&error));
        common_check(comm,error<1.e-13&&correction.prepared&&counter.calls==2,
                     "multi-column trace correction disagrees with the coupled pressure equation");
    };
    // Provide Q b_base = x - 0.5 C T U^T (B x - wall) for two exact solutions x.
    set(y.get(),.734875,-.534375,.098875);
    set(wall.get(),1.25,-.625);
    set(expected.get(),.75,-.5,.125);
    check();
    set(y.get(),.108375,.30,-1.4915);
    set(wall.get(),-2,.25);
    set(expected.get(),.125,.375,-1.5);
    check();

    auto expect_error=[&](PetscErrorCode expected_error) {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        const auto error=correction.correct(pc.get(),y.get());
        EONSIM_PETSC(PetscPopErrorHandler());
        common_check(comm,error==expected_error,"trace correction missed a collective failure");
    };
    // A nonfinite input on a single owner must propagate to every peer.
    set(wall.get(),std::numeric_limits<double>::quiet_NaN(),0.);
    EONSIM_PETSC(correction.force(wall.get()));
    expect_error(PETSC_ERR_FP);

    correction.finish();
    counter.fail=4;
    expect_error(PETSC_ERR_LIB);
    common_check(comm,!correction.prepared&&counter.calls==4,"partial trace factor was cached");
    EONSIM_PETSC(PCSetFailedReason(pc.get(),PC_NOERROR));
    counter.fail=0;

    // With B = [I 0], C = B^T, the second pivot of I - V^T QD
    // remains nonzero but falls well below the stability threshold.
    const PetscScalar select[]={1,0,0, 0,1,0},inject[]={1,0, 0,1, 0,0};
    b=matrix(2,3,select);
    c=matrix(3,2,inject);
    correction.reset(comm);
    set(u.get(),1.,0.);
    set(t.get(),.5,0.);
    correction.add(b.get(),c.get(),u.get(),t.get());
    set(u.get(),0.,1.);
    set(t.get(),0.,2.-1.e-13);
    correction.add(b.get(),c.get(),u.get(),t.get());
    correction.finish();
    expect_error(PETSC_ERR_MAT_LU_ZRPVT);
    common_check(comm,!correction.prepared,"ill-conditioned pressure projection was cached");
    for(int singular=0;singular<2;++singular) {
        if(singular) {
            correction.reset(comm);
            set(t.get(),0.,2.);
            correction.add(b.get(),c.get(),u.get(),t.get());
            correction.finish();
        }
        set(y.get(),.25,-.75,2.);
        set(wall.get(),3.,-1.);
        EONSIM_PETSC(VecCopy(y.get(),expected.get()));
        EONSIM_PETSC(correction.force(wall.get()));
        EONSIM_PETSC(correction.correct(pc.get(),y.get(),true));
        PetscBool equal=PETSC_FALSE;
        EONSIM_PETSC(VecEqual(y.get(),expected.get(),&equal));
        common_check(comm,equal&&!correction.dim&&!correction.prepared,
                     "rejected shared projection modified the base pressure response");
    }
}
} // namespace eonsim

namespace frozen_spectral {
// Frozen SPD block diagnostic. All numerical workspace belongs to the caller.
struct Cycle {
    Mat a{},p{};
    Vec residual{},coarse_rhs{},coarse_sol{};
    KSP coarse{}; PC smoother{};
};

static PetscErrorCode apply(PC pc,Vec b,Vec x) {
    PetscFunctionBeginUser;
    Cycle *w=nullptr;
    PetscCall(PCShellGetContext(pc,&w));
    PetscCall(PCApply(w->smoother,b,x));
    PetscCall(MatMult(w->a,x,w->residual));
    PetscCall(VecAYPX(w->residual,-1.,b));
    PetscCall(MatMultTranspose(w->p,w->residual,w->coarse_rhs));
    PetscCall(KSPSolve(w->coarse,w->coarse_rhs,w->coarse_sol));
    KSPConvergedReason reason;
    PetscCall(KSPGetConvergedReason(w->coarse,&reason));
    PetscCheck(reason>0,PetscObjectComm((PetscObject)pc),PETSC_ERR_NOT_CONVERGED,"coarse solve");
    PetscCall(MatMultAdd(w->p,w->coarse_sol,x,x));
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode run() {
    PetscFunctionBeginUser;
    MPI_Comm comm=PETSC_COMM_WORLD;
    Cycle w;
    PetscViewer in,out;
    PetscCall(PetscViewerBinaryOpen(comm,"inputs.bin",FILE_MODE_READ,&in));
    for(auto slot:{&w.a,&w.p}) {
        PetscCall(MatCreate(comm,slot));
        PetscCall(MatSetType(*slot,MATAIJ));
        PetscCall(MatLoad(*slot,in));
    }
    PetscInt rows,cols,fine,coarse;
    PetscCall(MatGetSize(w.a,&rows,&cols));
    PetscCall(MatGetSize(w.p,&fine,&coarse));
    PetscCheck(rows==357 && cols==rows && fine==rows && coarse==24,comm,
               PETSC_ERR_ARG_SIZ,"Expected frozen 357-row operator and 24 coarse vectors");
    Mat ac;
    PetscCall(MatPtAP(w.a,w.p,MAT_INITIAL_MATRIX,PETSC_DEFAULT,&ac));
    PetscCall(KSPCreate(comm,&w.coarse));
    PetscCall(KSPSetOperators(w.coarse,ac,ac));
    PetscCall(KSPSetType(w.coarse,KSPPREONLY));
    PC factor;
    PetscCall(KSPGetPC(w.coarse,&factor));
    PetscCall(PCSetType(factor,PCLU));
    PetscCall(PCFactorSetMatSolverType(factor,MATSOLVERMUMPS));
    PetscCall(KSPSetUp(w.coarse));
    Vec b,x;
    PetscCall(MatCreateVecs(w.a,&x,&b));
    PetscCall(VecDuplicate(b,&w.residual));

    PetscCall(MatCreateVecs(ac,&w.coarse_sol,&w.coarse_rhs));
    PetscCall(PCCreate(comm,&w.smoother));
    PetscCall(PCSetType(w.smoother,PCASM));
    PetscCall(PCSetOperators(w.smoother,w.a,w.a));
    PetscMPIInt size;
    PetscCallMPI(MPI_Comm_size(comm,&size));
    PetscCheck(8%size==0,comm,PETSC_ERR_SUP,"Expected 1,2,4 or 8 ranks");
    PetscCall(PCASMSetLocalSubdomains(w.smoother,8/size,nullptr,nullptr));
    PetscCall(PCASMSetOverlap(w.smoother,2));
    PetscCall(PCASMSetType(w.smoother,PC_ASM_RESTRICT));
    PetscCall(PCSetUp(w.smoother));
    KSP *local;
    PetscInt count;
    PetscCall(PCASMGetSubKSP(w.smoother,&count,nullptr,&local));
    for(PetscInt i=0;i<count;++i) {
        PC sub;
        Mat mat;
        PetscInt rows,total;
        PetscCall(KSPGetOperators(local[i],&mat,nullptr));
        PetscCall(MatGetSize(mat,&rows,nullptr));
        PetscCall(MatGetSize(w.a,&total,nullptr));
        PetscCall(PetscSynchronizedPrintf(comm,"subdomain %d of %d\n",int(rows),int(total)));
        PetscCheck(rows<total,comm,PETSC_ERR_SUP,"Whole-block factor forbidden");
        PetscCall(KSPSetType(local[i],KSPPREONLY));
        PetscCall(KSPGetPC(local[i],&sub));
        PetscCall(PCSetType(sub,PCLU));
        PetscCall(KSPSetUp(local[i]));
    }

    PetscCall(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    PC pc;
    PetscCall(PCCreate(comm,&pc));
    PetscCall(PCSetType(pc,PCSHELL));
    PetscCall(PCShellSetContext(pc,&w));
    PetscCall(PCShellSetApply(pc,apply));
    PetscCall(PCSetOperators(pc,w.a,w.a));
    PetscCall(PCSetUp(pc));
    KSP solver;
    PetscCall(KSPCreate(comm,&solver));
    PetscCall(KSPSetType(solver,KSPFGMRES));
    PetscCall(KSPGMRESSetRestart(solver,30));
    PetscCall(KSPGMRESSetCGSRefinementType(solver,KSP_GMRES_CGS_REFINE_ALWAYS));
    PetscCall(KSPSetPCSide(solver,PC_RIGHT));
    PetscCall(KSPSetNormType(solver,KSP_NORM_UNPRECONDITIONED));
    PetscCall(KSPSetInitialGuessNonzero(solver,PETSC_FALSE));
    PetscCall(KSPSetTolerances(solver,5e-11,5e-24,PETSC_DEFAULT,100));
    PetscCall(KSPSetOperators(solver,w.a,w.a));
    PetscCall(KSPSetPC(solver,pc));
    // The capture contains three trajectories on the same frozen operator.
    // Never carry a previous column's initial guess or remaining budget.
    PetscInt failed=0;

    PetscCall(PetscViewerBinaryOpen(comm,"output.bin",FILE_MODE_WRITE,&out));
    for(int col=0;col<300;++col) {
        PetscCall(VecLoad(b,in));
        PetscCall(KSPSolve(solver,b,x));
        KSPConvergedReason reason;
        PetscInt its;
        PetscReal bnorm,rnorm;
        PetscCall(KSPGetConvergedReason(solver,&reason));
        PetscCall(KSPGetIterationNumber(solver,&its));
        PetscCall(MatMult(w.a,x,w.residual));
        PetscCall(VecAXPY(w.residual,-1.,b));
        PetscCall(VecNorm(b,NORM_2,&bnorm));
        PetscCall(VecNorm(w.residual,NORM_2,&rnorm));
        const PetscReal limit=PetscMax(1.e-23,1.e-10*bnorm);
        if(reason>0 && !PetscIsInfOrNanReal(rnorm) && rnorm>limit && its<100) {
            PetscCall(PetscPrintf(comm,"gap %d %d %.17g\n",col+1,int(its),double(rnorm/limit)));
            PetscCall(KSPSetInitialGuessNonzero(solver,PETSC_TRUE));
            PetscCall(KSPSetTolerances(solver,5e-11,5e-24,PETSC_DEFAULT,100-its));
            PetscCall(KSPSolve(solver,b,x));
            PetscInt extra;
            PetscCall(KSPGetIterationNumber(solver,&extra));
            its+=extra;
            PetscCheck(its<=100,comm,PETSC_ERR_PLIB,"Combined iteration cap exceeded");
            PetscCall(KSPGetConvergedReason(solver,&reason));
            PetscCall(MatMult(w.a,x,w.residual));
            PetscCall(VecAXPY(w.residual,-1.,b));
            PetscCall(VecNorm(w.residual,NORM_2,&rnorm));
            PetscCall(KSPSetInitialGuessNonzero(solver,PETSC_FALSE));
            PetscCall(KSPSetTolerances(solver,5e-11,5e-24,PETSC_DEFAULT,100));
        }

        if(reason<=0||PetscIsInfOrNanReal(limit)||!(rnorm<=limit)) ++failed;
        PetscCall(PetscPrintf(comm,"column %d %d %d %.17g %.17g\n",col+1,int(reason),int(its),double(rnorm),double(limit)));

        PetscCall(VecView(x,out));
    }
    PetscCall(PetscViewerDestroy(&in));
    PetscCall(PetscViewerDestroy(&out));
    PetscCall(PetscPrintf(comm,"failed %d\n",int(failed)));
    PetscCall(KSPDestroy(&solver));
    PetscCall(PCDestroy(&pc));
    PetscCall(PCDestroy(&w.smoother));
    PetscCall(KSPDestroy(&w.coarse));
    for(auto slot:{&w.residual,&w.coarse_rhs,&w.coarse_sol,&b,&x}) PetscCall(VecDestroy(slot));
    for(auto slot:{&ac,&w.p,&w.a}) PetscCall(MatDestroy(slot));
    PetscCheck(!failed,comm,PETSC_ERR_NOT_CONVERGED,"Frozen structure residual gate failed");
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace frozen_spectral

#include "eonsim/pc_plan.hpp"
#include "eonsim/coupled_velocity_pc.hpp"
#include "eonsim/schur_solver.hpp"
#include <array>
#include <algorithm>
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/reduced_layout.hpp"
#include <cmath>
#include <cstdio>
#include <iostream>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
using namespace eonsim;
namespace {
void check(MPI_Comm comm,bool ok,const char* msg) {
    int bad=!ok,any=0; MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
    if(any) throw std::runtime_error(msg);
}
double entry(PetscInt i,PetscInt j) {return (i==j?100.:0.)+.01*(i+1)+.02*(j+1);}
using Oracle=std::map<std::string,std::vector<PetscInt>>;
struct ScopedOptions {
    std::vector<std::string> names;
    void set(const std::string& name,const std::string& value) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,name.c_str(),value.c_str()));
        names.push_back(name);
    }
    ~ScopedOptions() { for(const auto& name:names) (void)PetscOptionsClearValue(nullptr,name.c_str()); }
};
KSP child_solver(MPI_Comm comm,KSP parent,PetscInt index,bool schur=false) {
    PC pc; EONSIM_PETSC(KSPGetPC(parent,&pc));
    PetscInt count=0; KSP* children=nullptr;
    if(schur) EONSIM_PETSC(PCFieldSplitSchurGetSubKSP(pc,&count,&children));
    else EONSIM_PETSC(PCFieldSplitGetSubKSP(pc,&count,&children));
    check(comm,index>=0&&index<count,"Missing expected block solver");
    KSP result=children[index]; EONSIM_PETSC(PetscFree(children));
    return result;
}
void solve_exact(MPI_Comm comm,KSP solver,Mat matrix,const char* label) {
    PetscOwner<Vec,VecDestroy> exact,rhs,solution,defect;
    EONSIM_PETSC(MatCreateVecs(matrix,exact.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(exact.get(),solution.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),defect.put()));
    PetscInt begin,end; EONSIM_PETSC(VecGetOwnershipRange(exact.get(),&begin,&end));
    for(PetscInt i=begin;i<end;++i) EONSIM_PETSC(VecSetValue(exact.get(),i,.25*(i+1),INSERT_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(exact.get())); EONSIM_PETSC(VecAssemblyEnd(exact.get()));
    EONSIM_PETSC(MatMult(matrix,exact.get(),rhs.get()));
    EONSIM_PETSC(VecSet(solution.get(),0.));
    EONSIM_PETSC(KSPSolve(solver,rhs.get(),solution.get()));
    KSPConvergedReason reason; EONSIM_PETSC(KSPGetConvergedReason(solver,&reason));
    EONSIM_PETSC(MatMult(matrix,solution.get(),defect.get()));
    EONSIM_PETSC(VecAXPY(defect.get(),-1.,rhs.get()));
    PetscReal residual,rhs_norm,error;
    EONSIM_PETSC(VecNorm(defect.get(),NORM_2,&residual));
    EONSIM_PETSC(VecNorm(rhs.get(),NORM_2,&rhs_norm));
    EONSIM_PETSC(VecAXPY(solution.get(),-1.,exact.get()));
    EONSIM_PETSC(VecNorm(solution.get(),NORM_INFINITY,&error));
    const bool good=reason>0&&residual<=1e-10*(1+rhs_norm)&&error<1e-9;
    if(!good) EONSIM_PETSC(PetscPrintf(comm,
        "pc_test_solve_failed case=%s reason=%d residual=%.17g rhs_norm=%.17g solution_error=%.17g\n",
        label,static_cast<int>(reason),static_cast<double>(residual),static_cast<double>(rhs_norm),
        static_cast<double>(error)));
    check(comm,good,
          "Block solve changed the exact solution or failed the true residual check");
}
void verify_profile_switch(MPI_Comm comm,int rank,int size,const std::string& mode) {
    const bool mixed=mode=="last-on"||mode=="last-off";
    check(comm,size>=2&&(mixed||mode=="on"||mode=="off"),"Invalid profile switch fixture");
    const bool enabled=mode=="on"||(mode=="last-on"&&rank==size-1)||(mode=="last-off"&&rank!=size-1);
    ScopedOptions options;
    options.set("-pc_plan_coarse_cost_profile",enabled?"true":"false");
    PetscOwner<Mat,MatDestroy> a;
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(MatCreateAIJ(comm,1,1,size,size,1,nullptr,0,nullptr,a.put()));
    EONSIM_PETSC(MatSetValue(a.get(),rank,rank,2.,INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"profile_switch_"));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
    EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
    std::fprintf(stderr,"profile_switch_enter rank=%d enabled=%d\n",rank,int(enabled));
    auto status=configure_measured_coarse(ksp.get());
    EONSIM_PETSC(PetscPopErrorHandler());
    std::fprintf(stderr,"profile_switch_return rank=%d status=%d\n",rank,int(status));
    check(comm,mixed?status==PETSC_ERR_ARG_INCOMP:status==PETSC_SUCCESS,"Unexpected profile switch result");
    if(!mixed) {
        EONSIM_PETSC(configure_measured_coarse(ksp.get()));
        EONSIM_PETSC(MatScale(a.get(),2.));
        EONSIM_PETSC(configure_measured_coarse(ksp.get()));
    }
    EONSIM_PETSC(KSPDestroy(ksp.put()));
    const auto target="coarse-cost-rank"+std::to_string(rank)+".tsv";
    check(comm,std::filesystem::exists(target)==(mode=="on"),"Unexpected profile output");
}
void verify_profile_write_failure(MPI_Comm comm,int rank,int size,bool final_write) {
    check(comm,size>=2,"Profile I/O test requires multiple ranks");
    ScopedOptions options;
    options.set("-pc_plan_coarse_cost_profile","true");
    const std::filesystem::path target="coarse-cost-rank"+std::to_string(rank)+".tsv";
    check(comm,!std::filesystem::exists(target),"Run the profile I/O fixture in a new directory");
    std::error_code ec;
    if(rank==size-1) std::filesystem::create_directory(target,ec);
    check(comm,!ec,"Cannot prepare the single failing profile target");
    PetscOwner<Mat,MatDestroy> a;
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(MatCreateAIJ(comm,1,1,size,size,1,nullptr,0,nullptr,a.put()));
    EONSIM_PETSC(MatSetValue(a.get(),rank,rank,2.,INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"profile_io_"));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
    EONSIM_PETSC(configure_measured_coarse(ksp.get()));
    if(!final_write) {
        EONSIM_PETSC(MatScale(a.get(),2.));
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        const auto status=configure_measured_coarse(ksp.get());
        EONSIM_PETSC(PetscPopErrorHandler());
        check(comm,status==PETSC_ERR_FILE_WRITE,"Profile generation write failure did not reach all parent ranks");
    }
    EONSIM_PETSC(KSPDestroy(ksp.put()));
    check(comm,rank==size-1 ? std::filesystem::is_directory(target) : std::filesystem::is_regular_file(target),
          "Expected exactly the last rank's write to fail");
    EONSIM_PETSC(PetscPrintf(comm,"profile_io_test phase=%s ranks=%d joined=1\n",final_write?"destruction":"generation",size));
}

void verify_measured_coarse(MPI_Comm comm,int rank,int size) {
    PetscOwner<KSP,KSPDestroy> solver;
    EONSIM_PETSC(KSPCreate(comm,solver.put()));
    // Repeat with the same KSP and different ownership, dimension and budget.
    // Case 0 has all rows on the last rank, including when rank zero is empty.
    for(int fixture=0;fixture<4;++fixture) {
        const PetscInt rows=fixture==1?8:4;
        const PetscInt local=fixture==2?rows/size:(rank==size-1?rows:0);
        PetscOwner<Mat,MatDestroy> matrix;
        EONSIM_PETSC(MatCreateAIJ(comm,local,local,rows,rows,1,nullptr,0,nullptr,matrix.put()));
        PetscInt begin,end;
        EONSIM_PETSC(MatGetOwnershipRange(matrix.get(),&begin,&end));
        for(PetscInt row=begin;row<end;++row)
            EONSIM_PETSC(MatSetValue(matrix.get(),row,row,row+1.,INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        ScopedOptions budget;
        if(fixture==1) budget.set("-pc_plan_coarse_child_lu","true");
        if(fixture==3) budget.set("-pc_plan_coarse_budget_bytes","0");
        // PETSc requires a reset when the dimensions of an existing KSP change.
        EONSIM_PETSC(KSPReset(solver.get()));
        EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),matrix.get()));
        EONSIM_PETSC(configure_measured_coarse(solver.get()));
        PC pc;
        PCType type;
        EONSIM_PETSC(KSPGetPC(solver.get(),&pc));
        EONSIM_PETSC(PCGetType(pc,&type));
        const bool wrapped=size>1&&fixture<2;
        check(comm,std::string(type)==(wrapped?PCTELESCOPE:PCJACOBI),"Incorrect measured coarse communicator decision");
        solve_exact(comm,solver.get(),matrix.get(),"measured_coarse");
        PetscInt calls=0,pairs=0,retained=0;
        EONSIM_PETSC(measured_coarse_calls(solver.get(),&calls,&pairs,&retained));
        check(comm,calls==pairs+retained&&pairs==(size>1?std::min(fixture+1,2):0),"Parent/child lifetime accounting changed");
        check(comm,calls==fixture+1,"Missing measured parent coarse call");
        if(wrapped) {
            KSP child=nullptr;
            EONSIM_PETSC(PCTelescopeGetKSP(pc,&child));
            int count=child!=nullptr,total=0;
            MPI_Allreduce(&count,&total,1,MPI_INT,MPI_SUM,comm);
            check(comm,total==1,"Measured coarse child must use one rank");
            PetscInt completed=0;
            PCType child_type=nullptr;
            if(child) {
                PC inner=nullptr;
                EONSIM_PETSC(KSPGetPC(child,&inner));
                EONSIM_PETSC(PCGetType(inner,&child_type));
                EONSIM_PETSC(measured_coarse_calls(child,&completed));
            }
            check(comm,!child || std::string(child_type)==(fixture==1?PCLU:PCJACOBI),
                  "Measured child preconditioner differed from the requested policy");
            check(comm,!child||completed>=1,"Measured coarse child did not solve");
            PetscOwner<Mat,MatDestroy> replacement;
            EONSIM_PETSC(MatDuplicate(matrix.get(),MAT_COPY_VALUES,replacement.put()));
            EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),replacement.get()));
            EONSIM_PETSC(configure_measured_coarse(solver.get()));
            EONSIM_PETSC(PCGetType(pc,&type));
            check(comm,std::string(type)==PCJACOBI,"Distinct replacement P reused the previous coarse policy");

        }
    }
}
void verify_measured_options(MPI_Comm comm,int size) {
    const PetscInt rows=128,local=rows/size;
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,local,local,rows,rows,3,nullptr,2,nullptr,matrix.put()));
    PetscInt begin,end;
    EONSIM_PETSC(MatGetOwnershipRange(matrix.get(),&begin,&end));
    for(PetscInt row=begin;row<end;++row) {
        EONSIM_PETSC(MatSetValue(matrix.get(),row,row,4.,INSERT_VALUES));
        if(row>0) EONSIM_PETSC(MatSetValue(matrix.get(),row,row-1,-1.,INSERT_VALUES));
        if(row+1<rows) EONSIM_PETSC(MatSetValue(matrix.get(),row,row+1,-1.,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
    PcBlock leaf;
    leaf.name="mesh";leaf.global=rows;leaf.begin=begin;
    leaf.root_rows.resize(local);
    std::iota(leaf.root_rows.begin(),leaf.root_rows.end(),begin);
    ScopedOptions options;
    for(const char* method:{PCLU,PCASM,PCBJACOBI,PCJACOBI,PCNONE}) {
        ScopedOptions direct;
        direct.set("-direct_leaf_pc_type",method);
        PetscOwner<KSP,KSPDestroy> k;
        EONSIM_PETSC(KSPCreate(comm,k.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(k.get(),"direct_leaf_"));
        configure_pc_plan(comm,k.get(),matrix.get(),leaf);
        PC pc;
        PCType type=nullptr;
        EONSIM_PETSC(KSPGetPC(k.get(),&pc));
        EONSIM_PETSC(PCGetType(pc,&type));
        check(comm,type&&std::string(type)==method,"Explicit leaf PC was replaced");
        for(const char* suffix:{"ksp_type","pc_type","ksp_rtol","ksp_max_it","ksp_norm_type"}) {
            PetscBool present=PETSC_FALSE;
            const std::string key=std::string("-direct_leaf_mg_coarse_")+suffix;
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,key.c_str(),&present));
            check(comm,!present,"Injected an unused MG default on a non-GAMG leaf");
        }
    }
    if(size>1) {
        ScopedOptions inconsistent;
        inconsistent.set("-mixed_leaf_pc_type",begin==0?"lu":"asm");
        PetscOwner<KSP,KSPDestroy> k;
        EONSIM_PETSC(KSPCreate(comm,k.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(k.get(),"mixed_leaf_"));
        bool rejected=false;
        try { configure_pc_plan(comm,k.get(),matrix.get(),leaf); }
        catch(const std::runtime_error& e) {
            rejected=std::string(e.what()).find("inconsistent LU/ASM")!=std::string::npos;
        }
        check(comm,rejected,"Rank-local ASM disagreement not rejected");
    }
    options.set("-measure_test_ksp_type","fgmres");
    options.set("-measure_test_ksp_rtol","1e-13");
    PetscOwner<KSP,KSPDestroy> solver;
    EONSIM_PETSC(KSPCreate(comm,solver.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),"measure_test_"));
    for(int pass=0;pass<3;++pass) {
        if(pass==1) options.set("-pc_plan_measured_coarse","true");
        // The final explicit value equals the first program default. Retain
        // the user's parent Jacobi solve even on the same prefix and mesh.
        if(pass==2) {
            const auto before=pc_plan_coarse_options_generation();
            options.set("-measure_test_mg_coarse_pc_type","jacobi");
            check(comm,pc_plan_coarse_options_generation()!=before,"Same-value coarse override did not invalidate workspace reuse");
        }
        configure_pc_plan(comm,solver.get(),matrix.get(),leaf);
        solve_exact(comm,solver.get(),matrix.get(),"measured_options");
        PC gamg;KSP coarse;
        EONSIM_PETSC(KSPGetPC(solver.get(),&gamg));
        EONSIM_PETSC(PCMGGetCoarseSolve(gamg,&coarse));
        if(pass==0) {
            KSPType method=nullptr;PC coarse_pc;PCType type=nullptr;
            PetscReal rtol=0;PetscInt limit=0;KSPNormType norm;
            EONSIM_PETSC(KSPGetType(coarse,&method));
            EONSIM_PETSC(KSPGetPC(coarse,&coarse_pc));
            EONSIM_PETSC(PCGetType(coarse_pc,&type));
            EONSIM_PETSC(KSPGetTolerances(coarse,&rtol,nullptr,nullptr,&limit));
            EONSIM_PETSC(KSPGetNormType(coarse,&norm));
            check(comm,method&&std::string(method)==KSPGMRES&&type&&std::string(type)==PCJACOBI&&
                  rtol==1e-10&&limit==200&&norm==KSP_NORM_UNPRECONDITIONED,
                  "GAMG did not consume the five coarse defaults");
        }
        PetscInt calls;
        EONSIM_PETSC(measured_coarse_calls(coarse,&calls));
        check(comm,pass==1?calls>0:calls==-1,"Explicit PETSc coarse option priority changed");
    }
}
void verify_preonly_action(MPI_Comm comm,KSP solver) {
    KSPType type=nullptr; PC pc; Mat matrix=nullptr;
    EONSIM_PETSC(KSPGetType(solver,&type)); EONSIM_PETSC(KSPGetPC(solver,&pc));
    EONSIM_PETSC(KSPGetOperators(solver,&matrix,nullptr));
    check(comm,type&&std::string(type)==KSPPREONLY,"Default response did not retain PREONLY");
    PetscOwner<Vec,VecDestroy> rhs,solution,applied;
    EONSIM_PETSC(MatCreateVecs(matrix,solution.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(solution.get(),applied.put()));
    PetscInt begin,end; EONSIM_PETSC(VecGetOwnershipRange(rhs.get(),&begin,&end));
    for(PetscInt i=begin;i<end;++i) EONSIM_PETSC(VecSetValue(rhs.get(),i,.5+.25*i,INSERT_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(rhs.get())); EONSIM_PETSC(VecAssemblyEnd(rhs.get()));
    EONSIM_PETSC(VecSet(solution.get(),0.)); EONSIM_PETSC(VecSet(applied.get(),0.));
    EONSIM_PETSC(KSPSolve(solver,rhs.get(),solution.get()));
    KSPConvergedReason reason; PetscInt iterations=0;
    EONSIM_PETSC(KSPGetConvergedReason(solver,&reason));
    EONSIM_PETSC(KSPGetIterationNumber(solver,&iterations));
    EONSIM_PETSC(PCApply(pc,rhs.get(),applied.get()));
    PetscReal magnitude=0,difference=0;
    EONSIM_PETSC(VecNorm(solution.get(),NORM_INFINITY,&magnitude));
    EONSIM_PETSC(VecAXPY(applied.get(),-1.,solution.get()));
    EONSIM_PETSC(VecNorm(applied.get(),NORM_INFINITY,&difference));
    PCFailedReason failure; EONSIM_PETSC(PCGetFailedReason(pc,&failure));
    // This is one PC application on this call, not accumulated inner work or
    // an assertion that the coarse iterative response is a fixed linear map.
    check(comm,reason>0&&iterations==1&&failure==PC_NOERROR&&std::isfinite(magnitude)&&
               magnitude>0&&std::isfinite(difference)&&difference<1e-11*(1+magnitude),
          "Default PREONLY response differed from one successful PC application");
}
void verify_tree(MPI_Comm comm,Mat parent,const PcBlock& node,const std::string& path,const Oracle& oracle) {
    for(const auto& child:node.children) {
        const auto name=path+"/"+child.name;
        const auto& expected=oracle.at(name);
        PetscOwner<IS,ISDestroy> is; PetscOwner<Mat,MatDestroy> sub;
        EONSIM_PETSC(ISCreateGeneral(comm,child.parent_rows.size(),child.parent_rows.data(),PETSC_COPY_VALUES,is.put()));
        EONSIM_PETSC(MatCreateSubMatrix(parent,is.get(),is.get(),MAT_INITIAL_MATRIX,sub.put()));
        PetscInt begin,end,n,m; EONSIM_PETSC(MatGetSize(sub.get(),&m,&n));
        EONSIM_PETSC(MatGetOwnershipRange(sub.get(),&begin,&end));
        bool good=m==static_cast<PetscInt>(expected.size())&&m==n&&begin==child.begin;
        for(PetscInt row=begin;row<end;++row) {
            PetscInt count; const PetscInt* cols; const PetscScalar* values;
            EONSIM_PETSC(MatGetRow(sub.get(),row,&count,&cols,&values));
            good=good&&count==m;
            for(PetscInt i=0;i<count;++i) good=good&&values[i]==entry(expected.at(row),expected.at(cols[i]));
            EONSIM_PETSC(MatRestoreRow(sub.get(),row,&count,&cols,&values));
        }
        check(comm,good,"Nested matrix value/ownership oracle failed");
        verify_tree(comm,sub.get(),child,name,oracle);
    }
}
// Independent 1--3 component cofactor oracle. It intentionally uses the
// original root numbering and does not consult the production velocity groups.
double inverse_entry(const std::vector<PetscInt>& g,int i,int j) {
    const int n=static_cast<int>(g.size());
    const auto a=[&](int r,int c){return entry(g[r],g[c]);};
    if(n==1) return 1/a(0,0);
    if(n==2) return (i==j?a(1-i,1-j):-a(i,j))/(a(0,0)*a(1,1)-a(0,1)*a(1,0));
    const auto cofactor=[&](int r,int c) {
        std::array<int,2> rows{},cols{}; int nr=0,nc=0;
        for(int k=0;k<3;++k) {if(k!=r) rows[nr++]=k;if(k!=c) cols[nc++]=k;}
        return ((r+c)%2?-1.:1.)*(a(rows[0],cols[0])*a(rows[1],cols[1])-a(rows[0],cols[1])*a(rows[1],cols[0]));
    };
    const double det=a(0,0)*cofactor(0,0)+a(0,1)*cofactor(0,1)+a(0,2)*cofactor(0,2);
    return cofactor(j,i)/det;
}
double schur_entry(PetscInt i,PetscInt j,const std::vector<std::vector<PetscInt>>& groups,
                   bool diagonal=false) {
    double v=entry(i,j);
    for(const auto& g:groups) for(int k=0;k<static_cast<int>(g.size());++k)
        for(int l=0;l<static_cast<int>(g.size());++l) {
            const double inverse=diagonal?(k==l?1./entry(g[k],g[k]):0.):inverse_entry(g,k,l);
            v-=entry(i,g[k])*inverse*entry(g[l],j);
        }
    return v;
}
struct VelocityOracle {
    // Both maps are indexed by compact velocity row. Groups use only root rows.
    const std::vector<PetscInt> roots{2,4,6,8,10},fluid_rows{1,2,3,5,6};
    const std::vector<std::vector<PetscInt>> groups{{2,6},{4},{8,10}};
    PetscInt begin,end;
    explicit VelocityOracle(const AlgebraLayout& layout) {
        const auto first=std::lower_bound(roots.begin(),roots.end(),layout.begin);
        const auto last=std::lower_bound(first,roots.end(),layout.begin+layout.owned);
        begin=static_cast<PetscInt>(first-roots.begin());
        end=static_cast<PetscInt>(last-roots.begin());
    }
    double inverse(PetscInt row,PetscInt col,bool diagonal) const {
        if(diagonal) return row==col?1./entry(roots[row],roots[col]):0.;
        for(const auto& group:groups) {
            const auto i=std::find(group.begin(),group.end(),roots[row]);
            const auto j=std::find(group.begin(),group.end(),roots[col]);
            if(i!=group.end()&&j!=group.end())
                return inverse_entry(group,static_cast<int>(i-group.begin()),static_cast<int>(j-group.begin()));
        }
        return 0.;
    }
};
void verify_nodal_a00(MPI_Comm comm,KSP velocity_ksp,const VelocityOracle& oracle,double factor,bool diagonal) {
    Mat a00=nullptr;
    EONSIM_PETSC(KSPGetOperators(velocity_ksp,&a00,nullptr));
    PetscOwner<Vec,VecDestroy> load,response;
    PetscInt first,last,response_first,response_last,n;
    EONSIM_PETSC(MatCreateVecs(a00,response.put(),load.put()));
    EONSIM_PETSC(VecGetSize(load.get(),&n));
    EONSIM_PETSC(VecGetOwnershipRange(load.get(),&first,&last));
    EONSIM_PETSC(VecGetOwnershipRange(response.get(),&response_first,&response_last));
    check(comm,n==static_cast<PetscInt>(oracle.roots.size())&&first==oracle.begin&&last==oracle.end&&
               response_first==first&&response_last==last,"Unexpected A00 compact ownership");
    bool correct=true;
    for(PetscInt col=0;col<n;++col) {
        EONSIM_PETSC(VecSet(load.get(),0.));
        if(first<=col&&col<last) EONSIM_PETSC(VecSetValue(load.get(),col,1.,INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(load.get())); EONSIM_PETSC(VecAssemblyEnd(load.get()));
        EONSIM_PETSC(KSPSolve(velocity_ksp,load.get(),response.get()));
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetConvergedReason(velocity_ksp,&reason));
        correct=correct&&reason>0;
        const PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArrayRead(response.get(),&values));
        for(PetscInt row=first;row<last;++row) {
            const auto expected=oracle.inverse(row,col,diagonal);
            correct=correct&&std::abs(values[row-first]-expected/factor)<1e-12;
        }
        EONSIM_PETSC(VecRestoreArrayRead(response.get(),&values));
    }
    check(comm,correct,"Velocity PC disagrees with the refreshed semantic block inverse");
}

// All three KSPs are distinct in this fixture. Reacquire them after setup,
// and compare both columns of the implicit Schur matrix with the root-row oracle.
void verify_nodal_schur_hooks(MPI_Comm comm,PC fluid,const std::vector<PetscInt>& pressure,
                             const VelocityOracle& oracle,double factor,bool diagonal) {
    PetscInt count=0;
    KSP *sub=nullptr,inner=nullptr;
    EONSIM_PETSC(PCFieldSplitSchurGetSubKSP(fluid,&count,&sub));
    check(comm,count==3,"Expected separate main and upper Schur solvers");
    const KSP main=sub[0],upper=sub[2];
    EONSIM_PETSC(PetscFree(sub));
    Mat schur=nullptr;
    EONSIM_PETSC(PCFieldSplitSchurGetS(fluid,&schur));
    EONSIM_PETSC(MatSchurComplementGetKSP(schur,&inner));
    check(comm,inner!=main&&inner!=upper&&main!=upper,"Expected three distinct A00 handles");
    for(KSP solver:{main,inner,upper}) verify_nodal_a00(comm,solver,oracle,factor,diagonal);

    PetscOwner<Vec,VecDestroy> q,response;
    EONSIM_PETSC(MatCreateVecs(schur,q.put(),response.put()));
    PetscInt begin,end;
    EONSIM_PETSC(VecGetOwnershipRange(q.get(),&begin,&end));
    bool correct=true;
    for(PetscInt j=0;j<static_cast<PetscInt>(pressure.size());++j) {
        EONSIM_PETSC(VecSet(q.get(),0.));
        if(begin<=j&&j<end) EONSIM_PETSC(VecSetValue(q.get(),j,1.,INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(q.get())); EONSIM_PETSC(VecAssemblyEnd(q.get()));
        EONSIM_PETSC(MatMult(schur,q.get(),response.get()));
        const PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArrayRead(response.get(),&values));
        for(PetscInt i=begin;i<end;++i) {
            const double expected=factor*schur_entry(pressure.at(i),pressure.at(j),oracle.groups,diagonal);
            correct=correct&&std::abs(values[i-begin]-expected)<1e-11*(1+std::abs(expected));
        }
        EONSIM_PETSC(VecRestoreArrayRead(response.get(),&values));
    }
    EONSIM_PETSC(PCFieldSplitSchurRestoreS(fluid,&schur));
    check(comm,correct,"Implicit Schur action differs from D-C*H*B");
}

void verify_nodal_parent_scaling(MPI_Comm comm,const PcBlock& plan,Mat matrix,bool candidate) {
    int rank,size; MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    for(const std::string mode:{"root","fluid","api"}) {
        ScopedOptions options;
        PetscOwner<KSP,KSPDestroy> ksp;
        EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"parent_test_"));
        const std::string key=mode=="fluid"?"-parent_test_fieldsplit_fluid_ksp_diagonal_scale":
                                            "-parent_test_ksp_diagonal_scale";
        if(mode=="api") EONSIM_PETSC(KSPSetDiagonalScale(ksp.get(),PETSC_TRUE));
        else if(mode=="root"||rank==size-1) options.set(key,"true");
        // Only the last rank requests fluid scaling, including the empty owner.
        // Candidate rejection must reach every rank before configuring the PC.
        PcSchurUpdates updates;
        bool rejected=false;
        try {
            if(candidate) configure_pc_plan(comm,ksp.get(),matrix,plan,&updates);
            else validate_pc_plan_options(comm,ksp.get(),plan);
        } catch(const std::runtime_error& e) {
            if(std::string(e.what()).find("nodal_local_velocity requires an unscaled parent: "+key)==std::string::npos) throw;
            rejected=true;
        }
        PetscBool amat=PETSC_FALSE,pmat=PETSC_FALSE;
        EONSIM_PETSC(KSPGetOperatorsSet(ksp.get(),&amat,&pmat));
        check(comm,rejected==candidate&&!amat&&!pmat&&updates.refreshers.empty(),
              "Parent scaling selection changed legacy validation or configured a rejected candidate");
    }
}
void set_test_fields(AlgebraLayout& layout) {
    for(const char* name:{"velocity","pressure","mesh","structure"}) layout.fields[name].clear();
    for(PetscInt k=0;k<layout.owned;++k) {
        const auto& key=layout.owned_semantics[k];
        const char* field=key.domain==DofDomain::solid?"structure":key.domain==DofDomain::mesh?"mesh":
                          key.quantity==DofQuantity::pressure?"pressure":"velocity";
        layout.fields[field].push_back(layout.begin+k);
    }
}
// Hand-ordered two-owner velocity block, independent of the pressure PC graph.
// The test matrix is dense, so the restricted defect keeps every column.
double corrected_pressure_entry(PetscInt i,PetscInt j,const VelocityOracle& oracle,
                                bool diagonal,const std::string& mode) {
    const auto& rows=oracle.roots;
    const auto& groups=oracle.groups;
    std::array<double,5> hb{},result{};
    for(int k=0;k<5;++k) for(int l=0;l<5;++l)
        hb[k]+=oracle.inverse(k,l,diagonal)*entry(rows[l],j);
    const bool lump=mode!="-eon_schur_velocity_defect";
    const int steps=mode=="joint2"?2:mode=="joint1"||!lump?1:0;
    std::array<double,5> scale{{1,1,1,1,1}};
    if(lump) for(const auto& group:groups) {
        double mass=0.,diag=0.;
        for(auto row:group) {
            diag+=entry(row,row);
            for(auto col:rows) if(std::find(group.begin(),group.end(),col)==group.end())
                mass+=entry(row,col);
        }
        for(int k=0;k<5;++k) if(std::find(group.begin(),group.end(),rows[k])!=group.end())
            scale[k]=1./(1.+.5*std::clamp(mass/diag,0.,1.5));
    }
    for(int k=0;k<5;++k) result[k]=scale[k]*hb[k];
    for(int sweep=0;sweep<steps;++sweep) {
        const auto prev=result;
        for(int k=0;k<5;++k) {
            result[k]+=.5*scale[k]*hb[k];
            for(int l=0;l<5;++l) for(int m=0;m<5;++m) {
                double value=entry(rows[l],rows[m]);
                if(diagonal&&l!=m) for(const auto& group:groups)
                    if(std::find(group.begin(),group.end(),rows[l])!=group.end()&&
                       std::find(group.begin(),group.end(),rows[m])!=group.end()) value=0.;
                result[k]-=.5*scale[k]*oracle.inverse(k,l,diagonal)*value*prev[m];
            }
        }
    }
    double schur=entry(i,j);
    for(int k=0;k<5;++k) schur-=entry(i,rows[k])*result[k];
    return schur;
}
void verify_nodal_schur(MPI_Comm comm,AlgebraLayout layout,Mat matrix) {
    using D=DofDomain; using Q=DofQuantity; using E=DofEntity;
    // Each row is a root equation. Node 10 has two nonconsecutive velocity
    // components and a separate mode. Node 20 belongs to the second owner.
    const std::array<DofKey,14> keys{{
        {10,D::mesh,Q::displacement}, {10,D::fluid,Q::pressure},
        {10,D::fluid,Q::velocity,E::vertex,2}, {11,D::solid,Q::velocity},
        {10,D::fluid,Q::velocity,E::vertex,1,1}, {11,D::solid,Q::velocity,E::vertex,2},
        {10,D::fluid,Q::velocity}, {20,D::fluid,Q::pressure,E::boundary},
        {20,D::fluid,Q::velocity,E::vertex,1}, {20,D::mesh,Q::displacement},
        {20,D::fluid,Q::velocity}, {30,D::solid,Q::velocity},
        {30,D::solid,Q::velocity,E::vertex,1}, {30,D::solid,Q::velocity,E::vertex,2}
    }};
    layout.owned_semantics.assign(keys.begin()+layout.begin,keys.begin()+layout.begin+layout.owned);
    set_test_fields(layout);
    const VelocityOracle oracle(layout);
    const std::vector<PetscInt> pressure{1,7};
    int size=0;
    MPI_Comm_size(comm,&size);
    struct Case { std::string recipe,approximation; bool separate; const char* correction=nullptr; };
    for(const auto& [recipe,approximation,separate,correction]:std::array<Case,10>{{
            {"physics","nodal_correction",false},{"physics","nodal_upper",true},{"physics","nodal",false},{"physics","nodal_local_velocity",false},
            {"physics","nodal",false,"-eon_schur_velocity_lump"},
            {"physics","nodal",false,"-eon_schur_velocity_defect"},
            {"physics","nodal",false,"joint1"},{"physics","nodal",false,"joint2"},
            {"physics","nodal_local_velocity",true},{"hybrid","nodal",false}}}) {
        const bool upper_only=approximation=="nodal_upper";
        const bool local_velocity=approximation=="nodal_local_velocity";
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_plan_schur_approx",approximation.c_str()));
        if(recipe=="hybrid")
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_plan_velocity_solver","coupled"));
        auto plan=make_pc_plan(comm,layout,recipe);
        const auto& dynamics=plan.children.front();
        const auto& velocity=dynamics.children.front();
        if(local_velocity) {
            check(comm,velocity.begin==oracle.begin&&velocity.global==static_cast<PetscInt>(oracle.roots.size())&&
                      std::equal(oracle.roots.begin()+oracle.begin,oracle.roots.begin()+oracle.end,
                                 velocity.root_rows.begin(),velocity.root_rows.end())&&
                      std::equal(oracle.fluid_rows.begin()+oracle.begin,oracle.fluid_rows.begin()+oracle.end,
                                 velocity.parent_rows.begin(),velocity.parent_rows.end()),
                  "Velocity root, fluid-parent or compact ownership map differs");
            const int local[]={!velocity.root_rows.empty(),layout.owned==0};
            int counts[2]{};
            MPI_Allreduce(local,counts,2,MPI_INT,MPI_SUM,comm);
            check(comm,counts[0]==std::min(size,2)&&counts[1]==(size==4?1:0),
                  "Expected two velocity owners in parallel and one empty root owner on four ranks");
        }
        check(comm,dynamics.nodal_schur&&(recipe!="hybrid"||
              (velocity.coupled_velocity&&velocity.children.empty())),"New PC topology was not selected");
        PcSchurUpdates updates;
        PetscOwner<KSP,KSPDestroy> outer;
        EONSIM_PETSC(KSPCreate(comm,outer.put()));
        EONSIM_PETSC(KSPSetType(outer.get(),KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(outer.get(),1e-12,1e-13,PETSC_DEFAULT,200));
        ScopedOptions options;
        if(correction&&correction[0]=='j') {
            options.set("-eon_schur_velocity_lump","0.5");
            options.set("-eon_schur_velocity_defect","0.5");
            options.set("-eon_schur_velocity_order",correction[5]=='2'?"2":"1");
        } else if(correction) options.set(correction,"0.5");
        if(upper_only) {
            verify_nodal_parent_scaling(comm,plan,matrix,true);
            EONSIM_PETSC(KSPSetOptionsPrefix(outer.get(),"three_h_"));
            for(int bad=0;bad<3;++bad) {
                ScopedOptions invalid;
                if(bad) invalid.set("-three_h_fieldsplit_fluid_fieldsplit_pressure_upper_ksp_type","preonly");
                if(bad==1) invalid.set("-three_h_fieldsplit_fluid_pc_fieldsplit_schur_fact_type","lower");
                if(bad==2) invalid.set("-three_h_fieldsplit_fluid_fieldsplit_pressure_upper_ksp_diagonal_scale","true");
                bool rejected=false;
                try { validate_pc_plan_options(comm,outer.get(),plan); }
                catch(const std::runtime_error&) { rejected=true; }
                check(comm,rejected,"nodal_upper accepted absent, non-FULL or scaled upper KSP");
            }
        }
        if(approximation=="nodal_correction") {
            check(comm,dynamics.nodal_correction&&plan.requires_unscaled_parent,"Missing lower correction");
            ScopedOptions invalid;
            invalid.set("-fieldsplit_fluid_pc_fieldsplit_schur_fact_type","full");
            bool rejected=false;
            try { validate_pc_plan_options(comm,outer.get(),plan); }
            catch(const std::runtime_error&) { rejected=true; }
            check(comm,rejected,"Nodal correction allowed a second velocity backsolve");
        } else if(recipe=="physics"&&!separate) verify_nodal_parent_scaling(comm,plan,matrix,local_velocity);
        if(separate) {
            EONSIM_PETSC(KSPSetOptionsPrefix(outer.get(),"three_h_"));
            options.set("-three_h_ksp_diagonal_scale_fix","true");
            options.set("-three_h_fieldsplit_fluid_ksp_diagonal_scale_fix","true");
            options.set("-three_h_fieldsplit_fluid_fieldsplit_pressure_inner_ksp_type","preonly");
            options.set("-three_h_fieldsplit_fluid_fieldsplit_pressure_upper_ksp_type","preonly");
        }
        configure_pc_plan(comm,outer.get(),matrix,plan,&updates);
        PC root_pc,dynamics_pc;
        KSP *sub=nullptr;
        PetscInt count=0;
        EONSIM_PETSC(KSPGetPC(outer.get(),&root_pc));
        EONSIM_PETSC(PCFieldSplitGetSubKSP(root_pc,&count,&sub));
        check(comm,count==static_cast<PetscInt>(plan.children.size()),"Wrong root block count");
        KSP fluid=sub[0];
        EONSIM_PETSC(PetscFree(sub));
        EONSIM_PETSC(KSPGetPC(fluid,&dynamics_pc));
        if(separate) for(KSP parent:{outer.get(),fluid}) {
            PetscBool scaled=PETSC_FALSE,fix=PETSC_FALSE;
            EONSIM_PETSC(KSPGetDiagonalScale(parent,&scaled));
            EONSIM_PETSC(KSPGetDiagonalScaleFix(parent,&fix));
            check(comm,!scaled&&fix,"Restore-only option unexpectedly enabled parent scaling");
        }
        auto groups=oracle.groups;
        if(recipe=="hybrid") groups.insert(groups.end(),{{3,5},{11,12,13}});
        PetscOwner<Vec,VecDestroy> rhs,sol,exact,defect;
        EONSIM_PETSC(MatCreateVecs(matrix,sol.put(),rhs.put()));
        EONSIM_PETSC(VecDuplicate(sol.get(),exact.put()));
        EONSIM_PETSC(VecDuplicate(rhs.get(),defect.put()));
        EONSIM_PETSC(VecSet(exact.get(),1.));
        PetscInt accumulated=0;
        for(int phase=0;phase<4;++phase) {
            const double factor=phase==1?2.:1.;
            const bool diagonal=phase==2;
            if(phase) {
                // The fixed graph must retain slots when an inverse block's
                // off-diagonals become zero, then populate them again on the
                // next refresh. The hand-written groups are independent of
                // the production extraction/COO ordering.
                for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) for(PetscInt j=0;j<14;++j) {
                    double value=factor*entry(i,j);
                    if(diagonal&&i!=j) for(const auto& group:groups)
                        if(std::find(group.begin(),group.end(),i)!=group.end()&&
                           std::find(group.begin(),group.end(),j)!=group.end()) value=0.;
                    EONSIM_PETSC(MatSetValue(matrix,i,j,value,INSERT_VALUES));
                }
                EONSIM_PETSC(MatAssemblyBegin(matrix,MAT_FINAL_ASSEMBLY));
                EONSIM_PETSC(MatAssemblyEnd(matrix,MAT_FINAL_ASSEMBLY));
                // With -log_view, each numerical refresh must reach exactly
                // one shared pressure workspace, even with separate upper KSP.
                PetscBool events=PETSC_FALSE;
                EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_nodal_events",&events,nullptr));
                auto calls=[](const char* name) {
                    PetscLogEvent event=-1;
                    EONSIM_PETSC(PetscLogEventGetId(name,&event));
                    PetscEventPerfInfo info{};
                    EONSIM_PETSC(PetscLogEventGetPerfInfo(0,event,&info));
                    return info.count;
                };
                const std::array<const char*,8> names{"EonPressBuild","EonPressPattern",
                    "EonPressRefresh","EonPressExtract","EonPressInverse","EonPressHB",
                    "EonPressCHB","EonPressCompose"};
                std::array<int,8> before{};
                if(events) for(std::size_t i=0;i<names.size();++i) before[i]=calls(names[i]);
                updates.refresh(matrix);
                if(events) for(std::size_t i=0;i<names.size();++i)
                    check(comm,calls(names[i])-before[i]==(i<2?0:1),"Unexpected nodal event count");
            }
            // A direct child action precedes KSPSolve(outer), so update B
            // from the same matrix generation as the refreshed nodal inverse.
            if(separate||approximation=="nodal_correction") {
                EONSIM_PETSC(KSPSetOperators(outer.get(),matrix,matrix));
                EONSIM_PETSC(KSPSetUp(outer.get()));
                fluid=child_solver(comm,outer.get(),0);
                EONSIM_PETSC(KSPSetUp(fluid));
                EONSIM_PETSC(KSPSetUpOnBlocks(fluid));
                EONSIM_PETSC(KSPGetPC(fluid,&dynamics_pc));
            }
            PetscInt inner_count=0;
            KSP *inner=nullptr;
            EONSIM_PETSC(PCFieldSplitGetSubKSP(dynamics_pc,&inner_count,&inner));
            check(comm,inner_count==2,"Missing pressure Schur block");
            KSP velocity_ksp=inner[0];
            Mat approx=nullptr;
            EONSIM_PETSC(KSPGetOperators(inner[1],nullptr,&approx));
            EONSIM_PETSC(PetscFree(inner));
            PetscInt first,last; EONSIM_PETSC(MatGetOwnershipRange(approx,&first,&last));
            bool correct=true;
            for(PetscInt i=first;i<last;++i) for(PetscInt j=0;j<2;++j) {
                double v=0;
                EONSIM_PETSC(MatGetValues(approx,1,&i,1,&j,&v));
                const double expected=factor*(correction?corrected_pressure_entry(pressure.at(i),pressure.at(j),
                    oracle,diagonal,correction):
                    schur_entry(pressure.at(i),pressure.at(j),groups,diagonal));
                correct=correct&&std::abs(v-expected)<1e-11*(1+std::abs(expected));
            }
            check(comm,correct,"Nodal Schur cofactor oracle or numeric refresh failed");
            if(upper_only) {
                KSP main=child_solver(comm,fluid,0,true),upper=child_solver(comm,fluid,2,true);
                check(comm,main!=upper&&velocity_ksp!=upper,"Upper KSP alias");
                for(KSP untouched:{main,velocity_ksp}) {
                    PC child;
                    PetscBool shell=PETSC_FALSE;
                    EONSIM_PETSC(KSPGetPC(untouched,&child));
                    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(child),PCSHELL,&shell));
                    check(comm,!shell,"nodal_upper replaced main or inner response");
                }
                verify_nodal_a00(comm,upper,oracle,factor,diagonal);
            } else if(separate) verify_nodal_schur_hooks(comm,dynamics_pc,pressure,oracle,factor,diagonal);
            else if(local_velocity) verify_nodal_a00(comm,velocity_ksp,oracle,factor,diagonal);
            if(approximation=="nodal_correction") {
                // Independent one-action oracle. The seven fluid rows are
                // [p1,u2,u4,u6,p7,u8,u10]. H scales as 1/factor and B as factor.
                Mat fmat=nullptr;
                EONSIM_PETSC(KSPGetOperators(fluid,&fmat,nullptr));
                PetscOwner<Vec,VecDestroy> load,lower,corrected;
                EONSIM_PETSC(MatCreateVecs(fmat,lower.put(),load.put()));
                EONSIM_PETSC(VecDuplicate(lower.get(),corrected.put()));
                EONSIM_PETSC(VecSet(load.get(),1.));
                EONSIM_PETSC(PCApply(dynamics_pc,load.get(),lower.get()));
                EONSIM_PETSC(KSPSolve(fluid,load.get(),corrected.get()));
                PetscInt lo,hi;
                EONSIM_PETSC(VecGetOwnershipRange(lower.get(),&lo,&hi));
                const PetscScalar *baseline=nullptr,*observed=nullptr;
                EONSIM_PETSC(VecGetArrayRead(lower.get(),&baseline));
                EONSIM_PETSC(VecGetArrayRead(corrected.get(),&observed));
                double local_p[2]{},p[2]{};
                for(int j=0;j<2;++j)
                    if(lo<=4*j&&4*j<hi) local_p[j]=PetscRealPart(baseline[4*j-lo]);
                MPI_Allreduce(local_p,p,2,MPI_DOUBLE,MPI_SUM,comm);
                bool valid=true;
                for(PetscInt row=lo;row<hi;++row) {
                    double expected=PetscRealPart(baseline[row-lo]);
                    for(PetscInt i=0;i<5;++i) if(row==oracle.fluid_rows[i])
                        for(PetscInt k=0;k<5;++k)
                            for(int j=0;j<2;++j)
                                expected-=oracle.inverse(i,k,diagonal)*entry(oracle.roots[k],pressure[j])*p[j];
                    if(!(std::abs(observed[row-lo]-expected)<1e-11)) {
                        std::cerr<<"nodal correction phase="<<phase<<" row="<<row
                                 <<" expected="<<expected<<" actual="<<observed[row-lo]<<std::endl;
                        valid=false;
                    }
                }
                EONSIM_PETSC(VecRestoreArrayRead(corrected.get(),&observed));
                EONSIM_PETSC(VecRestoreArrayRead(lower.get(),&baseline));
                check(comm,valid,"LOWER nodal velocity correction differs from the dense block action");
            }
            EONSIM_PETSC(MatMult(matrix,exact.get(),rhs.get()));
            EONSIM_PETSC(VecSet(sol.get(),0.));
            EONSIM_PETSC(KSPSolve(outer.get(),rhs.get(),sol.get()));
            PetscInt latest;
            EONSIM_PETSC(KSPGetIterationNumber(outer.get(),&latest));
            accumulated+=latest;
            PetscObjectId id;
            EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(outer.get()),&id));
            int local_rank=0;
            MPI_Comm_rank(comm,&local_rank);
            const auto report=eonsim::solver_diagnostics::local_solver_report(outer.get(),local_rank);
            const auto root_line=report.substr(0,report.find('\n'));
            check(comm,root_line.find(" ksp_object_id="+std::to_string(id)+" total_iterations="+
                  std::to_string(accumulated)+" last_iterations="+std::to_string(latest)+" ")!=std::string::npos,
                  "Solver diagnostics lost the per-object iteration history");
            KSPConvergedReason reason; EONSIM_PETSC(KSPGetConvergedReason(outer.get(),&reason));
            EONSIM_PETSC(MatMult(matrix,sol.get(),defect.get()));
            EONSIM_PETSC(VecAXPY(defect.get(),-1,rhs.get()));
            PetscReal norm,bnorm;
            EONSIM_PETSC(VecNorm(defect.get(),NORM_2,&norm)); EONSIM_PETSC(VecNorm(rhs.get(),NORM_2,&bnorm));
            check(comm,reason>0&&norm<=1e-11*bnorm,"Nodal/coupled solve failed independent residual check");
        }
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_plan_velocity_solver"));
    }
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_plan_schur_approx"));
}
// This small dense reference eliminates the complete fluid saddle-point block.
// It is deliberately independent of PETSc's Schur objects and PC-tree indices.
std::vector<double> dense_solve(std::vector<std::vector<double>> a,std::vector<double> b) {
    const auto n=b.size();
    for(std::size_t k=0;k<n;++k) {
        std::size_t pivot=k;
        for(std::size_t i=k+1;i<n;++i) if(std::abs(a[i][k])>std::abs(a[pivot][k])) pivot=i;
        if(std::abs(a[pivot][k])<1e-14) throw std::runtime_error("Singular independent dense oracle");
        std::swap(a[k],a[pivot]); std::swap(b[k],b[pivot]);
        for(std::size_t i=k+1;i<n;++i) {
            const double factor=a[i][k]/a[k][k];
            for(std::size_t j=k+1;j<n;++j) a[i][j]-=factor*a[k][j];
            b[i]-=factor*b[k];
        }
    }
    for(std::size_t k=n;k-->0;) {
        for(std::size_t j=k+1;j<n;++j) b[k]-=a[k][j]*b[j];
        b[k]/=a[k][k];
    }
    return b;
}
double added_mass_entry(PetscInt i,PetscInt j,int phase) {
    const auto pressure=[](PetscInt row){return row==3?0:row==7?1:-1;};
    const auto pi=pressure(i),pj=pressure(j);
    if(i<3&&j<3) return i==j?4.+i+.4*phase:.12+.03*(i+j);
    if(i<3&&pj>=0) return .3+.11*i+.13*pj+.04*phase;
    if(pi>=0&&j<3) return .3+.11*j+.13*pi+.04*phase;
    if(pi>=0&&pj>=0) return pi==pj?-.2-.1*pi-.03*phase:-.02;
    if(i>=8&&j>=8) return (i==j?7.+.2*phase:0.)+.03*(i+j-14);
    if(i>=8&&pj>=0) return .15*(i-7)*(pj+1)+.02*phase;
    if(pi>=0&&j>=8) return .15*(j-7)*(pi+1)+.02*phase;
    if(i>=8&&j<3) return .025*(i-7)*(j+1);
    if(i<3&&j>=8) return .025*(j-7)*(i+1);
    const bool mi=i>=4&&i<=6,mj=j>=4&&j<=6;
    if(mi&&mj) return i==j?2.+.1*phase:.01;
    return .002*(1+(i+2*j)%5);
}
void verify_added_mass(MPI_Comm comm,const AlgebraLayout& original) {
    auto layout=original;
    for(PetscInt i=0;i<layout.owned;++i)
        if(layout.begin+i==7) layout.owned_semantics[i].kind=DofEntity::boundary;
    ScopedOptions options;
    options.set("-pc_plan_schur_approx","nodal");
    options.set("-added_oracle_fieldsplit_dynamics_fieldsplit_fluid_ksp_type","fgmres");
    options.set("-added_oracle_fieldsplit_dynamics_fieldsplit_fluid_ksp_rtol","1e-13");
    options.set("-added_oracle_fieldsplit_dynamics_fieldsplit_fluid_ksp_max_it","100");
    options.set("-added_oracle_fieldsplit_dynamics_fieldsplit_structure_ksp_rtol","1e-12");
    options.set("-added_oracle_fieldsplit_dynamics_fieldsplit_structure_ksp_max_it","100");
    for(const std::string role:{"inner","upper"}) {
        const auto base="-added_oracle_fieldsplit_dynamics_fieldsplit_structure_"+role+"_";
        options.set(base+"ksp_type","fgmres");
        options.set(base+"ksp_rtol",role=="inner"?"2e-13":"3e-13");
        options.set(base+"ksp_max_it",role=="inner"?"101":"102");
    }
    auto plan=make_pc_plan(comm,layout,"added_mass");
    PcSchurUpdates updates;
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,14,14,layout.owned,nullptr,
                             14-layout.owned,nullptr,matrix.put()));
    PetscOwner<KSP,KSPDestroy> solver;
    EONSIM_PETSC(KSPCreate(comm,solver.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),"added_oracle_"));
    EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
    EONSIM_PETSC(KSPSetTolerances(solver.get(),1e-12,1e-13,PETSC_DEFAULT,200));
    const std::vector<PetscInt> fluid{0,1,2,3,7},velocity{0,1,2};
    for(int phase=0;phase<2;++phase) {
        for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) for(PetscInt j=0;j<14;++j)
            EONSIM_PETSC(MatSetValue(matrix.get(),i,j,added_mass_entry(i,j,phase),INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        if(!phase) configure_pc_plan(comm,solver.get(),matrix.get(),plan,&updates);
        else updates.refresh(matrix.get());
        solve_exact(comm,solver.get(),matrix.get(),phase?"added_mass_refreshed":"added_mass_initial");
        const auto dynamics=child_solver(comm,solver.get(),0);
        PC dynamics_pc; EONSIM_PETSC(KSPGetPC(dynamics,&dynamics_pc));
        Mat structural_schur=nullptr; KSP fluid_inner=nullptr;
        EONSIM_PETSC(PCFieldSplitSchurGetS(dynamics_pc,&structural_schur));
        EONSIM_PETSC(MatSchurComplementGetKSP(structural_schur,&fluid_inner));
        EONSIM_PETSC(PCFieldSplitSchurRestoreS(dynamics_pc,&structural_schur));
        const std::array<KSP,3> fluid_solvers{{child_solver(comm,dynamics,0,true),fluid_inner,
                                             child_solver(comm,dynamics,2,true)}};
        Mat shared_pressure=nullptr;
        bool shared=updates.refreshers.size()==1&&fluid_solvers[0]!=fluid_solvers[1]&&
                    fluid_solvers[0]!=fluid_solvers[2]&&fluid_solvers[1]!=fluid_solvers[2];
        for(int role=0;role<3;++role) {
            const auto fluid_solver=fluid_solvers[role];
            const char* prefix=nullptr; KSPType type=nullptr; PC pc; PCType pc_type=nullptr;
            PetscReal rtol=0; PetscInt max_it=0;
            EONSIM_PETSC(KSPGetOptionsPrefix(fluid_solver,&prefix));
            EONSIM_PETSC(KSPGetType(fluid_solver,&type));
            EONSIM_PETSC(KSPGetPC(fluid_solver,&pc)); EONSIM_PETSC(PCGetType(pc,&pc_type));
            EONSIM_PETSC(KSPGetTolerances(fluid_solver,&rtol,nullptr,nullptr,&max_it));
            const std::string expected="added_oracle_fieldsplit_dynamics_fieldsplit_"+
                std::string(role==0?"fluid_":role==1?"structure_inner_":"structure_upper_");
            shared=shared&&std::string(prefix?prefix:"")==expected&&std::string(type)==KSPFGMRES&&
                   std::string(pc_type)==PCFIELDSPLIT&&std::abs(rtol-(role+1)*1e-13)<1e-25&&max_it==100+role;
            const auto pressure_solver=child_solver(comm,fluid_solver,1,true);
            Mat p=nullptr; EONSIM_PETSC(KSPGetOperators(pressure_solver,nullptr,&p));
            if(!shared_pressure) shared_pressure=p;
            else shared=shared&&p==shared_pressure;
        }
        check(comm,shared,"Independent full-fluid solver overrides or shared nodal Schur refresh were lost");
        const auto structure=child_solver(comm,dynamics,1,true);
        Mat schur=nullptr,preconditioner=nullptr;
        EONSIM_PETSC(KSPGetOperators(structure,&schur,&preconditioner));
        PetscOwner<Vec,VecDestroy> basis,column;
        EONSIM_PETSC(MatCreateVecs(schur,basis.put(),column.put()));
        PetscInt begin,end; EONSIM_PETSC(VecGetOwnershipRange(column.get(),&begin,&end));
        bool correct=true,pressure_matters=false;
        for(PetscInt j=0;j<6;++j) {
            std::vector<std::vector<double>> f(5,std::vector<double>(5));
            std::vector<double> rhs(5);
            for(int k=0;k<5;++k) {
                rhs[k]=added_mass_entry(fluid[k],j+8,phase);
                for(int l=0;l<5;++l) f[k][l]=added_mass_entry(fluid[k],fluid[l],phase);
            }
            const auto response=dense_solve(f,rhs);
            f.resize(3); rhs.resize(3); for(auto& row:f) row.resize(3);
            const auto velocity_only=dense_solve(f,rhs);
            EONSIM_PETSC(VecSet(basis.get(),0.));
            if(j>=begin&&j<end) EONSIM_PETSC(VecSetValue(basis.get(),j,1.,INSERT_VALUES));
            EONSIM_PETSC(VecAssemblyBegin(basis.get())); EONSIM_PETSC(VecAssemblyEnd(basis.get()));
            EONSIM_PETSC(MatMult(schur,basis.get(),column.get()));
            const PetscScalar* values=nullptr; EONSIM_PETSC(VecGetArrayRead(column.get(),&values));
            for(PetscInt i=begin;i<end;++i) {
                double expected=added_mass_entry(i+8,j+8,phase),incomplete=expected;
                for(int k=0;k<5;++k) expected-=added_mass_entry(i+8,fluid[k],phase)*response[k];
                for(int k=0;k<3;++k) incomplete-=added_mass_entry(i+8,velocity[k],phase)*velocity_only[k];
                correct=correct&&std::abs(values[i-begin]-expected)<1e-9;
                pressure_matters=pressure_matters||std::abs(expected-incomplete)>1e-3;
                double p=0; EONSIM_PETSC(MatGetValues(preconditioner,1,&i,1,&j,&p));
                correct=correct&&std::abs(p-added_mass_entry(i+8,j+8,phase))<1e-12;
            }
            EONSIM_PETSC(VecRestoreArrayRead(column.get(),&values));
        }
        int local=pressure_matters,any=0; MPI_Allreduce(&local,&any,1,MPI_INT,MPI_MAX,comm);
        check(comm,correct&&any,"Added-mass Schur omitted full-fluid pressure response or reused stale values");
    }
}
// A separate nonsymmetric fixture: neither B/C nor E/G are transposes.
// The optional constraints replace rows only, matching the physical assembly.
double structural_nodal_entry(PetscInt i,PetscInt j,int phase,bool partial) {
    if(partial&&(i==0||i==13)) return i==j?1.:0.;
    const bool fi=i<4||i==7,fj=j<4||j==7;
    double value=added_mass_entry(i,j,phase);
    if(fi&&fj&&i!=j) value+=.017*(i+1)-.011*(j+1);
    if(fi&&j>=8) value+=.009*(i+1)+.004*(j-7)*(j-7)+.003*phase*(i+j);
    if(i>=8&&fj) value+=-.006*(j+1)+.013*(i-7)+.002*phase*(2*i+j);
    if(i>=8&&j>=8&&i!=j) value+=.002*(i-8)-.003*(j-8);
    return value;
}
// Root indices below are hand-written, not taken from PcBlock.fluid_groups.
std::vector<double> structural_column(const std::vector<std::vector<PetscInt>>& groups,
                                      PetscInt column,int phase,bool partial) {
    std::vector<double> result(6);
    for(int i=0;i<6;++i) result[i]=structural_nodal_entry(i+8,column+8,phase,partial);
    for(const auto& group:groups) {
        std::vector<std::vector<double>> block(group.size(),std::vector<double>(group.size()));
        std::vector<double> rhs(group.size());
        for(std::size_t i=0;i<group.size();++i) {
            rhs[i]=structural_nodal_entry(group[i],column+8,phase,partial);
            for(std::size_t j=0;j<group.size();++j)
                block[i][j]=structural_nodal_entry(group[i],group[j],phase,partial);
        }
        const auto response=dense_solve(block,rhs);
        for(int i=0;i<6;++i) for(std::size_t k=0;k<group.size();++k)
            result[i]-=structural_nodal_entry(i+8,group[k],phase,partial)*response[k];
    }
    return result;
}
void verify_structural_nodal(MPI_Comm comm,const AlgebraLayout& original) {
    const std::vector<PetscInt> fluid{0,1,2,3,7};
    for(int profile=0;profile<3;++profile) {
        const bool partial=profile==1,scaled=profile==2;
        auto layout=original;
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto row=layout.begin+i;
            if(partial&&row==1) layout.owned_semantics[i].mode=1;
            if(row==7) {
                // An RCR-like scalar may share the vertex's numeric entity ID.
                auto& key=layout.owned_semantics[i];
                key.entity=10; key.kind=DofEntity::boundary; key.space=0;
            }
        }
        const std::vector<std::vector<PetscInt>> groups=partial?
            std::vector<std::vector<PetscInt>>{{0,2,3},{1},{7}}:
            std::vector<std::vector<PetscInt>>{{0,1,2,3},{7}};
        auto no_boundary=groups; no_boundary.pop_back();
        const std::vector<std::vector<PetscInt>> velocity=partial?
            std::vector<std::vector<PetscInt>>{{0,2},{1}}:
            std::vector<std::vector<PetscInt>>{{0,1,2}};
        const std::string prefix=profile==0?"struct_full_":partial?"struct_partial_":"struct_scaled_";
        const std::string structural="-"+prefix+"fieldsplit_dynamics_fieldsplit_structure_";
        ScopedOptions options;
        options.set("-pc_plan_structure_approx","nodal");
        options.set("-pc_plan_schur_approx",scaled?"diagonal":"nodal");
        if(!scaled) {
            // Tighten only F^{-1} for an independent implicit-A oracle. The
            // full profile deliberately keeps the new structural default.
            for(const auto& base:std::vector<std::string>{
                "-"+prefix+"fieldsplit_dynamics_fieldsplit_fluid_",
                structural+"inner_",structural+"upper_"}) {
                options.set(base+"ksp_type","fgmres");
                options.set(base+"ksp_rtol","1e-13");
                options.set(base+"ksp_max_it","100");
            }
        }
        if(partial) {
            options.set(structural+"ksp_type","fgmres");
            options.set(structural+"ksp_rtol","1e-12");
            options.set(structural+"ksp_max_it","100");
        }
        if(partial||scaled) options.set(structural+"pc_type","jacobi");
        if(scaled) {
            const std::string base="-"+prefix+"fieldsplit_dynamics_fieldsplit_fluid_";
            options.set(base+"ksp_type","preonly");
            options.set(base+"fieldsplit_velocity_pc_type","jacobi");
            options.set(base+"fieldsplit_pressure_pc_type","jacobi");
        }
        // F'=R F C, E'=R E and G'=G C leave both structural complements
        // invariant. Evaluate the reference in original units, independently
        // of the production equilibration/inversion algorithm.
        const auto coefficient=[&](PetscInt i,PetscInt j,int phase) {
            const std::array<double,5> rows{{1e-8,1e4,1e-2,1e8,1e-4}};
            const std::array<double,5> columns{{1e6,1e-6,1e2,1e-4,1e4}};
            double value=structural_nodal_entry(i,j,phase,partial);
            if(scaled) {
                const auto row=std::find(fluid.begin(),fluid.end(),i),column=std::find(fluid.begin(),fluid.end(),j);
                if(row!=fluid.end()) value*=rows[row-fluid.begin()];
                if(column!=fluid.end()) value*=columns[column-fluid.begin()];
            }
            return value;
        };
        PetscOwner<Mat,MatDestroy> matrix;
        EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,14,14,layout.owned,nullptr,
                                 14-layout.owned,nullptr,matrix.put()));
        const auto fill=[&](int phase) {
            for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) for(PetscInt j=0;j<14;++j)
                EONSIM_PETSC(MatSetValue(matrix.get(),i,j,coefficient(i,j,phase),INSERT_VALUES));
            EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        };
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),prefix.c_str()));
        EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(solver.get(),1e-12,1e-13,PETSC_DEFAULT,200));
        const auto plan=make_pc_plan(comm,layout,"added_mass");
        PcSchurUpdates updates;
        Mat first_p=nullptr;
        for(int phase=0;phase<2;++phase) {
            fill(phase);
            if(!phase) configure_pc_plan(comm,solver.get(),matrix.get(),plan,&updates);
            else updates.refresh(matrix.get());
            if(!scaled) solve_exact(comm,solver.get(),matrix.get(),partial?"structural_nodal_partial":"structural_nodal_default");
            // Extreme mixed units test only the invariant preconditioner, not
            // whether unscaled Krylov can solve an arbitrarily conditioned J.
            const auto dynamics=child_solver(comm,solver.get(),0);
            const auto structure=child_solver(comm,dynamics,1,true);
            Mat a=nullptr,p=nullptr,root_a=nullptr;
            EONSIM_PETSC(KSPGetOperators(structure,&a,&p));
            EONSIM_PETSC(KSPGetOperators(solver.get(),&root_a,nullptr));
            if(!first_p) first_p=p;
            MatType type=nullptr; KSPType ksp_type=nullptr; PCType pc_type=nullptr;
            PC pc; PetscBool use_a=PETSC_TRUE;
            EONSIM_PETSC(MatGetType(a,&type)); EONSIM_PETSC(KSPGetType(structure,&ksp_type));
            EONSIM_PETSC(KSPGetPC(structure,&pc)); EONSIM_PETSC(PCGetType(pc,&pc_type));
            EONSIM_PETSC(PCGetUseAmat(pc,&use_a));
            check(comm,a!=p&&p==first_p&&root_a==matrix.get()&&std::string(type)==MATSCHURCOMPLEMENT&&
                       std::string(ksp_type)==(partial?KSPFGMRES:KSPPREONLY)&&!use_a&&
                       std::string(pc_type)==(profile==0?PCGAMG:PCJACOBI)&&
                       updates.refreshers.size()==static_cast<std::size_t>(scaled?1:2),
                  "Nodal structure replaced A, lost USER P reuse, or changed default/override solver semantics");
            PetscInt begin,end;
            EONSIM_PETSC(MatGetOwnershipRange(p,&begin,&end));
            std::vector<std::vector<double>> expected_p(6,std::vector<double>(6)),expected_a=expected_p;
            PetscOwner<Vec,VecDestroy> basis,action;
            EONSIM_PETSC(MatCreateVecs(a,basis.put(),action.put()));
            bool correct=true; int effects[3]{};
            for(PetscInt j=0;j<6;++j) {
                const auto expected=structural_column(groups,j,phase,partial);
                const auto full=structural_column({fluid},j,phase,partial);
                const auto without_pressure=structural_column(velocity,j,phase,partial);
                const auto without_boundary=structural_column(no_boundary,j,phase,partial);
                for(int i=0;i<6;++i) { expected_p[i][j]=expected[i]; expected_a[i][j]=full[i]; }
                if(!scaled) {
                    EONSIM_PETSC(VecSet(basis.get(),0.));
                    if(j>=begin&&j<end) EONSIM_PETSC(VecSetValue(basis.get(),j,1.,INSERT_VALUES));
                    EONSIM_PETSC(VecAssemblyBegin(basis.get())); EONSIM_PETSC(VecAssemblyEnd(basis.get()));
                    EONSIM_PETSC(MatMult(a,basis.get(),action.get()));
                }
                const PetscScalar* values=nullptr;
                if(!scaled) EONSIM_PETSC(VecGetArrayRead(action.get(),&values));
                for(PetscInt i=begin;i<end;++i) {
                    double actual=0; EONSIM_PETSC(MatGetValues(p,1,&i,1,&j,&actual));
                    correct=correct&&std::abs(actual-expected[i])<3e-11*(1+std::abs(expected[i]));
                    if(!scaled) correct=correct&&std::abs(values[i-begin]-full[i])<1e-9*(1+std::abs(full[i]));
                    effects[0]=effects[0]||std::abs(expected[i]-without_pressure[i])>1e-3;
                    effects[1]=effects[1]||std::abs(expected[i]-without_boundary[i])>1e-3;
                    effects[2]=effects[2]||std::abs(expected[i]-full[i])>1e-3;
                }
                if(!scaled) EONSIM_PETSC(VecRestoreArrayRead(action.get(),&values));
            }
            int global_effects[3]{}; MPI_Allreduce(effects,global_effects,3,MPI_INT,MPI_MAX,comm);
            check(comm,correct&&global_effects[0]&&global_effects[1]&&global_effects[2],
                  "Independent structural Schur oracle, boundary pressure feedback, or mixed scaling failed");
            // Exercise the real default PREONLY/GAMG action as well as a simple
            // independent Jacobi action and the explicit iterative override.
            for(PetscInt i=begin;i<end;++i) EONSIM_PETSC(VecSetValue(basis.get(),i,.5+.25*i,INSERT_VALUES));
            EONSIM_PETSC(VecAssemblyBegin(basis.get())); EONSIM_PETSC(VecAssemblyEnd(basis.get()));
            EONSIM_PETSC(VecSet(action.get(),0.)); EONSIM_PETSC(KSPSolve(structure,basis.get(),action.get()));
            KSPConvergedReason reason; EONSIM_PETSC(KSPGetConvergedReason(structure,&reason));
            correct=reason>0;
            if(profile==0) {
                PetscOwner<Vec,VecDestroy> applied;
                EONSIM_PETSC(VecDuplicate(action.get(),applied.put())); EONSIM_PETSC(PCApply(pc,basis.get(),applied.get()));
                EONSIM_PETSC(VecAXPY(applied.get(),-1.,action.get()));
                PetscReal difference=0; EONSIM_PETSC(VecNorm(applied.get(),NORM_INFINITY,&difference));
                PetscInt iterations=0; EONSIM_PETSC(KSPGetIterationNumber(structure,&iterations));
                correct=correct&&difference<1e-11&&iterations==1;
            } else {
                std::vector<double> rhs(6); for(int i=0;i<6;++i) rhs[i]=.5+.25*i;
                const auto exact=partial?dense_solve(expected_a,rhs):rhs;
                const PetscScalar* values=nullptr; EONSIM_PETSC(VecGetArrayRead(action.get(),&values));
                for(PetscInt i=begin;i<end;++i) {
                    const auto expected=partial?exact[i]:rhs[i]/expected_p[i][i];
                    correct=correct&&std::abs(values[i-begin]-expected)<1e-9*(1+std::abs(expected));
                }
                EONSIM_PETSC(VecRestoreArrayRead(action.get(),&values));
            }
            for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) for(PetscInt j=0;j<14;++j) {
                double value=0; EONSIM_PETSC(MatGetValues(matrix.get(),1,&i,1,&j,&value));
                correct=correct&&value==coefficient(i,j,phase);
            }
            check(comm,correct,"Structural PC action ignored USER P, changed physical J, or lost explicit KSP override");
        }
        if(scaled) for(int fault=0;fault<2;++fault) {
            const double invalid=fault?std::numeric_limits<double>::quiet_NaN():0.;
            // A pressure-only local block must fail even when global F could
            // remain invertible through its off-diagonal velocity coupling.
            if(layout.begin<=7&&7<layout.begin+layout.owned)
                EONSIM_PETSC(MatSetValue(matrix.get(),7,7,invalid,INSERT_VALUES));
            EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
            bool rejected=false;
            try {updates.refresh(matrix.get());}
            catch(const std::runtime_error& error) {
                rejected=std::string(error.what()).find("nodal fluid block")!=std::string::npos;
            }
            check(comm,rejected,"Singular/nonfinite local fluid response was silently accepted");
            fill(fault+2); updates.refresh(matrix.get());
            const auto structure=child_solver(comm,child_solver(comm,solver.get(),0),1,true);
            Mat recovered=nullptr; EONSIM_PETSC(KSPGetOperators(structure,nullptr,&recovered));
            PetscInt begin,end; EONSIM_PETSC(MatGetOwnershipRange(recovered,&begin,&end));
            bool correct=recovered==first_p;
            for(PetscInt j=0;j<6;++j) {
                const auto expected=structural_column(groups,j,fault+2,partial);
                for(PetscInt i=begin;i<end;++i) {
                    double actual=0; EONSIM_PETSC(MatGetValues(recovered,1,&i,1,&j,&actual));
                    correct=correct&&std::abs(actual-expected[i])<3e-11*(1+std::abs(expected[i]));
                }
            }
            check(comm,correct,"Failed structural refresh lost recovery values or the reusable USER matrix");
        }
    }
}
void verify_auxiliary_solvers(MPI_Comm comm,const AlgebraLayout& layout,Mat matrix) {
    for(int variant=0;variant<4;++variant) {
        const bool legacy=variant==1,twolevel=variant==2,gamg=variant==3,multilevel=twolevel||gamg;
        ScopedOptions options;
        const std::string root_prefix=legacy?"aux_legacy_":twolevel?"aux_twolevel_":gamg?"aux_gamg_":"aux_semantic_";
        const std::string prefix=root_prefix+(legacy?"fieldsplit_flow_":"fieldsplit_dynamics_");
        if(!legacy) options.set("-pc_plan_velocity_solver",twolevel?"twolevel":gamg?"gamg":"coupled");
        auto geometric_layout=layout;
        if(twolevel) {
            options.set("-pc_plan_velocity_coarse_space","rigid");
            geometric_layout.owned_reference_coordinates.clear();
            for(const auto& key:geometric_layout.owned_semantics)
                geometric_layout.owned_reference_coordinates.push_back(
                    {{key.entity==20?1.:0.,key.entity==30?1.:0.,0.}});
        }
        if(multilevel) {
            const auto base="-"+prefix+"fieldsplit_velocity_";
            options.set(base+"ksp_type","fgmres");
            options.set(base+"ksp_rtol","1e-12");
            options.set(base+"ksp_max_it","43");
        }
        for(const auto& role:{std::string("inner"),std::string("upper")}) {
            const std::string base="-"+prefix+"fieldsplit_pressure_"+role+"_";
            options.set(base+"ksp_type",multilevel?"fgmres":"gmres");
            options.set(base+"pc_type",twolevel?"mg":gamg?"gamg":"jacobi");
            options.set(base+"ksp_rtol",role=="inner"?"1e-11":"1e-9");
            options.set(base+"ksp_max_it",role=="inner"?"37":"41");
        }
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),root_prefix.c_str()));
        EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(solver.get(),1e-12,1e-13,PETSC_DEFAULT,200));
        if(legacy) configure_schur_solver(comm,solver.get(),layout,matrix);
        else configure_pc_plan(comm,solver.get(),matrix,make_pc_plan(comm,geometric_layout,"hybrid"));
        const auto block=child_solver(comm,solver.get(),0);
        PC pc; EONSIM_PETSC(KSPGetPC(block,&pc));
        PetscInt count=0; KSP* sub=nullptr;
        EONSIM_PETSC(PCFieldSplitSchurGetSubKSP(pc,&count,&sub));
        check(comm,count==3,"FULL Schur did not create an independent upper solver");
        Mat schur=nullptr; KSP inner=nullptr;
        EONSIM_PETSC(PCFieldSplitSchurGetS(pc,&schur));
        EONSIM_PETSC(MatSchurComplementGetKSP(schur,&inner));
        EONSIM_PETSC(PCFieldSplitSchurRestoreS(pc,&schur));
        bool correct=inner!=sub[0]&&inner!=sub[2]&&sub[0]!=sub[2];
        if(multilevel) {
            const char* actual_prefix=nullptr; KSPType type=nullptr; PCType pc_type=nullptr;
            PC main_pc; PetscInt max_it=0,levels=0; PetscReal rtol=0;
            EONSIM_PETSC(KSPGetOptionsPrefix(sub[0],&actual_prefix)); EONSIM_PETSC(KSPGetType(sub[0],&type));
            EONSIM_PETSC(KSPGetPC(sub[0],&main_pc)); EONSIM_PETSC(PCGetType(main_pc,&pc_type));
            EONSIM_PETSC(KSPGetTolerances(sub[0],&rtol,nullptr,nullptr,&max_it));
            EONSIM_PETSC(PCMGGetLevels(main_pc,&levels));
            correct=correct&&std::string(actual_prefix?actual_prefix:"")==prefix+"fieldsplit_velocity_"&&
                    std::string(type)==KSPFGMRES&&std::string(pc_type)==(twolevel?PCMG:PCGAMG)&&
                    (twolevel?levels==2:levels>=1)&&
                    std::abs(rtol-1e-12)<1e-15&&max_it==43;
        }
        for(int i=0;i<2;++i) {
            const auto ksp=i?sub[2]:inner;
            const char* actual_prefix=nullptr; KSPType type=nullptr; PCType pc_type=nullptr;
            PC inverse_pc; PetscInt max_it=0; PetscReal rtol=0;
            EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&actual_prefix)); EONSIM_PETSC(KSPGetType(ksp,&type));
            EONSIM_PETSC(KSPGetPC(ksp,&inverse_pc)); EONSIM_PETSC(PCGetType(inverse_pc,&pc_type));
            EONSIM_PETSC(KSPGetTolerances(ksp,&rtol,nullptr,nullptr,&max_it));
            correct=correct&&std::string(actual_prefix?actual_prefix:"")==prefix+"fieldsplit_pressure_"+(i?"upper_":"inner_")&&
                std::string(type)==(multilevel?KSPFGMRES:KSPGMRES)&&
                std::string(pc_type)==(twolevel?PCMG:gamg?PCGAMG:PCJACOBI)&&
                std::abs(rtol-(i?1e-9:1e-11))<1e-15&&max_it==(i?41:37);
            if(gamg) {
                Mat operator_matrix=nullptr; MatNullSpace space=nullptr;
                EONSIM_PETSC(KSPGetOperators(ksp,&operator_matrix,nullptr));
                EONSIM_PETSC(MatGetNearNullSpace(operator_matrix,&space));
                correct=correct&&space!=nullptr;
            }
            if(twolevel) {
                PetscInt levels=0; EONSIM_PETSC(PCMGGetLevels(inverse_pc,&levels));
                correct=correct&&levels==2;
            }
        }
        EONSIM_PETSC(PetscFree(sub));
        check(comm,correct,"Schur auxiliary solvers lost prefixes, independent identity, or user settings");
        solve_exact(comm,solver.get(),matrix,legacy?"legacy_auxiliary":twolevel?"twolevel_auxiliary":gamg?"gamg_auxiliary":"hybrid_auxiliary");
        // A bounded inner action is allowed to reach ITS. A genuine breakdown
        // must mark its enclosing fieldsplit, even if the iterate is finite.
        EONSIM_PETSC(PCFieldSplitSchurGetS(pc,&schur));
        PetscOwner<Vec,VecDestroy> input,action;
        EONSIM_PETSC(MatCreateVecs(schur,input.put(),action.put()));
        EONSIM_PETSC(VecSet(input.get(),1.));
        PCFailedReason failure; KSPConvergedReason reason;
        if(!multilevel) {
            // Jacobi makes this bounded action inexact. A two-level cycle may
            // solve the tiny oracle in one iteration, so retain the ITS probe
            // on these existing fixtures rather than require artificial work.
            EONSIM_PETSC(KSPSetTolerances(inner,1e-30,1e-30,PETSC_DEFAULT,1));
            EONSIM_PETSC(PCSetFailedReason(pc,PC_NOERROR));
            EONSIM_PETSC(MatMult(schur,input.get(),action.get()));
            EONSIM_PETSC(PCGetFailedReason(pc,&failure));
            EONSIM_PETSC(KSPGetConvergedReason(inner,&reason));
            check(comm,reason==KSP_DIVERGED_ITS&&failure==PC_NOERROR,
                  "Intentional bounded Schur inner solve was classified as a PC failure");
        }
        // Every solver here is explicitly iterative; PREONLY would not call
        // this convergence callback and is covered by the real PC fault test.
        EONSIM_PETSC(KSPSetConvergenceTest(inner,
            [](KSP,PetscInt,PetscReal,KSPConvergedReason* why,void*) -> PetscErrorCode {
                *why=KSP_DIVERGED_BREAKDOWN; return 0;
            },nullptr,nullptr));
        EONSIM_PETSC(PCSetFailedReason(pc,PC_NOERROR));
        EONSIM_PETSC(MatMult(schur,input.get(),action.get()));
        EONSIM_PETSC(PCGetFailedReason(pc,&failure));
        EONSIM_PETSC(PCFieldSplitSchurRestoreS(pc,&schur));
        check(comm,failure!=PC_NOERROR,"Schur MatMult hid a genuine inner solver breakdown");
    }
}
void verify_twolevel(MPI_Comm comm,const AlgebraLayout& layout) {
    int size=0; MPI_Comm_size(comm,&size);
    ScopedOptions options; options.set("-pc_plan_velocity_solver","twolevel");
    const std::vector<PetscInt> velocity{0,1,2,8,9,10,11,12,13};
    const std::vector<std::vector<PetscInt>> groups=size==4?
        std::vector<std::vector<PetscInt>>{{0},{1},{2},{8},{9},{10},{11},{12}}:
        std::vector<std::vector<PetscInt>>{{0},{1},{2},{8,11},{9,12},{10}};
    const auto coefficient=[](PetscInt i,PetscInt j,int phase) {
        if(i==13) return i==j?1.:0.; // A constrained velocity component.
        return entry(i,j)+phase*((i==j?i+1.:0.)+.003*(i+1)*(j+1));
    };
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,14,14,layout.owned,nullptr,
                             14-layout.owned,nullptr,matrix.put()));
    PetscOwner<KSP,KSPDestroy> solver;
    EONSIM_PETSC(KSPCreate(comm,solver.put()));
    EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
    EONSIM_PETSC(KSPSetTolerances(solver.get(),1e-12,1e-13,PETSC_DEFAULT,200));
    const auto plan=make_pc_plan(comm,layout,"hybrid");
    for(int phase=0;phase<2;++phase) {
        for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) for(PetscInt j=0;j<14;++j)
            EONSIM_PETSC(MatSetValue(matrix.get(),i,j,coefficient(i,j,phase),INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        if(!phase) configure_pc_plan(comm,solver.get(),matrix.get(),plan);
        solve_exact(comm,solver.get(),matrix.get(),phase?"twolevel_refreshed":"twolevel_initial");
        const auto dynamics=child_solver(comm,solver.get(),0);
        const auto momentum=child_solver(comm,dynamics,0,true);
        PC pc; EONSIM_PETSC(KSPGetPC(momentum,&pc));
        KSPType type=nullptr; PCType pc_type=nullptr; PetscReal rtol=0;
        PetscInt levels=0,max_it=0; EONSIM_PETSC(PCMGGetLevels(pc,&levels));
        EONSIM_PETSC(KSPGetType(momentum,&type)); EONSIM_PETSC(PCGetType(pc,&pc_type));
        EONSIM_PETSC(KSPGetTolerances(momentum,&rtol,nullptr,nullptr,&max_it));
        check(comm,levels==2&&std::string(type)==KSPPREONLY&&std::string(pc_type)==PCMG&&
                   std::abs(rtol-1e-4)<1e-15&&max_it==20,
              "Coupled two-level default lost PREONLY, its coarse correction, or its explicit-override budget");
        Mat interpolation=nullptr,coarse_matrix=nullptr; KSP coarse=nullptr;
        EONSIM_PETSC(PCMGGetInterpolation(pc,1,&interpolation));
        EONSIM_PETSC(PCMGGetCoarseSolve(pc,&coarse));
        EONSIM_PETSC(KSPGetOperators(coarse,&coarse_matrix,nullptr));
        PetscInt rows=0,columns=0,begin=0,end=0;
        EONSIM_PETSC(MatGetSize(interpolation,&rows,&columns));
        bool correct=rows==9&&columns==static_cast<PetscInt>(groups.size());
        EONSIM_PETSC(MatGetOwnershipRange(interpolation,&begin,&end));
        for(PetscInt i=begin;i<end;++i) for(PetscInt j=0;j<columns;++j) {
            double actual=0; EONSIM_PETSC(MatGetValues(interpolation,1,&i,1,&j,&actual));
            const auto& g=groups[j];
            const double expected=std::find(g.begin(),g.end(),velocity.at(i))==g.end()?0.:1/std::sqrt(double(g.size()));
            correct=correct&&std::abs(actual-expected)<1e-12;
        }
        EONSIM_PETSC(MatGetOwnershipRange(coarse_matrix,&begin,&end));
        for(PetscInt i=begin;i<end;++i) for(PetscInt j=0;j<columns;++j) {
            double actual=0,expected=0;
            EONSIM_PETSC(MatGetValues(coarse_matrix,1,&i,1,&j,&actual));
            for(auto a:groups[i]) for(auto b:groups[j]) expected+=coefficient(a,b,phase);
            expected/=std::sqrt(double(groups[i].size()*groups[j].size()));
            correct=correct&&std::abs(actual-expected)<1e-10;
        }
        check(comm,correct,"Two-level interpolation, constraint handling or Galerkin numerical update failed");
        verify_preonly_action(comm,momentum);
    }
    // Recreate the solver for a completely constrained operator: no coarse
    // modes exist, but the same public option must remain well-defined.
    EONSIM_PETSC(MatZeroEntries(matrix.get()));
    for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i)
        EONSIM_PETSC(MatSetValue(matrix.get(),i,i,1.,INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<KSP,KSPDestroy> identity_solver;
    EONSIM_PETSC(KSPCreate(comm,identity_solver.put()));
    EONSIM_PETSC(KSPSetType(identity_solver.get(),KSPFGMRES));
    EONSIM_PETSC(KSPSetTolerances(identity_solver.get(),1e-12,1e-13,PETSC_DEFAULT,200));
    configure_pc_plan(comm,identity_solver.get(),matrix.get(),plan);
    solve_exact(comm,identity_solver.get(),matrix.get(),"twolevel_identity");
    const auto identity_velocity=child_solver(comm,child_solver(comm,identity_solver.get(),0),0,true);
    PC identity_pc,coarse_pc; KSP coarse=nullptr; KSPType coarse_type=nullptr;
    PCType identity_type=nullptr,coarse_pc_type=nullptr; PetscInt levels=0;
    EONSIM_PETSC(KSPGetPC(identity_velocity,&identity_pc)); EONSIM_PETSC(PCGetType(identity_pc,&identity_type));
    EONSIM_PETSC(PCMGGetLevels(identity_pc,&levels)); EONSIM_PETSC(PCMGGetCoarseSolve(identity_pc,&coarse));
    EONSIM_PETSC(KSPGetType(coarse,&coarse_type)); EONSIM_PETSC(KSPGetPC(coarse,&coarse_pc));
    EONSIM_PETSC(PCGetType(coarse_pc,&coarse_pc_type));
    check(comm,std::string(identity_type)==PCMG&&levels==1&&std::string(coarse_type)==KSPPREONLY&&
               std::string(coarse_pc_type)==PCJACOBI,
          "All-identity two-level default did not retain its one-level Jacobi action");
    verify_preonly_action(comm,identity_velocity);
}
// Test the geometric span, not an implementation-dependent QR column order.
// The last row is a body scalar: its zero coordinate is not a vertex. One
// vertex lacks its z component; one other component is prescribed. Four-rank
// execution leaves two owners empty without collecting the distributed matrix.
void verify_coordinate_coarse_spaces(MPI_Comm comm) {
    int rank=0,size=0; MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    constexpr PetscInt n=24,constrained=14;
    const PetscInt cuts2[]{0,12,n},cuts4[]{0,6,n,n,n};
    const PetscInt begin=size==1?0:size==2?cuts2[rank]:cuts4[rank];
    const PetscInt end=size==1?n:size==2?cuts2[rank+1]:cuts4[rank+1];
    const std::array<std::array<double,3>,8> points{{
        {{0,0,0}},{{1,0,0}},{{0,2,0}},{{0,0,3}},
        {{2,0,0}},{{3,0,0}},{{2,2,0}},{{2,0,3}}}};
    std::vector<DofKey> keys;
    std::vector<std::array<double,3>> coordinates;
    for(PetscInt i=begin;i<end;++i) {
        DofKey key; key.entity=i/3; key.component=i%3;
        key.domain=i<12?DofDomain::fluid:DofDomain::solid;
        if(i==n-1) {key.entity=100;key.kind=DofEntity::body;key.component=0;key.space=0;}
        keys.push_back(key);
        coordinates.push_back(i==n-1?std::array<double,3>{{0,0,0}}:points[i/3]);
    }
    const auto coefficient=[](PetscInt i,PetscInt j,int phase) {
        if(i==constrained) return i==j?1.:0.;
        return (i==j?80.+phase*(i+1):0.)+.003*(i+1)+.007*(j+1)+phase*.0001*(i+1)*(j+1);
    };
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,end-begin,end-begin,n,n,end-begin,nullptr,n-end+begin,nullptr,matrix.put()));
    const auto fill=[&](int phase,bool identity=false) {
        EONSIM_PETSC(MatZeroEntries(matrix.get()));
        for(PetscInt i=begin;i<end;++i) for(PetscInt j=0;j<n;++j)
            EONSIM_PETSC(MatSetValue(matrix.get(),i,j,identity?(i==j?1.:0.):coefficient(i,j,phase),INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
    };
    for(int variant=0;variant<3;++variant) {
        const bool gamg=variant==1,aggregate=variant==2,rigid=!gamg;
        ScopedOptions options;
        if(gamg) {
            // Force this connected 24-row oracle through actual aggregation,
            // rather than accepting GAMG's tiny-matrix single-level fallback.
            options.set("-geometry_gamg_pc_gamg_coarse_eq_limit","2");
            options.set("-geometry_gamg_pc_gamg_threshold","0");
        }
        if(aggregate) {
            options.set("-geometry_aggregate_mg_coarse_pc_gamg_coarse_eq_limit","2");
            options.set("-geometry_aggregate_mg_coarse_pc_gamg_threshold","0");
        }
        fill(0);
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),gamg?"geometry_gamg_":aggregate?"geometry_aggregate_":"geometry_twolevel_"));
        EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),matrix.get()));
        if(gamg) configure_coupled_velocity_gamg(comm,solver.get(),keys);
        else configure_coupled_velocity_twolevel(comm,solver.get(),keys,coordinates,rigid,aggregate?2:0);
        EONSIM_PETSC(KSPSetUp(solver.get()));
        PC pc; PCType type=nullptr; PetscInt blocksize=0;
        EONSIM_PETSC(KSPGetPC(solver.get(),&pc)); EONSIM_PETSC(PCGetType(pc,&type));
        EONSIM_PETSC(MatGetBlockSize(matrix.get(),&blocksize));
        check(comm,std::string(type)==(gamg?PCGAMG:PCMG)&&blocksize==1,
              "Coupled geometric PC lost its full scalar matrix or selected backend");
        if(gamg) {
            PetscInt levels=0; EONSIM_PETSC(PCMGGetLevels(pc,&levels));
            check(comm,levels>=2,"Scalar GAMG oracle did not exercise a genuine multilevel cycle");
        }
        verify_preonly_action(comm,solver.get());
        std::vector<PetscOwner<Vec,VecDestroy>> basis;
        Mat interpolation=nullptr;
        if(gamg) {
            MatNullSpace space=nullptr; PetscBool constant=PETSC_FALSE; PetscInt count=0; const Vec* vectors=nullptr;
            EONSIM_PETSC(MatGetNearNullSpace(matrix.get(),&space));
            check(comm,space!=nullptr,"GAMG omitted the semantic near-nullspace");
            EONSIM_PETSC(MatNullSpaceGetVecs(space,&constant,&count,&vectors));
            check(comm,!constant&&count==1,"Scalar GAMG did not retain its single active-row constant");
            for(PetscInt j=0;j<count;++j) {
                basis.emplace_back(); EONSIM_PETSC(VecDuplicate(vectors[j],basis.back().put()));
                EONSIM_PETSC(VecCopy(vectors[j],basis.back().get()));
            }
        } else {
            EONSIM_PETSC(PCMGGetInterpolation(pc,1,&interpolation));
            PetscInt rows=0,columns=0;
            EONSIM_PETSC(MatGetSize(interpolation,&rows,&columns));
            check(comm,rows==n&&(aggregate?columns>(size==4?13:10):columns==(size==4?13:10)),
                  "Rigid two-level/aggregate coarse-space rank is incorrect");
            if(aggregate) {
                KSP coarse=nullptr; PC coarse_pc; PCType coarse_type=nullptr; PetscInt levels=0;
                EONSIM_PETSC(PCMGGetCoarseSolve(pc,&coarse)); EONSIM_PETSC(KSPGetPC(coarse,&coarse_pc));
                EONSIM_PETSC(PCGetType(coarse_pc,&coarse_type)); EONSIM_PETSC(PCMGGetLevels(coarse_pc,&levels));
                check(comm,std::string(coarse_type)==PCGAMG&&levels>=2,
                      "Aggregate coarse operator did not use an actual GAMG hierarchy");
            }
            PetscOwner<Vec,VecDestroy> coarse,fine;
            EONSIM_PETSC(MatCreateVecs(interpolation,coarse.put(),fine.put()));
            PetscInt first=0,last=0; EONSIM_PETSC(VecGetOwnershipRange(coarse.get(),&first,&last));
            for(PetscInt j=0;j<columns;++j) {
                EONSIM_PETSC(VecSet(coarse.get(),0.));
                if(j>=first&&j<last) EONSIM_PETSC(VecSetValue(coarse.get(),j,1.,INSERT_VALUES));
                EONSIM_PETSC(VecAssemblyBegin(coarse.get())); EONSIM_PETSC(VecAssemblyEnd(coarse.get()));
                EONSIM_PETSC(MatMult(interpolation,coarse.get(),fine.get()));
                basis.emplace_back(); EONSIM_PETSC(VecDuplicate(fine.get(),basis.back().put()));
                EONSIM_PETSC(VecCopy(fine.get(),basis.back().get()));
            }
        }
        for(std::size_t i=0;i<basis.size();++i) {
            const PetscScalar* values=nullptr; EONSIM_PETSC(VecGetArrayRead(basis[i].get(),&values));
            bool valid=true;
            std::set<std::tuple<DofDomain,DofEntity,std::int64_t>> support_nodes;
            for(PetscInt row=begin;row<end;++row)
                valid=valid&&std::isfinite(values[row-begin])&&(row!=constrained||values[row-begin]==0.);
            if(aggregate) for(PetscInt row=begin;row<end;++row) if(values[row-begin]!=0) {
                const auto& key=keys[row-begin]; support_nodes.insert({key.domain,key.kind,key.entity});
            }
            valid=valid&&(!aggregate||support_nodes.size()<=2);
            EONSIM_PETSC(VecRestoreArrayRead(basis[i].get(),&values));
            check(comm,valid,"Geometric coarse vector changed a constrained row or contains nonfinite data");
            for(std::size_t j=0;j<basis.size();++j) {
                PetscScalar dot=0; EONSIM_PETSC(VecDot(basis[i].get(),basis[j].get(),&dot));
                check(comm,std::abs(dot-(i==j?1.:0.))<2e-11,"Geometric coarse vectors are not orthonormal");
            }
        }
        PetscOwner<Vec,VecDestroy> target,projected;
        EONSIM_PETSC(MatCreateVecs(matrix.get(),target.put(),projected.put()));
        const auto span=[&](int owner,int domain,int mode,bool body) {
            PetscScalar* values=nullptr; EONSIM_PETSC(VecGetArray(target.get(),&values));
            for(PetscInt row=begin;row<end;++row) {
                double value=0.; const auto& key=keys[row-begin];
                if(row!=constrained&&(owner<0||owner==rank)&&
                   (domain<0||domain==static_cast<int>(key.domain))) {
                    if(gamg) value=1.;
                    else if(body) value=key.kind==DofEntity::body?1.:0.;
                    else if(key.kind==DofEntity::vertex) {
                        // A large translation of the coordinate origin must
                        // not change the rigid span after translations exist.
                        const auto& x=coordinates[row-begin];
                        const double y[3]{x[0]+123.,x[1]-456.,x[2]+17.};
                        if(mode<3) value=key.component==mode?1.:0.;
                        else {
                            const double rotation[3][3]{{0.,-y[2],y[1]},
                                                       {y[2],0.,-y[0]},
                                                       {-y[1],y[0],0.}};
                            value=rotation[mode-3][key.component];
                        }
                    }
                }
                values[row-begin]=value;
            }
            EONSIM_PETSC(VecRestoreArray(target.get(),&values));
            EONSIM_PETSC(VecCopy(target.get(),projected.get()));
            for(const auto& vector:basis) {
                PetscScalar dot=0; EONSIM_PETSC(VecDot(vector.get(),target.get(),&dot));
                EONSIM_PETSC(VecAXPY(projected.get(),-dot,vector.get()));
            }
            PetscReal norm=0,error=0;
            EONSIM_PETSC(VecNorm(target.get(),NORM_2,&norm));
            EONSIM_PETSC(VecNorm(projected.get(),NORM_2,&error));
            check(comm,error<2e-11*(1+norm),"Coordinate translations/rotations are missing from the coarse span");
        };
        if(gamg) {
            span(-1,-1,0,false);
        } else for(int owner=0;owner<size;++owner) {
            for(int mode=0;mode<3;++mode) span(owner,static_cast<int>(DofDomain::fluid),mode,false);
            for(int mode=0;mode<6;++mode) span(owner,static_cast<int>(DofDomain::solid),mode,false);
            span(owner,static_cast<int>(DofDomain::solid),0,true);
        }
        EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(solver.get(),1e-12,1e-13,PETSC_DEFAULT,200));
        for(int phase=0;phase<2;++phase) {
            if(phase) fill(phase);
            solve_exact(comm,solver.get(),matrix.get(),gamg?"gamg_coordinate_refresh":aggregate?"aggregate_rigid_refresh":"twolevel_rigid_refresh");
            if(!gamg) {
                KSP coarse=nullptr; Mat product=nullptr; PetscInt first=0,last=0;
                EONSIM_PETSC(PCMGGetCoarseSolve(pc,&coarse));
                EONSIM_PETSC(KSPGetOperators(coarse,&product,nullptr));
                EONSIM_PETSC(MatGetOwnershipRange(product,&first,&last));
                for(PetscInt j=0;j<static_cast<PetscInt>(basis.size());++j) {
                    EONSIM_PETSC(MatMult(matrix.get(),basis[j].get(),projected.get()));
                    for(PetscInt i=0;i<static_cast<PetscInt>(basis.size());++i) {
                        PetscScalar expected=0; EONSIM_PETSC(VecDot(basis[i].get(),projected.get(),&expected));
                        bool valid=true;
                        if(i>=first&&i<last) {
                            PetscScalar actual=0; EONSIM_PETSC(MatGetValues(product,1,&i,1,&j,&actual));
                            valid=std::abs(actual-expected)<2e-10*(1+std::abs(expected));
                        }
                        check(comm,valid,"Rigid Galerkin matrix failed independent action/refresh oracle");
                    }
                }
            } else {
                PetscInt levels=0; Mat transfer=nullptr,product=nullptr; KSP coarse=nullptr;
                EONSIM_PETSC(PCMGGetLevels(pc,&levels));
                EONSIM_PETSC(PCMGGetInterpolation(pc,levels-1,&transfer));
                EONSIM_PETSC(PCMGGetSmoother(pc,levels-2,&coarse));
                EONSIM_PETSC(KSPGetOperators(coarse,&product,nullptr));
                PetscOwner<Vec,VecDestroy> unit,fine;
                EONSIM_PETSC(MatCreateVecs(transfer,unit.put(),fine.put()));
                PetscInt count=0,first=0,last=0;
                EONSIM_PETSC(VecGetSize(unit.get(),&count));
                EONSIM_PETSC(VecGetOwnershipRange(unit.get(),&first,&last));
                std::vector<PetscOwner<Vec,VecDestroy>> columns;
                for(PetscInt j=0;j<count;++j) {
                    EONSIM_PETSC(VecSet(unit.get(),0.));
                    if(j>=first&&j<last) EONSIM_PETSC(VecSetValue(unit.get(),j,1.,INSERT_VALUES));
                    EONSIM_PETSC(VecAssemblyBegin(unit.get())); EONSIM_PETSC(VecAssemblyEnd(unit.get()));
                    EONSIM_PETSC(MatMult(transfer,unit.get(),fine.get()));
                    columns.emplace_back(); EONSIM_PETSC(VecDuplicate(fine.get(),columns.back().put()));
                    EONSIM_PETSC(VecCopy(fine.get(),columns.back().get()));
                }
                EONSIM_PETSC(MatGetOwnershipRange(product,&first,&last));
                for(PetscInt j=0;j<count;++j) {
                    EONSIM_PETSC(MatMult(matrix.get(),columns[j].get(),projected.get()));
                    for(PetscInt i=0;i<count;++i) {
                        PetscScalar expected=0; EONSIM_PETSC(VecDot(columns[i].get(),projected.get(),&expected));
                        bool valid=true;
                        if(i>=first&&i<last) {
                            PetscScalar actual=0; EONSIM_PETSC(MatGetValues(product,1,&i,1,&j,&actual));
                            valid=std::abs(actual-expected)<2e-10*(1+std::abs(expected));
                        }
                        check(comm,valid,"GAMG fine Galerkin matrix failed independent action/refresh oracle");
                    }
                }
            }
        }
    }
    // Degenerate positions retain the two-level constants/body mode and drop
    // rotations. Native scalar GAMG deliberately rejects a rigid-vector set.
    fill(0);
    PetscOwner<KSP,KSPDestroy> degenerate;
    EONSIM_PETSC(KSPCreate(comm,degenerate.put()));
    EONSIM_PETSC(KSPSetOperators(degenerate.get(),matrix.get(),matrix.get()));
    const std::vector<std::array<double,3>> coincident(keys.size(),{{5.,5.,5.}});
    configure_coupled_velocity_twolevel(comm,degenerate.get(),keys,coincident,true);
    PC degenerate_pc; Mat degenerate_interpolation=nullptr; PetscInt rows=0,columns=0;
    EONSIM_PETSC(KSPGetPC(degenerate.get(),&degenerate_pc));
    EONSIM_PETSC(PCMGGetInterpolation(degenerate_pc,1,&degenerate_interpolation));
    EONSIM_PETSC(MatGetSize(degenerate_interpolation,&rows,&columns));
    check(comm,rows==n&&columns==(size==4?10:7),"Degenerate rigid modes were not removed");
    fill(0,true);
    PetscOwner<KSP,KSPDestroy> identity;
    EONSIM_PETSC(KSPCreate(comm,identity.put()));
    EONSIM_PETSC(KSPSetOperators(identity.get(),matrix.get(),matrix.get()));
    configure_coupled_velocity_gamg(comm,identity.get(),keys);
    PC pc; PCType type=nullptr; EONSIM_PETSC(KSPGetPC(identity.get(),&pc)); EONSIM_PETSC(PCGetType(pc,&type));
    check(comm,std::string(type)==PCJACOBI,"All-identity GAMG did not select exact Jacobi fallback");
    verify_preonly_action(comm,identity.get());
}

AlgebraLayout pc_test_layout(int rank,int size) {
    const int cuts4[]={0,7,11,14,14},cuts2[]={0,7,14};
    AlgebraLayout l; l.global=14;l.begin=size==1?0:(size==2?cuts2[rank]:cuts4[rank]);
    l.owned=(size==1?14:(size==2?cuts2[rank+1]:cuts4[rank+1]))-l.begin;
    for(PetscInt row=l.begin;row<l.begin+l.owned;++row) {
        l.local_to_global.push_back(row);
        DofKey key;
        key.entity=row<7?10:row<11?20:30;
        key.domain=row>=8?DofDomain::solid:row>=4&&row<=6?DofDomain::mesh:DofDomain::fluid;
        key.quantity=row==3||row==7?DofQuantity::pressure:key.domain==DofDomain::mesh?DofQuantity::displacement:DofQuantity::velocity;
        key.component=row<3?row:row>=4&&row<=6?row-4:row>=8&&row<=10?row-8:row>=11?row-11:0;
        l.owned_semantics.push_back(key);
    }
    set_test_fields(l);
    l.diagonal.assign(l.owned,l.owned); l.off_diagonal.assign(l.owned,14-l.owned);
    return l;
}
PetscOwner<Mat,MatDestroy> pc_test_matrix(MPI_Comm comm,const AlgebraLayout& l) {
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,l.owned,l.owned,14,14,l.owned,nullptr,14-l.owned,nullptr,matrix.put()));
    for(PetscInt row=l.begin;row<l.begin+l.owned;++row) for(PetscInt col=0;col<14;++col)
        EONSIM_PETSC(MatSetValue(matrix.get(),row,col,entry(row,col),INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY)); EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
    return matrix;
}
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
// With PCNONE, a frozen inverse corrects only the selected eigendirection.
// The solid pair spans two owners at size 4. All ALE rows live on rank 0
// and the last rank owns nothing, including no entries of the coarse vectors.
void verify_frozen_ritz(MPI_Comm comm,int rank,int size,bool fused) {
    auto layout=pc_test_layout(rank,size);
    layout.owned_reference_coordinates.assign(layout.owned,{{0.,0.,0.}});
    layout.owned_interface.assign(layout.owned,0);
    for(PetscInt i=0;i<layout.owned;++i) layout.owned_interface[i]=layout.begin+i==8;
    ScopedOptions options;
    options.set("-pc_plan_schur_approx","nodal_trace");
    options.set("-pc_trace_compact","true");
    options.set("-fieldsplit_fluid_fieldsplit_velocity_pc_type","jacobi");
    options.set("-fieldsplit_fluid_fieldsplit_pressure_pc_type","jacobi");
    for(std::string block:{"solid","mesh"}) {
        const auto prefix="-fieldsplit_"+block+"_";
        options.set(prefix+"pc_type","none");
        options.set(prefix+"frozen_ritz","1");
        if(fused) options.set(prefix+"frozen_fused","true");
    }
    const auto plan=make_pc_plan(comm,layout,"physics");
    auto a=pc_test_matrix(comm,layout);
    PetscOwner<KSP,KSPDestroy> outer;
    EONSIM_PETSC(KSPCreate(comm,outer.put()));
    EONSIM_PETSC(KSPSetType(outer.get(),KSPFGMRES));
    EONSIM_PETSC(KSPSetTolerances(outer.get(),1.e-12,PETSC_DEFAULT,PETSC_DEFAULT,40));
    PetscOwner<Vec,VecDestroy> rhs,expected,x;
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),expected.put()));
    PcSchurUpdates updates;
    // Each block uses two or three of its global coordinates.
    const auto index=[](PetscInt row) {
        if(row==4||row==9) return 0;
        if(row==5||row==11) return 1;
        if(row==6||row==12) return 2;
        return 3;
    };
    for(int generation=0;generation<4;++generation) {
        // Swap which coordinate carries the small eigenvalue. On the third
        // generation use two collinear samples so that the only mode wins.
        const bool dependent=generation==2;
        const bool oblique=generation==3;
        const auto diagonal=[&](PetscInt row) {
            if(oblique) return 1.+index(row);
            const bool small=(row==5||row==9)!=(generation==1);
            return (small?2.:5.)+generation;
        };
        EONSIM_PETSC(MatZeroEntries(a.get()));
        for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i)
            EONSIM_PETSC(MatSetValue(a.get(),i,i,diagonal(i),INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
        if(!generation) {
            const auto reject=[&](const char* key,const char* value,const char* diagnostic) {
                ScopedOptions bad;
                bad.set(key,value);
                PcSchurUpdates scratch;
                PetscOwner<KSP,KSPDestroy> invalid;
                EONSIM_PETSC(KSPCreate(comm,invalid.put()));
                EONSIM_PETSC(KSPSetType(invalid.get(),KSPFGMRES));
                bool refused=false;
                try { configure_pc_plan(comm,invalid.get(),a.get(),plan,&scratch); }
                catch(const std::runtime_error& e) { refused=std::string(e.what()).find(diagnostic)!=std::string::npos; }
                check(comm,refused,(std::string("Missing frozen block diagnostic for ")+key).c_str());
            };
            // Invalid only on the last rank (an empty owner at size four).
            reject("-fieldsplit_mesh_frozen_samples",rank==size-1?"17":"2","frozen");
#if !defined(PETSC_HAVE_HPDDM)
            reject("-fieldsplit_mesh_frozen_gcrodr","true","HPDDM");
#else
            if(size>1) reject("-fieldsplit_mesh_frozen_gcrodr","true","rows per rank");
#endif
            options.set("-fieldsplit_mesh_frozen_samples","2");
            options.set("-fieldsplit_solid_frozen_samples","2");
            configure_pc_plan(comm,outer.get(),a.get(),plan,&updates);
        } else {
            updates.refresh(a.get());
            EONSIM_PETSC(KSPSetOperators(outer.get(),a.get(),a.get()));
        }
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(outer.get(),&pc));
        using Values=std::array<double,4>;
        const auto apply=[&](Values load,Values mesh,Values solid) {
            PetscScalar *b=nullptr,*target=nullptr;
            EONSIM_PETSC(VecGetArrayWrite(rhs.get(),&b));
            EONSIM_PETSC(VecGetArrayWrite(expected.get(),&target));
            for(PetscInt i=0;i<layout.owned;++i) {
                const auto row=layout.begin+i;
                b[i]=load[index(row)];
                target[i]=(row>=8?solid:mesh)[index(row)];
            }
            EONSIM_PETSC(VecRestoreArrayWrite(expected.get(),&target));
            EONSIM_PETSC(VecRestoreArrayWrite(rhs.get(),&b));
            EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
            EONSIM_PETSC(VecAXPY(x.get(),-1.,expected.get()));
            PetscReal error=0;
            EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
            check(comm,error<1.e-11,"Frozen block action disagrees with diagonal harmonic Ritz oracle");
        };
        if(oblique) {
            // The span of the two samples is not invariant. For A=diag(1,2,3)
            // and Z=[(1,0,1),(0,1,1)], det(Z' A (A-theta I) Z)=
            // 11 theta^2 - 48 theta + 49. Ordinary Ritz gives another direction.
            apply({1.,0.,1.},{1.,0.,1.},{1.,0.,1.});
            apply({0.,1.,1.},{0.,1.,1.},{0.,1.,1.});
            const double theta=(24.-std::sqrt(37.))/11.;
            const double x0=9.-3.*theta,x1=4.*theta-10.,x2=x0+x1;
            const double alpha=x0/(x0*x0+4.*x1*x1+9.*x2*x2);
            const Values projected={1.,-alpha*x1,-2.*alpha*x2};
            apply({1.},projected,projected);
        } else {
            const double scale=dependent?0.:1.;
            apply({1.,scale},{1.,scale},{1.,scale});
            apply({2.,-scale},{2.,-scale},{2.,-scale});
            // The two blocks have opposite eigenvalue orderings.
            if(!generation) apply({3.,-4.},{3.,-2.},{1.5,-4.});
            else if(dependent) apply({3.,-4.},{3./7.,-4.},{.75,-4.});
            else apply({3.,-4.},{1.,-4.},{3.,-4./3.});
        }
        if(!generation) {
            EONSIM_PETSC(PCSetReusePreconditioner(pc,PETSC_TRUE));
            EONSIM_PETSC(MatScale(a.get(),1.5));
            apply({-1.,2.},{-1.,1.},{-.5,2.});
            EONSIM_PETSC(PCSetReusePreconditioner(pc,PETSC_FALSE));
        }
    }
    solve_exact(comm,outer.get(),a.get(),"frozen harmonic Ritz");
}

#if defined(PETSC_HAVE_HPDDM)
void verify_gcro_seed(MPI_Comm comm) {
    namespace frozen=pc_detail::frozen_space;
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,16,16,1,nullptr,0,nullptr,a.put()));
    PetscInt begin,end;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&begin,&end));
    for(PetscInt i=begin;i<end;++i) EONSIM_PETSC(MatSetValue(a.get(),i,i,1.+i,INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<KSP,KSPDestroy> child;
    EONSIM_PETSC(KSPCreate(comm,child.put()));
    EONSIM_PETSC(KSPSetType(child.get(),KSPPREONLY));
    EONSIM_PETSC(KSPSetOperators(child.get(),a.get(),a.get()));
    PC base=nullptr;
    EONSIM_PETSC(KSPGetPC(child.get(),&base));
    EONSIM_PETSC(PCSetType(base,PCNONE));
    bool refused=false;
    try { frozen::install(comm,child.get(),1,16,false,true,true); }
    catch(const std::runtime_error& e) { refused=std::string(e.what()).find("global rows")!=std::string::npos; }
    check(comm,refused,"GCRO-DR seed accepted a restart spanning the entire block");
    frozen::install(comm,child.get(),1,2,false,true,true);
    frozen::State* state=nullptr;
    EONSIM_PETSC(PetscObjectContainerQuery(reinterpret_cast<PetscObject>(child.get()),frozen::key,&state));
    check(comm,state&&state->seed,"Missing GCRO-DR seed");
    PetscOwner<Vec,VecDestroy> b,x,r;
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),b.put()));
    EONSIM_PETSC(VecDuplicate(b.get(),r.put()));
    const auto exact=[&] {
        EONSIM_PETSC(MatMult(a.get(),x.get(),r.get()));
        EONSIM_PETSC(VecAXPY(r.get(),-1.,b.get()));
        PetscReal norm=0.;
        EONSIM_PETSC(VecNorm(r.get(),NORM_2,&norm));
        check(comm,norm<1.e-10,"Inexact GCRO-DR coarse image or early convergence");
    };
    for(int cycle=0;cycle<2;++cycle) {
        if(cycle) {
            // An identity block converges before restart. Continuing Arnoldi
            // through exact breakdown can create a nonfinite recycled vector.
            EONSIM_PETSC(MatZeroEntries(a.get()));
            EONSIM_PETSC(MatShift(a.get(),1.));
            EONSIM_PETSC(KSPSetOperators(child.get(),a.get(),a.get()));
        }
        EONSIM_PETSC(VecSet(b.get(),0.));
        EONSIM_PETSC(KSPSolve(child.get(),b.get(),x.get()));
        check(comm,!state->active&&!state->seed->solves,"GCRO-DR reused stale modes or trained on zero");
        for(int j=0;j<2;++j) {
            for(PetscInt i=begin;i<end;++i) EONSIM_PETSC(VecSetValue(b.get(),i,1.+i+j,INSERT_VALUES));
            EONSIM_PETSC(VecAssemblyBegin(b.get()));
            EONSIM_PETSC(VecAssemblyEnd(b.get()));
            EONSIM_PETSC(KSPSolve(child.get(),b.get(),x.get()));
            if(cycle) exact();
        }
        if(!cycle) {
            check(comm,state->active==1&&state->seed->solves==2,"GCRO-DR did not retain a harmonic direction");
            EONSIM_PETSC(VecCopy(state->coarse.images[0],b.get()));
            EONSIM_PETSC(KSPSolve(child.get(),b.get(),x.get()));
            exact();
            check(comm,state->projections==1,"GCRO-DR did not switch to the frozen correction");
        }
    }
}
#endif

void verify_icc_levels(MPI_Comm comm,bool nodes) {
    using namespace eonsim::pc_detail::packed_icc;
    // Sibling panels in a reduction tree share target rows, so a parallel
    // forward scatter would race. Add edges from the first node to higher
    // levels to cover two full tiles, one singleton and a third full tile.
    // With 45 rows all panels are aligned triples. The extra row in the
    // 46-row variant must cause compact packing to fall back cleanly.
    const PetscInt n=nodes?45:46;
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,n,n,24,nullptr,a.put()));
    const auto set=[&](PetscInt i,PetscInt j) {
        const auto v=i==j?3.+.01*i:-.03-.001*((i+2*j)%11);
        EONSIM_PETSC(MatSetValue(a.get(),n-1-i,n-1-j,v,INSERT_VALUES));
        if(i!=j) EONSIM_PETSC(MatSetValue(a.get(),n-1-j,n-1-i,v,INSERT_VALUES));
    };
    for(PetscInt i=0;i<n-1;++i) {
        const auto node=i/3;
        for(PetscInt j=i;j<3*(node+1);++j) set(i,j);
        if(node<14) {
            const auto parent=8+node/2;
            for(PetscInt j=3*parent;j<3*(parent+1);++j) set(i,j);
            if(node==0) {
                for(PetscInt j=27;j<33;++j) set(i,j);
                for(PetscInt j=35;j<39;++j) set(i,j);
            }
        } else if(!nodes) set(i,n-1);
    }
    set(n-1,n-1);
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<IS,ISDestroy> permutation;
    EONSIM_PETSC(ISCreateStride(PETSC_COMM_SELF,n,n-1,-1,permutation.put()));
    MatFactorInfo info;
    EONSIM_PETSC(MatFactorInfoInitialize(&info));
    info.fill=1.;
    std::vector<double> b(n),reference(n),serial(n),actual(n);
    PetscOwner<Vec,VecDestroy> rhs,ref,x;
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,b.data(),rhs.put()));
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,reference.data(),ref.put()));
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,actual.data(),x.put()));
    int provided=MPI_THREAD_SINGLE;
#ifdef _OPENMP
    check(comm,MPI_Query_thread(&provided)==MPI_SUCCESS,"Cannot query MPI thread support for ICC");
#endif
    struct Mode { int threads; bool tiles,stream; bool fold=false,solid=true,pair_tiles=false; };
    // The last panel targets only column n-1. The first spans both an
    // internal gap and a partial tail. Check both against the native solve.
    for(const auto& [threads,tiles,stream,fold,solid,pair_tiles]:{
            Mode{1,false,false},Mode{1,true,false},Mode{1,true,true},Mode{1,false,true},
            Mode{2,true,true},Mode{4,false,false},Mode{1,true,false,true},
            Mode{1,true,false,true,false},Mode{2,true,true,true},
            Mode{1,true,false,false,true,true},Mode{1,true,false,true,true,true},
            Mode{1,true,false,false,false,true},Mode{2,true,false,false,true,true}}) {
        ScopedOptions options;
        options.set("-eon_icc_threads",std::to_string(threads));
        options.set("-eon_icc_tiles",tiles?"true":"false");
        options.set("-eon_icc_stream",stream?"true":"false");
        options.set("-eon_icc_compact","true");
        options.set("-eon_icc_fold",fold?"true":"false");
        options.set("-eon_icc_pair_tiles",pair_tiles?"true":"false");
        if(fold) options.set("-eon_fsi_accel","256");
        EONSIM_PETSC(MatSetOptionsPrefix(a.get(),solid?"fieldsplit_solid_sub_":"fieldsplit_mesh_sub_"));
        PetscOwner<Mat,MatDestroy> factor;
        if(threads>1&&provided<MPI_THREAD_FUNNELED) {
            EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
            const auto error=create(a.get(),MAT_FACTOR_ICC,factor.put());
            EONSIM_PETSC(PetscPopErrorHandler());
            check(comm,error==PETSC_ERR_SUP,"Threaded ICC accepted without OpenMP or MPI thread support");
            continue;
        }
        EONSIM_PETSC(MatGetFactor(a.get(),"eon_icc",MAT_FACTOR_ICC,factor.put()));
        EONSIM_PETSC(MatICCFactorSymbolic(factor.get(),a.get(),permutation.get(),&info));
        for(int refresh=0;refresh<2;++refresh) {
            if(refresh) EONSIM_PETSC(MatShift(a.get(),.17));
            EONSIM_PETSC(MatCholeskyFactorNumeric(factor.get(),a.get(),&info));
            Context* ctx=nullptr;
            EONSIM_PETSC(PetscObjectContainerQuery(reinterpret_cast<PetscObject>(factor.get()),key,&ctx));
            Operation op=nullptr;
            EONSIM_PETSC(MatGetOperation(factor.get(),MATOP_SOLVE,&op));
            check(comm,ctx&&ctx->threads==threads&&op==reinterpret_cast<Operation>(solve),
                  "Packed ICC failed the native factor probe");
            const bool compact=nodes&&threads==1;
            const bool padded=(compact||stream)&&threads==1;
            check(comm,ctx->folded==(compact&&solid&&fold),
                  "ICC node folding must be limited to requested compact solid factors");
#ifdef __AVX2__
            // The first node targets five padded triples, the rest at most one.
            const bool paired=compact&&solid&&pair_tiles;
            check(comm,ctx->tile_pairs==(paired?2u:0u)&&
                       ctx->reverse_tiles.size()==(paired?ctx->tile_count:0u),
                  "ICC tile pairs missing, stale or active outside compact solid solve");
#else
            check(comm,!ctx->tile_pairs,"ICC tile pairs require AVX2");
#endif
            check(comm,ctx->nodal==compact&&ctx->tile_count==(padded?18u:(tiles&&threads==1)?3u:0u)&&
                  ctx->padded_columns==(compact?2u:padded?19u:0u),
                  "ICC consecutive tiles missing or applied to a level-scheduled factor");
            if(compact) check(comm,ctx->values.size()==9*ctx->tile_count+1&&ctx->work.size()==60,
                              "Compact ICC did not split the factor and workspace strides");
#ifdef _OPENMP
            check(comm,threads==1?!ctx->levels:
                  (ctx->levels&&ctx->levels->forward.offset.size()==(nodes?5u:6u)&&
                   ctx->levels->backward.offset.size()==(nodes?5u:6u)),
                  "ICC misidentified the panel graph or scheduled a serial factor");
            if(threads>1&&!omp_get_dynamic()&&omp_get_thread_limit()>=threads)
                check(comm,ctx->levels->actual_threads==threads,"ICC probe ran with an unexpected team size");
#endif
            for(PetscInt trial=0;trial<8;++trial) {
                for(PetscInt i=0;i<n;++i) b[i]=std::sin(.135*(i+1)*(trial+1));
                EONSIM_PETSC(ctx->original(factor.get(),rhs.get(),ref.get()));
                // Compare the paired path to the unpaired compact solve on
                // the same factors, including the odd final target.
                if(ctx->tile_pairs&&ctx->folded)
                    ctx->serial_solve<true,true,true>(b.data(),serial.data());
                else if(ctx->tile_pairs)
                    ctx->serial_solve<true>(b.data(),serial.data());
                else ctx->serial_apply(b.data(),serial.data());
                EONSIM_PETSC(MatSolve(factor.get(),rhs.get(),x.get()));
                bool same=true;
                for(PetscInt i=0;i<n;++i)
                    same&=std::abs(actual[i]-reference[i])<1.e-12&&std::abs(actual[i]-serial[i])<1.e-14;
                check(comm,same,"Packed ICC differs from native or serial solve of the same factor");
            }
        }
    }
}

void verify_packed_icc(MPI_Comm comm) {
    using namespace eonsim::pc_detail::packed_icc;
    ScopedOptions options;
    options.set("-fieldsplit_solid_pc_type","asm");
    options.set("-fieldsplit_solid_pc_asm_overlap","1");
    options.set("-fieldsplit_solid_sub_ksp_type","preonly");
    options.set("-fieldsplit_solid_sub_pc_type","icc");
    options.set("-fieldsplit_solid_sub_pc_factor_mat_solver_type","eon_icc");
    options.set("-fieldsplit_solid_sub_pc_factor_mat_ordering_type","rcm");
    options.set("-fieldsplit_solid_sub_pc_factor_levels","3");
    const auto layout=pc_test_layout(0,1);
    auto matrix=pc_test_matrix(comm,layout);
    const auto plan=make_pc_plan(comm,layout,"physics");
    PetscOwner<KSP,KSPDestroy> outer;
    EONSIM_PETSC(KSPCreate(comm,outer.put()));
    EONSIM_PETSC(KSPSetType(outer.get(),KSPFGMRES));
    EONSIM_PETSC(KSPSetTolerances(outer.get(),1.e-12,PETSC_DEFAULT,PETSC_DEFAULT,60));
    for(int generation=0;generation<2;++generation) {
        // Two dense SPD vector nodes exercise shared three-row tails and
        // force a numeric refresh without changing the matrix structure.
        for(PetscInt i=8;i<14;++i) for(PetscInt j=8;j<14;++j)
            EONSIM_PETSC(MatSetValue(matrix.get(),i,j,i==j?20.+i+generation:.05*(i+j),INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        if(!generation) configure_pc_plan(comm,outer.get(),matrix.get(),plan);
        solve_exact(comm,outer.get(),matrix.get(),"packed solid ICC");
        PC solid=nullptr,local=nullptr;
        EONSIM_PETSC(KSPGetPC(child_solver(comm,outer.get(),1),&solid));
        KSP* sub=nullptr; PetscInt count=0;
        EONSIM_PETSC(PCASMGetSubKSP(solid,&count,nullptr,&sub));
        check(comm,count==1,"Expected one local solid subdomain");
        EONSIM_PETSC(KSPGetPC(sub[0],&local));
        Mat factor=nullptr;
        EONSIM_PETSC(PCFactorGetMatrix(local,&factor));
        Operation op=nullptr;
        EONSIM_PETSC(MatGetOperation(factor,MATOP_SOLVE,&op));
        check(comm,op==reinterpret_cast<Operation>(solve),"Packed ICC was not active after factorization");
    }
    verify_icc_levels(comm,false);
    verify_icc_levels(comm,true);
}
#endif
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_HAVE_HYPRE)
void verify_ale_compact(MPI_Comm comm,int size) {
    ScopedOptions options;
    options.set("-eon_ale_compact","true");
    options.set("-eon_ale_verify","true");
    PetscOwner<Mat,MatDestroy> a;
    PetscOwner<KSP,KSPDestroy> mesh;
    const PetscInt n=6*size;
    EONSIM_PETSC(MatCreateAIJ(comm,6,6,n,n,3,nullptr,size>1?1:0,nullptr,a.put()));
    EONSIM_PETSC(MatSetOption(a.get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_FALSE));
    PetscInt first,last;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&first,&last));
    for(int pass=0;pass<3;++pass) {
        for(PetscInt i=first;i<last;++i) {
            EONSIM_PETSC(MatSetValue(a.get(),i,i,4.,INSERT_VALUES));
            EONSIM_PETSC(MatSetValue(a.get(),i,(i+n-1)%n,pass==1?-1.:0.,INSERT_VALUES));
            EONSIM_PETSC(MatSetValue(a.get(),i,(i+1)%n,pass==1?-1.:0.,INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
        if(!pass) {
            EONSIM_PETSC(KSPCreate(comm,mesh.put()));
            EONSIM_PETSC(KSPSetType(mesh.get(),KSPPREONLY));
            EONSIM_PETSC(KSPSetOperators(mesh.get(),a.get(),a.get()));
            PC base=nullptr;
            EONSIM_PETSC(KSPGetPC(mesh.get(),&base));
            EONSIM_PETSC(PCSetType(base,PCHYPRE));
            EONSIM_PETSC(PCHYPRESetType(base,"boomeramg"));
            eonsim::pc_detail::ale_compact::bind(comm,mesh.get(),true);
        }
        PC shell=nullptr;
        EONSIM_PETSC(KSPGetPC(mesh.get(),&shell));
        EONSIM_PETSC(PCSetUp(shell));
        eonsim::pc_detail::ale_compact::State* state=nullptr;
        EONSIM_PETSC(PCShellGetContext(shell,&state));
        Mat compact=nullptr;
        EONSIM_PETSC(PCGetOperators(state->base.get(),nullptr,&compact));
        MatInfo full{},pruned{};
        EONSIM_PETSC(MatGetInfo(a.get(),MAT_GLOBAL_SUM,&full));
        EONSIM_PETSC(MatGetInfo(compact,MAT_GLOBAL_SUM,&pruned));
        check(comm,state->generation==pass+1&&full.nz_used==3*n&&pruned.nz_used==(pass==1?3*n:n),
              "stale ALE graph after a zero edge became active");
    }
}
#endif
// Row 8 is the sole trace component. Row 11 is a solid interior row on
// a different owner at size 4. H* = (4-a*b/5)^-1 is a true restricted
// global inverse even though the trace itself is one-dimensional.
void verify_local_refresh(MPI_Comm comm,int rank,int size) {
    auto layout=pc_test_layout(rank,size);
    layout.owned_interface.assign(layout.owned,0);
    for(PetscInt i=0;i<layout.owned;++i) layout.owned_interface[i]=layout.begin+i==8;
    ScopedOptions opts;
    opts.set("-pc_plan_schur_approx","nodal_trace");
    opts.set("-pc_trace_compact","true");
    opts.set("-select_fieldsplit_solid_pc_type","jacobi");
    opts.set("-select_fieldsplit_fluid_fieldsplit_velocity_pc_type","jacobi");
    opts.set("-select_fieldsplit_fluid_fieldsplit_pressure_pc_type","jacobi");
    opts.set("-select_fieldsplit_mesh_pc_type","jacobi");
    opts.set("-eon_pressure_refresh_interval","1");
    opts.set("-eon_pressure_max_age","3");
    opts.set("-eon_solid_refresh_interval","2");
    opts.set("-eon_ale_refresh_interval","3");
    opts.set("-eon_refresh_report","true");
    const auto plan=make_pc_plan(comm,layout,"physics");
    {
        ScopedOptions bad;
        bad.set("-eon_pressure_delta_rank",rank==0?(size==1?"9":"1"):"2");
        bool refused=false;
        try { (void)pc_detail::TraceResponse::create(comm,plan); }
        catch(const std::runtime_error&) { refused=true; }
        check(comm,refused,"invalid or inconsistent Schur delta rank accepted");
    }
    for(int mode=0;mode<5;++mode) {
        ScopedOptions extra;
        if(mode==1||mode==3||mode==4) extra.set("-eon_pressure_refresh_tolerance","0.10");
        if(mode==4) extra.set("-eon_pressure_output_monitor","true");
        if(mode==2||mode==3) extra.set("-eon_pressure_delta_rank","3");
        PetscOwner<Mat,MatDestroy> a;
        EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,14,14,layout.owned,nullptr,
                                  14-layout.owned,nullptr,a.put()));
        PetscOwner<KSP,KSPDestroy> outer;
        EONSIM_PETSC(KSPCreate(comm,outer.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(outer.get(),"select_"));
        EONSIM_PETSC(KSPSetType(outer.get(),KSPFGMRES));
        PetscOwner<Vec,VecDestroy> rhs,x;
        EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
        PcSchurUpdates updates;
        for(int phase=0;phase<5;++phase) {
            const double d=phase==1?6.1:6.+phase;
            for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) {
                EONSIM_PETSC(MatSetValue(a.get(),i,i,i==3?d:i==0?4.:4.+phase,INSERT_VALUES));
                if(i==0) EONSIM_PETSC(MatSetValue(a.get(),0,3,-1.,INSERT_VALUES));
                if(i==3) EONSIM_PETSC(MatSetValue(a.get(),3,0,.5,INSERT_VALUES));
            }
            EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
            if(!phase) configure_pc_plan(comm,outer.get(),a.get(),plan,&updates);
            if(phase==4) updates.refresh(a.get());
            const bool full=phase==0||phase==4;
            check(comm,bool(updates.advance),"missing selective refresh callback");
            updates.advance(a.get(),full);
            PC pc=nullptr;
            EONSIM_PETSC(KSPGetPC(outer.get(),&pc));
            EONSIM_PETSC(PCSetReusePreconditioner(pc,full?PETSC_FALSE:PETSC_TRUE));
            EONSIM_PETSC(VecSet(rhs.get(),0.));
            if(layout.begin<=3&&layout.begin+layout.owned>3)
                EONSIM_PETSC(VecSetValue(rhs.get(),3,3.,INSERT_VALUES));
            EONSIM_PETSC(VecAssemblyBegin(rhs.get()));
            EONSIM_PETSC(VecAssemblyEnd(rhs.get()));
            if(mode==3) {
                // First RHS monitors row 3. Training sees only the other
                // pressure row, so the projected update must fail validation.
                EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
                PetscOwner<Vec,VecDestroy> other;
                EONSIM_PETSC(VecDuplicate(rhs.get(),other.put()));
                EONSIM_PETSC(VecSet(other.get(),0.));
                if(layout.begin<=7&&layout.begin+layout.owned>7)
                    EONSIM_PETSC(VecSetValue(other.get(),7,2.,INSERT_VALUES));
                EONSIM_PETSC(VecAssemblyBegin(other.get()));
                EONSIM_PETSC(VecAssemblyEnd(other.get()));
                EONSIM_PETSC(PCApply(pc,other.get(),x.get()));
            } else EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
            EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
            const double expected=3./(((mode==1||mode==3||mode==4)&&phase==1?6.:d)+.125);
            const PetscScalar* y;
            EONSIM_PETSC(VecGetArrayRead(x.get(),&y));
            bool valid=layout.begin>3||layout.begin+layout.owned<=3||std::abs(y[3-layout.begin]-expected)<1.e-10;
            EONSIM_PETSC(VecRestoreArrayRead(x.get(),&y));
            check(comm,valid,"selective pressure refresh or projected update mismatch");
            pc_detail::trace_load::State* state=nullptr;
            EONSIM_PETSC(PCShellGetContext(pc,&state));
            check(comm,state->response->delta.dim==(mode==2&&phase>0&&phase<3?1:0),
                  "dependent pressure snapshots not truncated or old correction survived rebuild");
        }
    }
}

void verify_trace_response(MPI_Comm comm,int rank,int size) {
    auto layout=pc_test_layout(rank,size);
    layout.owned_interface.assign(layout.owned,0);
    for(PetscInt i=0;i<layout.owned;++i) layout.owned_interface[i]=layout.begin+i==8;
    ScopedOptions opts;
    opts.set("-pc_plan_schur_approx","nodal_trace");
    opts.set("-pc_trace_compact","true");
    opts.set("-response_fieldsplit_solid_pc_type","jacobi");
    opts.set("-response_fieldsplit_fluid_fieldsplit_velocity_pc_type","jacobi");
    opts.set("-response_fieldsplit_fluid_fieldsplit_pressure_pc_type","jacobi");
    opts.set("-response_fieldsplit_mesh_pc_type","jacobi");
    opts.set("-trace_response_ksp_rtol","1e-12");
    const auto plan=make_pc_plan(comm,layout,"physics");
    {
        ScopedOptions bad;
        bad.set("-pc_trace_response","impedance");
        bad.set("-pc_trace_impedance",rank==size-1?(size>1?"3":"0"):"2");
        bool refused=false;
        try {(void)pc_detail::TraceResponse::create(comm,plan);}
        catch(const std::runtime_error& e) {refused=std::string(e.what()).find("-pc_trace_response")!=std::string::npos;}
        check(comm,refused,"invalid or inconsistent trace impedance accepted");
    }
    {
        ScopedOptions bad;
        bad.set("-pc_trace_audit_interval",rank==size-1?(size>1?"1":"-1"):"2");
        bool refused=false;
        try {(void)pc_detail::TraceResponse::create(comm,plan);}
        catch(const std::runtime_error&) {refused=true;}
        check(comm,refused,"invalid or inconsistent trace audit schedule accepted");
    }
    {
        ScopedOptions bad;
        bad.set("-pc_trace_energy",rank==size-1?(size>1?"0.95":"1.2"):"0.9");
        bool refused=false;
        try {pc_detail::TraceModel::Options{}.read(comm,4,false);}
        catch(const std::runtime_error&) {refused=true;}
        check(comm,refused,"inconsistent or invalid POD energy accepted");
    }
    for(int mode=0;mode<6;++mode) {
        ScopedOptions options;
        options.set("-pc_trace_response",mode==0?"nodal":mode==1?"impedance":mode==2?"coarse":
                    mode==3?"adaptive":"subspace");
        if(mode>=3) {
            options.set("-pc_trace_period","1");
            options.set("-pc_trace_ridge","0");
            options.set("-pc_trace_response_report","true");
            options.set("-pc_trace_spectrum","3");
            options.set("-pc_trace_samples","3");
            if(mode==5) {
                options.set("-pc_trace_history","true");
                options.set("-pc_trace_energy","0.9");
                options.set("-pc_trace_drift","0.5");
            } else options.set("-pc_trace_rough","1");
            options.set("-trace_response_ksp_rtol","1e-4");
        }
        if(mode) options.set("-pc_trace_impedance","2");
        const bool monitor=mode==1||mode==5;
        if(monitor) options.set("-pc_trace_audit_interval","1");
        if(mode==2) options.set("-pc_trace_response_report","true");
        if(mode==0) options.set("-pc_trace_solid_audit","true");
        PetscOwner<Mat,MatDestroy> a;
        EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,14,14,layout.owned,nullptr,
                                  14-layout.owned,nullptr,a.put()));
        PetscOwner<KSP,KSPDestroy> outer;
        EONSIM_PETSC(KSPCreate(comm,outer.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(outer.get(),"response_"));
        EONSIM_PETSC(KSPSetType(outer.get(),KSPFGMRES));
        PetscOwner<Vec,VecDestroy> rhs,x;
        EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
        PcSchurUpdates updates;
        for(int phase=0;phase<2;++phase) {
            const double ab=phase?1.:2.,ba=1.5;
            const double star=1./(4.-ab*ba/5.);
            const double h=mode==0?.25:mode==1?.125:star;
            for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) {
                EONSIM_PETSC(MatSetValue(a.get(),i,i,i==3?6.:i==11?5.:4.,INSERT_VALUES));
                if(i==0) EONSIM_PETSC(MatSetValue(a.get(),0,3,-1.,INSERT_VALUES));
                if(i==3) {
                    EONSIM_PETSC(MatSetValue(a.get(),3,0,.5,INSERT_VALUES));
                    EONSIM_PETSC(MatSetValue(a.get(),3,8,1.5,INSERT_VALUES));
                }
                if(i==8) {
                    EONSIM_PETSC(MatSetValue(a.get(),8,3,-2.,INSERT_VALUES));
                    EONSIM_PETSC(MatSetValue(a.get(),8,11,ab,INSERT_VALUES));
                }
                if(i==11) EONSIM_PETSC(MatSetValue(a.get(),11,8,ba,INSERT_VALUES));
            }
            EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
            if(!phase) configure_pc_plan(comm,outer.get(),a.get(),plan,&updates);
            else {
                // Probe the new constrained tangent while the PC still
                // contains the old coupling and the preceding pressure RHS.
                if(monitor) updates.inspect(a.get());
                updates.refresh(a.get());
                EONSIM_PETSC(KSPSetOperators(outer.get(),a.get(),a.get()));
            }
            check(comm,static_cast<bool>(updates.inspect)==monitor,"trace audit hook mismatch");
            if(monitor) updates.inspect(a.get());
            PC pc=nullptr;
            EONSIM_PETSC(KSPGetPC(outer.get(),&pc));
            for(double load:{2.,0.}) {
                PetscScalar* r=nullptr;
                EONSIM_PETSC(VecGetArrayWrite(rhs.get(),&r));
                for(PetscInt j=0;j<layout.owned;++j) {
                    const auto row=layout.begin+j;
                    r[j]=row==3?3.:row==8?load:0.;
                }
                EONSIM_PETSC(VecRestoreArrayWrite(rhs.get(),&r));
                EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
                const PetscScalar* result=nullptr;
                EONSIM_PETSC(VecGetArrayRead(x.get(),&result));
                // Exact pressure solve with a diagonal base P. H acts on
                // both the pressure operator and the current structural RHS.
                const auto expected=(3.-1.5*h*load)/(6.+.5/4.+3.*h);
                const bool valid=layout.begin>3||layout.begin+layout.owned<=3||
                                 std::abs(result[3-layout.begin]-expected)<1.e-11;
                EONSIM_PETSC(VecRestoreArrayRead(x.get(),&result));
                check(comm,valid,"restricted structural inverse or pressure load response mismatch");
            }
            if(mode==2&&phase==1) {
                // The extra Qd solve may return a finite vector and flag an
                // error on only one owner. All ranks must reject that cache.
                pc_detail::trace_load::State* state=nullptr;
                EONSIM_PETSC(PCShellGetContext(pc,&state));
                auto& response=*state->response;
                check(comm,response.prepared,"trace pressure response cache never built");
                response.prepared=false;
                const auto pressure=child_solver(comm,state->compact->child[0],1,true);
                PC shell=nullptr;
                EONSIM_PETSC(KSPGetPC(pressure,&shell));
                EONSIM_PETSC(PCSetType(shell,PCSHELL));
                EONSIM_PETSC(PCShellSetApply(shell,[](PC sub,Vec r,Vec z)->PetscErrorCode {
                    PetscCall(VecCopy(r,z));
                    int owner=0;
                    PetscCallMPI(MPI_Comm_rank(PetscObjectComm(reinterpret_cast<PetscObject>(sub)),&owner));
                    return PCSetFailedReason(sub,owner==0?PC_SUBPC_ERROR:PC_NOERROR);
                }));
                EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
                const auto error=pc_detail::TraceResponse::correct(pressure,nullptr,state->pressure.get(),&response);
                EONSIM_PETSC(PetscPopErrorHandler());
                check(comm,error==PETSC_ERR_LIB&&!response.prepared,"trace pressure response hid a failed Qd solve");
            }
        }
    }
}
// Manufactured block identity, no time stepping. Only row 8 is a free trace
// component. A pressure owner may own no structure rows and conversely.
void verify_trace_elimination(MPI_Comm comm,int rank,int size,bool compact,bool sparse=false) {
    auto layout=pc_test_layout(rank,size);
    layout.owned_reference_coordinates.assign(layout.owned,{{0.,0.,0.}});
    layout.owned_interface.assign(layout.owned,0);
    ScopedOptions options;
    options.set("-pc_plan_schur_approx","nodal_trace");
    options.set("-pc_trace_compact",compact?"true":"false");
    options.set("-pc_trace_sparse",sparse?"true":"false");
    options.set("-pc_plan_solid_modes","balanced");
    options.set("-trace_test_fieldsplit_solid_balanced_pc_type","jacobi");
    options.set("-trace_test_fieldsplit_fluid_fieldsplit_velocity_pc_type","jacobi");
    options.set("-trace_test_fieldsplit_fluid_fieldsplit_pressure_pc_type","jacobi");
    options.set("-trace_test_fieldsplit_mesh_pc_type","jacobi");
    bool rejected=false;
    try { (void)make_pc_plan(comm,layout,"physics"); } catch(const std::runtime_error&) { rejected=true; }
    check(comm,rejected,"empty interface accepted for nodal_trace");
    for(PetscInt i=0;i<layout.owned;++i) if(layout.begin+i==8) layout.owned_interface[i]=1;
    const auto plan=make_pc_plan(comm,layout,"physics");
    check(comm,plan.nodal_trace&&plan.children[0].nodal_correction&&plan.children[1].solid_modes==5,
          "trace and balanced structure failed to compose");
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,14,14,layout.owned,nullptr,14-layout.owned,nullptr,a.put()));
    PetscOwner<KSP,KSPDestroy> outer;
    EONSIM_PETSC(KSPCreate(comm,outer.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(outer.get(),"trace_test_"));
    EONSIM_PETSC(KSPSetType(outer.get(),KSPFGMRES));
    {
        ScopedOptions bad_pressure;
        bad_pressure.set("-trace_test_fieldsplit_fluid_fieldsplit_pressure_ksp_type","gmres");
        bool refused=false;
        try { validate_pc_plan_options(comm,outer.get(),plan); } catch(const std::runtime_error&) {refused=true;}
        check(comm,refused,"trace pressure silently used the implicit fluid-only operator");
    }
    PetscOwner<Vec,VecDestroy> exact,rhs,x,saved;
    EONSIM_PETSC(MatCreateVecs(a.get(),exact.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),x.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),saved.put()));
    PetscScalar* data=nullptr;
    EONSIM_PETSC(VecGetArray(exact.get(),&data));
    for(PetscInt i=0;i<layout.owned;++i) data[i]=1.+.21*(layout.begin+i);
    EONSIM_PETSC(VecRestoreArray(exact.get(),&data));
    PcSchurUpdates updates;
    for(int phase=0;phase<3;++phase) {
        for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) {
            EONSIM_PETSC(MatSetValue(a.get(),i,i,i==6?1.:4.+.3*phase,INSERT_VALUES));
            // Interleaved rows. The mesh sees fluid, pressure and structure
            // entries, including a coefficient becoming zero on refresh.
            // Its last equation is an untouched constrained identity row.
            if(i==4) {
                // On the sparse path, only a remote pressure column switches
                // on at phase 1. The stored graph is identical in all phases.
                EONSIM_PETSC(MatSetValue(a.get(),4,0,sparse?0.:.2,INSERT_VALUES));
                EONSIM_PETSC(MatSetValue(a.get(),4,7,sparse&&phase!=1?0.:-.3,INSERT_VALUES));
                EONSIM_PETSC(MatSetValue(a.get(),4,8,phase==2?0.:.5,INSERT_VALUES));
            }
            if(i==5) EONSIM_PETSC(MatSetValue(a.get(),5,13,-.2*phase,INSERT_VALUES));
            if(i==0) EONSIM_PETSC(MatSetValue(a.get(),0,3,-1.-.3*phase,INSERT_VALUES));
            if(i==3) {
                EONSIM_PETSC(MatSetValue(a.get(),3,0,.5,INSERT_VALUES));
                EONSIM_PETSC(MatSetValue(a.get(),3,8,phase==2?0.:1.5+phase,INSERT_VALUES));
            }
            if(i==8) EONSIM_PETSC(MatSetValue(a.get(),8,3,-2.+phase*.1,INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
        if(compact&&!phase) {
            // Only rank zero owns mesh rows. Corrupt root provenance without
            // altering the PETSc split itself. All ranks must reject the map.
            auto stale=plan;
            if(rank==0) stale.children.at(2).root_rows.at(0)=layout.global;
            PcSchurUpdates scratch;
            PetscOwner<KSP,KSPDestroy> invalid;
            EONSIM_PETSC(KSPCreate(comm,invalid.put()));
            EONSIM_PETSC(KSPSetOptionsPrefix(invalid.get(),"trace_test_"));
            EONSIM_PETSC(KSPSetType(invalid.get(),KSPFGMRES));
            bool refused=false;
            try { configure_pc_plan(comm,invalid.get(),a.get(),stale,&scratch); }
            catch(const std::runtime_error& e) {
                refused=std::string(e.what()).find("inconsistent nodal trace load ownership")!=std::string::npos;
            }
            check(comm,refused,"compact trace accepted an off-owner root row");
        }
        if(!phase) configure_pc_plan(comm,outer.get(),a.get(),plan,&updates);
        else {
            updates.refresh(a.get());
            EONSIM_PETSC(KSPSetOperators(outer.get(),a.get(),a.get()));
        }
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(outer.get(),&pc));
        const char* shell_name=nullptr;
        EONSIM_PETSC(PCShellGetName(pc,&shell_name));
        check(comm,shell_name&&(std::string(shell_name).find("compact sweep")!=std::string::npos)==compact,
              "trace application mode did not match the requested option");
        EONSIM_PETSC(MatMult(a.get(),exact.get(),rhs.get()));
        EONSIM_PETSC(VecCopy(rhs.get(),saved.get()));
        EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
        if(sparse) {
            pc_detail::trace_load::State* state=nullptr;
            EONSIM_PETSC(PCShellGetContext(pc,&state));
            check(comm,state&&state->compact&&state->compact->solid_only==(phase!=1)&&
                       (phase||!state->compact->prior.get()),
                  "sparse trace missed an ALE coupling change or allocated a redundant gather");
        }
        PetscBool same=PETSC_FALSE;
        EONSIM_PETSC(VecEqual(rhs.get(),saved.get(),&same));
        EONSIM_PETSC(VecAXPY(x.get(),-1.,exact.get()));
        PetscReal error=0.;
        EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
        check(comm,same&&error<2.e-11,"trace load, projected pressure, H*B refresh or original RHS mismatch");
        // A different load on a fixed matrix must overwrite the previous trace.
        EONSIM_PETSC(VecShift(exact.get(),-.27));
        EONSIM_PETSC(MatMult(a.get(),exact.get(),rhs.get()));
        EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
        EONSIM_PETSC(VecAXPY(x.get(),-1.,exact.get()));
        EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
        check(comm,error<2.e-11,"stale trace load on a second PC application");
        // Advance the root matrix state without refreshing P. Both trace and
        // inner FieldSplit must still apply the previous preconditioner.
        if(!phase) {
            const auto report=eonsim::solver_diagnostics::local_solver_report(outer.get(),rank);
            check(comm,report.find("prefix=trace_test_fieldsplit_fluid_fieldsplit_velocity_ ksp=preonly pc=jacobi")!=std::string::npos&&
                       report.find("prefix=trace_test_fieldsplit_fluid_fieldsplit_pressure_ ksp=preonly pc=jacobi")!=std::string::npos&&
                       report.find("prefix=trace_test_fieldsplit_solid_ ksp=preonly pc=shell")!=std::string::npos&&
                       report.find("prefix=trace_test_fieldsplit_mesh_ ksp=preonly pc=jacobi")!=std::string::npos,
                  "trace solver report omitted a physical block");
            EONSIM_PETSC(PCSetReusePreconditioner(pc,PETSC_TRUE));
            EONSIM_PETSC(MatScale(a.get(),1.5));
            EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
            EONSIM_PETSC(VecAXPY(x.get(),-1.,exact.get()));
            EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
            check(comm,error<2.e-11,"trace shell rebuilt FieldSplit during reuse");
            EONSIM_PETSC(PCSetReusePreconditioner(pc,PETSC_FALSE));
        }
        if(compact&&phase==2) {
            // A failed child may still finish KSPSolve without an API error.
            // Its failure flag must survive the compact root callback.
            PetscObject split=nullptr;
            EONSIM_PETSC(PetscObjectQuery(reinterpret_cast<PetscObject>(pc),pc_detail::trace_fields_key,&split));
            PetscInt count=0;
            KSP* sub=nullptr;
            EONSIM_PETSC(PCFieldSplitGetSubKSP(reinterpret_cast<PC>(split),&count,&sub));
            check(comm,count==3,"missing compact trace child");
            PC mesh=nullptr;
            EONSIM_PETSC(KSPGetPC(sub[2],&mesh));
            EONSIM_PETSC(PetscFree(sub));
            EONSIM_PETSC(PCSetType(mesh,PCSHELL));
            EONSIM_PETSC(PCShellSetApply(mesh,[](PC shell,Vec r,Vec z)->PetscErrorCode {
                PetscCall(VecCopy(r,z));
                return PCSetFailedReason(shell,PC_SUBPC_ERROR);
            }));
            EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
            PCFailedReason failure=PC_NOERROR;
            EONSIM_PETSC(PCGetFailedReason(pc,&failure));
            check(comm,failure!=PC_NOERROR,"compact trace swallowed a failed mesh PC");
        }
    }
}

void verify_malformed_controls(MPI_Comm comm,int rank,int size) {
    const auto layout=pc_test_layout(rank,size);
    for(int mode=0;mode<(size>1?3:2);++mode) {
        ScopedOptions options;
        options.set("-pc_plan_schur_approx","nodal_trace");
        options.set("-pc_trace_compact",mode?"true":"false");
        options.set("-pc_trace_sparse",rank==size-1&&mode?(mode==1?"malformed":"false"):"true");
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        bool refused=false;
        try { (void)make_pc_plan(comm,layout,"physics"); }
        catch(const std::runtime_error& e) {refused=std::string(e.what()).find("-pc_trace_sparse")!=std::string::npos;}
        EONSIM_PETSC(PetscPopErrorHandler());
        check(comm,refused,"sparse trace accepted malformed, incompatible or inconsistent controls");
    }
    for(bool malformed:{false,true}) {
        ScopedOptions options;
        options.set("-pc_trace_compact",malformed&&rank==size-1?"malformed":"true");
        if(malformed) options.set("-pc_plan_schur_approx","nodal_trace");
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        bool refused=false;
        try { (void)make_pc_plan(comm,layout,"physics"); }
        catch(const std::runtime_error& e) {refused=std::string(e.what()).find("-pc_trace_compact")!=std::string::npos;}
        EONSIM_PETSC(PetscPopErrorHandler());
        check(comm,refused,"compact trace accepted malformed or incompatible controls");
    }
    auto matrix=pc_test_matrix(comm,layout);
    // Only the last rank rejects the spelling. On four ranks it owns no rows.
    PetscOwner<KSP,KSPDestroy> coarse;
    EONSIM_PETSC(KSPCreate(comm,coarse.put()));
    EONSIM_PETSC(KSPSetOperators(coarse.get(),matrix.get(),matrix.get()));
    EONSIM_PETSC(configure_measured_coarse(coarse.get()));
    for(const char* key:{"-pc_plan_coarse_child_lu","-pc_plan_coarse_budget_bytes"}) {
        ScopedOptions options;
        if(rank==size-1) options.set(key,"malformed");
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        const auto status=configure_measured_coarse(coarse.get());
        EONSIM_PETSC(PetscPopErrorHandler());
        check(comm,status==PETSC_ERR_ARG_INCOMP,"Malformed coarse refresh did not fail on every parent");
    }
    // Once corrected, the unchanged generation can still be used.
    EONSIM_PETSC(configure_measured_coarse(coarse.get()));
    for(const std::string key:{"-pc_plan_measured_coarse","-pc_plan_coarse_budget_bytes",
                               "-fieldsplit_fluid_ksp_diagonal_scale"}) {
        ScopedOptions options;
        const bool scale=key=="-fieldsplit_fluid_ksp_diagonal_scale";
        if(scale) options.set("-pc_plan_schur_approx","nodal_local_velocity");
        auto plan=make_pc_plan(comm,layout,"physics");
        PetscOwner<KSP,KSPDestroy> ksp;
        EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        if(rank==size-1) options.set(key,"malformed");
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        bool rejected=false;
        try { configure_pc_plan(comm,ksp.get(),matrix.get(),plan); }
        catch(const std::runtime_error& error) {
            rejected=std::string(error.what()).find(key)!=std::string::npos;
        }
        EONSIM_PETSC(PetscPopErrorHandler());
        check(comm,rejected,"Malformed leaf or parent control escaped collective validation");
    }
}
void verify_weighted_trace(MPI_Comm comm,const double (&dense)[5][5]) {
    ReducedLayout layout;
    layout.algebra.owned=1;
    layout.interface_nodes={true};
    layout.global.assign(layout.components,-1);
    layout.local.assign(layout.components,-1);
    layout.weighted.resize(layout.components);
    layout.weighted_slots.resize(layout.components);
    const int mesh=Tet4Ale::mesh_offset;
    for(int slot:{0,mesh}) {
        layout.weighted_slots[slot]=1;
        auto& stencil=layout.weighted[slot];
        stencil.count=2;
        // Synthetic halo: global column 1 is owned, column 0 is remote.
        stencil.terms[0]={1,0,.75};
        stencil.terms[1]={0,1,.25};
    }
    const ReducedSlot slots[]={{0,1,0,1,0},{1,0,1,1,0},layout.slot(0,.5),
                               layout.slot(mesh,.5,2.),{-1,-1,-1,0,2}};
    const std::vector<double> local_state{8,4};
    const double direction[]={1,3};
    // T rows: e0, e1, t=(1,3)/4, t/2, 0. The last two rows
    // have lifting 2 and no test equation. All values are dyadic.
    const double state[]={4,8,7,5.5,2},delta[]={1,3,2.5,1.25,0};
    double residual[2]{},action[2]{},force[2]{};
    const double load[]={1,2,4,9,7};
    bool valid=layout.needs_ghost(0)&&layout.needs_ghost(mesh);
    for(int i=0;i<5;++i) {
        double trial=0;
        slots[i].trial([&](PetscInt col,double weight){trial+=weight*direction[col];});
        valid=valid&&slots[i].expand(local_state)==state[i]&&trial==delta[i];
        slots[i].test([&](PetscInt row,double weight) {
            force[row]+=weight*load[i];
            for(int j=0;j<5;++j) {
                residual[row]+=weight*dense[i][j]*slots[j].expand(local_state);
                slots[j].trial([&](PetscInt col,double scale) {
                    action[row]+=weight*dense[i][j]*scale*direction[col];
                });
            }
        });
    }
    // First three physical rows of A*x and A*T*v respectively:
    // (33.5,84,72.5), (6.25,28,28.75). Trace virtual work is 17.
    check(comm,valid&&residual[0]==51.625&&residual[1]==138.375&&
          action[0]==13.4375&&action[1]==49.5625&&force[0]==2&&force[1]==5&&
          force[0]*direction[0]+force[1]*direction[1]==17,
          "Weighted trace expansion, projection or chain rule failed");
}

void verify_distributed_trace(MPI_Comm comm,int rank,int size) {
    // Each slave interpolates its owner and the next rank in a ring.
    // The transpose therefore receives a contribution from the previous rank.
    const PetscInt next=(rank+1)%size;
    const int previous=(rank+size-1)%size;
    ReducedLayout layout;
    layout.algebra.owned=1;
    layout.interface_nodes={true};
    layout.global={-1};
    layout.local={-1};
    layout.weighted_slots={1};
    layout.weighted.resize(1);
    auto& stencil=layout.weighted.front();
    stencil.count=2;
    stencil.terms[0]={rank,0,.75};
    stencil.terms[1]={next,1,.25};
    const auto trace=layout.slot(0,1.);
    check(comm,layout.needs_ghost(0),"Remote trace master classified as owned");

    PetscOwner<Vec,VecDestroy> values,forces;
    EONSIM_PETSC(VecCreateGhost(comm,1,size,1,&next,values.put()));
    EONSIM_PETSC(VecCreateMPI(comm,1,size,forces.put()));
    std::vector<double> local(2);
    for(double scale:{1.,-2.}) {
        EONSIM_PETSC(VecSet(values.get(),scale*(rank+1)));
        EONSIM_PETSC(VecGhostUpdateBegin(values.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecGhostUpdateEnd(values.get(),INSERT_VALUES,SCATTER_FORWARD));
        Vec form=nullptr;
        const PetscScalar* data=nullptr;
        EONSIM_PETSC(VecGhostGetLocalForm(values.get(),&form));
        EONSIM_PETSC(VecGetArrayRead(form,&data));
        for(int i=0;i<2;++i) local[i]=PetscRealPart(data[i]);
        EONSIM_PETSC(VecRestoreArrayRead(form,&data));
        EONSIM_PETSC(VecGhostRestoreLocalForm(values.get(),&form));
        const double velocity=trace.expand(local);
        const double load=rank+2.;
        EONSIM_PETSC(VecSet(forces.get(),0.));
        trace.test([&](PetscInt row,double weight) {
            EONSIM_PETSC(VecSetValue(forces.get(),row,weight*load,ADD_VALUES));
        });
        EONSIM_PETSC(VecAssemblyBegin(forces.get()));
        EONSIM_PETSC(VecAssemblyEnd(forces.get()));
        PetscScalar owned{};
        const PetscInt row=rank;
        EONSIM_PETSC(VecGetValues(forces.get(),1,&row,&owned));
        PetscScalar work{};
        EONSIM_PETSC(VecDot(values.get(),forces.get(),&work));
        const double power=velocity*load;
        double total=0.;
        const int status=MPI_Allreduce(&power,&total,1,MPI_DOUBLE,MPI_SUM,comm);
        check(comm,status==MPI_SUCCESS&&velocity==scale*(3*(rank+1)+next+1)/4.&&
              owned==(3*(rank+2)+previous+2)/4.&&work==total,
              "Distributed trace ghost refresh, transpose or virtual work mismatch");
    }
}

// A=2, B=3, C=-1, D=5. With r=(4,11), y=2 and p=(11+y)/6.5=2.
// FULL returns (-1,2), LOWER (2,2). Their original velocity defects are 0 and 6.
void verify_factor_actions() {
    struct Response { double inverse; int calls=0; };
    for(auto kind:{PC_FIELDSPLIT_SCHUR_FACT_FULL,PC_FIELDSPLIT_SCHUR_FACT_LOWER}) {
        Response velocity{.5},pressure{1./6.5};
        PetscOwner<Mat,MatDestroy> matrix;
        EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,2,2,2,nullptr,matrix.put()));
        const PetscInt rows[]={0,1};
        const PetscScalar values[]={2,3,-1,5};
        EONSIM_PETSC(MatSetValues(matrix.get(),2,rows,2,rows,values,INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        PetscOwner<PC,PCDestroy> split;
        EONSIM_PETSC(PCCreate(PETSC_COMM_SELF,split.put()));
        PC pc=split.get();
        EONSIM_PETSC(PCSetOperators(pc,matrix.get(),matrix.get()));
        EONSIM_PETSC(PCSetType(pc,PCFIELDSPLIT));
        EONSIM_PETSC(PCFieldSplitSetType(pc,PC_COMPOSITE_SCHUR));
        EONSIM_PETSC(PCFieldSplitSetSchurFactType(pc,kind));
        EONSIM_PETSC(PCFieldSplitSetSchurPre(pc,PC_FIELDSPLIT_SCHUR_PRE_A11,nullptr));
        for(PetscInt i:rows) {
            PetscOwner<IS,ISDestroy> field;
            EONSIM_PETSC(ISCreateStride(PETSC_COMM_SELF,1,i,1,field.put()));
            EONSIM_PETSC(PCFieldSplitSetIS(pc,i?"pressure":"velocity",field.get()));
        }
        EONSIM_PETSC(PCSetUp(pc));
        auto bind=[](KSP ksp,Response& data) {
            PC child;
            EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
            EONSIM_PETSC(KSPGetPC(ksp,&child));
            EONSIM_PETSC(PCSetType(child,PCSHELL));
            EONSIM_PETSC(PCShellSetContext(child,&data));
            EONSIM_PETSC(PCShellSetApply(child,[](PC self,Vec x,Vec y)->PetscErrorCode {
                void* raw=nullptr;
                PetscCall(PCShellGetContext(self,&raw));
                auto& response=*static_cast<Response*>(raw);
                ++response.calls;
                PetscCall(VecCopy(x,y));
                return VecScale(y,response.inverse);
            }));
        };
        configure_schur_subsolvers(PETSC_COMM_SELF,pc,[&](KSP k){bind(k,velocity);},
                                    [&](KSP k){bind(k,pressure);});
        PetscOwner<Vec,VecDestroy> rhs,result;
        EONSIM_PETSC(MatCreateVecs(matrix.get(),result.put(),rhs.put()));
        const PetscScalar input[]={4,11};
        EONSIM_PETSC(VecSetValues(rhs.get(),2,rows,input,INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(rhs.get()));
        EONSIM_PETSC(VecAssemblyEnd(rhs.get()));
        EONSIM_PETSC(PCApply(pc,rhs.get(),result.get()));
        PetscScalar out[2]{};
        EONSIM_PETSC(VecGetValues(result.get(),2,rows,out));
        const bool full=kind==PC_FIELDSPLIT_SCHUR_FACT_FULL;
        check(PETSC_COMM_SELF,velocity.calls==(full?2:1)&&pressure.calls==1&&
              std::abs(out[0]-(full?-1.:2.))<1e-12&&std::abs(out[1]-2.)<1e-12,
              "Wrong Schur factor action or response count");
    }
}

// Force repeated numerical setup on the same shell. Compare each response
// against a newly constructed shell, including after a rank-local opt-out.
void verify_ras_scratch(MPI_Comm comm,int rank) {
    ScopedOptions options;
    options.set("-scratch_ras_pc_asm_blocks","8");
    options.set("-scratch_ras_pc_asm_overlap","1");
    options.set("-scratch_ras_sub_pc_type","lu");
    PetscOwner<Mat,MatDestroy> a;
    constexpr PetscInt n=128;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,n,n,5,nullptr,5,nullptr,a.put()));
    PcBlock block;
    block.name="solid";
    block.global=n;
    block.solid_modes=4;
    PetscInt end;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&block.begin,&end));
    for(PetscInt i=block.begin;i<end;++i) {
        block.root_rows.push_back(i);
        block.solid_candidates.push_back({1.,0.,0.,0.,0.,0.});
        for(PetscInt j=std::max(PetscInt(0),i-2);j<=std::min(n-1,i+2);++j)
            EONSIM_PETSC(MatSetValue(a.get(),i,j,i==j?5.+0.01*i:-1.,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<Vec,VecDestroy> rhs,x,y;
    EONSIM_PETSC(MatCreateVecs(a.get(),rhs.put(),x.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),y.put()));
    EONSIM_PETSC(VecSet(rhs.get(),1.));
    auto make=[&](bool retain) {
        ScopedOptions policy;
        policy.set("-solid_ras_retain_vectors",retain?"true":"false");
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),"scratch_"));
        configure_pc_plan(comm,solver.get(),a.get(),block);
        return solver;
    };
    auto apply=[&](KSP solver,Vec output) {
        EONSIM_PETSC(KSPSetOperators(solver,a.get(),a.get()));
        EONSIM_PETSC(KSPSetUp(solver));
        PC pc;
        EONSIM_PETSC(KSPGetPC(solver,&pc));
        EONSIM_PETSC(PCApply(pc,rhs.get(),output));
    };
    for(bool veto:{false,true}) {
        auto held=make(!veto||rank!=0);
        for(double shift:{0.,0.75,-0.25}) {
            EONSIM_PETSC(MatShift(a.get(),shift));
            auto fresh=make(false);
            apply(held.get(),x.get());
            apply(fresh.get(),y.get());
            PetscReal error,norm;
            EONSIM_PETSC(VecNorm(y.get(),NORM_2,&norm));
            EONSIM_PETSC(VecAXPY(x.get(),-1.,y.get()));
            EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
            check(comm,norm>0.&&error<=1e-11*norm,"rigid RAS refresh changed the action");
        }
    }
}


// Exercise the shell without a mesh, time integration or an outer solve.
// The upper and lower diagonals differ so L=A^T Z cannot be replaced by AZ.
void verify_balanced_solid(MPI_Comm comm,int rank,int size) {
    constexpr PetscInt n=23;
    const int owners=size==1?1:size-1;
    const PetscInt local=rank<owners?n/owners+(rank<n%owners):0;
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,local,local,n,n,3,nullptr,3,nullptr,a.put()));
    PcBlock block;
    block.name="solid";
    block.global=n;
    block.solid_modes=5;
    block.requires_unscaled_parent=true;
    PetscInt end;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&block.begin,&end));
    for(PetscInt i=block.begin;i<end;++i) {
        block.root_rows.push_back(i);
        const double t=double(i)/n;
        block.solid_candidates.push_back({1.,t,2.*t,0.,0.,0.});
        EONSIM_PETSC(MatSetValue(a.get(),i,i,3.+t,INSERT_VALUES));
        if(i) EONSIM_PETSC(MatSetValue(a.get(),i,i-1,-.6,INSERT_VALUES));
        if(i+1<n) EONSIM_PETSC(MatSetValue(a.get(),i,i+1,-1.1,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<Vec,VecDestroy> rhs,x,y,v,az;
    EONSIM_PETSC(MatCreateVecs(a.get(),rhs.put(),x.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),y.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),v.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),az.put()));
    auto make=[&](bool packed,int limit,bool hypre=false,bool schwarz=false,bool compact=false) {
        ScopedOptions options;
        options.set("-balance_test_balanced_pc_type",schwarz?"asm":hypre?"hypre":"jacobi");
        options.set("-balance_test_balanced_max_modes",std::to_string(limit));
        options.set("-balance_test_balanced_packed",packed?"true":"false");
        options.set("-balance_test_balanced_compact",compact?"true":"false");
        PetscOwner<KSP,KSPDestroy> ksp;
        EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"balance_test_"));
        configure_pc_plan(comm,ksp.get(),a.get(),block);
        return ksp;
    };
    {
        ScopedOptions asm_options;
        asm_options.set("-balance_test_balanced_pc_type","asm");
        asm_options.set("-balance_test_balanced_sub_ksp_type","preonly");
        asm_options.set("-balance_test_balanced_sub_pc_type","ilu");
        bool rejected=false;
        try { (void)pc_detail::balanced_options(comm,"balance_test_"); }
        catch(const std::runtime_error&) { rejected=true; }
        check(comm,rejected,"packed ASM accepted an unqualified subsolver");
    }
    {
        bool rejected=false;
        try { auto invalid=make(false,4,false,false,true); }
        catch(const std::runtime_error&) { rejected=true; }
        check(comm,rejected,"compact kernel requires the packed action");
        if(size>1) {
            rejected=false;
            try { auto invalid=make(true,4,false,false,rank==0); }
            catch(const std::runtime_error&) { rejected=true; }
            check(comm,rejected,"inconsistent compact selection was accepted");
        }
        PetscScalar p[37]{},q[37]{};
        long double dot=0;
        for(int i=0;i<=37;++i) {
            const auto computed=pc_detail::balanced::compensated_dot(p,q,i);
            check(comm,std::abs(computed-dot)<1.e-13L,"compensated moment tail mismatch");
            if(i<37) {
                p[i]=std::sin(.7*i); q[i]=std::cos(.37*i);
                dot+=static_cast<long double>(p[i])*q[i];
            }
        }
    }
    for(int limit:{0,1,25}) {
        bool rejected=false;
        try { auto invalid=make(true,limit); } catch(const std::runtime_error&) { rejected=true; }
        check(comm,rejected,"balanced solid accepted invalid cap");
    }
    if(size>1) {
        bool rejected=false;
        try { auto invalid=make(rank==0,4); } catch(const std::runtime_error&) { rejected=true; }
        check(comm,rejected,"balanced solid accepted inconsistent mode");
    }
    {
        ScopedOptions adaptive;
        adaptive.set("-balance_test_balanced_pc_hypre_boomeramg_tol","0.01");
        bool rejected=false;
        try { auto invalid=make(true,4,true); } catch(const std::runtime_error&) { rejected=true; }
        check(comm,rejected,"packed solid accepted adaptive base");
    }
    std::vector<std::pair<int,bool>> configurations={{2,false},{3,false},{6,false}};
#if defined(PETSC_HAVE_HYPRE)
    // Include the production base PC without imposing empty-owner support
    // on a third-party coarsener. The Jacobi checks retain empty owners.
    if(size==1) configurations.emplace_back(2,true);
#endif
    // For one subdomain ASM/LU is exact. Only the two independent
    // rigid seeds survive, so cap the test there.
    if(size==1) configurations.emplace_back(-2,false);
    for(bool compact:{false,true}) for(const auto& configuration:configurations) {
        const bool schwarz=configuration.first<0;
        ScopedOptions asm_options;
        if(schwarz) {
            asm_options.set("-balance_test_balanced_sub_ksp_type","preonly");
            asm_options.set("-balance_test_balanced_sub_pc_type","lu");
            asm_options.set("-balance_test_balanced_pc_asm_overlap","1");
        }
        const int limit=std::abs(configuration.first);
        auto packed=make(true,limit,configuration.second,schwarz,compact),direct=make(false,limit,configuration.second,schwarz);
        PetscInt previous=0;
        for(double shift:{0.,.35}) {
            if(shift) EONSIM_PETSC(MatShift(a.get(),shift));
            auto prepare=[&](KSP ksp) {
                EONSIM_PETSC(KSPSetOperators(ksp,a.get(),a.get()));
                EONSIM_PETSC(KSPSetUp(ksp));
                PC pc=nullptr;
                EONSIM_PETSC(KSPGetPC(ksp,&pc));
                return pc;
            };
            const auto pc=prepare(packed.get()),ref=prepare(direct.get());
            pc_detail::balanced::State* s=nullptr;
            EONSIM_PETSC(PCShellGetContext(pc,&s));
            check(comm,s&&s->ready&&s->generation>previous&&s->dim==limit,
                  "balanced solid lost its cap, rank filtering or refresh");
            check(comm,s->closed>=0&&s->closed<s->dim,"invalid balanced prefix");
            if(!compact||limit<=3) check(comm,s->closed==0,"wrongly pruned an incomplete level");
            if(compact&&limit==6&&!configuration.second)
                check(comm,s->closed==4,"expected two complete Jacobi error levels");
            previous=s->generation;
            // Both coarse identities and packed/direct equality for every column.
            for(int j=0;j<s->dim;++j) {
                EONSIM_PETSC(MatMult(a.get(),s->z[j],az.get()));
                EONSIM_PETSC(PCApply(pc,az.get(),x.get()));
                EONSIM_PETSC(VecAXPY(x.get(),-1.,s->z[j]));
                PetscReal error;
                EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
                check(comm,error<2.e-11,"balanced solid M A Z != Z");
            }
            for(PetscInt j=0;j<n;++j) {
                EONSIM_PETSC(VecSet(rhs.get(),0.));
                if(j>=block.begin&&j<end) EONSIM_PETSC(VecSetValue(rhs.get(),j,1.,INSERT_VALUES));
                EONSIM_PETSC(VecAssemblyBegin(rhs.get()));
                EONSIM_PETSC(VecAssemblyEnd(rhs.get()));
                EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
                EONSIM_PETSC(PCApply(ref,rhs.get(),y.get()));
                EONSIM_PETSC(MatMult(a.get(),x.get(),v.get()));
                EONSIM_PETSC(VecAXPY(v.get(),-1.,rhs.get()));
                PetscScalar moments[pc_detail::BalancedOptions::cap];
                EONSIM_PETSC(VecMDot(v.get(),s->dim,s->z,moments));
                for(int i=0;i<s->dim;++i)
                    check(comm,std::abs(moments[i])<2.e-11,"balanced solid Z^T A M != Z^T");
                EONSIM_PETSC(VecAXPY(x.get(),-1.,y.get()));
                PetscReal error;
                EONSIM_PETSC(VecNorm(x.get(),NORM_2,&error));
                check(comm,error<2.e-11,"balanced packed and direct actions differ");
            }
        }
    }
}

// Test the pressure action without the surrounding fluid factorization.
void verify_projection(MPI_Comm comm,bool enrich,bool adjoint=false) {
    int rank=0,size=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,4,4,PETSC_DECIDE,PETSC_DECIDE,3,nullptr,2,nullptr,a.put()));
    for(PetscInt i=4*rank;i<4*(rank+1);++i) {
        EONSIM_PETSC(MatSetValue(a.get(),i,i,4.,INSERT_VALUES));
        if(i) EONSIM_PETSC(MatSetValue(a.get(),i,i-1,-1.,INSERT_VALUES));
        if(i+1<4*size) EONSIM_PETSC(MatSetValue(a.get(),i,i+1,-.5,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<Vec,VecDestroy> b,x,r;
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),b.put()));
    EONSIM_PETSC(VecDuplicate(b.get(),r.put()));
    EONSIM_PETSC(VecSet(b.get(),1.+rank));
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetType(ksp.get(),KSPPREONLY));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
    PC pc;
    EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
    EONSIM_PETSC(PCSetType(pc,PCASM));
    EONSIM_PETSC(PCASMSetOverlap(pc,0));
    EONSIM_PETSC(PCASMSetTotalSubdomains(pc,2*size,nullptr,nullptr));
    PcSchurUpdates updates;
    pc_detail::bind_pressure_projection(comm,ksp.get(),updates);
    check(comm,updates.refreshers.empty(),"disabled projection registered a refresh");
    if(size>1) {
        ScopedOptions mixed;
        if(rank) mixed.set("-nodal_pressure_projection","true");
        bool rejected=false;
        try {pc_detail::bind_pressure_projection(comm,ksp.get(),updates);}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected&&updates.refreshers.empty(),"rank veto ignored");
    }
    ScopedOptions enable;
    enable.set("-nodal_pressure_projection","true");
    if(adjoint&&size>1) {
        ScopedOptions mixed;
        if(!rank) mixed.set("-nodal_pressure_adjoint_projection","true");
        bool rejected=false;
        try { pc_detail::bind_pressure_projection(comm,ksp.get(),updates); }
        catch(const std::runtime_error&) { rejected=true; }
        check(comm,rejected&&updates.refreshers.empty(),"adjoint option veto ignored");
    }
    if(adjoint) enable.set("-nodal_pressure_adjoint_projection","true");
    if(enrich) enable.set("-nodal_pressure_enrich","true");
    pc_detail::bind_pressure_projection(comm,ksp.get(),updates);
    for(int step=0;step<2;++step) {
        if(step) {
            EONSIM_PETSC(MatShift(a.get(),2.));
            updates.refresh(a.get());
        }
        EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
        EONSIM_PETSC(MatMult(a.get(),x.get(),r.get()));
        EONSIM_PETSC(VecAXPY(r.get(),-1.,b.get()));
        const PetscScalar* data;
        EONSIM_PETSC(VecGetArrayRead(r.get(),&data));
        const auto moment=data[0]+data[1]+data[2]+data[3];
        EONSIM_PETSC(VecRestoreArrayRead(r.get(),&data));
        check(comm,PetscAbsScalar(moment)<1.e-11,"pressure moment not eliminated");
    }
    if(adjoint) {
        // A zero right hand side after nonzero solves must not retain moments.
        EONSIM_PETSC(VecSet(b.get(),0.));
        EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
        PetscReal norm=0.;
        EONSIM_PETSC(VecNorm(x.get(),NORM_2,&norm));
        check(comm,norm==0.,"stale pressure moments");
        EONSIM_PETSC(VecSet(b.get(),1.+rank));
    }
    if(adjoint&&enrich) {
        // Weak coupling gives nonzero smoothed columns, but their energy
        // is quadratic in the coupling. Reject before publishing this LU.
        PetscOwner<Mat,MatDestroy> saved;
        EONSIM_PETSC(MatDuplicate(a.get(),MAT_COPY_VALUES,saved.put()));
        EONSIM_PETSC(MatScale(a.get(),1.e-6));
        EONSIM_PETSC(MatShift(a.get(),1.));
        updates.refresh(a.get());
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        const auto error=KSPSolve(ksp.get(),b.get(),x.get());
        EONSIM_PETSC(PetscPopErrorHandler());
        check(comm,error==PETSC_ERR_MAT_LU_ZRPVT,"weak enrichment accepted");
        EONSIM_PETSC(MatCopy(saved.get(),a.get(),SAME_NONZERO_PATTERN));
        updates.refresh(a.get());
        EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
        EONSIM_PETSC(MatMult(a.get(),x.get(),r.get()));
        EONSIM_PETSC(VecAXPY(r.get(),-1.,b.get()));
        PetscScalar sum=0.;
        EONSIM_PETSC(VecSum(r.get(),&sum));
        check(comm,PetscAbsScalar(sum)<1.e-10,"failed pressure generation reused");
    }
    if(enrich) {
        // Exact block solves of the identity annihilate every smoothed column.
        EONSIM_PETSC(MatZeroEntries(a.get()));
        EONSIM_PETSC(MatShift(a.get(),1.));
        updates.refresh(a.get());
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        const auto error=KSPSolve(ksp.get(),b.get(),x.get());
        EONSIM_PETSC(PetscPopErrorHandler());
        check(comm,error==PETSC_ERR_MAT_LU_ZRPVT,"degenerate enrichment accepted");
    }
}
// Compare the packed / fused code to literal compositions formed with the
// original nonsymmetric operator. At four ranks two own no structural rows.
void verify_physical_coarse(MPI_Comm comm,int rank,int size) {
    using namespace pc_detail::solid_coarse;
    const PetscInt n=15,owned=size==1?n:rank==0?8:rank==1?n-8:0;
    PcBlock block;
    block.name="solid";
    block.global=n;
    block.solid_modes=7;
    Matrix a;
    EONSIM_PETSC(MatCreateAIJ(comm,owned,owned,n,n,owned,nullptr,n-owned,nullptr,a.put()));
    PetscInt end;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&block.begin,&end));
    for(PetscInt i=block.begin;i<end;++i) {
        block.root_rows.push_back(i);
        std::array<double,6> q{};
        q[i%3]=1.;
        block.solid_candidates.push_back(q);
        block.solid_interface.push_back(i>=6);
        const double t=i/3;
        block.velocity_reference_coordinates.push_back({t,std::sin(t),std::cos(t)});
        for(PetscInt j=0;j<n;++j)
            EONSIM_PETSC(MatSetValue(a.get(),i,j,i==j?5.+.2*i:.01*i-.02*j,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    Vector b,x,oracle,tmp,delta,diagonal;
    EONSIM_PETSC(MatCreateVecs(a.get(),b.put(),x.put()));
    for(auto v:{&oracle,&tmp,&delta,&diagonal}) EONSIM_PETSC(VecDuplicate(x.get(),v->put()));
    EONSIM_PETSC(VecSet(b.get(),1.));
    for(int variant=0;variant<7;++variant) {
        ScopedOptions controls;
        controls.set("-two_pc_type","jacobi");
        controls.set("-eon_solid_coarse_type",variant==0?"additive":variant==1?"post":"balanced");
        controls.set("-eon_solid_coarse_packed",variant==2?"false":"true");
        controls.set("-eon_solid_coarse_modes",variant==4?"history":variant==5?"trace":variant==3?"rigid":"geometry");
        controls.set("-eon_solid_coarse_rank","8");
        controls.set("-eon_solid_coarse_refresh",variant==4?"periodic":"drift");
        controls.set("-eon_solid_coarse_threshold","0.01");
        if(variant==6) {
            controls.set("-eon_solid_coarse_adaptive","true");
            controls.set("-eon_solid_coarse_defect_energy","0.9");
            controls.set("-eon_solid_coarse_defect_floor","1e-7");
        }
        PetscOwner<KSP,KSPDestroy> ksp;
        EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"two_"));
        EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
        configure(comm,ksp.get(),pc,block,false);
        EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
        for(int step=0;step<3;++step) {
            if(step) EONSIM_PETSC(MatScale(a.get(),step==1?1.+1.e-8:1.1));
            EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
            EONSIM_PETSC(KSPSetUp(ksp.get()));
            EONSIM_PETSC(PCApply(pc,b.get(),x.get()));
            auto* s=borrow(ksp.get());
            check(comm,s&&s->dim>0&&s->dim<=8&&s->fused==(variant>=3)&&
                s->builds==(variant==4?step+1:step==2?2:1),"invalid solid coarse rank, fusion or drift refresh");
            if(variant==4&&step>0) check(comm,s->dim==1,"did not retain unique historical response");
            if(variant==6) check(comm,s->pool>s->dim&&s->defect_max>0.&&s->defect_coverage>=.9,
                                 "adaptive solid rank or defect coverage is inconsistent");
            if(step==1&&variant!=4) continue; // projected operator deliberately retained
            auto project=[&](Vec rhs,Vec y) {
                double moments[cap]{};
                EONSIM_PETSC(VecMDot(rhs,s->dim,s->z,moments));
                EONSIM_PETSC(s->solve(moments,1));
                EONSIM_PETSC(VecSet(y,0.));
                EONSIM_PETSC(VecMAXPY(y,s->dim,moments,s->z));
            };
            EONSIM_PETSC(MatGetDiagonal(a.get(),diagonal.get()));
            EONSIM_PETSC(VecCopy(b.get(),tmp.get()));
            if(variant>=2) {
                project(b.get(),delta.get());
                EONSIM_PETSC(MatMult(a.get(),delta.get(),tmp.get()));
                EONSIM_PETSC(VecAYPX(tmp.get(),-1.,b.get()));
            }
            EONSIM_PETSC(VecPointwiseDivide(oracle.get(),tmp.get(),diagonal.get()));
            if(variant!=0) {
                EONSIM_PETSC(MatMult(a.get(),oracle.get(),tmp.get()));
                EONSIM_PETSC(VecAYPX(tmp.get(),-1.,b.get()));
            }
            project(tmp.get(),delta.get());
            EONSIM_PETSC(VecAXPY(oracle.get(),1.,delta.get()));
            EONSIM_PETSC(VecAXPY(oracle.get(),-1.,x.get()));
            double error=0.;
            EONSIM_PETSC(VecNorm(oracle.get(),NORM_2,&error));
            check(comm,error<1.e-10,"physical coarse action disagrees with literal two-level formula");
            if(variant!=0) {
                EONSIM_PETSC(MatMult(a.get(),x.get(),tmp.get()));
                EONSIM_PETSC(VecAYPX(tmp.get(),-1.,b.get()));
                double inner[cap]{};
                EONSIM_PETSC(VecMDot(tmp.get(),s->dim,s->z,inner));
                for(int j=0;j<s->dim;++j)
                    check(comm,std::abs(inner[j])<1.e-10,"solid residual not orthogonal to coarse space");
            }
        }
    }
    // Compact sweeps lazily set up the solid PC between the outer 0 and
    // first positive monitors. Distinguish a new solve from a restart.
    for(auto policy:{Policy::growth,Policy::work}) {
        State state;
        state.options.policy=policy;
        state.comm=comm;
        state.generation=2;
        state.rebuild_seconds=.1;
        state.window=std::make_shared<Window>();
        state.window->sample(0,1.);
        state.window->sample(4,1.4);
        state.window->sample(6,1.6);
        state.window->sample(0,2.);
        bool rebuild=false;
        EONSIM_PETSC(state.refresh_needed(a.get(),rebuild));
        check(comm,!rebuild&&state.reference_iterations==6.,"incorrect outer reference window");
        const double base=state.window->last;
        state.window->sample(6,base+.6);
        state.window->sample(10,base+1.);
        EONSIM_PETSC(state.refresh_needed(a.get(),rebuild));
        check(comm,rebuild,"iteration or work trigger ignored a sustained deterioration");
    }
    {
        State state;
        state.comm=comm;
        state.global=n;
        state.rows=owned;
        EONSIM_PETSC(VecDuplicate(b.get(),state.buffer.put()));
        state.dim=2;
        EONSIM_PETSC(VecCopy(b.get(),tmp.get()));
        state.z[0]=b.get();
        state.z[1]=tmp.get();
        EONSIM_PETSC(state.factor(a.get()));
        check(comm,!state.dim,"rank-deficient structure projection did not fall back");
    }
    // With S_ii=4 and trial columns e0,e1, the defect has right singular
    // vectors (e0 +/- e1)/sqrt(2) and squared singular values 4.5/16, .5/16.
    // Swap the difficult direction without changing the sparsity pattern.
    {
        State state;
        state.comm=comm;
        state.global=n;
        state.rows=owned;
        state.options.adaptive=PETSC_TRUE;
        state.options.defect_energy=.85;
        EONSIM_PETSC(VecDuplicate(b.get(),state.buffer.put()));
        EONSIM_PETSC(PCCreate(comm,state.local.put()));
        EONSIM_PETSC(PCSetType(state.local.get(),PCJACOBI));
        for(int k=0;k<3;++k) {
            const double sign=k==0?1.:-1.;
            EONSIM_PETSC(MatZeroEntries(a.get()));
            for(PetscInt i=block.begin;i<end;++i) {
                EONSIM_PETSC(MatSetValue(a.get(),i,i,4.,INSERT_VALUES));
                if(i==2||i==3) {
                    EONSIM_PETSC(MatSetValue(a.get(),i,0,i==2?1.5:-.5,INSERT_VALUES));
                    EONSIM_PETSC(MatSetValue(a.get(),i,1,sign*(i==2?1.5:.5),INSERT_VALUES));
                }
            }
            EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(PCSetOperators(state.local.get(),a.get(),a.get()));
            EONSIM_PETSC(PCSetUp(state.local.get()));
            state.dim=2;
            state.z[0]=x.get();
            state.z[1]=tmp.get();
            for(int j=0;j<2;++j) {
                EONSIM_PETSC(VecSet(state.z[j],0.));
                if(!rank) EONSIM_PETSC(VecSetValue(state.z[j],j,1.,INSERT_VALUES));
                EONSIM_PETSC(VecAssemblyBegin(state.z[j]));
                EONSIM_PETSC(VecAssemblyEnd(state.z[j]));
            }
            EONSIM_PETSC(VecWAXPY(oracle.get(),sign,tmp.get(),x.get()));
            if(k==2) state.options.defect_floor=1.;
            EONSIM_PETSC(state.factor(a.get()));
            if(k==2) {
                check(comm,!state.dim&&std::string(state.reason)=="defect_below_floor",
                      "exactly screened solid pool did not revert to local action");
            } else {
                double dot=0.;
                EONSIM_PETSC(VecDot(state.z[0],oracle.get(),&dot));
                check(comm,state.dim==1&&std::abs(std::abs(dot)-std::sqrt(2.))<1.e-12&&
                        std::abs(state.defect_max-std::sqrt(4.5/16.))<1.e-12&&
                        std::abs(state.defect_coverage-.9)<1.e-12,
                      "solid selection missed the leading right singular direction");
            }
        }
    }
    {
        ScopedOptions controls;
        controls.set("-fieldsplit_solid_pc_type","asm");
        controls.set("-fieldsplit_solid_pc_asm_overlap","2");
        controls.set("-fieldsplit_solid_sub_ksp_type","preonly");
        controls.set("-fieldsplit_solid_sub_pc_type","icc");
        controls.set("-fieldsplit_solid_sub_pc_factor_levels","3");
        controls.set("-fieldsplit_solid_sub_pc_factor_mat_ordering_type","rcm");
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
        controls.set("-fieldsplit_solid_sub_pc_factor_mat_solver_type","eon_icc");
        controls.set("-eon_icc_tiles","true");
        controls.set("-eon_icc_compact","true");
#endif
        controls.set("-eon_solid_coarse_adaptive","true");
        controls.set("-eon_solid_coarse_rank","8");
        controls.set("-eon_solid_coarse_refresh","frozen");
        check_adaptive_asm(comm);
    }
    for(auto option:{"-eon_solid_coarse_defect_energy","-eon_solid_coarse_defect_floor"}) {
        ScopedOptions bad;
        bad.set("-eon_solid_coarse_adaptive","true");
        bad.set(option,"-0.01");
        bool rejected=false;
        try { (void)read_options(comm,"two_"); } catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"invalid adaptive solid threshold accepted");
    }
    ScopedOptions invalid;
    invalid.set("-eon_solid_coarse_rank",size==1?"65":rank?"6":"7");
    bool caught=false;
    try { (void)read_options(comm,"two_"); } catch(const std::runtime_error&) {caught=true;}
    check(comm,caught,"invalid or inconsistent solid rank accepted");
}

// Check the space PETSc actually sees, including the distinct Schur P.
void check_field_space(MPI_Comm comm,KSP solver,const AlgebraLayout& layout,const PcBlock& block,
                       int expected,bool collapsed) {
    Mat a=nullptr,p=nullptr; EONSIM_PETSC(KSPGetOperators(solver,&a,&p));
    MatNullSpace space=nullptr,exact=nullptr;
    EONSIM_PETSC(MatGetNearNullSpace(p,&space));
    MatNullSpace on_a=nullptr;
    EONSIM_PETSC(MatGetNearNullSpace(a,&on_a));
    EONSIM_PETSC(MatGetNullSpace(p,&exact));
    check(comm,space&&space==on_a&&!exact,
          ("Missing near space or unexpected exact nullspace on "+block.name).c_str());
    PetscInt n=0; const Vec* vectors=nullptr; PetscBool constant=PETSC_FALSE;
    EONSIM_PETSC(MatNullSpaceGetVecs(space,&constant,&n,&vectors));
    check(comm,!constant&&n==expected,"Wrong FSI near-mode rank");
    bool good=true;
    for(int i=0;i<n;++i) for(int j=0;j<=i;++j) {
        PetscScalar dot=0;
        EONSIM_PETSC(VecDot(vectors[i],vectors[j],&dot));
        good=good&&std::abs(dot-(i==j?1.:0.))<1.e-12;
    }
    // Independently form translations and e_axis cross x about the world origin.
    PetscOwner<Vec,VecDestroy> trial;
    EONSIM_PETSC(MatCreateVecs(p,trial.put(),nullptr));
    for(int j=0;j<(collapsed?3:expected);++j) {
        PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArray(trial.get(),&values));
        for(std::size_t i=0;i<block.root_rows.size();++i) {
            const auto k=block.root_rows[i]-layout.begin;
            const auto& key=layout.owned_semantics[k];
            const auto& x=layout.owned_reference_coordinates[k];
            const double rotation[3][3]={{0.,-x[2],x[1]},{x[2],0.,-x[0]},{-x[1],x[0],0.}};
            values[i]=key.kind==DofEntity::boundary?0.:
                j<3?double(j==key.component):rotation[j-3][key.component];
        }
        EONSIM_PETSC(VecRestoreArray(trial.get(),&values));
        EONSIM_PETSC(MatNullSpaceRemove(space,trial.get()));
        PetscReal norm=0.; EONSIM_PETSC(VecNorm(trial.get(),NORM_2,&norm));
        good=good&&norm<1.e-10;
    }
    check(comm,good,"Field basis is not orthonormal or does not span the physical modes");
}

void verify_fsi_field_spaces(MPI_Comm comm,int rank,int size) {
    using D=DofDomain; using Q=DofQuantity; using E=DofEntity;
    AlgebraLayout layout;
    // Nonconsecutive, permuted components and a pressure-free rank. Include
    // a WK3 port in the pressure IS so an indiscriminate all-ones vector fails.
    for(int i=0;i<8;++i) if(i%size==rank) {
        const std::array<double,3> x{{10.+(i&1),-3.+((i>>1)&1),.25*((i>>2)&1)}};
        const auto add=[&](D d,Q q,int c,E e=E::vertex) {
            layout.owned_semantics.push_back({i,d,q,e,static_cast<std::uint16_t>(c),0,1});
            layout.owned_reference_coordinates.push_back(x);
        };
        if(i%2==0) add(D::fluid,Q::pressure,0);
        for(auto c:{2,0,1}) {
            if(i!=1||c!=0) add(D::mesh,Q::displacement,c);
            if(i!=2||c!=1) add(D::solid,Q::velocity,c);
            if(i!=0||c!=2) add(D::fluid,Q::velocity,c);
        }
        if(i==0) add(D::fluid,Q::pressure,0,E::boundary);
    }
    layout.owned=static_cast<PetscInt>(layout.owned_semantics.size());
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,PETSC_DETERMINE,PETSC_DETERMINE,
                              3,nullptr,0,nullptr,matrix.put()));
    PetscInt end=0;
    EONSIM_PETSC(MatGetOwnershipRange(matrix.get(),&layout.begin,&end));
    EONSIM_PETSC(MatGetSize(matrix.get(),&layout.global,nullptr));
    std::map<std::pair<D,Q>,PetscInt> previous;
    for(PetscInt i=layout.begin;i<end;++i) {
        layout.local_to_global.push_back(i);
        EONSIM_PETSC(MatSetValue(matrix.get(),i,i,2.,INSERT_VALUES));
        // Nondiagonal field operators exercise actual GAMG setup. Keep
        // pressure diagonal, including ranks with no pressure vertices.
        const auto& key=layout.owned_semantics[i-layout.begin];
        if(key.quantity==Q::pressure) continue;
        const auto field=std::make_pair(key.domain,key.quantity);
        if(previous.count(field)) {
            EONSIM_PETSC(MatSetValue(matrix.get(),i,previous.at(field),-.1,INSERT_VALUES));
            EONSIM_PETSC(MatSetValue(matrix.get(),previous.at(field),i,-.1,INSERT_VALUES));
        }
        previous[field]=i;
    }
    EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
    const auto plain=make_pc_plan(comm,layout,"physics");
    check(comm,!plain.child("mesh").near_modes,"FSI near space must be opt-in");
    ScopedOptions options;
    options.set("-pc_plan_fsi_near_nullspace","true");
    for(int test=0;test<3;++test) {
        layout.ale_elasticity=test!=0;
        const bool collapsed=test==2;
        if(collapsed) for(auto& point:layout.owned_reference_coordinates) point={{1.,2.,3.}};
        const auto plan=make_pc_plan(comm,layout,"physics");
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(solver.get(),1.e-12,1.e-13,PETSC_DEFAULT,40));
        configure_pc_plan(comm,solver.get(),matrix.get(),plan);
        solve_exact(comm,solver.get(),matrix.get(),"fsi-field-modes");
        if(test==1) {
            EONSIM_PETSC(MatScale(matrix.get(),1.25));
            EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),matrix.get()));
            solve_exact(comm,solver.get(),matrix.get(),"fsi-field-modes-refresh");
        }
        const auto fluid=child_solver(comm,solver.get(),0);
        for(KSP child:{child_solver(comm,fluid,0,true),child_solver(comm,solver.get(),1),child_solver(comm,solver.get(),2)}) {
            PC pc=nullptr; PetscBool uses_gamg=PETSC_FALSE;
            EONSIM_PETSC(KSPGetPC(child,&pc));
            EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCGAMG,&uses_gamg));
            check(comm,uses_gamg,"Expected GAMG on the nondiagonal vector field");
        }
        const auto& f=plan.child("fluid");
        check_field_space(comm,child_solver(comm,fluid,0,true),layout,f.child("velocity"),3,false);
        check_field_space(comm,child_solver(comm,fluid,1,true),layout,f.child("pressure"),1,false);
        check_field_space(comm,child_solver(comm,solver.get(),1),layout,plan.child("solid"),collapsed?3:6,collapsed);
        check_field_space(comm,child_solver(comm,solver.get(),2),layout,plan.child("mesh"),test==1?6:3,collapsed);
    }
    if(size>1) {
        layout.ale_elasticity=rank!=0;
        bool mismatch=false;
        try { (void)make_pc_plan(comm,layout,"physics"); } catch(const std::runtime_error&) {mismatch=true;}
        check(comm,mismatch,"Rank-dependent ALE law was accepted");
        layout.ale_elasticity=true;
    }
    options.set("-pc_plan_rcr_ports","true");
    const auto bulk=make_pc_plan(comm,layout,"physics");
    check(comm,bulk.split(0).child("mesh").near_modes==6,"Lost ALE law in RCR bulk plan");
    if(!rank) layout.owned_reference_coordinates.clear();
    bool rejected=false;
    try { (void)make_pc_plan(comm,layout,"physics"); } catch(const std::runtime_error&) {rejected=true;}
    check(comm,rejected,"Missing rotation geometry was accepted");
    if(!rank) std::cout<<"FSI field near spaces passed on "<<size<<" rank(s)\n";
}

void run(MPI_Comm comm) {
    verify_projection(comm,false);
    verify_projection(comm,true);
    verify_projection(comm,false,true);
    verify_projection(comm,true,true);
    verify_factor_actions();
    int rank,size; MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    check(comm,size==1||size==2||size==4,"Expected 1/2/4 ranks");
    verify_fsi_field_spaces(comm,rank,size);
    verify_ras_scratch(comm,rank);
    verify_balanced_solid(comm,rank,size);
    verify_physical_coarse(comm,rank,size);
    verify_trace_elimination(comm,rank,size,false);
    verify_trace_elimination(comm,rank,size,true);
    verify_trace_elimination(comm,rank,size,true,true);
    eonsim::pc_detail::check_trace_regions(comm);
    eonsim::pc_detail::check_full_schur_reference(comm);
    check_trace_spectrum(comm);
    eonsim::verify_trace_history(comm);
    eonsim::verify_trace_woodbury(comm);
    verify_trace_response(comm,rank,size);
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_HAVE_HYPRE)
    verify_ale_compact(comm,size);
#endif
    verify_local_refresh(comm,rank,size);
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
    verify_frozen_ritz(comm,rank,size,false);
    verify_frozen_ritz(comm,rank,size,true);
#if defined(PETSC_HAVE_HPDDM)
    verify_gcro_seed(comm);
#endif
    if(size==1) verify_packed_icc(comm);
#endif
    PetscBool nodal_only=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_test_nodal_parent_scaling",&nodal_only,nullptr));
    if(nodal_only) {
        const auto layout=pc_test_layout(rank,size);
        auto matrix=pc_test_matrix(comm,layout);
        verify_nodal_schur(comm,layout,matrix.get());
        if(!rank) std::cout<<"Nodal parent scaling and Schur actions passed on "<<size<<" rank(s)\n";
        return;
    }
    char mode[32]{};
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_test_profile_switch",mode,sizeof(mode),nullptr));
    if(mode[0]) {
        verify_profile_switch(comm,rank,size,mode);
        return;
    }
    PetscBool io_change=PETSC_FALSE,io_final=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_test_profile_io_change",&io_change,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_test_profile_io_final",&io_final,nullptr));
    if(io_change||io_final) {
        verify_profile_write_failure(comm,rank,size,io_final);
        return;
    }
    verify_malformed_controls(comm,rank,size);
    verify_measured_coarse(comm,rank,size);
    verify_measured_options(comm,size);
    // G0A's nonsymmetric 5x5 oracle: W != K, nonzero lifting and shared alias.
    const double dense[5][5]={{2,1,-1,3,4},{5,6,2,0,1},{-2,4,7,1,-3},{9,8,6,5,2},{1,0,3,2,4}};
    verify_weighted_trace(comm,dense);
    if(size>1) verify_distributed_trace(comm,rank,size);
    const std::vector<ReducedSlot> mapping{{0,0,0,1,0},{1,1,1,1,0},{1,1,1,1,0},{1,1,-1,2,3},{-1,-1,-1,0,5}};
    const std::vector<double> q{1,2}; double residual[2]{},jac[2][2]{};
    for(int i=0;i<5;++i) {
        double ri=-(i+1);
        for(int j=0;j<5;++j) ri+=dense[i][j]*mapping[j].expand(q);
        if(mapping[i].test_row<0) continue;
        const auto row=mapping[i].test_row; residual[row]+=ri;
        for(int j=0;j<5;++j) if(mapping[j].column>=0)
            jac[row][mapping[j].column]+=dense[i][j]*mapping[j].trial_weight;
    }
    check(comm,residual[0]==42&&residual[1]==33&&jac[0][0]==2&&jac[0][1]==6&&jac[1][0]==3&&jac[1][1]==21,
          "Affine constraint/lifting oracle failed");
    auto l=pc_test_layout(rank,size);
    // Matrix and physical acceptance are identical across recipes. Diagonal
    // exact solution x_i=i+1 is independent of the PC-plan implementation.
    NonlinearSystem system(comm,l);
    std::vector<double> initial(l.owned,0);
    int failure=0;
    const auto assemble=[&](const std::vector<double>& x,Vec residual,Mat jacobian) {
        if(rank==size-1&&(failure==1||failure==2)) {
            EONSIM_PETSC(VecSetValue(residual,0,777,ADD_VALUES));
            if(failure==1) throw StepRejected("synthetic rejected trial");
            throw std::runtime_error("synthetic invalid callback");
        }
        for(PetscInt i=0;i<l.owned;++i) {
            const auto row=l.begin+i;
            EONSIM_PETSC(VecSetValue(residual,row,2*(x[i]-(row+1)),ADD_VALUES));
            if(jacobian) EONSIM_PETSC(MatSetValue(jacobian,row,row,(failure==3&&row==13)?0:2,ADD_VALUES));
        }
    };
    for(const std::string recipe:{"physics","quantity","hybrid","added_mass"}) {
        SolverConfig config;config.pc_recipe=recipe;
        auto solved=system.solve(config,initial,{}, {},assemble);
        bool good=true;
        for(PetscInt i=0;i<l.owned;++i) good=good&&std::abs(solved.values[i]-(l.begin+i+1))<1e-10;
        for(const auto& f:solved.field_residuals) good=good&&f.rms<=f.limit;
        check(comm,good,"Recipe changed exact solution or physical acceptance");
        if(recipe=="physics") {
            ScopedOptions runtime;
            runtime.set("-pc_plan_measured_coarse","true");
            system.solve(config,initial,{}, {},assemble);
            const auto prior=system.solve(config,initial,{}, {},assemble);
            check(comm,prior.solver_reused,"Measured workspace was not reusable");
            runtime.set("-fieldsplit_solid_mg_coarse_pc_type","jacobi");
            const auto explicit_solve=system.solve(config,initial,{}, {},assemble);
            check(comm,!explicit_solve.solver_reused&&explicit_solve.solver_generation==prior.solver_generation+1,
                  "Workspace retained measured policy after a same-value explicit option");
            check(comm,system.solve(config,initial,{}, {},assemble).solver_reused,
                  "Unchanged explicit options repeatedly invalidated the workspace");
        }
        for(int mode:{1,2}) {
            failure=mode;bool caught=false;
            try {system.solve(config,initial,{}, {},assemble);}
            catch(const StepRejected&) {caught=mode==1;}
            catch(const std::runtime_error&) {caught=mode==2;}
            check(comm,caught,"Callback failure category changed");
            failure=0;
            const auto restored=system.solve(config,initial,{}, {},assemble);
            bool same=initial==std::vector<double>(l.owned,0);
            for(PetscInt i=0;i<l.owned;++i) same=same&&std::abs(restored.values[i]-(l.begin+i+1))<1e-10;
            check(comm,same,"Failed callback polluted accepted state or next solve");
        }
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_max_it","0"));
        bool linear_failed=false;
        try {system.solve(config,initial,{}, {},assemble);}
        catch(const StepRejected&) {linear_failed=false;}
        catch(const std::runtime_error& e) {linear_failed=std::string(e.what()).find("Linear solver failure")!=std::string::npos;}
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-ksp_max_it"));
        check(comm,linear_failed,"Recipe hid linear nonconvergence");
        const std::string leaf=recipe=="physics"?"-fieldsplit_solid_":recipe=="quantity"?
            "-fieldsplit_velocity_fieldsplit_structure_":recipe=="added_mass"?
            "-fieldsplit_dynamics_fieldsplit_structure_":"-fieldsplit_dynamics_fieldsplit_velocity_fieldsplit_structure_";
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,(leaf+"pc_type").c_str(),"bjacobi"));
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,(leaf+"sub_pc_type").c_str(),"ilu"));
        failure=3;bool pc_failed=false,pc_exception=false;
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        try {system.solve(config,initial,{}, {},assemble);}
        catch(const StepRejected& e) {
            pc_exception=true; pc_failed=false;
            std::cerr<<"pc_test_failure_category rank="<<rank<<" recipe="<<recipe<<" step_rejected="<<e.what()<<'\n';
        }
        catch(const std::runtime_error& e) {
            pc_exception=true;
            pc_failed=std::string(e.what()).find("Linear solver failure")!=std::string::npos&&
                std::string(e.what()).find("DIVERGED_PC_FAILED")!=std::string::npos;
            if(!pc_failed) std::cerr<<"pc_test_failure_category rank="<<rank<<" recipe="<<recipe<<" error="<<e.what()<<'\n';
        }
        if(!pc_exception) std::cerr<<"pc_test_failure_category rank="<<rank<<" recipe="<<recipe<<" unexpectedly_accepted=1\n";
        EONSIM_PETSC(PetscPopErrorHandler());
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,(leaf+"pc_type").c_str()));
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,(leaf+"sub_pc_type").c_str()));
        check(comm,pc_failed,"Recipe did not diagnose local PC failure");
        failure=0;
        auto recovered=system.solve(config,initial,{}, {},assemble);
        bool same=initial==std::vector<double>(l.owned,0);
        for(PetscInt i=0;i<l.owned;++i) same=same&&std::abs(recovered.values[i]-(l.begin+i+1))<1e-10;
        check(comm,same,"PC failure polluted accepted state or recovery");
        const auto zero=[](const std::vector<double>&,Vec,Mat) {};
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_fieldsplit_type","additive"));
        bool invalid_zero=false;
        try {system.solve(config,initial,{}, {},zero);} catch(const std::runtime_error&) {invalid_zero=true;}
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_fieldsplit_type"));
        check(comm,invalid_zero,"Zero initial residual bypassed invalid recipe options");
        const auto unchanged=system.solve(config,initial,{}, {},zero);
        check(comm,unchanged.iterations==0&&unchanged.values==initial,"Initially converged solve changed state");
    }
    // Optional permutation diagnostics must also fail collectively and leave
    // the same nonlinear object usable, including the empty-owned fourth rank.
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-verify_operator_permutation","true"));
    failure=3;
    bool diagnostic_failed=false;
    EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
    try { system.solve(SolverConfig{},initial,{}, {},assemble); }
    catch(const std::runtime_error& error) {
        diagnostic_failed=std::string(error.what()).find("permutation reference solve failed")!=std::string::npos;
    }
    EONSIM_PETSC(PetscPopErrorHandler());
    failure=0;
    const auto diagnostic_recovered=system.solve(SolverConfig{},initial,{}, {},assemble);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-verify_operator_permutation"));
    bool diagnostic_exact=initial==std::vector<double>(l.owned,0);
    for(PetscInt i=0;i<l.owned;++i)
        diagnostic_exact=diagnostic_exact&&std::abs(diagnostic_recovered.values[i]-(l.begin+i+1))<1e-10;
    check(comm,diagnostic_failed&&diagnostic_exact,"Permutation diagnostic failure/recovery contract failed");
    auto matrix=pc_test_matrix(comm,l);
    // Coordinate permutation q=P*y, with reverse global ordering. This tests
    // PETSc algebra only; it does not introduce a production storage option.
    std::vector<PetscInt> reverse;
    for(PetscInt i=l.begin;i<l.begin+l.owned;++i) reverse.push_back(13-i);
    PetscOwner<IS,ISDestroy> permutation; PetscOwner<Mat,MatDestroy> permuted;
    EONSIM_PETSC(ISCreateGeneral(comm,reverse.size(),reverse.data(),PETSC_COPY_VALUES,permutation.put()));
    EONSIM_PETSC(MatPermute(matrix.get(),permutation.get(),permutation.get(),permuted.put()));
    for(bool changed:{false,true}) {
        Mat a=changed?permuted.get():matrix.get();
        PetscOwner<Vec,VecDestroy> rhs,x,defect;
        EONSIM_PETSC(MatCreateVecs(a,x.put(),rhs.put())); EONSIM_PETSC(VecDuplicate(rhs.get(),defect.put()));
        for(PetscInt i=l.begin;i<l.begin+l.owned;++i) {
            const auto old=changed?13-i:i;
            // Sum_j A_ij*(j+1): sum(j+1)=105, sum((j+1)^2)=1015.
            EONSIM_PETSC(VecSetValue(rhs.get(),i,101.05*(old+1)+20.3,INSERT_VALUES));
        }
        EONSIM_PETSC(VecAssemblyBegin(rhs.get())); EONSIM_PETSC(VecAssemblyEnd(rhs.get()));
        PetscOwner<KSP,KSPDestroy> solver; EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetOperators(solver.get(),a,a)); EONSIM_PETSC(KSPSetType(solver.get(),KSPGMRES));
        PC pc; EONSIM_PETSC(KSPGetPC(solver.get(),&pc)); EONSIM_PETSC(PCSetType(pc,PCJACOBI));
        EONSIM_PETSC(KSPSetTolerances(solver.get(),1e-13,1e-13,PETSC_DEFAULT,100));
        EONSIM_PETSC(KSPSolve(solver.get(),rhs.get(),x.get()));
        const PetscScalar* values; EONSIM_PETSC(VecGetArrayRead(x.get(),&values));
        bool exact=true;
        for(PetscInt i=0;i<l.owned;++i) exact=exact&&std::abs(values[i]-(changed?14-(l.begin+i):l.begin+i+1))<1e-10;
        EONSIM_PETSC(VecRestoreArrayRead(x.get(),&values));
        EONSIM_PETSC(MatMult(a,x.get(),defect.get())); EONSIM_PETSC(VecAXPY(defect.get(),-1,rhs.get()));
        PetscReal norm; EONSIM_PETSC(VecNorm(defect.get(),NORM_INFINITY,&norm));
        check(comm,exact&&norm<1e-9,"Permutation changed exact solution or residual");
        for(PetscInt row=l.begin;row<l.begin+l.owned;++row) {
            PetscInt count; const PetscInt* cols; const PetscScalar* vals;
            EONSIM_PETSC(MatGetRow(a,row,&count,&cols,&vals));
            for(PetscInt j=0;j<count;++j) exact=exact&&vals[j]==entry(changed?13-row:row,changed?13-cols[j]:cols[j]);
            EONSIM_PETSC(MatRestoreRow(a,row,&count,&cols,&vals));
        }
        check(comm,exact,"Permutation Jacobian value oracle failed");
    }
    // Exercise nested pressure rows, empty owners and missing interface labels.
    const auto trace_prefix="verify-pressure-"+std::to_string(size);
    const auto trace_file=trace_prefix+"-"+std::to_string(rank)+".csv";
    for(bool marked:{false,true}) {
        auto tracked=l;
        if(marked) {
            tracked.owned_interface.assign(l.owned,0);
            if(l.begin<=7&&7<l.begin+l.owned) tracked.owned_interface[7-l.begin]=1;
        } else tracked.owned_interface.clear();
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_plan_pressure_trace",trace_prefix.c_str()));
        make_pc_plan(comm,tracked,"physics");
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_plan_pressure_trace"));
        std::ifstream input(trace_file);
        std::ostringstream expected,actual;
        expected<<"rank,pressure_row,parent_row,root_row,entity,interface\n";
        if(l.begin<=3&&3<l.begin+l.owned) expected<<rank<<",0,3,3,10,"<<(marked?0:2)<<'\n';
        if(l.begin<=7&&7<l.begin+l.owned) expected<<rank<<",1,4,7,20,"<<(marked?1:2)<<'\n';
        actual<<input.rdbuf();
        input.close();
        check(comm,actual.str()==expected.str(),"Pressure child, parent, root or interface trace differs");
        check(comm,std::remove(trace_file.c_str())==0,"Could not clean up pressure trace");
    }
    if(size>1) {
        if(rank==0) EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_plan_pressure_trace",trace_prefix.c_str()));
        bool rejected=false;
        try { make_pc_plan(comm,l,"physics"); } catch(const std::runtime_error&) { rejected=true; }
        if(rank==0) EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_plan_pressure_trace"));
        check(comm,rejected,"Inconsistent pressure trace setting was accepted");
    }
    // Handwritten independent root-provenance oracle, not generated from the plan.
    const std::vector<PetscInt> v{0,1,2,8,9,10,11,12,13},p{3,7},mesh{4,5,6},solid{8,9,10,11,12,13};
    for(const std::string recipe:{"physics","quantity","hybrid","added_mass"}) {
        Oracle oracle;
        if(recipe=="physics") oracle={{"/fluid",{0,1,2,3,7}},{"/fluid/velocity",{0,1,2}},{"/fluid/pressure",p},{"/solid",solid},{"/mesh",mesh}};
        if(recipe=="quantity") oracle={{"/velocity",v},{"/velocity/fluid_interior",{0,1,2}},{"/velocity/structure",solid},{"/pressure",p},{"/mesh",mesh}};
        if(recipe=="hybrid") oracle={{"/dynamics",{0,1,2,3,7,8,9,10,11,12,13}},{"/dynamics/velocity",v},{"/dynamics/velocity/fluid_interior",{0,1,2}},{"/dynamics/velocity/structure",solid},{"/dynamics/pressure",p},{"/mesh",mesh}};
        if(recipe=="added_mass") oracle={{"/dynamics",{0,1,2,3,7,8,9,10,11,12,13}},{"/dynamics/fluid",{0,1,2,3,7}},{"/dynamics/fluid/velocity",{0,1,2}},{"/dynamics/fluid/pressure",p},{"/dynamics/structure",solid},{"/mesh",mesh}};
        const auto plan=make_pc_plan(comm,l,recipe);
        verify_tree(comm,matrix.get(),plan,"",oracle);
        PetscOwner<KSP,KSPDestroy> ksp; EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        EONSIM_PETSC(KSPSetType(ksp.get(),KSPFGMRES));
        configure_pc_plan(comm,ksp.get(),matrix.get(),plan);
        if(recipe=="added_mass") {
            const auto dynamics=child_solver(comm,ksp.get(),0);
            const auto fluid=child_solver(comm,dynamics,0,true),structure=child_solver(comm,dynamics,1,true);
            PC fluid_pc; PCType pc_type=nullptr; KSPType structure_type=nullptr;
            Mat schur=nullptr; KSP interior=nullptr;
            PetscReal fluid_rtol=0,structure_rtol=0; PetscInt fluid_max=0,structure_max=0;
            EONSIM_PETSC(KSPGetPC(fluid,&fluid_pc)); EONSIM_PETSC(PCGetType(fluid_pc,&pc_type));
            EONSIM_PETSC(KSPGetOperators(structure,&schur,nullptr));
            EONSIM_PETSC(MatSchurComplementGetKSP(schur,&interior));
            EONSIM_PETSC(KSPGetType(structure,&structure_type));
            EONSIM_PETSC(KSPGetTolerances(fluid,&fluid_rtol,nullptr,nullptr,&fluid_max));
            EONSIM_PETSC(KSPGetTolerances(structure,&structure_rtol,nullptr,nullptr,&structure_max));
            check(comm,interior==fluid&&std::string(pc_type)==PCFIELDSPLIT&&
                       std::string(structure_type)==KSPFGMRES&&fluid_max==20&&structure_max==20&&
                       std::abs(fluid_rtol-1e-4)<1e-15&&std::abs(structure_rtol-1e-2)<1e-15,
                  "Added-mass defaults lost shared fluid action or the retained iterative-override budgets");
            verify_preonly_action(comm,fluid);
        }
    }
    verify_nodal_schur(comm,l,matrix.get());
    verify_added_mass(comm,l);
    verify_structural_nodal(comm,l);
    verify_twolevel(comm,l);
    verify_coordinate_coarse_spaces(comm);
    verify_auxiliary_solvers(comm,l,matrix.get());
    // Exercise the production SNES callback with changing Jacobian values.
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_plan_schur_approx","nodal"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_plan_velocity_solver","coupled"));
    SolverConfig improved; improved.pc_recipe="hybrid";
    const auto nonlinear=[&](const std::vector<double>& x,Vec residual,Mat jacobian) {
        for(PetscInt i=0;i<l.owned;++i) {
            const auto row=l.begin+i; const double target=row+1;
            EONSIM_PETSC(VecSetValue(residual,row,2*(x[i]-target)+.01*(x[i]*x[i]-target*target),ADD_VALUES));
            if(jacobian) EONSIM_PETSC(MatSetValue(jacobian,row,row,2+.02*x[i],ADD_VALUES));
        }
    };
    {
        ScopedOptions options;
        options.set("-ksp_type","gmres");
        bool rejected=false;
        try { system.solve(improved,initial,{}, {},nonlinear); }
        catch(const std::runtime_error& e) { rejected=std::string(e.what()).find("FGMRES")!=std::string::npos; }
        check(comm,rejected,"Coupled velocity accepted nonflexible GMRES");
    }
    const auto improved_result=system.solve(improved,initial,{}, {},nonlinear);
    bool improved_exact=true;
    for(PetscInt i=0;i<l.owned;++i)
        improved_exact=improved_exact&&std::abs(improved_result.values[i]-(l.begin+i+1))<1e-8;
    check(comm,improved_exact&&improved_result.iterations>1,"Nodal refresh during nonlinear solve failed");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_plan_velocity_solver"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_plan_schur_approx"));
    // Configuration errors must be detected even at an already converged state.
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"-pc_plan_schur_approx","invalid"},{"-pc_plan_velocity_solver","invalid"}}) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,option.first.c_str(),option.second.c_str()));
        bool rejected=false;
        try {system.solve(improved,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,option.first.c_str()));
        check(comm,rejected,"Invalid new PC option was ignored");
    }
    for(const auto& configuration:std::vector<std::pair<std::string,std::string>>{
        {"","a11"},{"","nodal"},{"hybrid","nodal"},{"added_mass","invalid"}}) {
        ScopedOptions options; options.set("-pc_plan_structure_approx",configuration.second);
        SolverConfig config; config.pc_recipe=configuration.first;
        bool rejected=false;
        try {system.solve(config,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Structural approximation option escaped validation at zero residual");
    }
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"-fieldsplit_dynamics_pc_fieldsplit_schur_precondition","a11"},
        {"-fieldsplit_dynamics_fieldsplit_structure_mat_schur_complement_ainv_type","diag"}}) {
        ScopedOptions options; options.set("-pc_plan_structure_approx","nodal");
        options.set(option.first,option.second);
        SolverConfig config; config.pc_recipe="added_mass";
        bool rejected=false;
        try {system.solve(config,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Conflicting structural USER approximation was accepted at zero residual");
    }
    if(size>1) {
        ScopedOptions options;
        if(rank==0) options.set("-pc_plan_structure_approx","nodal");
        SolverConfig config; config.pc_recipe="added_mass";
        bool rejected=false;
        try {system.solve(config,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Rank-inconsistent structural approximation was accepted at zero residual");
    }
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"-fieldsplit_dynamics_fieldsplit_velocity_pc_type","asm"},
        {"-fieldsplit_dynamics_fieldsplit_velocity_pc_mg_levels","3"},
        {"-fieldsplit_dynamics_fieldsplit_velocity_ksp_type","gmres"},
        {"-ksp_type","gmres"}}) {
        ScopedOptions options;
        options.set("-pc_plan_velocity_solver","twolevel");
        options.set(option.first,option.second);
        bool rejected=false;
        try {system.solve(improved,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Invalid two-level topology or nonflexible outer solver was ignored at zero residual");
    }
    for(const auto& configuration:std::vector<std::array<std::string,3>>{
        {{"","","constants"}},{{"hybrid","split","constants"}},
        {{"hybrid","coupled","rigid"}},{{"hybrid","gamg","invalid"}},
        {{"hybrid","gamg","rigid"}},{{"hybrid","twolevel","rigid"}}}) {
        ScopedOptions options;
        if(!configuration[1].empty()) options.set("-pc_plan_velocity_solver",configuration[1]);
        options.set("-pc_plan_velocity_coarse_space",configuration[2]);
        SolverConfig config; config.pc_recipe=configuration[0];
        bool rejected=false;
        try {system.solve(config,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Invalid coarse-space option or missing coordinates escaped zero-residual validation");
    }
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"-fieldsplit_dynamics_fieldsplit_velocity_pc_type","asm"},
        {"-fieldsplit_dynamics_fieldsplit_velocity_ksp_type","gmres"},
        {"-ksp_type","gmres"}}) {
        ScopedOptions options; options.set("-pc_plan_velocity_solver","gamg");
        options.set(option.first,option.second);
        bool rejected=false;
        try {system.solve(improved,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Invalid coupled GAMG configuration escaped zero-residual validation");
    }
    {
        ScopedOptions options;
        options.set("-pc_plan_solid_modes","aggregate");
        options.set("-ksp_type","fgmres");
        auto geometry=pc_test_layout(rank,size);
        geometry.owned_reference_coordinates.assign(geometry.owned,{{0.,0.,0.}});
        for(PetscInt i=0;i<geometry.owned;++i)
            geometry.owned_reference_coordinates[i][0]=geometry.owned_semantics[i].entity;
        const auto plan=make_pc_plan(comm,geometry,"physics");
        check(comm,plan.children[1].field_amg_velocity&&plan.children[1].rigid_velocity_modes&&
              !plan.children[0].field_amg_velocity,"solid aggregate leaked into fluid");
        NonlinearSystem aggregate(comm,geometry);
        SolverConfig config; config.pc_recipe="physics";
        auto result=aggregate.solve(config,initial,{}, {},assemble);
        bool correct=true;
        for(PetscInt i=0;i<geometry.owned;++i)
            correct=correct&&std::abs(result.values[i]-(geometry.begin+i+1))<1e-10;
        check(comm,correct,"solid field hierarchy changed exact solution");
        auto matrix=pc_test_matrix(comm,geometry);
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),matrix.get()));
        EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
        configure_pc_plan(comm,solver.get(),matrix.get(),plan);
        PC solid_pc=nullptr,coarse_pc=nullptr;
        KSP coarse=nullptr;
        EONSIM_PETSC(KSPGetPC(child_solver(comm,solver.get(),1),&solid_pc));
        EONSIM_PETSC(PCMGGetCoarseSolve(solid_pc,&coarse));
        EONSIM_PETSC(KSPGetPC(coarse,&coarse_pc));
        PetscBool diagonal=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(coarse_pc),PCJACOBI,&diagonal));
        PetscBool iterative=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(coarse),KSPGMRES,&iterative));
        check(comm,diagonal&&iterative,"non-diagonal aggregate requires a Jacobi-preconditioned coarse solve");
    }
    {
        ScopedOptions options;
        for(bool veto:{false,true,false}) {
            bool retain=!(veto&&rank==0);
            PetscInt largest=rank+1;
            EONSIM_PETSC(eonsim::pc_detail::ras_setup_vote(comm,largest,retain));
            check(comm,retain==!veto&&largest==size,"rigid RAS vote or maximum diverged");
        }
        options.set("-pc_plan_solid_modes","rigid_ras");
        auto ras_layout=pc_test_layout(rank,size);
        ras_layout.owned_reference_coordinates.assign(ras_layout.owned,{{0.,0.,0.}});
        const auto ras_plan=make_pc_plan(comm,ras_layout,"physics");
        check(comm,ras_plan.children[1].solid_modes==4&&ras_plan.requires_unscaled_parent&&
              !ras_plan.children[0].solid_modes,"rigid RAS leaked into fluid");
    }
    {
        ScopedOptions options;
        options.set("-pc_plan_solid_modes","balanced");
        auto layout=pc_test_layout(rank,size);
        layout.owned_reference_coordinates.assign(layout.owned,{{.1,.2,.3}});
        const auto plan=make_pc_plan(comm,layout,"physics");
        check(comm,plan.children[1].solid_modes==5&&plan.requires_unscaled_parent&&
            pc_detail::requires_flexible_outer(plan)&&!plan.children[0].solid_modes&&
            !plan.children[2].solid_modes,"balanced PC escaped the solid leaf or lost its flexible outer");
    }
    {
        ScopedOptions options;
        options.set("-pc_plan_solid_modes","hpddm");
        auto plan=make_pc_plan(comm,pc_test_layout(rank,size),"physics");
        check(comm,plan.children.at(1).solid_modes==6&&pc_detail::requires_flexible_outer(plan),
              "HPDDM did not select the structure leaf");
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),"dd_test_"));
#if defined(PETSC_HAVE_HPDDM)
        validate_pc_plan_options(comm,solver.get(),plan);
#endif
        options.set("-dd_test_fieldsplit_solid_pc_hpddm_levels_1_eps_nev","0");
        bool rejected=false;
        try {validate_pc_plan_options(comm,solver.get(),plan);} catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"invalid HPDDM setup accepted");
    }
    {
        ScopedOptions options;
        options.set("-dd_test_balanced_pc_type","hpddm");
        const auto config=pc_detail::balanced_options(comm,"dd_test_");
        check(comm,config.hpddm&&!config.packed,"HPDDM must select direct structural composition");
        options.set("-dd_test_balanced_packed","true");
        bool rejected=false;
        try {(void)pc_detail::balanced_options(comm,"dd_test_");} catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"packed HPDDM accepted without a fixed-linearity contract");
    }
    {
        ScopedOptions options;
        options.set("-pc_plan_solid_modes","probe");
        auto geometry=pc_test_layout(rank,size);
        geometry.owned_reference_coordinates.assign(geometry.owned,{{1.,2.,3.}});
        const auto plan=make_pc_plan(comm,geometry,"physics");
        const auto& leaf=plan.children.at(1);
        bool correct=leaf.solid_modes==1&&leaf.solid_candidates.size()==leaf.root_rows.size();
        for(std::size_t i=0;i<leaf.root_rows.size();++i) {
            const auto c=geometry.owned_semantics[leaf.root_rows[i]-geometry.begin].component;
            const auto& q=leaf.solid_candidates[i];
            correct=correct&&q[c]==1.&&q[3+(c+1)%3]==1.+(c+2)%3&&q[3+(c+2)%3]==-1.-(c+1)%3;
        }
        check(comm,correct,"incorrect free solid row rotation");
        if(rank==0) geometry.owned_reference_coordinates.clear();
        bool rejected=false;
        try {make_pc_plan(comm,geometry,"physics");} catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"solid probe accepted incomplete reference geometry");
    }
    for(int fault=0;fault<4;++fault) {
        ScopedOptions options; options.set("-pc_plan_velocity_solver","twolevel");
        options.set("-pc_plan_velocity_coarse_space","rigid");
        auto invalid=l;
        invalid.owned_reference_coordinates.assign(invalid.owned,{{0.,0.,0.}});
        if(rank==0&&invalid.owned) {
            if(fault==0) invalid.owned_reference_coordinates.pop_back();
            if(fault==1) invalid.owned_reference_coordinates[0][1]=std::numeric_limits<double>::quiet_NaN();
            if(fault==2) invalid.owned_semantics[0].mode=1;
            if(fault==3) invalid.owned_semantics[0].kind=DofEntity::edge;
        }
        bool rejected=false;
        try {make_pc_plan(comm,invalid,"hybrid");}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Invalid rank-local coordinate metadata was not collectively rejected");
    }
    if(size>1) {
        ScopedOptions options; options.set("-pc_plan_velocity_solver","twolevel");
        options.set("-pc_plan_velocity_coarse_space",rank==0?"rigid":"constants");
        auto geometry=l;
        geometry.owned_reference_coordinates.assign(geometry.owned,{{0.,0.,0.}});
        bool rejected=false;
        try {make_pc_plan(comm,geometry,"hybrid");}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Rank-inconsistent coarse-space options were accepted");
    }
    {
        ScopedOptions options; options.set("-pc_plan_velocity_solver","gamg");
        options.set("-pc_plan_velocity_coarse_space","rigid");
        auto geometry=l;
        geometry.owned_reference_coordinates.assign(geometry.owned,{{0.,0.,0.}});
        bool rejected=false;
        try {make_pc_plan(comm,geometry,"hybrid");}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Native scalar GAMG accepted an unsupported multivector rigid near-nullspace");
    }
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"-fieldsplit_dynamics_pc_fieldsplit_schur_precondition","selfp"},
        {"-pc_plan_velocity_solver","coupled"},{"-ksp_type","gmres"}}) {
        ScopedOptions options; options.set(option.first,option.second);
        SolverConfig added_mass; added_mass.pc_recipe="added_mass";
        bool rejected=false;
        try {system.solve(added_mass,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
        catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Invalid added-mass topology or nonflexible outer solver was ignored at zero residual");
    }
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_plan_schur_approx","nodal"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-fieldsplit_dynamics_pc_fieldsplit_schur_precondition","selfp"));
    bool conflict=false;
    try {system.solve(improved,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
    catch(const std::runtime_error&) {conflict=true;}
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-fieldsplit_dynamics_pc_fieldsplit_schur_precondition"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_plan_schur_approx"));
    check(comm,conflict,"Conflicting Schur preconditioner was ignored");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-schur_pc","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-fieldsplit_flow_pc_fieldsplit_type","additive"));
    bool old_conflict=false;
    try {system.solve(SolverConfig{},initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
    catch(const std::runtime_error&) {old_conflict=true;}
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-fieldsplit_flow_pc_fieldsplit_type"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-schur_pc"));
    check(comm,old_conflict,"Legacy Schur topology conflict was ignored at zero residual");
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"-pc_fieldsplit_type","additive"}}) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,option.first.c_str(),option.second.c_str()));
        bool rejected=false;
        try {
            auto plan=make_pc_plan(comm,l,"hybrid");
            PetscOwner<KSP,KSPDestroy> ksp; EONSIM_PETSC(KSPCreate(comm,ksp.put()));
            configure_pc_plan(comm,ksp.get(),matrix.get(),plan);
        } catch(const std::runtime_error&) {rejected=true;}
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,option.first.c_str()));
        check(comm,rejected,"Unsupported recipe override was not rejected");
    }
    if(size>1) for(bool mixed_method:{true,false}) {
        ScopedOptions options;
        if(mixed_method) options.set("-ksp_type",rank==0?"fgmres":"pipefgmres");
        else options.set("-pc_plan_report",rank==0?"false":"true");
        auto plan=make_pc_plan(comm,l,"added_mass");
        PetscOwner<KSP,KSPDestroy> ksp; EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        bool rejected=false;
        try { configure_pc_plan(comm,ksp.get(),matrix.get(),plan); }
        catch(const std::runtime_error& error) {
            rejected=std::string(error.what()).find(mixed_method?"identical on all ranks":"-pc_plan_report")!=std::string::npos;
        }
        check(comm,rejected,"Rank-specific flexible method or synchronized report was not rejected collectively");
    }
    for(bool legacy:{false,true}) {
        const std::string prefix=legacy?"-fieldsplit_flow_":"-fieldsplit_dynamics_";
        for(const std::string factor:{"lower","upper","diag"}) {
            ScopedOptions options;
            if(legacy) options.set("-schur_pc","true");
            options.set(prefix+"pc_fieldsplit_schur_fact_type",factor);
            options.set(prefix+"fieldsplit_pressure_upper_ksp_type","gmres");
            bool rejected=false;
            try {system.solve(legacy?SolverConfig{}:improved,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
            catch(const std::runtime_error&) {rejected=true;}
            check(comm,rejected,"Unused Schur upper options were accepted for a non-FULL factorization");
        }
        if(size>1) {
            ScopedOptions options;
            if(legacy) options.set("-schur_pc","true");
            if(rank==0) options.set(prefix+"fieldsplit_pressure_inner_ksp_type","gmres");
            bool rejected=false;
            try {system.solve(legacy?SolverConfig{}:improved,initial,{}, {},[](const std::vector<double>&,Vec,Mat){});}
            catch(const std::runtime_error&) {rejected=true;}
            check(comm,rejected,"Rank-specific Schur inner activation was not rejected collectively");
        }
    }
    for(auto quantity:{DofQuantity::pressure,DofQuantity::displacement}) {
        auto missing=l;
        for(auto& key:missing.owned_semantics) if(key.quantity==quantity) {
            key.entity+=100; key.domain=DofDomain::solid; key.quantity=DofQuantity::velocity;
        }
        bool rejected=false;
        try {make_pc_plan(comm,missing,"hybrid");} catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Globally empty block was not rejected");
    }
    bool caught=false;
    try { make_pc_plan(comm,l,rank==0?"invalid":"hybrid"); } catch(const std::runtime_error&) {caught=true;}
    check(comm,caught,"Rank-specific invalid recipe was not collectively rejected");
    for(int error:{0,1,2}) {
        auto invalid=l;
        if(rank==0) {
            if(error==0) invalid.local_to_global[1]=invalid.local_to_global[0];
            if(error==1) invalid.global+=1;
            if(error==2) invalid.owned_semantics.pop_back();
        }
        bool rejected=false;
        try {make_pc_plan(comm,invalid,"hybrid");} catch(const std::runtime_error&) {rejected=true;}
        check(comm,rejected,"Invalid ownership/missing identity was not collectively rejected");
    }
    auto invalid=l;
    if(rank==0) invalid.owned_semantics[1]=invalid.owned_semantics[0];
    caught=false;try { make_pc_plan(comm,invalid,"hybrid"); } catch(const std::runtime_error&) {caught=true;}
    check(comm,caught,"Duplicate identity was not collectively rejected");
    if(rank==0) std::cout<<"PC plan matrix provenance and collective negative cases passed\n";
}
}
#include "../src/algebra/nonlinear/fsi_nest.hpp"
static void nest_parity(MPI_Comm comm) {
    using namespace eonsim;
    using nonlinear_detail::FsiNest;
    int rank,size;
    MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    PcBlock plan;
    plan.children.resize(3);
    plan.children[0].name="fluid"; plan.children[1].name="solid"; plan.children[2].name="mesh";
    auto& fluid=plan.children[0];
    fluid.children.resize(2);
    fluid.children[0].name="velocity";
    fluid.children[1].name="pressure";
    const int local=(rank==0?5:0)+(rank==size-1?3:0);
    FsiNest::Matrix j;
    EONSIM_PETSC(MatCreateAIJ(comm,local,local,8,8,0,nullptr,0,nullptr,j.put()));
    EONSIM_PETSC(MatSetOption(j.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
    const int field[]={0,2,0,1,1,0,1,2};
    for(int i=rank?5:0;i<(rank?5:0)+local;++i) {
        plan.children[field[i]].parent_rows.push_back(i);
        if(!field[i]) fluid.children[i==2].parent_rows.push_back(i==5?2:i/2);
        for(int k=0;k<8;++k) if(k!=7||i!=0)
            EONSIM_PETSC(MatSetValue(j.get(),i,k,i==1?(i==k):double(7*i-3*k+2),INSERT_VALUES));
    }
    auto assemble=[&] {
        EONSIM_PETSC(MatAssemblyBegin(j.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(j.get(),MAT_FINAL_ASSEMBLY));
    };
    assemble();
    FsiNest nest; nest.mode=2; nest.check=PETSC_TRUE;
    nest.init(j.get(),plan);
    EONSIM_PETSC(MatScale(j.get(),2.));
    nest.refresh(false);
    if(!rank) EONSIM_PETSC(MatSetValue(j.get(),0,7,-15.,INSERT_VALUES));
    assemble();
    nest.refresh(true);
    if(nest.updates!=3) throw std::runtime_error("MatNest numeric refresh lost");

    // Build the same 8x8 layout from additive, duplicated COO producers.
    // The last rank produces an entry in rank zero's constrained row. On
    // four ranks two owners have no unknowns but still supply contributions.
    plan.global=8;
    PetscInt begin,end;
    EONSIM_PETSC(MatGetOwnershipRange(j.get(),&begin,&end));
    plan.begin=begin;
    auto describe=[&](PcBlock& block) {
        PetscInt n=block.root_rows.size();
        EONSIM_PETSC(MPI_Exscan(&n,&block.begin,1,MPIU_INT,MPI_SUM,comm));
        if(!rank) block.begin=0;
        EONSIM_PETSC(MPI_Allreduce(&n,&block.global,1,MPIU_INT,MPI_SUM,comm));
    };
    for(auto& child:plan.children) {
        child.root_rows=child.parent_rows;
        describe(child);
    }
    for(auto& child:fluid.children) {
        for(auto i:child.parent_rows) child.root_rows.push_back(fluid.root_rows.at(i-fluid.begin));
        describe(child);
    }
    std::vector<PetscInt> rows,cols,fixed;
    std::vector<PetscScalar> values;
    if(!rank) fixed.push_back(1);
    for(int i=0;i<8;++i) for(int k=0;k<8;++k) for(int p=0;p<2;++p)
        if((i+k+p)%size==rank) {
            rows.push_back(i); cols.push_back(k);
            values.push_back(i*11.-3*k+p+2);
        }
    const auto physical=values.size();
    for(auto i=begin;i<end;++i) {
        rows.push_back(i); cols.push_back(i); values.push_back(0.);
    }
    auto reference=[&] {
        EONSIM_PETSC(MatZeroEntries(j.get()));
        for(std::size_t k=0;k<physical;++k)
            EONSIM_PETSC(MatSetValue(j.get(),rows[k],cols[k],values[k],ADD_VALUES));
        assemble();
        EONSIM_PETSC(MatSetOption(j.get(),MAT_KEEP_NONZERO_PATTERN,PETSC_TRUE));
        EONSIM_PETSC(MatZeroRows(j.get(),fixed.size(),fixed.data(),1.,nullptr,nullptr));
    };
    reference();
    FsiNest native;
    native.mode=3; native.check=PETSC_TRUE;
    // Native and flat paths must follow the same semantic layout as the
    // unpermuted reference, including on ranks with no owned entries.
    std::swap(fluid.children[0],fluid.children[1]);
    std::swap(plan.children[0],plan.children[2]);
    native.init_native(j.get(),plan,rows,cols,values,fixed);
    auto* cache=native.native.get();
    if(cache->mask!=4095) throw std::runtime_error("Incomplete native COO graph");
    for(std::size_t k=0;k<physical;++k) values[k]*=2.;
    reference();
    native.refresh(false);
    const auto solid=cache->get(PcSchurUpdates::Leaf::Solid);
    if(cache->mask!=128||solid!=cache->get(PcSchurUpdates::Leaf::Solid)||
       cache->plans[11].version!=1||cache->plans[7].version!=2)
        throw std::runtime_error("Selective solid update touched a retained leaf");
    FsiNest::Matrix expected;
    auto is=native.top.index[1].get();
    EONSIM_PETSC(MatCreateSubMatrix(j.get(),is,is,MAT_INITIAL_MATRIX,expected.put()));
    FsiNest::verify(expected.get(),solid);
    native.refresh(true);

    // M5 has independent A/P storage for every one of the 16 leaves. Route
    // producer slots exactly as the element scatter does, including on empty owners.
    ScopedOptions packed_flags;
    packed_flags.set("-eon_fsi_accel","511");
    FsiNest split;
    split.mode=5;
    split.check=PETSC_TRUE;
    plan.nodal_trace=true;
    std::vector<std::uint32_t> permutation;
    std::vector<PetscScalar> direct(values.size());
    split.init_split(j.get(),plan,rows,cols,direct,fixed,permutation);
    auto route=[&] {
        for(std::size_t i=0;i<values.size();++i) direct.at(permutation.at(i))=values[i];
        split.publish_split();
        FsiNest::verify(j.get(),split.a());
    };
    route();
    for(int k=0;k<16;++k) {
        auto a=split.top.blocks[k].get(),p=split.frozen.blocks[k].get();
        if(a==p) throw std::runtime_error("M5 aliases a retained leaf");
        EONSIM_PETSC(MatCopy(a,p,SAME_NONZERO_PATTERN));
    }
    FsiNest::verify(j.get(),split.p());
    // Change the ALE diagonal on the frozen graph, including ranks with
    // zero ALE rows. Reuse one work vector and invalidate on a full setup.
    {
        FsiNest::Matrix test;
        EONSIM_PETSC(MatDuplicate(split.frozen.blocks[15].get(),MAT_DO_NOT_COPY_VALUES,test.put()));
        PetscOwner<Vec,VecDestroy> b,x,tmp;
        EONSIM_PETSC(MatCreateVecs(test.get(),x.put(),b.put()));
        EONSIM_PETSC(VecDuplicate(b.get(),tmp.put()));
        nonlinear_detail::FineJacobi post;
        for(double d:{2.,4.}) {
            EONSIM_PETSC(MatZeroEntries(test.get()));
            EONSIM_PETSC(MatShift(test.get(),d));
            EONSIM_PETSC(VecSet(b.get(),1.));
            EONSIM_PETSC(VecSet(x.get(),.125));
            post.update(test.get(),x.get());
            EONSIM_PETSC(post.correct(test.get(),b.get(),x.get(),tmp.get()));
            post.active=false;
            EONSIM_PETSC(post.correct(test.get(),b.get(),x.get(),tmp.get()));
            EONSIM_PETSC(VecShift(x.get(),-(.0625+.5/d)));
            PetscReal err;
            EONSIM_PETSC(VecNorm(x.get(),NORM_INFINITY,&err));
            if(err!=0.) throw std::runtime_error("Stale ALE smoother after diagonal change");
        }
    }
    // Overwrite all former nonzeros, keeping exactly one on the fixed row.
    std::fill(values.begin(),values.end(),0.);
    reference();
    native.refresh(true);
    route();
    for(int k=0;k<16;++k) {
        Mat live=split.top.blocks[k].get(),kept=split.frozen.blocks[k].get();
        PetscBool equal=PETSC_FALSE;
        EONSIM_PETSC(MatEqual(live,kept,&equal));
        if(equal) throw std::runtime_error("Retained M5 leaf changed with the tangent");
        EONSIM_PETSC(MatCopy(live,kept,SAME_NONZERO_PATTERN));
        EONSIM_PETSC(MatEqual(live,kept,&equal));
        if(!equal) throw std::runtime_error("Independent M5 leaf copy failed");
    }
    FsiNest::verify(j.get(),split.p());
}

int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int result=0;
    PetscBool frozen=PETSC_FALSE,fields=PETSC_FALSE;
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-pc_test_frozen_spectral",&frozen,nullptr));
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-pc_test_fsi_near_only",&fields,nullptr));
    if(frozen) result=frozen_spectral::run();
    else if(fields) try {
        int rank,size; MPI_Comm_rank(PETSC_COMM_WORLD,&rank); MPI_Comm_size(PETSC_COMM_WORLD,&size);
        verify_fsi_field_spaces(PETSC_COMM_WORLD,rank,size);
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';result=1;}
    else try {nest_parity(PETSC_COMM_WORLD);run(PETSC_COMM_WORLD);} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';result=1;}
    PetscFinalize();return result;
}
