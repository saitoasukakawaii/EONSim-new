#pragma once
#include "pc_internal.hpp"
#include "eonsim/woodbury.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <array>
#include <petscblaslapack.h>
#include <vector>

// Experimental real double M0 only. H^{-1} is the same S -> ALE sweep as REV.
// For V=[v_i], Y=-A_pc^{-1}[E F]V, D=-H_pc^{-1}[L;0]Y = W V.
// W_r=D V^T.  c=(I-V^T D)^{-1} V^T h0, u=u0+Yc, h=h0+Dc.
// With -pc_trip_condense, replace [Y;0;D] by Psi=[Y;0;D]-Base(0,Lp,0),
// Lp=J_pressure [Y;0;D]. The same dense solve now uses Psi_h instead of D.
// This eliminates pressure and the projected feedback coefficients together.
namespace eonsim::pc_detail {
struct RoundTrip {
    using Vector=PetscOwner<Vec,VecDestroy>;
    using Matrix=PetscOwner<Mat,MatDestroy>;
    static constexpr int cap=4;
    struct Column { Vector v[2], image[4]; };
    using Base=PetscErrorCode(*)(PC,Vec,Vec);
    PetscBool paired=PETSC_FALSE;
    Column col[cap];
    MPI_Comm comm=MPI_COMM_NULL;
    int wanted=0,dim=0,generation=0;
    bool used=false;
    WoodburyCore<cap> core;
    PetscInt sample_every=4,refresh_interval=8,freeze=48,check_after=12;
    double energy=.98,min_overlap=.5,pivot_floor=1.e-11,error_limit=1.e-9,gain_limit=1.e7;
    std::vector<PetscInt> map[4];
    PetscOwner<IS,ISDestroy> ids[4];
    Matrix e,f,l,w,b,t;
    Vector bu,bs,bm,p;
    // bits: 1 load POD, 2 actual post-H4 residual, 4 Ritz compression, 8 freeze
    PetscInt policy=0;
    double feedback_floor=1.e-15;
    PetscErrorCode disable(const char* reason) {
        PetscFunctionBeginUser;
        wanted=dim=policy=0;
        trained=pending=false;
        PetscCall(PetscPrintf(comm,"optimization_fallback kernel=woodbury effective=base reason=%s\n",reason));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    int observed=0,age=0,snapshots=0,next=0;
    bool pending=false,trained=false;
    KSP velocity=nullptr,structure=nullptr,ale=nullptr; // borrowed from Compact
    Vector residual_snapshot,loads[6],pod[2];
    int modes=0;
    PetscErrorCode observe_residual(Vec residual) {
        PetscFunctionBeginUser;
        if((policy&2)&&(!trained||age%sample_every==0)) {
            if(!residual_snapshot.get()) PetscCall(VecDuplicate(residual,residual_snapshot.put()));
            PetscCall(VecCopy(residual,residual_snapshot.get()));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode observe_pressure(Vec x) {
        PetscFunctionBeginUser;
        if(!policy||!generation) PetscFunctionReturn(PETSC_SUCCESS);
        ++observed; ++age;
        if((policy&1)&&(snapshots<6||observed%sample_every==0)) {
            // The pressure load entering the structural equation is
            // (T - L A_pc^{-1} B) delta_p, including the velocity path.
            PetscCall(VecISCopy(x,ids[3].get(),SCATTER_REVERSE,p.get()));
            if(!loads[next].get()) PetscCall(VecDuplicate(bs.get(),loads[next].put()));
            Vec load=loads[next].get();
            PetscCall(MatMult(b.get(),p.get(),bu.get()));
            Vector u;
            PetscCall(VecDuplicate(bu.get(),u.put()));
            PetscCall(KSPSolve(velocity,bu.get(),u.get()));
            PetscCall(VecScale(u.get(),-1.));
            PetscCall(MatMult(t.get(),p.get(),load));
            PetscCall(MatMultAdd(l.get(),u.get(),load,load));
            PetscReal len=0;
            PetscCall(VecNorm(load,NORM_2,&len));
            PetscCheck(std::isfinite(len),comm,PETSC_ERR_FP,"invalid pressure load");
            if(len>1.e-30) {
                PetscCall(VecScale(load,1./len));
                snapshots=std::min(6,snapshots+1);
                next=(next+1)%6;
                if(modes&&trained) {
                    double mass=0;
                    for(int i=0;i<modes;++i) {
                        double c;
                        PetscCall(VecDot(load,pod[i].get(),&c));
                        mass+=c*c;
                    }
                    if(age>=check_after&&mass<min_overlap) pending=true;
                }
            }
        }
        if((policy&3)&&(!(policy&1)||snapshots>=3)&&
            (!trained||age>=((policy&8)?freeze:refresh_interval))) pending=true;
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode build_pod() {
        PetscFunctionBeginUser;
        modes=0;
        if(!(policy&1)||snapshots<2) PetscFunctionReturn(PETSC_SUCCESS);
        const PetscBLASInt n=snapshots,worksize=64;
        PetscBLASInt info=0;
        double gram[36]{},lambda[6]{},work[64]{};
        Vec list[6]{};
        for(int i=0;i<n;++i) list[i]=loads[i].get();
        for(int i=0;i<n;++i) PetscCall(VecMDot(list[i],n,list,gram+i*n));
        LAPACKsyev_("V","U",&n,gram,&n,lambda,work,&worksize,&info);
        PetscCheck(!info,comm,PETSC_ERR_LIB,"load POD failed");
        double energy=0.,kept=0.;
        for(int i=0;i<n;++i) energy+=std::max(0.,lambda[i]);
        for(int i=n-1;i>=0&&modes<2&&lambda[i]>1.e-12*energy;++modes,--i) {
            if(!pod[modes].get()) PetscCall(VecDuplicate(bs.get(),pod[modes].put()));
            PetscCall(VecSet(pod[modes].get(),0.));
            PetscCall(VecMAXPY(pod[modes].get(),n,gram+i*n,list));
            PetscCall(VecScale(pod[modes].get(),1./std::sqrt(lambda[i])));
            kept+=lambda[i];
        }
        PetscCall(PetscPrintf(comm,"load_pod snapshots=%d modes=%d energy=%.10g\n",snapshots,modes,kept/std::max(energy,1.e-30)));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // Ritz spectrum of the represented round trip, before and after
    // pressure condensation. Use an orthonormal real invariant subspace.
    PetscErrorCode spectrum(bool reduce) {
        PetscFunctionBeginUser;
        const PetscBLASInt n=dim,one=1,lwork=64;
        PetscBLASInt info=0;
        double h[16]{},wr[4]{},wi[4]{},vec[16]{},unused,work[64]{};
        for(int j=0;j<n;++j) for(int i=0;i<n;++i)
            PetscCall(dot(col[i].v[0].get(),col[i].v[1].get(),col[j].image[1].get(),col[j].image[2].get(),h[j*n+i]));
        LAPACKgeev_("N","V",&n,h,&n,wr,wi,&unused,&one,vec,&n,work,&lwork,&info);
        PetscCheck(!info,comm,PETSC_ERR_LIB,"feedback eigenproblem failed");
        std::vector<int> order;
        double total=0.,rho=0.,gap=1.e30;
        auto mag=[&](int i){return std::hypot(wr[i],wi[i]);};
        for(int j=0;j<n;++j) {
            PetscCheck(std::isfinite(mag(j)),comm,PETSC_ERR_FP,"invalid Ritz value");
            if(wi[j]>=0.) order.push_back(j);
            total+=mag(j)*mag(j);
            rho=std::max(rho,mag(j));
            gap=std::min(gap,std::hypot(1.-wr[j],wi[j]));
            PetscCall(PetscPrintf(comm,"feedback_eigen generation=%d condensed=%d index=%d real=%.12g imag=%.12g\n",
                generation+1,int(reduce&&paired),j,wr[j],wi[j]));
        }
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){return mag(i)>mag(j);});
        int used=0;
        double basis[16]{},sum=0.;
        for(int j:order) {
            int width=wi[j]==0.?1:2;
            for(int a=0;a<width;++a) {
                auto* q=basis+used*n;
                std::copy_n(vec+(j+a)*n,n,q);
                for(int pass=0;pass<2;++pass) for(int k=0;k<used;++k) {
                    double coef=0;
                    for(int i=0;i<n;++i) coef+=q[i]*basis[k*n+i];
                    for(int i=0;i<n;++i) q[i]-=coef*basis[k*n+i];
                }
                double len=0;
                for(int i=0;i<n;++i) len+=q[i]*q[i];
                if(len<1.e-18) PetscFunctionReturn(PETSC_SUCCESS);
                for(int i=0;i<n;++i) q[i]/=std::sqrt(len);
                ++used;
            }
            sum+=width*mag(j)*mag(j);
            if(used>=2&&sum>=energy*total) break;
        }
        PetscCall(PetscPrintf(comm,"feedback_spectrum generation=%d projected=%d rho=%.10g gap=%.10g retained=%d age=%d\n",
                    generation+1,int(n),rho,gap,reduce?used:int(n),age));
        if(reduce&&used<n) {
            for(int k=0;k<(paired?6:5);++k) {
                auto field=[&](int i)->Vec {return k<2?col[i].v[k].get():col[i].image[k-2].get();};
                Vec src[cap]; Vector tmp[cap];
                for(int i=0;i<n;++i) src[i]=field(i);
                for(int i=0;i<used;++i) {
                    PetscCall(VecDuplicate(src[0],tmp[i].put()));
                    PetscCall(VecSet(tmp[i].get(),0.));
                    PetscCall(VecMAXPY(tmp[i].get(),n,basis+i*n,src));
                }
                for(int i=0;i<used;++i) PetscCall(VecCopy(tmp[i].get(),field(i)));
            }
            dim=used;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    void configure(MPI_Comm c,Mat a,const PcBlock& root) {
        comm=c;
        PetscInt r=0;
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-pc_trip_rank",&r,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trip_condense",&paired,nullptr));
        int bounds[4]={int(r),-int(r),int(paired),-int(paired)};
        if(MPI_Allreduce(MPI_IN_PLACE,bounds,4,MPI_INT,MPI_MAX,c)!=MPI_SUCCESS)
            throw std::runtime_error("roundtrip option error");
        common_check(c,bounds[2]==-bounds[3]&&(!paired||r>0),"condensation requires a common positive rank");
        common_check(c,bounds[0]==-bounds[1]&&(r==0||r==2||r==4),"roundtrip rank must be 0, 2 or 4");
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-pc_trip_history",&policy,nullptr));
        common_check(c,policy>=0&&policy<=15&&(!policy||paired),"history needs paired Compact");
        const auto integer=[&](const char* key,PetscInt& v) {
            EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,key,&v,nullptr));
        };
        const auto real=[&](const char* key,double& v) {
            EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,key,&v,nullptr));
        };
        integer("-pc_trip_sample_every",sample_every);
        integer("-pc_trip_refresh",refresh_interval);
        integer("-pc_trip_freeze",freeze);
        integer("-pc_trip_check_after",check_after);
        real("-pc_trip_energy",energy);
        real("-pc_trip_feedback_floor",feedback_floor);
        real("-pc_trip_min_overlap",min_overlap);
        real("-pc_trip_pivot_floor",pivot_floor);
        real("-pc_trip_error_limit",error_limit);
        real("-pc_trip_gain_limit",gain_limit);
        double parameters[]={double(policy),double(sample_every),double(refresh_interval),double(freeze),double(check_after),
                             energy,min_overlap,pivot_floor,error_limit,gain_limit,feedback_floor};
        constexpr auto size=std::size(parameters);
        double lo[size],hi[size];
        collective::check(c,MPI_Allreduce(parameters,lo,size,MPI_DOUBLE,MPI_MIN,c));
        collective::check(c,MPI_Allreduce(parameters,hi,size,MPI_DOUBLE,MPI_MAX,c));
        common_check(c,std::equal(lo,lo+size,hi)&&energy<=1&&min_overlap<=1&&
                     std::all_of(parameters+1,parameters+size,[](double v){return std::isfinite(v)&&v>0;}),
                     "invalid or rank-inconsistent Woodbury parameters");
        wanted=int(r);
        if(!wanted) return;
        const auto& fluid=root.child("fluid");
        const PcBlock* fields[4]={&fluid.child("velocity"),&root.child("solid"),&root.child("mesh"),&fluid.child("pressure")};
        PetscInt start,end;
        EONSIM_PETSC(MatGetOwnershipRange(a,&start,&end));
        bool valid=true;
        for(int j=0;j<4;++j) {
            const auto& list=fields[j]->root_rows;
            EONSIM_PETSC(ISCreateGeneral(c,list.size(),list.data(),PETSC_COPY_VALUES,ids[j].put()));
            if(j<3||paired) for(auto i:list) {
                valid=valid&&i>=start&&i<end;
                map[j].push_back(i-start);
            }
        }
        common_check(c,valid,"roundtrip ownership mismatch");
    }
    static PetscErrorCode dot(Vec x,Vec y,Vec u,Vec v,double& val) {
        PetscFunctionBeginUser;
        PetscScalar a,bv;
        PetscCall(VecDotBegin(x,u,&a)); PetscCall(VecDotBegin(y,v,&bv));
        PetscCall(VecDotEnd(x,u,&a)); PetscCall(VecDotEnd(y,v,&bv));
        val=PetscRealPart(a+bv);
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode pressure_columns(Mat a,PC outer,Base base) {
        PetscFunctionBeginUser;
        PetscCheck(outer&&base,comm,PETSC_ERR_SUP,"pressure condensation requires Compact");
        Vector work,load;
        PetscCall(MatCreateVecs(a,work.put(),load.put()));
        PetscInt n,rows,cols;
        PetscCall(VecGetLocalSize(work.get(),&cols));
        PetscCall(VecGetLocalSize(load.get(),&rows));
        PetscInt total=0;
        for(int j=0;j<4;++j) {
            PetscCall(VecGetLocalSize(col[0].image[j].get(),&n));
            PetscCheck(n==PetscInt(map[j].size()),comm,PETSC_ERR_ARG_SIZ,"field size mismatch");
            total+=n;
        }
        PetscCheck(total==rows&&total==cols,comm,PETSC_ERR_ARG_SIZ,"incomplete field coverage");
        double lp=0.,bp=0.,shift=0.;
        for(int i=0;i<dim;++i) {
            auto& z=col[i].image;
            PetscScalar* dst;
            const PetscScalar* src;
            PetscCall(VecSet(work.get(),0.));
            PetscCall(VecGetArray(work.get(),&dst));
            for(int j=0;j<3;++j) {
                PetscCall(VecGetArrayRead(z[j].get(),&src));
                for(size_t k=0;k<map[j].size();++k) dst[map[j][k]]=src[k];
                PetscCall(VecRestoreArrayRead(z[j].get(),&src));
            }
            PetscCall(VecRestoreArray(work.get(),&dst));
            // Include continuity against BOTH the wall and ALE images.
            PetscCall(MatMult(a,work.get(),load.get()));
            PetscCall(VecGetArray(load.get(),&dst));
            for(int j=0;j<3;++j) for(auto k:map[j]) dst[k]=0.;
            PetscCall(VecRestoreArray(load.get(),&dst));
            PetscReal norm;
            PetscCall(VecNorm(load.get(),NORM_2,&norm));
            PetscCheck(std::isfinite(norm),comm,PETSC_ERR_FP,"bad pressure image");
            lp=std::max(lp,double(norm));
            // Direct base sweep only. Do not re-enter PCSetUp or use an old trip inverse.
            PetscCall(VecSet(work.get(),0.));
            PetscCall(base(outer,load.get(),work.get()));
            PCFailedReason reason;
            PetscCall(PCGetFailedReason(outer,&reason));
            PetscCheck(reason==PC_NOERROR,comm,PETSC_ERR_CONV_FAILED,"pressure probe failed");
            double prior[cap]{};
            for(int k=0;k<dim;++k)
                PetscCall(dot(col[k].v[0].get(),col[k].v[1].get(),z[1].get(),z[2].get(),prior[k]));
            PetscCall(VecGetArrayRead(work.get(),&src));
            for(int j=0;j<4;++j) {
                PetscCall(VecGetArray(z[j].get(),&dst));
                for(size_t k=0;k<map[j].size();++k)
                    dst[k]=(j==3?0.:dst[k])-src[map[j][k]];
                PetscCall(VecRestoreArray(z[j].get(),&dst));
            }
            PetscCall(VecRestoreArrayRead(work.get(),&src));
            PetscCall(VecNorm(z[3].get(),NORM_2,&norm));
            PetscCheck(std::isfinite(norm),comm,PETSC_ERR_FP,"nonfinite pressure response");
            bp=std::max(bp,double(norm));
            for(int k=0;k<dim;++k) {
                double g=0.;
                PetscCall(dot(col[k].v[0].get(),col[k].v[1].get(),z[1].get(),z[2].get(),g));
                shift=std::max(shift,std::abs(g-prior[k]));
            }
        }
        PetscCheck(std::isfinite(shift),comm,PETSC_ERR_FP,"nonfinite pressure condensation");
        if(!(lp>0.&&bp>0.&&shift>0.)) PetscFunctionReturn(disable("inactive pressure condensation"));
        PetscCall(PetscPrintf(comm,"trip_condense generation=%d rank=%d pressure_load=%.10g pressure_image=%.10g schur_shift=%.10g\n",
                              generation+1,dim,lp,bp,shift));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode refresh(Mat a,KSP vel,KSP solid,KSP mesh,PC outer=nullptr,Base base=nullptr) {
        PetscFunctionBeginUser;
        if(!wanted) PetscFunctionReturn(PETSC_SUCCESS);
        const double begin=MPI_Wtime();
        velocity=vel; structure=solid; ale=mesh;
        const bool first=!generation;
        if(!first&&(policy&8)&&trained&&!pending&&age<freeze) {
            PetscCall(PetscPrintf(comm,"trip_reuse generation=%d age=%d\n",generation,age));
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        dim=0;
        used=false;
        for(auto k:{vel,solid,mesh}) {
            PetscBool fixed=PETSC_FALSE,nz=PETSC_FALSE;
            PetscCall(PetscObjectTypeCompare((PetscObject)k,KSPPREONLY,&fixed));
            PetscCall(KSPGetInitialGuessNonzero(k,&nz));
            if(!fixed||nz) PetscFunctionReturn(disable("nonstationary subsolver"));
            PetscCall(KSPSetUp(k));
        }
        const auto reuse=first?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX;
        PetscCall(MatCreateSubMatrix(a,ids[0].get(),ids[1].get(),reuse,e.put()));
        PetscCall(MatCreateSubMatrix(a,ids[0].get(),ids[2].get(),reuse,f.put()));
        PetscCall(MatCreateSubMatrix(a,ids[1].get(),ids[0].get(),reuse,l.put()));
        PetscCall(MatCreateSubMatrix(a,ids[2].get(),ids[1].get(),reuse,w.put()));
        PetscCall(MatCreateSubMatrix(a,ids[0].get(),ids[3].get(),reuse,b.put()));
        PetscCall(MatCreateSubMatrix(a,ids[1].get(),ids[3].get(),reuse,t.put()));
        if(first) {
            PetscCall(MatCreateVecs(b.get(),p.put(),bu.put()));
            PetscCall(MatCreateVecs(w.get(),bs.put(),bm.put()));
            for(int i=0;i<wanted;++i) {
                PetscCall(VecDuplicate(bs.get(),col[i].v[0].put()));
                PetscCall(VecDuplicate(bm.get(),col[i].v[1].put()));
                PetscCall(VecDuplicate(bu.get(),col[i].image[0].put()));
                PetscCall(VecDuplicate(bs.get(),col[i].image[1].put()));
                PetscCall(VecDuplicate(bm.get(),col[i].image[2].put()));
                if(paired) PetscCall(VecDuplicate(p.get(),col[i].image[3].put()));
            }
        }
        PetscCall(build_pod());
        Vector true_response;
        const bool have_residual=(policy&2)&&residual_snapshot.get();
        if(have_residual) {
            PetscCall(VecDuplicate(residual_snapshot.get(),true_response.put()));
            PetscCall(VecSet(true_response.get(),0.));
            PetscCall(base(outer,residual_snapshot.get(),true_response.get()));
        }
        int taken=0;
        double peak=0.;
        // Alternate pressure-driven seeds and true images of accepted seeds.
        for(int j=0;j<3*wanted && dim<wanted;++j) {
            auto& q=col[dim];
            Vec vs=q.v[0].get(),vm=q.v[1].get(),yu=q.image[0].get();
            Vec ds=q.image[1].get(),dm=q.image[2].get();
            const int start=modes+int(have_residual);
            if(j<start) {
                if(have_residual&&j==(modes?1:0)) {
                    PetscCall(VecISCopy(true_response.get(),ids[1].get(),SCATTER_REVERSE,vs));
                    PetscCall(VecISCopy(true_response.get(),ids[2].get(),SCATTER_REVERSE,vm));
                } else {
                    int id=j>0&&have_residual?j-1:j;
                    PetscCall(KSPSolve(solid,pod[id].get(),vs));
                    PetscCall(MatMult(w.get(),vs,bm.get()));
                    PetscCall(VecScale(bm.get(),-1.));
                    PetscCall(KSPSolve(mesh,bm.get(),vm));
                }
            } else if((j%2||j==start) && dim) {
                PetscCall(VecCopy(col[dim-1].image[1].get(),vs));
                PetscCall(VecCopy(col[dim-1].image[2].get(),vm));
            } else {
                PetscInt lo,hi;
                PetscScalar* pv;
                PetscCall(VecGetOwnershipRange(p.get(),&lo,&hi));
                PetscCall(VecGetArrayWrite(p.get(),&pv));
                for(PetscInt i=lo;i<hi;++i) pv[i-lo]=j?std::sin((i+1.)*(.42+.071*j)):1.;
                PetscCall(VecRestoreArrayWrite(p.get(),&pv));
                PetscCall(MatMult(b.get(),p.get(),bu.get()));
                PetscCall(KSPSolve(vel,bu.get(),yu));
                PetscCall(VecScale(yu,-1.));
                PetscCall(MatMult(t.get(),p.get(),bs.get()));
                PetscCall(MatMultAdd(l.get(),yu,bs.get(),bs.get()));
                PetscCall(KSPSolve(solid,bs.get(),vs));
                PetscCall(MatMult(w.get(),vs,bm.get()));
                PetscCall(VecScale(bm.get(),-1.));
                PetscCall(KSPSolve(mesh,bm.get(),vm));
            }
            double initial=0.,length=0.;
            PetscCall(dot(vs,vm,vs,vm,initial));
            for(int pass=0;pass<2;++pass) for(int k=0;k<dim;++k) {
                double coeff=0.;
                PetscCall(dot(vs,vm,col[k].v[0].get(),col[k].v[1].get(),coeff));
                PetscCall(VecAXPY(vs,-coeff,col[k].v[0].get()));
                PetscCall(VecAXPY(vm,-coeff,col[k].v[1].get()));
            }
            PetscCall(dot(vs,vm,vs,vm,length));
            PetscCheck(std::isfinite(length)&&std::isfinite(initial),comm,PETSC_ERR_FP,"nonfinite feedback direction");
            if(length<=1.e-20*initial || length<1.e-60) continue;
            PetscCall(VecScale(vs,1./std::sqrt(length)));
            PetscCall(VecScale(vm,1./std::sqrt(length)));
            PetscCall(MatMult(e.get(),vs,bu.get()));
            PetscCall(MatMultAdd(f.get(),vm,bu.get(),bu.get()));
            PetscCall(VecScale(bu.get(),-1.));
            PetscCall(KSPSolve(vel,bu.get(),yu));
            PetscCall(MatMult(l.get(),yu,bs.get()));
            PetscCall(VecScale(bs.get(),-1.));
            PetscCall(KSPSolve(solid,bs.get(),ds));
            PetscCall(MatMult(w.get(),ds,bm.get()));
            PetscCall(VecScale(bm.get(),-1.));
            PetscCall(KSPSolve(mesh,bm.get(),dm));
            double n2=0.;
            PetscCall(dot(ds,dm,ds,dm,n2));
            PetscCheck(std::isfinite(n2),comm,PETSC_ERR_FP,"nonfinite image");
            peak=std::max(peak,std::sqrt(n2));
            if(j<start) ++taken;
            ++dim;
        }
        if(dim!=wanted||peak<=feedback_floor) PetscFunctionReturn(disable("insufficient basis"));
        if(policy) PetscCall(spectrum(false));
        if(paired) PetscCall(pressure_columns(a,outer,base));
        if(!wanted) PetscFunctionReturn(PETSC_SUCCESS);
        if(policy&4) PetscCall(spectrum(true));
        trained=taken>0;
        if(policy) PetscCall(PetscPrintf(comm,"trip_history generation=%d samples=%d residual=%d taken=%d age=%d policy=%d\n",
            generation+1,snapshots,int(have_residual),taken,age,int(policy)));
        pending=false; age=0;
        double gram[cap][cap]{};
        double coupling=0.;
        for(int i=0;i<dim;++i) for(int j=0;j<dim;++j) {
            double g=0.;
            PetscCall(dot(col[i].v[0].get(),col[i].v[1].get(),col[j].image[1].get(),col[j].image[2].get(),g));
            coupling=std::max(coupling,std::abs(g));
            gram[i][j]=g;
        }
        if(coupling<=feedback_floor||!core.factor(dim,gram,pivot_floor,error_limit,gain_limit))
            PetscFunctionReturn(disable("unstable core"));
        const double err=core.error,gain=core.gain;
        ++generation;
        PetscCall(PetscPrintf(comm,"trip_setup generation=%d rank=%d peak=%.10g closure=%.10g inverse_error=%.10g gain=%.10g seconds=%.10g\n",
              generation,dim,peak,coupling,err,gain,MPI_Wtime()-begin));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // The two-pass path passes separate fields. Compact already scattered its result.
    PetscErrorCode correct(Vec root,Vec u=nullptr,Vec s=nullptr,Vec m=nullptr) {
        PetscFunctionBeginUser;
        if(!wanted) PetscFunctionReturn(PETSC_SUCCESS);
        PetscCheck(dim>0&&dim<=wanted&&generation,comm,PETSC_ERR_ORDER,"roundtrip not set up");
        PetscCheck(!paired||root,comm,PETSC_ERR_SUP,"missing pressure vector");
        Vec field[4]={u,s,m,nullptr};
        double local[cap]{},global[cap]{},c[cap]{};
        for(int j=1;j<=2;++j) {
            Vec v=root?root:field[j];
            const PetscScalar *x;
            PetscCall(VecGetArrayRead(v,&x));
            for(int i=0;i<dim;++i) {
                Vec z=col[i].v[j-1].get();
                const PetscScalar* a;
                PetscCall(VecGetArrayRead(z,&a));
                double sum=0.;
                if(root) for(size_t k=0;k<map[j].size();++k) sum+=x[map[j][k]]*a[k];
                else for(size_t k=0;k<map[j].size();++k) sum+=x[k]*a[k];
                local[i]+=sum;
                PetscCall(VecRestoreArrayRead(z,&a));
            }
            PetscCall(VecRestoreArrayRead(v,&x));
        }
        PetscCallMPI(MPI_Allreduce(local,global,dim,MPI_DOUBLE,MPI_SUM,comm));
        PetscCheck(core.solve(global,c),comm,PETSC_ERR_FP,"invalid Woodbury coefficients");
        double higher=0.;
        for(int i=0;i<dim;++i) {
            PetscCheck(std::isfinite(c[i]),comm,PETSC_ERR_FP,"invalid Woodbury coefficient");
            higher=std::max(higher,std::abs(c[i]-global[i]));
        }
        if(paired&&!used&&higher>0.) {
            PetscCall(VecSet(p.get(),0.));
            for(int i=0;i<dim;++i) PetscCall(VecAXPY(p.get(),c[i],col[i].image[3].get()));
            PetscReal delta;
            PetscCall(VecNorm(p.get(),NORM_2,&delta));
            PetscCheck(std::isfinite(delta)&&delta>0.,comm,PETSC_ERR_FP,"no pressure correction");
            PetscCall(PetscPrintf(comm,"trip_pressure generation=%d rank=%d delta=%.10g\n",generation,dim,double(delta)));
        }
        for(int j=0;j<(paired?4:3);++j) {
            Vec v=root?root:field[j];
            PetscScalar *x;
            PetscCall(VecGetArray(v,&x));
            for(int i=0;i<dim;++i) {
                Vec z=col[i].image[j].get();
                const PetscScalar* a;
                PetscCall(VecGetArrayRead(z,&a));
                if(root) for(size_t k=0;k<map[j].size();++k) x[map[j][k]]+=c[i]*a[k];
                else for(size_t k=0;k<map[j].size();++k) x[k]+=c[i]*a[k];
                PetscCall(VecRestoreArrayRead(z,&a));
            }
            PetscCall(VecRestoreArray(v,&x));
        }
        if(!used&&higher>0.) {
            PetscCall(PetscPrintf(comm,"trip_apply generation=%d rank=%d higher=%.10g\n",generation,dim,higher));
            used=true;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};
}
