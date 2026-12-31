#include "../../core/kernel_threads.hpp"
#include "outer_fgmres.hpp"
#include "../../core/collective_stage.hpp"
#include "eonsim/linear_system.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <memory>

// Only the registered method owns the fields of its KSP. Do not patch the
// operations of an existing FGMRES. Keep the PETSc implementation interface
// local and retain the stock solver on unsupported builds.
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX) && __has_include(<petsc/private/kspimpl.h>)
#define EON_OUTER_KSP_AVAILABLE
#include <petsc/private/kspimpl.h>
#include "arnoldi_panel.hpp"
#include "outer_spmv.hpp"
#include "nest_product.hpp"
#include "bipn_panel.hpp"
#include "strict_ritz.hpp"
#include "../preconditioner/roundtrip.hpp"
#endif

namespace eonsim::nonlinear_detail {
namespace {
struct Options {
    int batch=1,restart=0;
    bool single=false,packed=false,adaptive=false,report=false,block_qr=false,trim=false,reuse=false,stream=false,pin=false;
    bool parallel_spmv=false,pairs=false,tiles=false,early=false;
    double strict_rtol=0;
    PetscInt owned=1,halo=1,arnoldi=1,ritz_interval=12;
    PetscBool poll=PETSC_FALSE,ritz=PETSC_FALSE;
};
#ifdef EON_OUTER_KSP_AVAILABLE
using Owner=PetscOwner<Vec,VecDestroy>;
constexpr int width=4;
enum Operation { multiply,dot,update,norm,scale,reduce };
struct State {
    Options opt;
    BipnPanel bi;
    StrictRitz ritz;
    PetscInt local_threads=1,halo_threads=1;
    PetscBool poll=PETSC_FALSE;
    pc_detail::RoundTrip* trip=nullptr;
    ArnoldiPanel basis;
    std::uint64_t dot_vectors=0;
    OuterSpMV op;
    NestProduct* split=nullptr;
    PetscLogEvent events[6]{};
    Owner seed,residual,answer,check_rhs;
    std::array<Owner,width> images;
    std::vector<Owner> storage;
    std::vector<Vec> z;
    std::vector<double> h,g,c,s,y,work,gram;
    int ld=0,cols=0,limit=0,extra=0,batches=0,cycles=0;
    bool packed=false,lagged=false,fuse=false,reported_fallback=false;
    bool fuse_vectors=false;
    PetscInt fused_products=0,fused_updates=0;
    PetscInt parallel_calls=0,initial_pairs=-1,tile_calls=0,initial_tiles=-1;
    int spmv_team=1;
    double previous_diag=0.,previous_rhs=0.,pack_seconds=0.;
    PetscInt n=0;
    MPI_Comm comm=MPI_COMM_NULL;
    Mat A=nullptr;

    template<typename F>
    void timed(Operation event,F fn) {
        EONSIM_PETSC(PetscLogEventBegin(events[event],nullptr,nullptr,nullptr,nullptr));
        try { fn(); }
        catch(...) {
            (void)PetscLogEventEnd(events[event],nullptr,nullptr,nullptr,nullptr);
            throw;
        }
        EONSIM_PETSC(PetscLogEventEnd(events[event],nullptr,nullptr,nullptr,nullptr));
    }
    void allocate(KSP ksp) {
        comm=PetscObjectComm(reinterpret_cast<PetscObject>(ksp));
        const int m=opt.restart;
        ld=m+1;
        EONSIM_PETSC(VecGetLocalSize(ksp->vec_rhs,&n));
        if(!seed.get()) {
            collective::local_stage(comm,"FGMRES panels",[&] {
                if(bi.mode&&bi.labels[0].size()!=static_cast<std::size_t>(n))
                    throw std::runtime_error("BIPN physical groups do not match the distributed RHS");
                basis.resize(n,ld);
                z.resize(m+int(bi.mode==1)); storage.resize(z.size());
                h.resize(ld*m); g.resize(ld); c.resize(m); s.resize(m);
                y.resize(m); work.resize(ld); gram.resize(width*(ld+width));
            });
            auto make=[&](Owner& v){ EONSIM_PETSC(VecDuplicate(ksp->vec_rhs,v.put())); };
            make(seed); make(answer); make(residual);
            if(opt.early) make(check_rhs);
            for(int j=0;j<(bi.mode?3:opt.batch);++j) make(images[j]);
            for(std::size_t i=0;i<z.size();++i) { make(storage[i]); z[i]=storage[i].get(); }
        }
        EONSIM_PETSC(KSPGetOperators(ksp,&A,nullptr));
        const auto begin=opt.report?MPI_Wtime():0.;
        split=opt.packed?NestProduct::find(A):nullptr;
        packed=split||(opt.packed&&op.prepare(A,ksp->vec_rhs,opt.trim,opt.reuse,opt.stream,opt.pin,opt.tiles));
        if(opt.pairs&&(!packed||split)) throw std::runtime_error("Interleaved panels require packed AIJ");
        if(opt.tiles&&(!packed||split)) throw std::runtime_error("Coupled tiles require packed AIJ");
        if(opt.tiles&&initial_tiles<0) {
            const PetscInt count=op.tile_count();
            collective::check(comm,MPI_Allreduce(&count,&initial_tiles,1,MPIU_INT,MPI_SUM,comm));
        } else if(!opt.tiles) initial_tiles=-1;
        // One global count on the first graph: rank 0 could own solid rows only.
        if(opt.pairs&&initial_pairs<0) {
            op.set_pairs(true);
            collective::check(comm,MPI_Allreduce(&op.pair_count,&initial_pairs,1,MPIU_INT,MPI_SUM,comm));
        } else if(!opt.pairs) { op.set_pairs(false); initial_pairs=-1; }
        if(!reported_fallback&&((opt.packed&&!packed)||((!packed||split)&&(opt.owned>1||opt.halo>1||opt.poll)))) {
            EONSIM_PETSC(PetscPrintf(comm,"optimization_fallback kernel=spmv effective=%s reason=incompatible storage or team\n",
                                      split?"MatNest":"MatMult"));
            reported_fallback=true;
        }
        local_threads=opt.owned;
        halo_threads=opt.halo;
        poll=opt.poll;
        basis.workers=opt.arnoldi;
        op.threads(local_threads,halo_threads,poll);
        ritz.interval=opt.ritz_interval;
        ritz.enabled=opt.ritz&&ksp->rtol<=opt.strict_rtol;
        PetscObject hook=nullptr;
        EONSIM_PETSC(PetscObjectQuery((PetscObject)ksp->pc,"EONFeedback",&hook));
        void* raw=nullptr;
        if(hook) EONSIM_PETSC(PetscContainerGetPointer((PetscContainer)hook,&raw));
        trip=static_cast<pc_detail::RoundTrip*>(raw);
        if(opt.report) pack_seconds=MPI_Wtime()-begin;
        extra=batches=cycles=cols=0;
        dot_vectors=0;
        fused_products=fused_updates=0;
        parallel_calls=tile_calls=0;
        spmv_team=1;
        const auto flags=fsi_kernels();
        if(bi.mode) bi.start(ksp->vec_rhs);
        fuse=!bi.mode&&packed&&!split&&opt.batch==1&&!opt.single&&(flags&2048);
        if(opt.parallel_spmv&&(!packed||split||fuse))
            throw std::runtime_error("Threaded SpMV requires packed AIJ without fused Arnoldi slabs");
        fuse_vectors=!bi.mode&&opt.batch==1&&!opt.single&&(flags&32768);
    }
    void product(Vec x,Vec w) {
        if(split) timed(multiply,[&]{ split->apply<1>(&x,&w); });
#ifdef _OPENMP
        else if(opt.parallel_spmv) timed(multiply,[&] {
            const int team=op.apply_completed<true>(x,w,[](PetscInt,const double*) noexcept {});
            spmv_team=parallel_calls?std::min(spmv_team,team):team;
            ++parallel_calls;
        });
#endif
        else if(packed) timed(multiply,[&]{ op.apply(A,x,w); tile_calls+=opt.tiles; });
        else EONSIM_PETSC(MatMult(A,x,w));
    }
    void sum(double* values,int count) {
        if(bi.mode) ++bi.reductions;
        timed(reduce,[&]{
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,values,count,MPI_DOUBLE,MPI_SUM,comm));
        });
    }
    void store(int col,Vec v) {
        timed(update,[&]{
            const double* a=nullptr;
            EONSIM_PETSC(VecGetArrayRead(v,&a));
            basis.store(col,a);
            EONSIM_PETSC(VecRestoreArrayRead(v,&a));
        });
    }
    void subtract(int count,Vec v,const double* values) {
        timed(update,[&]{
            for(int i=0;i<count;++i) work[i]=-values[i];
            double* a=nullptr;
            EONSIM_PETSC(VecGetArray(v,&a));
            basis.add(count,work.data(),a);
            EONSIM_PETSC(VecRestoreArray(v,&a));
        });
    }
    double project_norm(int count,Vec v,const double* values) {
        double squared=0.;
        timed(update,[&]{
            for(int i=0;i<count;++i) work[i]=-values[i];
            double* a=nullptr;
            EONSIM_PETSC(VecGetArray(v,&a));
            squared=basis.add_norm2(count,work.data(),a);
            EONSIM_PETSC(VecRestoreArray(v,&a));
        });
        ++fused_updates;
        // Still a measured two-reduction Arnoldi step. Extreme magnitudes
        // use the original norm implementation on every rank.
        sum(&squared,1);
        if(std::isnormal(squared)&&squared>0.) return std::sqrt(squared);
        double fallback=0.;
        EONSIM_PETSC(VecNorm(v,NORM_2,&fallback));
        return fallback;
    }
    // A block of q candidate images W. Reduce [V'W, W'W] together.
    // After cancellation, use a fresh projection and measured residual norm.
    void products(int count,int q,bool combined) {
        const int stride=count+(combined?q:0);
        timed(dot,[&]{
            const double* a[width]{};
            for(int j=0;j<q;++j) {
                EONSIM_PETSC(VecGetArrayRead(images[j].get(),&a[j]));
                auto* values=gram.data()+stride*j;
                basis.dots(count,a[j],values);
                if(opt.report) dot_vectors+=basis.dot_vectors(count);
                if(combined) {
                    for(int k=0;k<=j;++k) {
                        double t=0.;
                        for(PetscInt i=0;i<n;++i) t+=a[j][i]*a[k][i];
                        values[count+k]=t;
                    }
                    std::fill(values+count+j+1,values+stride,0.);
                }
            }
            if(lagged) {
                const double* t=nullptr;
                EONSIM_PETSC(VecGetArrayRead(residual.get(),&t));
                double d=0.;
                for(PetscInt i=0;i<n;++i) d+=t[i]*t[i];
                EONSIM_PETSC(VecRestoreArrayRead(residual.get(),&t));
                gram[stride*q]=d;
            }
            for(int j=0;j<q;++j) EONSIM_PETSC(VecRestoreArrayRead(images[j].get(),&a[j]));
        });
        sum(gram.data(),stride*q+int(lagged));
        ++batches;
    }
    double direct(int count,Vec v,double* coeff) {
        // A second pass restores orthogonality at a small or rejected pivot.
        ++extra;
        timed(dot,[&] {
            const double* a=nullptr;
            EONSIM_PETSC(VecGetArrayRead(v,&a));
            basis.dots(count,a,y.data());
            if(opt.report) dot_vectors+=basis.dot_vectors(count);
            EONSIM_PETSC(VecRestoreArrayRead(v,&a));
        });
        sum(y.data(),count);
        subtract(count,v,y.data());
        for(int i=0;i<count;++i) coeff[i]+=y[i];
        double length=0;
        EONSIM_PETSC(VecNorm(v,NORM_2,&length));
        return length;
    }
    // Two exchanges per block, irrespective of the number of columns.
    // Reducing the Gram matrix *after* removing V avoids subtracting two
    // large, nearly equal inner products for an already well-resolved mode.
    int residual_qr(int start,int q) {
        const int count=start+1;
        products(count,q,false);
        Vec vectors[width]{};
        for(int j=0;j<q;++j) {
            vectors[j]=images[j].get();
            auto* col=h.data()+(start+j)*ld;
            std::copy_n(gram.data()+j*count,count,col);
            std::fill(col+count,col+count+j,0.);
            subtract(count,vectors[j],col);
        }
        // Reorthogonalize against the old space. Computing the correction
        // together with the small Gram matrix avoids a third exchange.
        products(count,q,true);
        std::array<double,width*width> small{};
        for(int j=0;j<q;++j) {
            const double* correction=gram.data()+j*(count+q);
            auto* col=h.data()+(start+j)*ld;
            for(int i=0;i<count;++i) col[i]+=correction[i];
            subtract(count,vectors[j],correction);
            for(int t=0;t<=j;++t) {
                const double* prior=gram.data()+t*(count+q);
                double d=correction[count+t];
                for(int i=0;i<count;++i) d-=correction[i]*prior[i];
                small[j*q+t]=d;
            }
        }
        bool repair=false;
        for(int j=0;j<q;++j) {
            const int k=start+j;
            auto* col=h.data()+k*ld;
            const double raw=small[j*q+j];
            double pivot=raw;
            for(int t=0;t<j&&!repair;++t) {
                const auto* prior=h.data()+(start+t)*ld;
                double v=small[j*q+t];
                for(int i=0;i<t;++i) v-=col[count+i]*prior[count+i];
                col[count+t]=v/prior[count+t];
                pivot-=col[count+t]*col[count+t];
            }
            double original=raw;
            for(int i=0;i<count;++i) original+=col[i]*col[i];
            repair=repair||!std::isfinite(original)||!(pivot>1.e-4*raw&&pivot>1.e-12*original);
            Vec w=vectors[j];
            double length;
            if(repair) {
                std::fill(col+count,col+count+j,0.);
                length=direct(k+1,w,col);
            } else {
                for(int t=0;t<j;++t) work[t]=-col[count+t];
                if(j) EONSIM_PETSC(VecMAXPY(w,j,work.data(),vectors));
                length=std::sqrt(pivot);
            }
            if(length<=64.*PETSC_MACHINE_EPSILON*std::sqrt(original)) length=0.;
            col[k+1]=length;
            if(!std::isfinite(length)||length<=std::numeric_limits<double>::min()) return j+1;
            EONSIM_PETSC(VecScale(w,1./length));
            store(k+1,w);
        }
        return q;
    }

    // Preserve the unrotated triangular factor until the entire panel is
    // projected. A flexibly preconditioned direction is retained as computed;
    // H represents A*Z, never a polynomial approximation to the true residual.
    int project(int start,int q) {
        if(opt.block_qr&&q>1) return residual_qr(start,q);
        const bool combined=opt.single||q>1;
        const int count=start+1,stride=count+(combined?q:0);
        if(fuse) {
            // Local dots were computed as the SpMV emitted completed slabs.
            sum(gram.data(),count);
            ++batches;
        } else products(count,q,combined);
        if(lagged) {
            // The Pythagorean norm from the last column only provided a
            // provisional scaling. Recover its actual length in this reduction
            // and repair the last Givens rotation before extending the QR.
            // Z is kept exactly as applied, a valid flexible search direction.
            const double d=std::sqrt(gram[stride*q]);
            if(!(d>0.)||!std::isfinite(d)) return 0;
            gram[start]/=d;
            EONSIM_PETSC(VecScale(residual.get(),1./d));
            store(start,residual.get());
            auto* last=h.data()+(start-1)*ld;
            last[start-1]=previous_diag;
            last[start]*=d;
            g[start-1]=previous_rhs;
            if(!finish_rotation(start-1)) return 0;
        }
        lagged=false;
        bool retry=false;
        for(int j=0;j<q;++j) {
            const int k=start+j;
            double* col=h.data()+k*ld;
            const auto* a=gram.data()+stride*j;
            std::copy_n(a,count,col);
            for(int t=0;t<j;++t) {
                const auto* prior=h.data()+(start+t)*ld;
                double v=a[count+t];
                for(int i=0;i<count+t;++i) v-=col[i]*prior[i];
                col[count+t]=v/prior[count+t];
            }
            Vec w=images[j].get();
            if(!fuse_vectors) subtract(k+1,w,col);
            double length=0.;
            if(fuse_vectors) length=project_norm(k+1,w,col);
            else if(combined) {
                const double raw=a[count+j];
                double pivot=raw;
                for(int i=0;i<=k;++i) pivot-=col[i]*col[i];
                const bool delayed=opt.single&&opt.batch==1;
                retry=retry||!std::isfinite(raw)||!(pivot>(delayed?1.e-10:1.e-3)*raw);
                lagged=delayed&&!retry;
                length=retry?direct(k+1,w,col):std::sqrt(pivot);
            } else EONSIM_PETSC(VecNorm(w,NORM_2,&length));
            // A dependent Newton direction can terminate the block early,
            // even if roundoff leaves a tiny nonzero vector after CGS2.
            if(combined&&std::isfinite(a[count+j])&&a[count+j]>=0.&&
               length<=64.*PETSC_MACHINE_EPSILON*std::sqrt(a[count+j])) length=0.;
            col[k+1]=length;
            if(!std::isfinite(length)||length<=std::numeric_limits<double>::min()) return j+1;
            if(fuse_vectors) {
                timed(scale,[&]{
                    double* a=nullptr;
                    EONSIM_PETSC(VecGetArray(w,&a));
                    basis.normalize_store(k+1,1./length,a);
                    EONSIM_PETSC(VecRestoreArray(w,&a));
                });
            } else {
                EONSIM_PETSC(VecScale(w,1./length));
                store(k+1,w);
            }
        }
        return q;
    }
    bool rotate(int k) {
        auto* col=h.data()+k*ld;
        for(int i=0;i<k;++i) {
            const double x=col[i],v=col[i+1];
            col[i]=c[i]*x+s[i]*v; col[i+1]=-s[i]*x+c[i]*v;
        }
        previous_diag=col[k];
        previous_rhs=g[k];
        return finish_rotation(k);
    }
    bool finish_rotation(int k) {
        auto* col=h.data()+k*ld;
        const auto d=std::hypot(col[k],col[k+1]);
        if(!std::isfinite(d)||d==0.) return false;
        c[k]=col[k]/d; s[k]=col[k+1]/d;
        col[k]=d;
        g[k+1]=-s[k]*g[k];
        g[k]*=c[k];
        cols=k+1;
        return true;
    }
    void solution(KSP ksp,Vec out) {
        for(int i=cols-1;i>=0;--i) {
            double x=g[i];
            for(int j=i+1;j<cols;++j) x-=h[j*ld+i]*y[j];
            y[i]=x/h[i*ld+i];
        }
        if(out!=ksp->vec_sol) EONSIM_PETSC(VecCopy(ksp->vec_sol,out));
        if(cols) EONSIM_PETSC(VecMAXPY(out,cols,y.data(),z.data()));
    }
    void check(KSP ksp,double r) {
        ksp->rnorm=r;
        EONSIM_PETSC(KSPLogResidualHistory(ksp,r));
        EONSIM_PETSC(KSPMonitor(ksp,ksp->its,r));
        EONSIM_PETSC((*ksp->converged)(ksp,ksp->its,r,&ksp->reason,ksp->cnvP));
    }
    // Flexible Arnoldi with a variable number of images per PC call.
    // QR gives A*Z = V*H even when successive right PCs are nonlinear.
    // Append the complete image first so a dependent trailing field can
    // be dropped without losing the original search direction.
    void split_cycle(KSP ksp,Vec v,int& applied,bool& plain) {
        // Explore two- and three-direction panels, then compare their
        // contraction per second. One collective at a decision boundary
        // keeps all ranks on the same branch even under load imbalance.
        int active=2,samples=0;
        double efficiency[2]{},gain=0.,elapsed=0.;
        while(cols<limit&&!ksp->reason&&ksp->its<ksp->max_it) {
            const int first=cols;
            const bool tune=bi.mode==4&&!plain;
            const double begin=tune?MPI_Wtime():0.;
            const int want=plain?1:(bi.mode==3?3:(tune?active:2));
            const int q=bi.mode==1?want:std::min(want,limit-first);
            Vec w[3]={images[0].get(),images[1].get(),images[2].get()};
            EONSIM_PETSC(KSP_PCApply(ksp,v,z[first]));
            ++applied;
            ++ksp->its;
            if(q==1) product(z[first],w[0]);
            else {
                timed(multiply,[&]{ bi.multiply(A,q,z.data()+first,w); });
                if(bi.mode==1) timed(dot,[&]{
                    bi.local_fit(v,z.data()+first,w,[&](double* d,int len){ sum(d,len); });
                });
            }
            const int size=bi.mode==1?1:q;
            const double before=std::abs(g[first]);
            int used=0;
            if(bi.batch&&size>1) used=residual_qr(first,size);
            else for(;used<size;) {
                if(used) std::swap(images[0],images[used]);
                const int k=first+used;
                residual_qr(k,1);
                if(used) std::swap(images[0],images[used]);
                ++used;
                if(!(h[k*ld+k+1]>0.)) break;
            }
            for(int j=0;j<used;++j) {
                const int k=first+j;
                // Guard against a numerically empty column after the
                // previous rotations. A happy breakdown can still solve.
                const auto* col=h.data()+ld*k;
                if(!std::isfinite(col[k+1])||!rotate(k)) break;
                double mag=0.;
                for(int i=0;i<=k;++i) mag=std::max(mag,std::abs(col[i]));
                if(std::abs(col[k])<=128.*PETSC_MACHINE_EPSILON*mag) {
                    cols=k;
                    g[k]=previous_rhs;
                    break;
                }
            }
            const int kept=cols-first;
            bi.retained+=kept;
            bi.dropped+=size-kept;
            if(!kept) {
                if(plain) ksp->reason=KSP_DIVERGED_BREAKDOWN;
                else { plain=true; ++bi.fallback; }
                break;
            }
            check(ksp,std::abs(g[cols]));
            if(ksp->reason) break;
            const double ratio=std::abs(g[cols])/before;
            if(kept!=size||h[(cols-1)*ld+cols]==0.||!std::isfinite(ratio)) {
                if(!plain) { plain=true; ++bi.fallback; }
                break;
            }
            if(cols==limit) break;
            if(tune&&q==active) {
                gain-=std::log(std::clamp(ratio,1.e-16,1.));
                elapsed+=MPI_Wtime()-begin;
                if(++samples==3) {
                    double slow=0.;
                    timed(reduce,[&]{
                        collective::check(comm,MPI_Allreduce(&elapsed,&slow,1,MPI_DOUBLE,MPI_MAX,comm));
                    });
                    ++bi.reductions;
                    efficiency[active-2]=gain/std::max(slow,1.e-12);
                    active=(cols==6||efficiency[1]>1.05*efficiency[0])?3:2;
                    elapsed=gain=0.;
                    samples=0;
                }
            }
            // Project the current least-squares residual onto the NEW
            // Arnoldi slab only. Its coordinates are the trailing column
            // of Q_Givens. At width one this is ordinary Arnoldi up to sign.
            double t=1.,length=0.,alpha[3]{};
            for(int j=kept-1;j>=0;--j) {
                alpha[j]=t*c[first+j];
                length=std::hypot(length,alpha[j]);
                t*=-s[first+j];
            }
            if(kept>1&&length<1.e-12) {
                if(!plain) { plain=true; ++bi.fallback; }
                break;
            }
            if(kept==1) EONSIM_PETSC(VecCopy(w[0],seed.get()));
            else {
                for(int j=0;j<kept;++j) alpha[j]/=length;
                EONSIM_PETSC(VecSet(seed.get(),0.));
                EONSIM_PETSC(VecMAXPY(seed.get(),kept,alpha,w));
            }
            v=seed.get();
        }
    }
    void run(KSP ksp) {
        allocate(ksp);
        ksp->its=0;
        ksp->reason=KSP_CONVERGED_ITERATING;
        op.phases={};
        op.phases.enabled=opt.early;
        // Observe existing search directions without another PCApply. Extra
        // products use the original operator and a private residual vector.
        double initial=0.,unit_defect=-1.,started=0.,excluded=0.;
        double early[6]={-1.,-1.,-1.,-1.,-1.,-1.};
        int residual_products=0;
        bool plain=false;
        if(!limit) limit=opt.restart;
        Vec v=residual.get();
        const int lower=std::min(16,opt.restart);
        while(!ksp->reason&&ksp->its<ksp->max_it) {
            ++cycles;
            lagged=false;
            if(!ksp->its&&ksp->guess_zero) EONSIM_PETSC(VecCopy(ksp->vec_rhs,v));
            else {
                if(packed&&opt.reuse) { product(ksp->vec_sol,v); ++residual_products; }
                else EONSIM_PETSC(MatMult(A,ksp->vec_sol,v));
                EONSIM_PETSC(VecAYPX(v,-1.,ksp->vec_rhs));
            }
            double beta=0.;
            EONSIM_PETSC(VecNorm(v,NORM_2,&beta));
            if(!ksp->its&&trip) EONSIM_PETSC(trip->observe_residual(v));
            if(!ksp->its&&ritz.enabled) ritz.project(A,ksp->vec_sol,ksp->vec_rhs,v,beta);
            if(!ksp->its) check(ksp,beta);
            else {
                ksp->rnorm=beta;
                EONSIM_PETSC((*ksp->converged)(ksp,ksp->its,beta,&ksp->reason,ksp->cnvP));
            }
            if(ksp->reason) break;
            if(!(beta>0.)||!std::isfinite(beta)) { ksp->reason=KSP_DIVERGED_BREAKDOWN; break; }
            if(opt.early&&!ksp->its) { initial=beta; started=MPI_Wtime(); }
            g[0]=beta;
            EONSIM_PETSC(VecScale(v,1./beta));
            store(0,v);
            const int budget=static_cast<int>(std::min<PetscInt>(limit,ksp->max_it-ksp->its));
            int applied=0;
            if(bi.mode) split_cycle(ksp,v,applied,plain);
            else while(!ksp->reason&&cols<budget) {
                const int start=cols,q=std::min(opt.batch,budget-start);
                // Build Newton directions (A M^{-1}-I) within the panel.
                // Do not assume that PCApply is linear: retain each z explicitly.
                Vec input=v;
                for(int j=0;j<q;++j) {
                    EONSIM_PETSC(KSP_PCApply(ksp,input,z[start+j]));
                    if(fuse) {
                        std::size_t cursor=0;
                        const int count=start+1;
                        std::fill_n(gram.data(),count,0.);
                        timed(multiply,[&] {
                            op.apply_completed(z[start],images[0].get(),[&](PetscInt end,const double* dst) noexcept {
                                if(end==n||static_cast<std::size_t>(end)>=cursor+ArnoldiPanel::slab_size)
                                    basis.complete_dots(count,dst,gram.data(),cursor,end);
                            });
                        });
                        assert(cursor==static_cast<std::size_t>(n));
                        if(opt.report) dot_vectors+=basis.dot_vectors(count);
                        ++fused_products;
                        tile_calls+=opt.tiles;
                    } else product(z[start+j],images[j].get());
                    if(opt.early&&!ksp->its) {
                        const double t=MPI_Wtime();
                        EONSIM_PETSC(VecWAXPY(check_rhs.get(),-1.,images[0].get(),input));
                        EONSIM_PETSC(VecNorm(check_rhs.get(),NORM_2,&unit_defect));
                        excluded+=MPI_Wtime()-t;
                    }
                    if(j+1<q) {
                        if(j==0) EONSIM_PETSC(VecWAXPY(seed.get(),-1.,input,images[j].get()));
                        else EONSIM_PETSC(VecAYPX(seed.get(),-1.,images[j].get()));
                        input=seed.get();
                    }
                }
                // Charge every PC application, including an unused tail on
                // happy breakdown. This preserves the total iteration budget.
                ksp->its+=q;
                applied+=q;
                const int used=project(start,q);
                for(int j=0;j<used;++j) {
                    if(!rotate(start+j)) break;
                }
                if(cols==start) { ksp->reason=KSP_DIVERGED_BREAKDOWN; break; }
                // Check convergence at block boundaries, never beyond max_it.
                check(ksp,std::abs(g[cols]));
                if(opt.early&&(ksp->its==1||ksp->its==5||ksp->its==10)) {
                    const auto i=ksp->its==1?0:ksp->its==5?2:4;
                    const double t=MPI_Wtime();
                    early[i+1]=t-started-excluded;
                    solution(ksp,answer.get());
                    EONSIM_PETSC(MatMult(A,answer.get(),check_rhs.get()));
                    EONSIM_PETSC(VecAYPX(check_rhs.get(),-1.,ksp->vec_rhs));
                    EONSIM_PETSC(VecNorm(check_rhs.get(),NORM_2,&early[i]));
                    early[i]/=initial;
                    excluded+=MPI_Wtime()-t;
                }
                if(ksp->reason||cols<start+q||h[(cols-1)*ld+cols]==0.) break;
                if(lagged) {
                    std::swap(residual,images[0]);
                    v=residual.get();
                } else v=images[used-1].get();
            }
            const int completed=cols;
            if(!completed) {
                if(bi.mode&&plain&&!ksp->reason) continue;
                break;
            }
            solution(ksp,ksp->vec_sol);
            if(ritz.enabled&&ksp->reason>0) ritz.learn(A,completed,z.data());
            cols=0;
            v=residual.get();
            if(bi.mode&&bi.mode!=1&&!plain&&!ksp->reason&&std::abs(g[completed])>.9*beta) {
                plain=true;
                ++bi.fallback;
            }
            if(opt.adaptive) {
                // Reserve headroom for the next solve. Slow or incomplete
                // cycles grow back to the configured cap, not beyond it.
                if(!ksp->reason||std::abs(g[completed])>.2*beta)
                    limit=std::min(opt.restart,limit+16);
                else if(ksp->reason>0&&cycles==1)
                    limit=std::clamp(((completed+15)/8)*8,lower,opt.restart);
            }
            if(opt.report) EONSIM_PETSC(PetscPrintf(comm,
                "outer_cycle cycle=%d used=%d retained=%d budget=%d next=%d batch=%d packed=%d projection_batches=%d fallback=%d\n",
                cycles,applied,completed,budget,limit,opt.batch,int(packed),batches,extra));
        }
        if(!ksp->reason) ksp->reason=KSP_DIVERGED_ITS;
        if(opt.early) {
            const auto& m=op.phases;
            double local[]={m.post,m.local,m.wait,m.remote,early[1],early[3],early[5]},peak[7]{};
            collective::check(comm,MPI_Reduce(local,peak,7,MPI_DOUBLE,MPI_MAX,0,comm));
            EONSIM_PETSC(PetscPrintf(comm,"early_krylov initial=%.13g unit_defect=%.13g "
                "r1=%.13g r5=%.13g r10=%.13g t1=%.10g t5=%.10g t10=%.10g "
                "post=%.10g local=%.10g wait=%.10g remote=%.10g\n",
                initial,unit_defect,early[0],early[2],early[4],peak[4],peak[5],peak[6],
                peak[0],peak[1],peak[2],peak[3]));
        }
        if(opt.report&&bi.mode) EONSIM_PETSC(PetscPrintf(comm,
            "bipn mode=%d batch=%d fuse=%d steps=%lld fused=%d dropped=%d retained=%d reductions=%d fallback=%d triples=%d\n",
            bi.mode,int(bi.batch),int(bi.fuse),static_cast<long long>(ksp->its),bi.fused,bi.dropped,
            bi.retained,bi.reductions,bi.fallback,bi.triples));
        if(trip&&ksp->reason>0) EONSIM_PETSC(trip->observe_pressure(ksp->vec_sol));
        if(opt.report&&(local_threads>1||halo_threads>1||basis.workers>1)) EONSIM_PETSC(PetscPrintf(comm,
              "tangent_team owned=%d halo=%d progress=%d fixed=%d arnoldi=%d\n",int(local_threads),int(halo_threads),int(poll),int(op.persistent()),basis.workers));
        if(opt.report) EONSIM_PETSC(PetscPrintf(comm,
            "outer_pack packed=%d cache_hit=%d residual_products=%d prepare_seconds=%.12g persistent=%d single=%d "
            "arnoldi_lanes=%d arnoldi_dot_vectors_rank0=%llu fused_products=%lld fused_updates=%lld "
            "spmv_team=%d spmv_parallel_calls=%lld paired=%d initial_pairs=%lld "
            "tiles=%d tile_calls=%lld initial_tiles=%lld\n",
            int(packed),int(split||(packed&&op.cache_hit())),residual_products,pack_seconds,int(!split&&packed&&op.persistent()),int(opt.single),
            ArnoldiPanel::lanes,static_cast<unsigned long long>(dot_vectors),static_cast<long long>(fused_products),
            static_cast<long long>(fused_updates),spmv_team,static_cast<long long>(parallel_calls),int(opt.pairs),static_cast<long long>(opt.pairs?initial_pairs:0),
            int(opt.tiles),static_cast<long long>(tile_calls),static_cast<long long>(opt.tiles?initial_tiles:0)));
    }
};

State& state(KSP ksp) { return *static_cast<State*>(ksp->data); }

PetscErrorCode solve(KSP ksp) {
    PetscCheck(!ksp->transpose_solve,PetscObjectComm((PetscObject)ksp),PETSC_ERR_SUP,
               "Outer Arnoldi requires ordinary forward solves");
    try { state(ksp).run(ksp); }
    catch(const std::exception& e) { SETERRQ(PetscObjectComm((PetscObject)ksp),PETSC_ERR_LIB,"%s",e.what()); }
    return PETSC_SUCCESS;
}
PetscErrorCode build(KSP ksp,Vec dest,Vec* out) {
    auto& w=state(ksp);
    if(!dest&&!w.cols) { *out=ksp->vec_sol; return PETSC_SUCCESS; }
    *out=dest?dest:w.answer.get();
    try { w.solution(ksp,*out); }
    catch(const std::exception& e) { SETERRQ(PetscObjectComm((PetscObject)ksp),PETSC_ERR_LIB,"%s",e.what()); }
    return PETSC_SUCCESS;
}
PetscErrorCode reset(KSP ksp) {
    auto& w=state(ksp);
    w.storage.clear(); w.z.clear(); w.answer={}; w.check_rhs={}; w.seed={}; w.residual={}; w.images={};
    w.bi.mask={}; w.bi.reference={};
    w.cols=w.limit=0;
    w.ritz=StrictRitz{};
    return PETSC_SUCCESS;
}
PetscErrorCode create(KSP ksp) {
    PetscCall(KSPSetSupportedNorm(ksp,KSP_NORM_UNPRECONDITIONED,PC_RIGHT,3));
    auto* ctx=new(std::nothrow) State;
    PetscCheck(ctx,PETSC_COMM_SELF,PETSC_ERR_MEM,"Outer Arnoldi allocation failed");
    ksp->data=ctx;
    ksp->ops->setup=[](KSP x)->PetscErrorCode {
        PetscCheck(state(x).opt.restart>0,PetscObjectComm((PetscObject)x),PETSC_ERR_ARG_WRONGSTATE,
                   "Enable the verified outer solver through -eon_outer, not -ksp_type");
        return PETSC_SUCCESS;
    };
    ksp->ops->solve=solve;
    ksp->ops->buildsolution=build;
    ksp->ops->reset=reset;
    ksp->ops->destroy=[](KSP x)->PetscErrorCode {
        delete static_cast<State*>(x->data);
        x->data=nullptr;
        return PETSC_SUCCESS;
    };
    const char* names[]={"EonOuterSpMV","EonOuterDot","EonOuterUpdate",
                         "EonOuterNorm","EonOuterScale","EonOuterReduce"};
    for(int i=0;i<6;++i) PetscCall(PetscLogEventRegister(names[i],KSP_CLASSID,&ctx->events[i]));
    return PETSC_SUCCESS;
}
#endif
} // namespace

void configure_outer_fgmres(KSP ksp,bool eligible,const std::vector<unsigned char>& fields,double strict_rtol) {
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(ksp));
    PetscBool enabled=PETSC_FALSE,single=PETSC_FALSE,packed=PETSC_FALSE,adaptive=PETSC_FALSE,report=PETSC_FALSE;
    PetscBool block_qr=PETSC_FALSE,trim=PETSC_FALSE,reuse=PETSC_FALSE,stream=PETSC_FALSE,pin=PETSC_FALSE;
    PetscBool pairs=PETSC_FALSE,tiles=PETSC_FALSE,early=PETSC_FALSE;
    PetscInt batch=1,restart=0,mode=0,spmv_threads=1;
    PetscBool combine=PETSC_FALSE,batched=PETSC_FALSE,verify=PETSC_FALSE;
    Options teams;
    if(strict_rtol<0) EONSIM_PETSC(KSPGetTolerances(ksp,&strict_rtol,nullptr,nullptr,nullptr));
    PetscBool scaled=PETSC_FALSE;
    collective::local_stage(comm,"Outer FGMRES options",[&] {
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_bipn_mode",&mode,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_bipn_fuse",&combine,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_bipn_batch",&batched,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_bipn_check",&verify,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer",&enabled,nullptr));
        if(enabled) {
            EONSIM_PETSC(kernel_threads("-eon_threads_spmv","-eon_p0_spmv_threads",&teams.owned,2));
            EONSIM_PETSC(kernel_threads("-eon_threads_halo","-eon_p0_halo_threads",&teams.halo,2));
            EONSIM_PETSC(kernel_threads("-eon_threads_arnoldi","-eon_p0_arnoldi_threads",&teams.arnoldi,2));
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_p0_progress",&teams.poll,nullptr));
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_p0_ritz",&teams.ritz,nullptr));
            EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_ritz_interval",&teams.ritz_interval,nullptr));
            if(teams.ritz_interval<1) throw std::runtime_error("Invalid -eon_ritz_interval");
        }
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_single",&single,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_spmv",&packed,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_spmv_pairs",&pairs,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_early_audit",&early,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_spmv_tiles",&tiles,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_outer_spmv_threads",&spmv_threads,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_adaptive",&adaptive,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_report",&report,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_block_qr",&block_qr,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_trim",&trim,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_reuse",&reuse,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_stream",&stream,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_fixed_halo",&pin,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_outer_batch",&batch,nullptr));
    });
    KSPType type=nullptr;
    EONSIM_PETSC(KSPGetType(ksp,&type));
    if(enabled&&type&&!std::strcmp(type,KSPFGMRES)) {
        EONSIM_PETSC(KSPGMRESGetRestart(ksp,&restart));
        PCSide side;
        EONSIM_PETSC(KSPGetPCSide(ksp,&side));
        EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
        eligible=eligible&&side==PC_RIGHT&&!scaled;
    }
    const PetscInt options[]={enabled,single,packed,spmv_threads,adaptive,report,batch,restart,block_qr,trim,reuse,stream,pin,mode,combine,batched,verify,pairs,tiles,early,
                              teams.owned,teams.halo,teams.arnoldi,teams.ritz_interval,teams.poll,teams.ritz,scaled,eligible};
    constexpr int count=sizeof(options)/sizeof(PetscInt);
    PetscInt lo[count]{},hi[count]{};
    collective::check(comm,MPI_Allreduce(options,lo,count,MPIU_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(options,hi,count,MPIU_INT,MPI_MAX,comm));
    if(!std::equal(lo,lo+count-1,hi)||(!enabled&&(single||packed||adaptive||report||block_qr||trim||reuse||stream||pin||batch!=1)))
        throw std::runtime_error("Inconsistent or missing -eon_outer option");
    const bool split_teams=teams.owned>1||teams.halo>1;
    if(spmv_threads!=1&&split_teams)
        throw std::runtime_error("Choose -eon_outer_spmv_threads or separate owned/halo teams");
    if(early&&(!enabled||!packed||batch!=1||mode||spmv_threads!=1||split_teams))
        throw std::runtime_error("Early residuals need packed, single-vector outer FGMRES");
    if(pairs&&(!stream||spmv_threads!=1||split_teams||mode))
        throw std::runtime_error("Interleaving needs single-threaded streamed AIJ without BIPN");
    if(tiles&&(!stream||pairs||spmv_threads!=1||split_teams||mode))
        throw std::runtime_error("Coupled tiles need single-threaded streamed AIJ without interleaving or BIPN");
#ifndef __AVX2__
    if(pairs) throw std::runtime_error("Interleaving requires AVX2");
    if(tiles) throw std::runtime_error("Coupled tiles require AVX2");
#endif
    if(spmv_threads!=1&&(spmv_threads!=2||!packed||mode))
        throw std::runtime_error("-eon_outer_spmv_threads expects 1 or 2, with packed non-BIPN SpMV for 2");
#ifndef _OPENMP
    if(spmv_threads!=1) throw std::runtime_error("Threaded SpMV needs OpenMP");
#endif
    if(mode<0||mode>4||(!mode&&(combine||batched||verify))||
       (mode&&(!enabled||batch!=1||single||block_qr||restart<3)))
        throw std::runtime_error("BIPN needs -eon_outer, mode 1..4, restart >=3, outer batch 1 and standard reductions");
    if(!enabled) return;
#ifdef EON_OUTER_KSP_AVAILABLE
    if(stream&&(!packed||trim))
        throw std::runtime_error("-eon_outer_stream requires -eon_outer_spmv and excludes -eon_outer_trim");
    if(((trim||reuse||pin)&&!packed)||(block_qr&&batch==1)||(single&&batch!=1))
        throw std::runtime_error("Outer trim, reuse and fixed halo need packed SpMV, block QR needs batch 2 or 4, single reduction needs batch 1");
    if(scaled) throw std::runtime_error("Outer Arnoldi excludes diagonal scaling");
    if(!lo[count-1]||restart<2||restart>512) {
        EONSIM_PETSC(PetscPrintf(comm,"optimization_fallback kernel=outer effective=PETSc reason=incompatible KSP or layout\n"));
        return;
    }
    if((batch!=1&&batch!=2&&batch!=4)||batch>restart)
        throw std::runtime_error("Outer Arnoldi requires unscaled, right-preconditioned, assembled verified FGMRES, restart 2..512 and batch 1, 2 or 4");
    EONSIM_PETSC(KSPRegister("eon_arnoldi",create));
    EONSIM_PETSC(KSPSetType(ksp,"eon_arnoldi"));
    EONSIM_PETSC(KSPSetPCSide(ksp,PC_RIGHT));
    EONSIM_PETSC(KSPSetNormType(ksp,KSP_NORM_UNPRECONDITIONED));
    if(mode) collective::local_stage(comm,"BIPN groups",[&] {
        auto& panel=state(ksp).bi;
        panel.mode=static_cast<int>(mode);
        panel.fuse=combine;
        panel.batch=batched;
        panel.verify=verify;
        panel.configure(fields);
    });
    state(ksp).opt={static_cast<int>(batch),static_cast<int>(restart),bool(single),bool(packed),
                    bool(adaptive),bool(report),bool(block_qr),bool(trim),bool(reuse),bool(stream),bool(pin),spmv_threads==2,bool(pairs),bool(tiles),bool(early),
                    strict_rtol,teams.owned,teams.halo,teams.arnoldi,teams.ritz_interval,teams.poll,teams.ritz};
#else
    (void)strict_rtol;
    EONSIM_PETSC(PetscPrintf(comm,"optimization_fallback kernel=outer effective=PETSc reason=unsupported build\n"));
#endif
}
} // namespace eonsim::nonlinear_detail
