#pragma once
#include "trace_regions.hpp"
#include "trace_spectrum.hpp"
#include "trace_woodbury.hpp"

namespace eonsim::pc_detail {
// Fit the scaled trace inverse on normalized structural loads.  Regions are
// material coordinates, not rank-local partitions. No dense interface matrix.
struct TraceModel {
    using Vector=PetscOwner<Vec,VecDestroy>;
    struct Column {Vector u,exact,t;};
    struct Options {
        PetscInt samples=1,keep=0,regions=1,period=0,spectrum=0,rough=0;
        PetscBool directional=PETSC_FALSE,history=PETSC_FALSE,fit=PETSC_FALSE;
        PetscReal blend=1.,ridge=.01,bound=4.;
        bool enabled=false;
        void read(MPI_Comm comm,int mode,bool report) {
            bool ok=true,used=false;
            const auto option=[&](const char* key,auto& target,auto get) {
                PetscBool set=PETSC_FALSE;
                ok&=!get(nullptr,nullptr,key,&target,&set);
                used=used||set;
            };
            if(mode==4) samples=keep=2;
            if(mode==3) fit=PETSC_TRUE;
            option("-pc_trace_samples",samples,PetscOptionsGetInt);
            option("-pc_trace_rank",keep,PetscOptionsGetInt);
            option("-pc_trace_regions",regions,PetscOptionsGetInt);
            option("-pc_trace_period",period,PetscOptionsGetInt);
            option("-pc_trace_rough",rough,PetscOptionsGetInt);
            option("-pc_trace_directional",directional,PetscOptionsGetBool);
            option("-pc_trace_history",history,PetscOptionsGetBool);
            option("-pc_trace_fit",fit,PetscOptionsGetBool);
            option("-pc_trace_blend",blend,PetscOptionsGetReal);
            option("-pc_trace_ridge",ridge,PetscOptionsGetReal);
            option("-pc_trace_bound",bound,PetscOptionsGetReal);
            ok=ok&&(!used||mode>=3);
            option("-pc_trace_spectrum",spectrum,PetscOptionsGetInt);
            enabled=mode>=3||spectrum>0;
            ok=ok&&samples>=1&&samples<=12&&keep>=0&&keep<=samples&&
                (mode!=4||keep>0)&&(mode!=3||(fit&&keep==0))&&
                spectrum>=0&&spectrum<=12&&(!spectrum||(mode!=2&&report))&&
                regions>=1&&regions<=4&&period>=0&&(!history||(period>0&&samples>1))&&
                rough>=0&&rough<samples&&(!history||!rough)&&
                (fit||(!directional&&regions==1))&&
                blend>=0.&&blend<=1.&&ridge>=0.&&ridge<=1.&&bound>=1.&&bound<=100.;
            double values[]={ok?1.:0.,double(samples),double(keep),double(regions),double(period),
                             double(spectrum),double(directional),double(history),double(fit),blend,ridge,bound,double(rough)};
            double low[13],high[13];
            EONSIM_PETSC(MPI_Allreduce(values,low,13,MPI_DOUBLE,MPI_MIN,comm));
            EONSIM_PETSC(MPI_Allreduce(values,high,13,MPI_DOUBLE,MPI_MAX,comm));
            if(!low[0]||!std::equal(low,low+13,high)) throw std::runtime_error(
                "PC plan: invalid or inconsistent trace model settings (rank <= samples <= 12, "
                "regions 1..4, history requires period, spectrum requires reporting)");
        }
    } opt;
    MPI_Comm comm=MPI_COMM_NULL;
    PcBlock layout;
    TraceRegions groups;
    TraceWoodbury wood;
    std::vector<double> gains;
    std::vector<Column> basis;
    // Pressure loads from the preceding generation, independent of the
    // nonlinear solver's H4 ring. Keep one disjoint load for validation.
    std::vector<Vector> previous;
    int collected=0;
    bool report=false,updated=false;
    PetscInt generation=0;
    double prior=1.;
    static Vector copy(Vec source) {
        Vector out;
        EONSIM_PETSC(VecDuplicate(source,out.put()));
        EONSIM_PETSC(VecCopy(source,out.get()));
        return out;
    }
    static double norm(Vec x) {
        PetscReal n;
        EONSIM_PETSC(VecNorm(x,NORM_2,&n));
        if(!std::isfinite(n)) throw std::runtime_error("nonfinite interface sample");
        return n;
    }
    void setup(MPI_Comm world,const PcBlock& fluid,double eta,bool log) {
        comm=world; report=log; prior=1./eta;
        layout.trace_groups=fluid.trace_groups;
        layout.trace_components=fluid.trace_components;
        layout.trace_reference_coordinates=fluid.trace_reference_coordinates;
        layout.trace_pressure_coordinates=fluid.trace_pressure_coordinates;
        layout.trace_pressure_vertex=fluid.trace_pressure_vertex;
        common_check(comm,std::isfinite(prior*opt.bound)&&prior/opt.bound>0.,
                     "trace impedance bounds exceed the floating point range");
    }
    bool retrain() const {return !generation||(opt.period>0&&generation%opt.period==0);}
    PetscErrorCode observe(Vec rhs) {
        PetscFunctionBeginUser;
        if(collected<static_cast<int>(previous.size())) {
            PetscCall(VecCopy(rhs,previous[collected].get()));
            ++collected;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // Gram of C Pi_i H0 u_j and the corresponding target C H* u_j.
    // Solve for gains relative to 1/eta. Ridge acts on the deviation from
    // that prior. A fixed number of cyclic sweeps solves the small box QP.
    void fit(Mat h,Mat c,const std::vector<Column>& samples) {
        const int k=groups.count();
        std::vector<double> a(k*k,0.),b(k,0.);
        std::vector<Vector> fields(k);
        for(auto& f:fields) EONSIM_PETSC(MatCreateVecs(c,nullptr,f.put()));
        Vector target,x,y;
        EONSIM_PETSC(MatCreateVecs(c,y.put(),target.put()));
        EONSIM_PETSC(VecDuplicate(y.get(),x.put()));
        for(const auto& col:samples) {
            EONSIM_PETSC(MatMult(h,col.u.get(),x.get()));
            EONSIM_PETSC(MatMult(c,col.exact.get(),target.get()));
            for(int i=0;i<k;++i) {
                groups.component(x.get(),y.get(),i);
                EONSIM_PETSC(MatMult(c,y.get(),fields[i].get()));
                EONSIM_PETSC(VecScale(fields[i].get(),prior));
            }
            for(int i=0;i<k;++i) {
                PetscScalar value;
                EONSIM_PETSC(VecDot(fields[i].get(),target.get(),&value));
                b[i]+=value;
                for(int j=0;j<=i;++j) {
                    EONSIM_PETSC(VecDot(fields[i].get(),fields[j].get(),&value));
                    a[i*k+j]+=value;
                    a[j*k+i]=a[i*k+j];
                }
            }
        }
        const auto scale=*std::max_element(a.begin(),a.end());
        common_check(comm,std::all_of(a.begin(),a.end(),[](double v){return std::isfinite(v);})&&
                     std::all_of(b.begin(),b.end(),[](double v){return std::isfinite(v);}),
                     "nonfinite trace regression");
        std::vector<double> xfit(k,1.);
        const double lambda=opt.ridge*scale;
        if(scale>0.) for(int sweep=0;sweep<128;++sweep) {
            double change=0.;
            for(int i=0;i<k;++i) {
                if(a[i*k+i]<=1.e-14*scale) continue;
                double residual=b[i]+lambda;
                for(int j=0;j<k;++j) if(i!=j) residual-=a[i*k+j]*xfit[j];
                const double next=std::clamp(residual/(a[i*k+i]+lambda),1./opt.bound,opt.bound);
                change=std::max(change,std::abs(next-xfit[i]));
                xfit[i]=next;
            }
            if(change<=1.e-12) break;
        }
        for(int i=0;i<k;++i) gains[i]=prior*(1.+opt.blend*(xfit[i]-1.));
    }

    // Compress response errors using the right singular vectors of C T in
    // an orthonormal load basis. T and U must use the same transformation.
    void compress(Mat h,Mat c,std::vector<Column>& samples) {
        basis.clear();
        if(!opt.keep||samples.empty()) return;
        TraceSpectrum pod;
        Vector z;
        EONSIM_PETSC(MatCreateVecs(c,nullptr,z.put()));
        for(auto& col:samples) {
            col.t=copy(col.exact.get());
            Vector x=copy(col.t.get());
            EONSIM_PETSC(MatMult(h,col.u.get(),x.get()));
            EONSIM_PETSC(VecAXPY(col.t.get(),-1.,x.get()));
            EONSIM_PETSC(MatMult(c,col.t.get(),z.get()));
            pod.add(z.get());
        }
        pod.report(comm,generation,report?"training":nullptr);
        for(int i=0;i<std::min<int>(opt.keep,pod.rank());++i) {
            auto& dest=basis.emplace_back();
            auto weights=pod.mode(i);
            dest.u=copy(samples[0].u.get());
            dest.t=copy(samples[0].t.get());
            EONSIM_PETSC(VecSet(dest.u.get(),0.));
            EONSIM_PETSC(VecSet(dest.t.get(),0.));
            for(int j=0;j<static_cast<int>(samples.size());++j) {
                EONSIM_PETSC(VecAXPY(dest.u.get(),weights[j],samples[j].u.get()));
                EONSIM_PETSC(VecAXPY(dest.t.get(),weights[j],samples[j].t.get()));
            }
        }
    }

    // Called before composing C H B and the matching action C H r.
    template<class Solve>
    void prepare(Mat b,Mat c,Mat h,Vec q,Vec load,Vec exact,Solve&& solve) {
        updated=retrain();
        ++generation;
        if(updated||opt.directional) groups.setup(comm,layout,b,opt.regions,opt.directional);
        if(previous.empty()&&(opt.history||report)) {
            previous.resize((opt.history?opt.samples-1:0)+1);
            for(auto& x:previous) EONSIM_PETSC(VecDuplicate(q,x.put()));
        }
        std::vector<Column> training;
        if(updated&&(opt.fit||opt.keep)) {
            for(int i=0;i<opt.samples;++i) {
                // Reserve previous[0] for validation. A constant pressure
                // keeps the dominant response even with sparse history.
                if(i&&opt.history&&i<collected) EONSIM_PETSC(VecCopy(previous[i].get(),q));
                else if(i>=opt.samples-opt.rough) {
                    // Deterministic high-frequency probes distinct from the
                    // independent 0.731 validation pattern. Fixed partition.
                    PetscInt lo,hi;
                    PetscScalar* a=nullptr;
                    EONSIM_PETSC(VecGetOwnershipRange(q,&lo,&hi));
                    EONSIM_PETSC(VecGetArrayWrite(q,&a));
                    const double omega=1.173+.359*(i-opt.samples+opt.rough);
                    for(PetscInt j=lo;j<hi;++j) a[j-lo]=std::sin(omega*(j+1));
                    EONSIM_PETSC(VecRestoreArrayWrite(q,&a));
                } else groups.pressure(q,i);
                EONSIM_PETSC(MatMult(b,q,load));
                const double initial=norm(load);
                if(initial<=1.e-30) continue;
                for(int pass=0;pass<2;++pass) for(auto& col:training) {
                    PetscScalar dot;
                    EONSIM_PETSC(VecDot(col.u.get(),load,&dot));
                    EONSIM_PETSC(VecAXPY(load,-dot,col.u.get()));
                }
                const auto scale=norm(load);
                if(scale<=1.e-10*initial) continue;
                EONSIM_PETSC(VecScale(load,1./scale));
                solve();
                auto& column=training.emplace_back();
                column.u=copy(load);
                column.exact=copy(exact);
            }
        }
        if(updated) {
            gains.assign(groups.count(),prior);
            if(opt.fit&&!training.empty()) fit(h,c,training);
        }
        groups.apply(h,gains);
        if(updated) compress(h,c,training);
        // Rebuild D=C T, V=B^T U and QD even for a frozen basis.
        wood.reset(comm);
        for(const auto& col:basis) wood.add(b,c,col.u.get(),col.t.get());
        wood.finish();
        if(report) {
            EONSIM_PETSC(PetscPrintf(comm,"trace_basis generation=%" PetscInt_FMT
                " rebuilt=%d samples=%d rank=%d geometric=%d observed=%d\n",
                generation,int(updated),int(training.size()),wood.dim,int(groups.geometric()),collected));
            for(int i=0;i<groups.count();++i)
                EONSIM_PETSC(PetscPrintf(comm,"trace_gain generation=%" PetscInt_FMT
                    " component=%d gain=%.12g eta=%.12g\n",generation,i,gains[i],1./gains[i]));
        } else collected=0;
    }
    template<class Solve>
    void validate(Mat b,Mat c,Mat h,Mat p,Vec q,Vec load,Vec exact,Vec err,Solve&& solve) {
        if(!report) return;
        TraceSpectrum wall,response,defect;
        Vector ref=copy(q),tmp=copy(q);
        auto probe=[&](const char* label,int index,bool spectral) {
            const auto size=norm(q);
            if(size<=1.e-30) return;
            EONSIM_PETSC(VecScale(q,1./size));
            EONSIM_PETSC(MatMult(b,q,load));
            const double rhs=norm(load);
            if(rhs<=1.e-30) return;
            const auto check=solve();
            EONSIM_PETSC(MatMult(h,load,err));
            EONSIM_PETSC(VecAYPX(err,-1.,exact));
            EONSIM_PETSC(MatMult(p,q,ref.get()));
            EONSIM_PETSC(MatMult(c,err,tmp.get()));
            EONSIM_PETSC(VecAXPY(ref.get(),-1.,tmp.get()));
            const auto initial=norm(tmp.get()),pressure=std::max(norm(ref.get()),1.e-30);
            for(const auto& col:basis) {
                PetscScalar dot;
                EONSIM_PETSC(VecDot(col.u.get(),load,&dot));
                EONSIM_PETSC(VecAXPY(err,-dot,col.t.get()));
            }
            EONSIM_PETSC(MatMult(c,err,tmp.get()));
            const auto diff=norm(tmp.get());
            EONSIM_PETSC(MatMult(c,exact,ref.get()));
            if(spectral) {
                wall.add(exact);
                response.add(ref.get());
                defect.add(tmp.get());
            }
            const auto interface=std::max(norm(ref.get()),1.e-30);
            const auto relative=norm(err)/std::max(norm(exact),1.e-30);
            EONSIM_PETSC(PetscPrintf(comm,"trace_sample generation=%" PetscInt_FMT
                " probe=%s index=%d rank=%d reason=%d solve_rel=%.12g h_rel=%.12g"
                " interface_rel=%.12g initial_schur_rel=%.12g schur_rel=%.12g"
                " reference=%.12g error=%.12g\n",generation,label,index,wood.dim,
                int(check.first),check.second,relative,diff/interface,initial/pressure,
                diff/pressure,pressure,diff));
        };
        for(int i=0;i<std::max<int>(1,opt.spectrum);++i) {
            groups.pressure(q,i);
            probe(i?"smooth":"constant",i,opt.spectrum>0);
        }
        if(opt.spectrum) {
            wall.report(comm,generation,"wall");
            response.report(comm,generation,"interface");
            defect.report(comm,generation,"error");
        }
        PetscInt begin,end;
        EONSIM_PETSC(VecGetOwnershipRange(q,&begin,&end));
        PetscScalar* out=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(q,&out));
        for(PetscInt i=begin;i<end;++i) out[i-begin]=std::sin(.731*(i+1));
        EONSIM_PETSC(VecRestoreArrayWrite(q,&out));
        probe("independent",0,false);
        // Smooth holdout has no common mode with the first 12 training
        // patterns, even when a history slot has yet to become available.
        groups.pressure(q,13);
        probe("holdout",13,false);
        if(collected) {
            EONSIM_PETSC(VecCopy(previous[0].get(),q));
            probe("residual",0,false);
        }
        collected=0;
    }
};
} // namespace eonsim::pc_detail
