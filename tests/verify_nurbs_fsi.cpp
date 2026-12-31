#include "eonsim/nurbs_fsi.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim;
using namespace eonsim::iga;
using Vector=std::vector<double>;
void check(bool pass,const char* what) { if(!pass) throw std::runtime_error(what); }
template<class Error,class F> void reject(F f) {
    try { f(); } catch(const Error&) { return; }
    throw std::runtime_error("Invalid NURBS FSI input accepted");
}

// Two axial spans, rational quarter cylinders, different radial degrees.
// The solid trace has a different homogeneous scale but the same basis.
Patch tube(bool solid) {
    Patch p;
    p.degree={2,3,solid?2:3};
    p.knots[0]={0,0,0,1,1,1};
    p.knots[1]={0,0,0,0,.4,1,1,1,1};
    p.knots[2].assign(p.degree[2]+1,-1.);
    p.knots[2].insert(p.knots[2].end(),p.degree[2]+1,2.);
    for(int w=0;w<=p.degree[2];++w) for(double z:{0.,.15,.48,.83,1.}) {
        const double r=solid?2.+.2*w:1.+w/3.;
        p.control.insert(p.control.end(),{{r,0,z},{r,r,z},{0,r,z}});
        const double scale=solid?3.:1.;
        p.weights.insert(p.weights.end(),{scale,scale*std::sqrt(.5),scale});
    }
    return p;
}

double tangent_check(int rule) {
    const auto f=tube(false),s=tube(true);
    FsiPatch patch(f,s,rule);
    constexpr std::size_t nf=60,nt=15,inner=nf-nt;
    check(patch.size()==4*nf+3*inner+3*(45-nt),"Reduced trace size");
    auto history=patch.rest();
    Vector x(patch.size()),d(x.size());
    for(std::size_t i=0;i<x.size();++i) {
        x[i]=.013*std::sin(.89*(i+1));
        history.state[i]=.002*std::cos(.2*i);
        d[i]=.3*std::cos(.78*(i+1));
    }
    for(std::size_t b=0;b<45;++b) for(int i=0;i<3;++i)
        history.displacement[b][i]=.003*std::cos(.36*b+i);
    FsiParameters p;
    p.poisson=.42;
    p.dt=.07;
    if(rule==4) p.stabilization_dt=.19;
    double worst=0.;
    for(auto law:{SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::nhk_st91,SolidLaw::nhk_quad}) {
        p.law=law;
        p.vms=law==SolidLaw::nhk_st91 || law==SolidLaw::nhk_quad;
        const auto frozen=patch.linearize(p,history,x);
        const auto all=frozen.apply(d);
        Vector sum(x.size());
        for(int block=0;block<5;++block) {
            // Interior velocity, pressure, trace, independent ALE, bulk solid.
            Vector v(x.size()),plus=x,minus=x;
            constexpr double h=2.e-6;
            for(std::size_t i=0;i<x.size();++i) {
                int field=i<4*nf?(i%4==3?1:i<4*inner?0:2):i<4*nf+3*inner?3:4;
                if(field==block) v[i]=d[i];
                plus[i]+=h*v[i]; minus[i]-=h*v[i];
            }
            const auto r1=patch.residual(p,history,plus),r0=patch.residual(p,history,minus);
            const auto jv=frozen.apply(v);
            double err=0.,scale=0.;
            for(std::size_t i=0;i<x.size();++i) {
                const auto diff=(r1[i]-r0[i])/(2*h);
                err+=std::pow(diff-jv[i],2);
                scale+=jv[i]*jv[i];
                sum[i]+=jv[i];
            }
            const double relative=std::sqrt(err/scale);
            check(scale>1.e-12 && relative<1.e-7,"Inconsistent coupled directional derivative");
            worst=std::max(worst,relative);
        }
        for(std::size_t i=0;i<x.size();++i)
            check(std::abs(sum[i]-all[i])<2.e-12*(1+std::abs(all[i])),"Nonlinear Krylov action");
        const auto r=patch.residual(p,history,x);
        for(std::size_t i=0;i<r.size();++i)
            check(std::abs(frozen.residual()[i]-r[i])<1.e-13*(1+std::abs(r[i])),"Fused residual mismatch");
        auto stiff=p;
        stiff.mesh_stiffness*=5;
        const auto r2=patch.residual(stiff,history,x);
        for(std::size_t i=0;i<x.size();++i) {
            const bool ale=i>=4*nf&&i<4*nf+3*inner;
            check(std::abs(r2[i]-(ale?5.:1.)*r[i])<1.e-12,"Artificial interface reaction");
        }
        check(frozen.apply(d)==all,"Frozen operator contaminated by residual trials");
    }
    // Changing the stabilization time must not change the integration
    // of displacement history, even on a moving rational interface.
    auto other=p;
    other.stabilization_dt=p.dt;
    auto automatic=other;
    automatic.stabilization_dt=0.;
    const auto base=patch.residual(automatic,history,x);
    check(base==patch.residual(other,history,x),"Automatic metric time mismatch");
    other.stabilization_dt=.31;
    check(base!=patch.residual(other,history,x),"Inactive metric time");
    check(patch.advance(other,history,x).displacement==patch.advance(automatic,history,x).displacement,
          "Stabilization changed the wall step");
    for(double invalid:{-1.,std::numeric_limits<double>::quiet_NaN(),
                        std::numeric_limits<double>::infinity()}) {
        other.stabilization_dt=invalid;
        reject<std::invalid_argument>([&]{patch.linearize(other,history,x);});
    }
    auto bad=s;
    bad.weights[2]*=.97;
    reject<std::invalid_argument>([&]{FsiPatch invalid(f,bad);});
    bad=s;
    bad.control[1][1]+=.001;
    reject<std::invalid_argument>([&]{FsiPatch invalid(f,bad);});
    auto trial=x;
    for(std::size_t a=0;a<inner;++a) trial[4*nf+3*a+2]=-2*f.control[a][2];
    const auto prior=history;
    reject<StepRejected>([&]{patch.residual(p,history,trial);});
    reject<StepRejected>([&]{patch.linearize(p,history,trial);});
    check(history.state==prior.state && history.displacement==prior.displacement,"Trial mutated history");
    return worst;
}

Patch slab(bool solid) {
    Patch p;
    p.degree={3,3,solid?1:2};
    for(int i=0;i<3;++i) {
        p.knots[i].assign(p.degree[i]+1,0.);
        p.knots[i].insert(p.knots[i].end(),p.degree[i]+1,1.);
    }
    for(int k=0;k<=p.degree[2];++k) for(int j=0;j<=3;++j) for(int i=0;i<=3;++i) {
        p.control.push_back({i/3.,j/3.,solid?1.+.5*k:.5*k});
        p.weights.push_back(1.);
    }
    return p;
}

// A uniform velocity increment transverse to a shear translates the
// whole ALE slab. At fixed relative velocity there is no incremental
// convection. Summing momentum rows removes test gradients and leaves
// only the integrated fluid and solid inertia, even on the shared trace.
void moving_shear_action() {
    const auto fluid=slab(false);
    const FsiPatch pair(fluid,slab(true),4);
    constexpr int nf=48,nt=16,inner=nf-nt;
    FsiParameters p;
    p.fluid_density=1.2;
    p.solid_density=1.7;
    for(double dt:{.07,.00025}) {
        p.dt=dt;
        auto old=pair.rest();
        Vector x(pair.size()),v(x.size());
        for(int a=0;a<nf;++a) {
            const double shear=fluid.control[a][1];
            x[4*a]=old.state[4*a]=shear;
            v[4*a+1]=1.;
            const int row=4*nf+3*a;
            if(a<inner) {
                x[row]=dt*shear;
                v[row+1]=dt;
            } else {
                x[row]=old.state[row]=shear;
                v[row+1]=1.;
            }
        }
        const auto jv=pair.linearize(p,old,x).apply(v);
        std::array<double,3> force{};
        for(int a=0;a<nf;++a) for(int d=0;d<3;++d) {
            force[d]+=jv[4*a+d];
            const double other=jv[4*nf+3*a+d];
            if(a<inner) check(std::abs(other)<1.e-12,"Mesh reacted to rigid translation");
            else force[d]+=other;
        }
        check(std::abs(force[0])+std::abs(force[2])<1.e-10 &&
              std::abs(force[1]*dt-(p.fluid_density+.5*p.solid_density))<1.e-12,
              "Incorrect co-moving inertia or spurious shear convection");
    }
}

void flow_time_scale() {
    const auto f=slab(false);
    const FsiPatch pair(f,slab(true));
    constexpr int nt=16,nf=3*nt;
    FsiParameters p;
    p.dt=.125;
    p.lagged_flow=FsiFlowNorms{};
    check(p.metric_time_step()==p.dt,"Wrong metric time at rest");
    // Height changes from 1.25 to 1.25+dt. In reference z the normal
    // velocity changes from 0 to 2-z and the mesh speed is z, including
    // the shared trace. A common tangential boost cancels in both norms.
    FsiFlowNorms flow{1.,1.};
    for(double boost:{0.,3.}) {
        p.fluid_density=1.+boost;
        auto old=pair.rest();
        auto x=old.state;
        for(auto& d:old.displacement) d[2]=.25;
        for(int a=0;a<nf;++a) {
            const double z=f.control[a][2];
            old.state[4*a]=x[4*a]=boost;
            x[4*a+2]=2.-z;
            const int row=4*nf+3*a;
            if(a<nf-nt) {
                old.state[row+2]=.25*z;
                x[row]=p.dt*boost;
                x[row+2]=(.25+p.dt)*z;
            } else {
                x[row]=boost;
                x[row+2]=1.;
            }
        }
        pair.advance(p,old,x,&flow);
        const double volume=1.25+p.dt;
        check(std::abs(flow.acceleration2*p.dt*p.dt-volume*7./3.)<1.e-12 &&
              std::abs(flow.relative2-volume*4./3.)<1.e-12,"Incorrect current-volume ALE norms");
        p.lagged_flow=flow;
        check(std::abs(p.metric_time_step()-4.*p.dt/std::sqrt(7.))<1.e-13,"Wrong lagged metric time");
    }
    const FsiPatch core(f);
    auto steady=core.rest();
    for(int a=0;a<nf;++a) steady.state[4*a]=1.;
    core.advance(p,steady,steady.state,&flow);
    p.lagged_flow=flow;
    check(flow.acceleration2==0. && std::abs(flow.relative2-1.)<1.e-12 &&
          p.metric_time_step()==std::numeric_limits<double>::infinity(),"Wrong steady flow limit");
    const auto action=core.linearize(p,steady,steady.state).apply(steady.state);
    for(double v:action) check(std::isfinite(v),"Nonfinite steady flow action");
    core.advance(p,steady,core.rest().state,&flow);
    p.lagged_flow=flow;
    check(flow.acceleration2>0. && flow.relative2==0. && p.metric_time_step()==p.dt,
          "Wrong metric time after stopping");
    p.stabilization_dt=.5;
    reject<std::invalid_argument>([&]{core.linearize(p,steady,steady.state);});
    p.stabilization_dt=0.;
    for(double bad:{-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})
        for(auto norms:{FsiFlowNorms{bad,1.},FsiFlowNorms{1.,bad}}) {
            p.lagged_flow=norms;
            reject<std::invalid_argument>([&]{core.linearize(p,steady,steady.state);});
        }
}

// Plane Couette flow with a moving lower wall and a clamped elastic cover.
// Test in the laterally uniform subspace (sum the rows of each layer).
// No load or wall velocity is prescribed on the FSI interface.
double shear_history() {
    const FsiPatch patch(slab(false),slab(true));
    auto old=patch.rest();
    FsiParameters p;
    p.viscosity=.8; p.fluid_density=1.2; p.solid_density=1.7; p.young=20.;
    constexpr int nt=16,nf=3*nt;
    auto x=old.state;
    double last=0.,mid=0.,wall=0.,disp=0.,maximum=0.;
    for(double drive:{.25,.45,.18,0.,-.12,0.}) {
        // Independent exact Bernstein mass/stiffness integrals on [0,1].
        // M = [6 3 1; 3 4 3; 1 3 6]/30. K has 4/3 and -2/3.
        const double a=p.fluid_density/(30*p.dt),b=p.viscosity/3;
        const double m=p.solid_density*.5/(3*p.dt),k=p.young/(2*(1+p.poisson)*.5);
        const double A=4*a+4*b,B=3*a-2*b,C=6*a+4*b+m+p.dt*k;
        const double f=a*(3*last+4*mid+3*wall)-(3*a-2*b)*drive;
        const double g=a*(last+3*mid+6*wall)+m*wall-k*disp-(a-2*b)*drive;
        mid=(C*f-B*g)/(A*C-B*B);
        wall=(A*g-B*f)/(A*C-B*B);
        last=drive; disp+=p.dt*wall;
        maximum=std::max(maximum,std::abs(wall));
        for(int j=0;j<nt;++j) {
            x[4*j]=drive;
            x[4*(j+nt)]=mid;
            x[4*(j+2*nt)]=wall;
            x[4*nf+3*(j+nt)]=.5*disp;
        }
        const auto r=patch.residual(p,old,x);
        for(int layer=0;layer<3;++layer) for(int i=0;i<4;++i) {
            if(layer==0 && i!=3) continue;
            double sum=0.;
            for(int j=0;j<nt;++j) sum+=r[4*(layer*nt+j)+i];
            check(std::abs(sum)<1.e-12,"Incorrect fluid or shared momentum balance");
        }
        for(int j=0;j<nt;++j) for(int i=0;i<3;++i)
            check(std::abs(r[4*nf+3*(j+nt)+i])<1.e-13,"ALE extension is not harmonic");
        old=patch.advance(p,old,x);
        check(std::abs(old.displacement[0][0]-disp)<1.e-14,"BE wall displacement");
    }
    check(maximum>.01,"No wall response");
    return maximum;
}
} // namespace

int main() {
    const auto error=std::max(tangent_check(0),tangent_check(4));
    moving_shear_action();
    flow_time_scale();
    const auto response=shear_history();
    std::cout<<"NURBS FSI max relative Jv error="<<error<<" peak shear velocity="<<response<<'\n';
}
