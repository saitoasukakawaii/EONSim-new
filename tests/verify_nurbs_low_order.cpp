#include "eonsim/nurbs_fsi.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim;
using namespace eonsim::iga;
using Vector=std::vector<double>;
void check(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}

void graph(const LowOrderPattern& g,std::size_t n,std::size_t nnz) {
    check(g.offsets.size()==n+1 && g.offsets.front()==0 && g.offsets.back()==nnz &&
          g.columns.size()==nnz,"Incorrect Q1 graph size");
    for(std::size_t r=0;r<n;++r) {
        check(g.offsets[r]<g.offsets[r+1] && g.offsets[r+1]<=nnz,"Empty or invalid Q1 row");
        bool diag=false;
        for(auto k=g.offsets[r];k<g.offsets[r+1];++k) {
            check(g.columns[k]<n && (k==g.offsets[r] || g.columns[k-1]<g.columns[k]),
                  "Q1 graph has invalid, duplicate or unsorted columns");
            diag|=g.columns[k]==r;
        }
        check(diag,"Missing Q1 diagonal");
    }
}

Vector multiply(const LowOrderPattern& g,const Vector& values,const Vector& x) {
    check(values.size()==g.columns.size(),"Wrong Q1 values count");
    Vector y(x.size());
    for(std::size_t r=0;r<y.size();++r)
        for(auto k=g.offsets[r];k<g.offsets[r+1];++k)
            y[r]+=values[k]*x[g.columns[k]];
    return y;
}

void reject(const FsiLinearization& op,const LowOrderPattern& g) {
    try { op.low_order_values(g); } catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("Accepted invalid Q1 graph");
}

// Skew affine boxes of volumes 1 and 1/2. Nonuniform spans require the
// physical metric and the mixed strong viscous derivatives in the PSPG rows.
Patch box(bool solid) {
    Patch a;
    a.degree={1,1,1};
    a.knots[0]={0,0,.35,1,1};
    a.knots[1]={0,0,1,1};
    a.knots[2]=solid ? Vector{0,0,1,1} : Vector{0,0,.4,1,1};
    for(double w:solid ? Vector{1.,1.5} : Vector{0.,.4,1.})
        for(double v:{0.,1.}) for(double u:{0.,.35,1.}) {
            a.control.push_back({u+.2*v,v-.14*w,w});
            a.weights.push_back(1.);
        }
    return a;
}

// The shared trace contributes inertia from both domains. A uniform velocity
// needs the corresponding dt-scaled mesh increment to give zero harmonic force.
double translation(const LowOrderPattern& g,const Vector& values,const FsiParameters& p,
                   std::size_t nf,std::size_t nt) {
    const auto end=4*nf+3*(nf-nt);
    constexpr double speed[]={.7,-.3,.53};
    Vector d(g.offsets.size()-1);
    for(std::size_t a=0;a<nf;++a) for(int i=0;i<3;++i) d[4*a+i]=speed[i];
    for(auto r=4*nf;r<end;++r) d[r]=p.dt*speed[(r-4*nf)%3];
    for(auto r=end;r<d.size();++r) d[r]=speed[(r-end)%3];
    const auto y=multiply(g,values,d);
    double sum[3]{},pressure=0.;
    for(std::size_t a=0;a<nf;++a) {
        for(int i=0;i<3;++i) sum[i]+=y[4*a+i];
        pressure+=y[4*a+3];
    }
    for(auto r=4*nf;r<end;++r) check(std::abs(y[r])<2.e-12,"Nonzero rigid ALE force");
    for(auto r=end;r<d.size();++r) sum[(r-end)%3]+=y[r];
    check(std::abs(pressure)<2.e-12,"Nonzero net continuity for translation");
    const double mass=sum[0]*p.dt/speed[0];
    check(mass>0. && std::isfinite(mass),"Invalid Q1 total inertial mass");
    for(int i=1;i<3;++i)
        check(std::abs(sum[i]*p.dt/speed[i]-mass)<2.e-12*mass,"Inconsistent translation inertia");
    return mass;
}

double affine() {
    const FsiPatch pair(box(false),box(true));
    const auto g=pair.low_order_pattern();
    constexpr std::size_t nf=18,nt=6,end=4*nf+3*(nf-nt);
    // A 1D n-node stencil has 3n-2 directed pairs. In the normal direction,
    // subtract one duplicated solid trace pair and both eliminated mesh test pairs.
    graph(g,pair.size(),7*4*(16*7+9*(4-1)+3*(7-2)));
    auto old=pair.rest();
    auto x=old.state;
    const auto op=pair.linearize({},old,x);
    const GrevillePreconditioner projected(pair);
    check(projected.pattern().offsets==g.offsets && projected.pattern().columns==g.columns &&
          projected.values(op)==op.low_order_values(g),"Linear transfer should preserve Q1");
    auto bad=g; bad.offsets.pop_back(); reject(op,bad);
    bad=g; bad.offsets[1]=g.columns.size()+1; reject(op,bad);
    bad=g; bad.columns[1]=bad.columns[0]; reject(op,bad);
    bad=g; bad.columns.back()=pair.size(); reject(op,bad);
    bad=g; std::swap(bad.columns[0],bad.columns[1]); reject(op,bad);
    double worst=0.;
    for(bool deformed:{false,true}) {
        FsiParameters p;
        if(deformed) {
            p.stabilization_dt=.15;
            p.dt=.037; p.viscosity=.29; p.vms=true; p.solid_density=1.8;
            p.fluid_density=1.3; p.young=19.; p.poisson=.41; p.law=SolidLaw::nhk_m94;
            // The fluid and interface remain at rest so that the omitted mesh
            // feedback vanishes. Exercise a finite solid strain in the cover.
            for(std::size_t b=nt;b<2*nt;++b) {
                old.displacement[b]={.014,-.02,.06};
                x[end+3*(b-nt)]=.07*std::sin(.8*b);
            }
        }
        const auto frozen=pair.linearize(p,old,x);
        const auto values=frozen.low_order_values(g);
        const double mass=translation(g,values,p,nf,nt);
        check(std::abs(mass-(p.fluid_density+.5*p.solid_density))<2.e-12,"Wrong Q1 inertia");
        // Independent matrix-free action, including mixed-derivative columns.
        for(int field=0;field<5;++field) {
            Vector d(pair.size());
            for(std::size_t i=0;i<d.size();++i) {
                const int block=i<4*nf ? (i%4==3?1:i<4*(nf-nt)?0:2) : (i<end?3:4);
                if(block==field) d[i]=std::sin(.83*(i+1));
            }
            const auto ref=frozen.apply(d),got=multiply(g,values,d);
            for(std::size_t i=0;i<ref.size();++i) {
                const double e=std::abs(got[i]-ref[i])/(1.+std::abs(ref[i]));
                check(e<3.e-12,"Q1 action differs from exact Jv on affine patch");
                worst=std::max(worst,e);
            }
        }
    }
    return worst;
}

// Different constant Jacobians on neighboring trilinear spans. Overintegration
// changes which point is nearest, but must sample the same physical subcell.
void sample_index() {
    auto f=box(false);
    for(std::size_t i=0;i<f.control.size();++i) {
        if(i%3==1) f.control[i][0]+=.09;
        if(i/6==1) f.control[i][2]-=.06;
    }
    const FsiPatch base(f),dense(f,4);
    const auto g=base.low_order_pattern();
    const auto state=base.rest();
    const auto a=base.linearize({},state,state.state).low_order_values(g);
    const auto b=dense.linearize({},state,state.state).low_order_values(g);
    FsiParameters physical;
    physical.stabilization_dt=.37;
    check(a!=base.linearize(physical,state,state.state).low_order_values(g),
          "Q1 ignored prescribed metric time");
    for(std::size_t j=0;j<a.size();++j)
        check(std::abs(a[j]-b[j])<3.e-12*(1.+std::abs(a[j])),"Wrong frozen Q1 sample");
}

Patch quarter(bool solid) {
    Patch p;
    p.degree={2,3,solid?1:2};
    p.knots[0]={0,0,0,1,1,1};
    p.knots[1]={0,0,0,0,.37,1,1,1,1};
    p.knots[2]=solid ? Vector{0,0,.21,1,1} : Vector{0,0,0,.61,1,1,1};
    for(double r:solid ? Vector{2.,2.084,2.4} : Vector{1.,1.305,1.805,2.})
        for(double z:{0.,.37/3,1.37/3,2.37/3,1.}) {
            p.control.insert(p.control.end(),{{r,0,z},{r,r,z},{0,r,z}});
            const double w=solid?3.:1.;
            p.weights.insert(p.weights.end(),{w,w*std::sqrt(.5),w});
        }
    return p;
}

void curved(int rule) {
    auto f=quarter(false),s=quarter(true);
    const FsiPatch pair(f,s,rule);
    const auto g=pair.low_order_pattern();
    graph(g,pair.size(),7*13*(16*10+9*(7-1)+3*(10-2)));
    constexpr std::size_t nf=60,nt=15,end=4*nf+3*(nf-nt);
    FsiParameters p;
    p.dt=.063; p.solid_density=2.; p.mesh_stiffness=1.6;
    auto old=pair.rest();
    auto x=old.state;
    const GrevillePreconditioner projected(pair);
    const auto& pg=projected.pattern();
    graph(pg,pair.size(),pg.columns.size());
    const auto rest=pair.linearize(p,old,x);
    const auto m=translation(g,rest.low_order_values(g),p,nf,nt);
    check(std::abs(translation(pg,projected.values(rest),p,nf,nt)-m)<1.e-11,
          "Projection changed inertia");
    for(std::size_t i=0;i<x.size();++i) x[i]=.006*std::cos(.94*i);
    const auto frozen=pair.linearize(p,old,x);
    const auto values=frozen.low_order_values(g);
    // Norms from the preceding step stay fixed for both Newton and Q1.
    auto fixed=p,lagged=p;
    fixed.stabilization_dt=.25;
    lagged.lagged_flow=FsiFlowNorms{64.,1.};
    const auto ref_op=pair.linearize(fixed,old,x),op=pair.linearize(lagged,old,x);
    check(ref_op.residual()==op.residual() && ref_op.apply(x)==op.apply(x),
          "Lagged metric changed Newton action");
    const auto q1=op.low_order_values(g);
    check(q1!=values && q1==ref_op.low_order_values(g),"Q1 used inconsistent lagged metric time");
    // Independent three-stage application with a nonsymmetric trial/test
    // transfer. A change of dt reuses the graph but changes the mesh lift.
    for(double dt:{p.dt,.19}) {
        auto params=p;
        params.dt=dt;
        const auto point=pair.linearize(params,old,x);
        const auto right=pair.greville_transfer(dt),left=pair.greville_transfer();
        Vector d(pair.size());
        for(std::size_t i=0;i<d.size();++i) d[i]=std::cos(.47*i);
        const auto z=multiply(g,point.low_order_values(g),multiply(right.graph,right.values,d));
        Vector ref(d.size());
        for(std::size_t i=0;i<d.size();++i)
            for(auto k=left.graph.offsets[i];k<left.graph.offsets[i+1];++k)
                ref[left.graph.columns[k]]+=left.values[k]*z[i];
        const auto entries=projected.values(point);
        const auto y=multiply(pg,entries,d);
        for(std::size_t i=0;i<y.size();++i)
            check(std::abs(y[i]-ref[i])<2.e-12*(1.+std::abs(ref[i])),"Wrong projected action");
        translation(pg,entries,params,nf,nt);
    }
    // An affine change of knot units leaves physical coefficients unchanged.
    for(auto a:{&f,&s}) for(int j=0;j<3;++j)
        for(double& knot:a->knots[j]) knot*=double(2<<j);
    const FsiPatch rescaled(f,s,rule);
    const auto foreign=rescaled.linearize(p,old,x);
    const auto other=foreign.low_order_values(g);
    bool rejected=false;
    try { (void)projected.values(foreign); } catch(const std::invalid_argument&) { rejected=true; }
    check(rejected,"Accepted a projection from another patch");
    p.mesh_stiffness*=5.;
    const auto stiff=pair.linearize(p,old,x).low_order_values(g);
    bool coupled=false;
    for(std::size_t i=0;i<pair.size();++i) {
        const bool mesh=i>=4*nf && i<end;
        for(auto k=g.offsets[i];k<g.offsets[i+1];++k) {
            const double tol=3.e-12*(1.+std::abs(values[k]));
            check(std::abs(other[k]-values[k])<tol,"Q1 depends on knot units");
            check(std::abs(stiff[k]-(mesh?5.:1.)*values[k])<tol,"Artificial ALE reaction");
            if(mesh && g.columns[k]<4*nf && std::abs(values[k])>1.e-10) coupled=true;
        }
    }
    check(coupled,"Missing velocity-to-mesh columns");
    x[1]+=.01; old.displacement[2][1]+=.01;
    const auto updated=pair.linearize(p,old,x).low_order_values(g);
    check(updated!=stiff && frozen.low_order_values(g)==values,"Stale or mutable Q1 linearization");
}
} // namespace

int main() {
    const auto error=affine();
    sample_index();
    curved(0);
    curved(4);
    std::cout<<"NURBS low-order Q1 max scaled affine action error="<<error<<'\n';
}
