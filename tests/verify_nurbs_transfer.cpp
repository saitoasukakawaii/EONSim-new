#include "eonsim/nurbs_fsi.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::iga;
using Vector=std::vector<double>;
using Index=std::size_t;
void check(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}

template<class Action> void reject(Action action) {
    try { action(); } catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid Greville input accepted");
}

Patch linear(bool solid) {
    Patch p;
    p.degree={1,1,1};
    p.knots[0]={0.,0.,.3,1.,1.};
    p.knots[1]=p.knots[2]={0.,0.,1.,1.};
    for(int k=0;k<2;++k) for(double y:{0.,1.}) for(double x:{0.,.3,1.}) {
        p.control.push_back({x,y,double(k+solid)});
        p.weights.push_back(1.+.02*x*y);
    }
    return p;
}

void identity() {
    const FsiPatch patch(linear(false),linear(true));
    const GrevilleInverse inv(patch);
    Vector x(patch.size(),.7),bad(patch.size()-1);
    reject([&]{inv.apply(bad,0.);});
    reject([&]{inv.apply_transpose(bad);});
    bad=x;
    bad.back()=std::numeric_limits<double>::quiet_NaN();
    reject([&]{inv.apply(bad,.1);});
    reject([&]{inv.apply_transpose(bad);});
    for(double dt:{-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
        reject([&]{patch.greville_transfer(dt);});
        reject([&]{inv.apply(x,dt);});
    }
    inv.apply(x,.11);
    inv.apply_transpose(x);
    const auto c=patch.greville_transfer();
    check(c.values.size()==patch.size() && c.graph.columns.size()==patch.size() &&
          c.graph.offsets.size()==patch.size()+1 && c.graph.offsets.back()==patch.size(),
          "Q1 identity extent");
    for(Index i=0;i<patch.size();++i) {
        check(c.graph.offsets[i]==i && c.graph.columns[i]==i && c.values[i]==1.,"Q1 identity");
        check(std::abs(x[i]-.7)<1.e-14,"Q1 inverse identity");
    }
}

// Repeated axial knots, with one cubic interior site on a simple
// knot. Preserve a true quarter circle at z=0 and on the conforming trace.
// Elsewhere perturb weights jointly across all three axes.
Patch curved(bool solid) {
    Patch p;
    const int degree=solid?2:3;
    p.degree={2,3,degree};
    p.knots[0]={0.,0.,0.,1.,1.,1.};
    p.knots[1]={0.,0.,0.,0.,.25,.25,.25,.5,.75,1.,1.,1.,1.};
    p.knots[2].assign(degree+1,0.);
    p.knots[2].insert(p.knots[2].end(),degree+1,1.);
    for(int k=0;k<=degree;++k) for(Index j=0;j<9;++j) {
        const double r=solid?2.+.2*k:1.+k/3.;
        const auto& t=p.knots[1];
        const double z=(t[j+1]+t[j+2]+t[j+3])/3;
        p.control.insert(p.control.end(),{{r,0,z},{r,r,z},{0,r,z}});
        for(int i=0;i<3;++i) {
            double w=(solid?4.:1.)*(i==1?std::sqrt(.5):1.);
            if(j && k!=(solid?0:degree)) w*=1.+.01*std::sin(i+.3*j+.8*k);
            p.weights.push_back(w);
        }
    }
    return p;
}

// Dense reference, starting with interval indicators on the entire knot axis.
Vector basis(const Vector& t,int p,Index row) {
    double x=0;
    for(int j=1;j<=p;++j) x+=t[row+j];
    x/=p;
    Vector b(t.size()-1);
    for(Index k=0;k<b.size();++k) b[k]=(t[k]<=x && x<t[k+1]);
    if(x==t.back()) b[t.size()-p-2]=1.;
    for(int d=1;d<=p;++d) {
        Vector next(b.size()-1);
        for(Index k=0;k<next.size();++k) {
            if(t[k+d]>t[k]) next[k]+=(x-t[k])*b[k]/(t[k+d]-t[k]);
            if(t[k+d+1]>t[k+1]) next[k]+=(t[k+d+1]-x)*b[k+1]/(t[k+d+1]-t[k+1]);
        }
        b.swap(next);
    }
    return b;
}

Vector dense(const Patch& p,Index site) {
    const auto n=p.shape();
    const auto u=basis(p.knots[0],p.degree[0],site%n[0]);
    const auto v=basis(p.knots[1],p.degree[1],site/n[0]%n[1]);
    const auto w=basis(p.knots[2],p.degree[2],site/(n[0]*n[1]));
    Vector row=p.weights;
    double den=0.;
    for(Index b=0;b<row.size();++b) {
        row[b]*=u[b%n[0]]*v[b/n[0]%n[1]]*w[b/(n[0]*n[1])];
        den+=row[b];
    }
    for(auto& y:row) y/=den;
    return row;
}

Vector product(const LowOrderPattern& graph,const Vector& values,const Vector& x,bool transpose=false) {
    Vector y(x.size());
    for(Index i=0;i<x.size();++i)
        for(Index k=graph.offsets[i];k<graph.offsets[i+1];++k) {
            const auto j=graph.columns[k];
            y[transpose?j:i]+=values[k]*x[transpose?i:j];
        }
    return y;
}

double inverse(const FsiPatch& patch) {
    const GrevilleInverse inv(patch);
    Vector x(patch.size()),y(x.size());
    for(Index i=0;i<x.size();++i) {
        x[i]=std::cos(1.27*i);
        y[i]=std::sin(.415*i+.25);
    }
    double worst=0.;
    const auto compare=[&](const Vector& got,const Vector& ref) {
        for(Index i=0;i<ref.size();++i) {
            const double err=std::abs(got.at(i)-ref[i])/(1.+std::abs(ref[i]));
            check(err<5.e-13,"Tensor inverse or transformed operator mismatch");
            worst=std::max(worst,err);
        }
    };
    // Reuse one factorization while changing the wall-to-mesh lift.
    const GrevillePreconditioner projected(patch);
    const auto low=patch.low_order_pattern();
    auto trial=x;
    for(auto& v:trial) v*=.001;
    for(double dt:{.073,1.2,0.}) {
        const auto c=patch.greville_transfer(dt);
        auto u=product(c.graph,c.values,x),v=x;
        inv.apply(u,dt);
        inv.apply(v,dt);
        compare(u,x);
        compare(product(c.graph,c.values,v),x);
        if(dt!=0.) {
            // C_0^{-T} P_projected C_dt^{-1} x = P_Q1 x at a moving state.
            FsiParameters params;
            params.dt=dt;
            const auto frozen=patch.linearize(params,patch.rest(),trial);
            auto result=product(projected.pattern(),projected.values(frozen),v);
            inv.apply_transpose(result);
            compare(result,product(low,frozen.low_order_values(low),x));
            continue;
        }
        auto a=product(c.graph,c.values,y,true),b=y;
        inv.apply_transpose(a);
        inv.apply_transpose(b);
        compare(a,y);
        compare(product(c.graph,c.values,b,true),y);
        const auto lhs=std::inner_product(v.begin(),v.end(),y.begin(),0.);
        const auto rhs=std::inner_product(x.begin(),x.end(),b.begin(),0.);
        check(std::abs(lhs-rhs)<2.e-12*(1.+std::abs(lhs)),"Inverse duality");
    }
    return worst;
}

// In a core block no face is a structural wall. Even the w-max layer
// must have independent mesh rows and move relative to the fluid.
double core_tangent(const FsiPatch& patch) {
    const auto nf=patch.fluid_controls(),mesh=4*nf,n=patch.size();
    check(n==7*nf && patch.trace_controls()==0,"Core layout");
    auto history=patch.rest();
    FsiParameters p;
    p.vms=true;
    p.solid_density=p.young=0.; // Unused in an ALE fluid block.
    Vector x(n),v(n);
    for(Index i=0;i<n;++i) {
        history.state[i]=.001*std::cos(.22*i);
        x[i]=.004*std::sin(.37*i);
        v[i]=std::cos(.74*i);
    }
    const auto next=patch.advance(p,history,x);
    check(next.displacement.empty() && next.state==x,"Unexpected core history");
    const auto frozen=patch.linearize(p,history,x);
    auto derivative=[&](const Vector& d) {
        constexpr double h=1.e-6;
        auto plus=x,minus=x;
        for(Index i=0;i<n;++i) { plus[i]+=h*d[i]; minus[i]-=h*d[i]; }
        const auto rp=patch.residual(p,history,plus),rm=patch.residual(p,history,minus);
        const auto y=frozen.apply(d);
        double err=0.,norm=0.;
        for(Index i=0;i<n;++i) {
            const auto e=(rp[i]-rm[i])/(2*h)-y[i];
            err+=e*e;
            norm+=y[i]*y[i];
        }
        check(norm>0. && err<1.e-14*norm,"Core ALE directional derivative");
        return std::sqrt(err/norm);
    };
    const auto mixed=derivative(v);
    v.assign(n,0.);
    v.back()=1.;
    const auto motion=frozen.apply(v);
    check(motion.back()>0. && std::any_of(motion.begin(),motion.begin()+mesh,
          [](double y){return std::abs(y)>1.e-10;}),"Missing w-max mesh row or fluid coupling");
    const auto edge=derivative(v);
    std::fill(v.begin()+mesh,v.end(),1.);
    const auto rigid=frozen.apply(v);
    for(Index i=mesh;i<n;++i) check(std::abs(rigid[i])<1.e-13,"Rigid core translation");

    // On an affine trilinear block at rest Q1 also gives an independent Jv.
    auto box=linear(false);
    std::fill(box.weights.begin(),box.weights.end(),1.);
    const FsiPatch core(box);
    const auto old=core.rest();
    const auto j=core.linearize(p,old,old.state);
    const auto g=core.low_order_pattern();
    Vector d(core.size());
    for(Index i=0;i<d.size();++i) d[i]=std::sin(.53*i);
    const auto y=j.apply(d),z=product(g,j.low_order_values(g),d);
    for(Index i=0;i<d.size();++i)
        check(std::abs(y[i]-z[i])<2.e-12*(1.+std::abs(y[i])),"Core Q1 action");
    return std::max(mixed,edge);
}

// Grow only one cubic axis. Dense axis factors would exhibit quadratic growth.
Index storage(Index n) {
    auto volume=[&](bool solid) {
        Patch p;
        p.degree={3,1,1};
        auto& t=p.knots[0];
        t.assign(4,0.);
        for(Index i=1;i<n;++i) t.push_back(double(i)/n);
        t.insert(t.end(),4,1.);
        p.knots[1]=p.knots[2]={0.,0.,1.,1.};
        for(int k=0;k<2;++k) for(double y:{0.,1.}) for(Index i=0;i<n+3;++i) {
            p.control.push_back({(t[i+1]+t[i+2]+t[i+3])/3,y,double(k+solid)});
            p.weights.push_back(1.);
        }
        return p;
    };
    return GrevilleInverse(FsiPatch(volume(false),volume(true))).storage_bytes();
}

double verify(double dt) {
    auto f=curved(false),s=curved(true);
    const FsiPatch patch(f,s);
    const auto c=patch.greville_transfer(dt);
    const auto& g=c.graph;
    const Index nt=27,nf=f.control.size(),inner=nf-nt,mesh=4*nf,bulk=mesh+3*inner;
    check(g.offsets.size()==patch.size()+1 && !g.offsets.front() &&
          g.offsets.back()==g.columns.size() && g.columns.size()==c.values.size(),
          "Inconsistent transfer extent");
    double worst=0.;
    for(Index row=0;row<patch.size();++row) {
        Vector ref(patch.size());
        if(row<mesh) {
            const auto b=dense(f,row/4);
            for(Index a=0;a<nf;++a) ref[4*a+row%4]=b[a];
        } else if(row<bulk) {
            const auto b=dense(f,(row-mesh)/3);
            for(Index a=0;a<inner;++a) ref[mesh+3*a+(row-mesh)%3]=b[a];
            for(Index a=inner;a<nf;++a) ref[4*a+(row-mesh)%3]=dt*b[a];
        } else {
            const auto b=dense(s,nt+(row-bulk)/3);
            for(Index a=0;a<b.size();++a)
                ref[(a<nt?4*(inner+a):bulk+3*(a-nt))+(row-bulk)%3]=b[a];
        }
        Index q=g.offsets[row];
        double sum=0.,shared=0.;
        for(Index j=0;j<ref.size();++j) if(ref[j]>0.) {
            check(q<g.offsets[row+1] && g.columns.at(q)==j && c.values.at(q)>0.,
                  "Incorrect or unsorted Greville support");
            const double err=std::abs(ref[j]-c.values[q]);
            check(err<8.e-15,"Incorrect rational Greville coefficient");
            worst=std::max(worst,err);
            sum+=c.values[q];
            if(j<mesh) shared+=c.values[q];
            ++q;
        }
        check(q==g.offsets[row+1],"Spurious Greville column");
        if(row<mesh || row>=bulk) check(std::abs(sum-1.)<1.e-14,"Partition of unity");
        else if(dt>0.)
            check(std::abs(dt*(sum-shared)+shared-dt)<1.e-14,"Inconsistent rigid translation");
        if(row==mesh+3*(2*nt+1))
            check(std::abs(sum-(19.+8.*dt)/27.)<1.e-14,"Incorrect mesh restriction or lift");
        if(row==bulk+3) check(std::abs(shared-.25)<1.e-14,"Missing shared solid trace");
    }
    // The same map must survive changes of homogeneous scale and knot origin.
    for(auto* p:{&f,&s}) {
        for(auto& w:p->weights) w*=p==&s?.5:2.;
        for(auto& t:p->knots) for(auto& knot:t) knot+=1.e9;
    }
    const auto other=FsiPatch(f,s).greville_transfer(dt);
    check(g.offsets==other.graph.offsets && g.columns==other.graph.columns && c.values==other.values,
          "Transfer depends on homogeneous scale or knot origin");
    return worst;
}
} // namespace

int main() {
    identity();
    const auto error=std::max(verify(0.),verify(.073));
    auto f=curved(false),s=curved(true);
    // Unequal nonzero spans on both sides of a simple cubic knot.
    f.knots[1][7]=s.knots[1][7]=.4375;
    const FsiPatch core(f),coupled(f,s);
    check(core.fluid_controls()==f.control.size() && coupled.fluid_controls()==f.control.size()
          && coupled.trace_controls()==27,"Fluid or interface control count");
    const auto tangent=core_tangent(core);
    const auto base=std::max(inverse(core),inverse(coupled));
    for(auto& w:f.weights) w=std::ldexp(w,200);
    for(auto& w:s.weights) w=std::ldexp(w,-200);
    const auto scaled=inverse(FsiPatch(f,s));
    const auto small=storage(24),large=storage(144);
    check(small>0 && large>small && large<8*small,"Greville inverse factor storage growth");
    std::cout<<"Greville transfer max absolute coefficient error="<<error
             <<" max scaled inverse and Q1 error="<<std::max(base,scaled)
             <<" core relative Jv error="<<tangent
             <<" factor bytes="<<small<<"/"<<large<<'\n';
}
