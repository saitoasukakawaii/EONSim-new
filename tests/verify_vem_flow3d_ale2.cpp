#include "eonsim/vem_flow3d_ale2.hpp"
#include "eonsim/vem_flow3d_rcr.hpp"

#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void check(double a,double b,const char* why) {
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>3e-10*(1+std::abs(b))) {
        std::cerr<<why<<" got "<<a<<" expected "<<b<<'\n';
        throw std::runtime_error("P2 ALE verification failed");
    }
}
template<class F> void rejects(F f) {
    try { f(); } catch(const std::runtime_error&) { return; }
    throw std::runtime_error("Invalid P2 ALE data accepted");
}
double dot(const Vector& a,const Vector& b) {
    if(a.size()!=b.size()) throw std::runtime_error("P2 ALE output size");
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}
constexpr double dt=.125;
const Point shift{-.25,.125,.0625};

void windkessel() {
    const RCR model{1.5,4.,.2,3.,-.5};
    const auto be=flow_time(dt);
    const auto first=rcr_step(model,be,model.initial);
    const auto decay=first.state(0.);
    check(decay.capacitor,model.initial/(1+dt/(model.distal*model.compliance)),"RCR BE decay");
    check(decay.energy_rate+decay.loss+decay.time_remainder,0,"RCR closed port work");
    check(first.state(.5).pressure-first.state(-.5).pressure,first.impedance,"RCR port tangent");
    check(first.state(0.).capacitor,decay.capacitor,"RCR trial history mutation");

    // Prescribe an exact quadratic capacitor history and derive Q analytically.
    const auto s=[](double t){return -.25-.5*t+1.5*t*t;};
    for(double prev:{dt/2,dt,2*dt}) {
        const auto step=rcr_step(model,flow_time(dt,prev),s(-dt),s(-dt-prev));
        const double flow=-.5*model.compliance+s(0)/model.distal;
        const auto trial=step.state(flow);
        check(trial.capacitor,s(0),"RCR BDF2 quadratic history");
        check(trial.pressure,model.reference+s(0)+model.proximal*flow,"RCR reverse flow");
        check(trial.energy,.5*model.compliance*s(0)*s(0),"RCR energy");
        check(trial.loss,model.proximal*flow*flow+s(0)*s(0)/model.distal,"RCR loss");
        check(trial.energy_rate+trial.loss+trial.time_remainder,
              (trial.pressure-model.reference)*flow,"RCR BDF2 work");
    }

    // Compare against the BDF2 frequency response, including phase, over
    // 20 periods. Initialize both accepted values on the periodic orbit.
    const double angle=std::acos(-1.)/16;
    const auto z=std::polar(1.,-angle);
    const auto gain=1./(1./model.distal+model.compliance*(3.-4.*z+z*z)/(2*dt));
    double older=std::real(gain*z),old=std::real(gain);
    for(int i=1;i<=20*32;++i) {
        const auto phase=std::polar(1.,i*angle);
        const auto a=rcr_step(model,flow_time(dt,dt),old,older).state(phase.real());
        check(a.pressure,model.reference+std::real((model.proximal+gain)*phase),"RCR impedance");
        check(a.energy_rate+a.loss+a.time_remainder,
              (a.pressure-model.reference)*phase.real(),"RCR periodic work");
        older=old;
        old=a.capacitor;
    }

    const auto inf=std::numeric_limits<double>::infinity();
    for(const auto& invalid:{RCR{0,1,1},RCR{1,-1,1},RCR{1,1,0},RCR{1,inf,1},
                             RCR{1,1,1,inf},RCR{1,1,1,0,inf}})
        rejects([&]{rcr_step(invalid,be,0);});
    rejects([&]{rcr_step(model,be,inf);});
    rejects([&]{rcr_step(model,flow_time(dt,dt),0,inf);});
    rejects([&]{first.state(std::numeric_limits<double>::max());});
    rejects([&]{first.state(std::numeric_limits<double>::quiet_NaN());});
}

void verify(const Element& old,const Element& now,bool translation) {
    const auto a=quadratic(old),b=quadratic(now);
    const auto t=transport2(now);
    const auto m=mesh_transport2(old,now,a,b,t,dt);
    Vector u(a.nv),v(a.nv),w(a.nv),sum(a.nv),constant(a.nv);
    for(std::size_t i=0;i<a.nv;++i) {
        u[i]=std::sin(.21*i);
        v[i]=std::cos(.47*i);
        w[i]=std::cos(1+.39*i);
        sum[i]=u[i]+v[i];
    }
    check(dot(w,t.advect(b,u,v)),dot(v,t.advect_transpose(b,u,w)),"transpose of advection");
    // Cross identity, also involving all three interior test and trial rows.
    const auto av=m.apply(a,b,t,v),au=m.apply(a,b,t,u);
    const double mixed=.5*(m.boundary(sum)-m.boundary(u)-m.boundary(v));
    check(dot(u,av)+dot(v,au)+mixed,(dot(u,b.mass(v))-dot(u,a.mass(v)))/dt,
          "discrete mesh integration by parts");
    for(int d=0;d<3;++d) {
        constant.assign(a.nv,0);
        for(std::size_t i=0;i<b.nodes.size();++i) constant[3*i+d]=1;
        check(m.boundary(constant),(now.volume-old.volume)/dt,"geometric conservation");
        for(double x:m.apply(a,b,t,constant)) check(x,0,"constant mesh transport");
    }
    if(translation) {
        // Test all quadratic monomials, not just solenoidal ones, in a
        // moving frame. For x_i x_j the analytical transport is
        // -(shift_i x_j+shift_j x_i)/dt, integrated against each test.
        for(int i=0;i<3;++i) for(int j=i;j<3;++j) for(int d=0;d<3;++d) {
            Vector z(b.nv);
            for(std::size_t k=0;k<b.nodes.size();++k)
                z[3*k+d]=b.nodes[k][i]*b.nodes[k][j];
            for(int r=0;r<3;++r) {
                const auto h=b.pressure_mass.begin()+4*(1+r)+1;
                z[z.size()-3+r]=b.h*b.h/b.volume*((d==i)*h[j]+(d==j)*h[i]);
            }
            const auto expected=t.load(b,[=](Point x) {
                Point f{};
                f[d]=-(shift[i]*x[j]+shift[j]*x[i])/dt;
                return f;
            });
            const auto actual=m.apply(a,b,t,z);
            for(std::size_t k=0;k<z.size();++k) check(actual[k],expected[k],"quadratic translation");
        }
    }
    rejects([&]{mesh_transport2(old,now,a,b,t,0);});
    rejects([&]{m.apply(a,b,t,{});});
    if(old.nodes!=now.nodes) {
        rejects([&]{mesh_transport2(old,now,b,a,t,dt);});
        rejects([&]{m.apply(b,a,t,u);});
    }
    u[0]=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{m.boundary(u);});
    rejects([&]{m.apply(a,b,t,u);});
}

void quintic_flux() {
    std::vector<Point> x{{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const std::vector<Face> cells{{0,1,2},{1,2,3},{2,3,0},{3,0,1}};
    const auto old=element(x,cells);
    x[1][0]+=dt;
    const auto now=element(x,cells);
    const auto a=quadratic(old),b=quadratic(now);
    const auto m=mesh_transport2(old,now,a,b,transport2(now),dt);
    Vector z(a.nv);
    for(std::size_t k=0;k<a.nodes.size();++k) z[3*k+1]=a.nodes[k][0]*a.nodes[k][0];
    // Unit tetrahedron stretched along x. The reference flux is x^5 n_x,
    // with integral 5 * integral x^4 = 5 * 4! / 7! = 1/42.
    check(m.boundary(z),1./42,"quintic swept trace moment");
}

void history(const Element& older,const Element& old,const Element& now,double prev) {
    const auto qm=quadratic(older),q0=quadratic(old),q1=quadratic(now);
    const auto adv=transport2(now);
    const auto m=mesh_transport2_bdf(older,old,now,qm,q0,q1,adv,prev,dt);
    // Differentiate the Lagrange polynomial at t = 0. The data are at
    // -(dt+prev), -dt, 0. This is independent of the driver's coefficient API.
    auto deriv=[=](double a,double b,double c) {
        return dt*a/(prev*(prev+dt))-(prev+dt)*b/(prev*dt)+(2*dt+prev)*c/(dt*(dt+prev));
    };
    Vector u(q1.nv),v(q1.nv),sum(q1.nv),one(q1.nv);
    for(std::size_t i=0;i<q1.nv;++i) {
        u[i]=std::cos(.23*i);
        v[i]=std::sin(.53*i+.12);
        sum[i]=u[i]+v[i];
    }
    const auto au=m.apply(q0,q1,adv,u,&qm),av=m.apply(q0,q1,adv,v,&qm);
    const double mixed=.5*(m.boundary(sum)-m.boundary(u)-m.boundary(v));
    check(dot(u,av)+dot(v,au)+mixed,deriv(dot(u,qm.mass(v)),dot(u,q0.mass(v)),dot(u,q1.mass(v))),
          "BDF2 mesh integration by parts");
    // Verify the full trace flux, including histories in which the final
    // interval is stationary but the preceding interval has nonzero sweep.
    const auto first=mesh_transport2(older,old,qm,q0,transport2(old),prev);
    const auto last=mesh_transport2(old,now,q0,q1,adv,dt);
    check(m.boundary(u),deriv(-prev*first.boundary(u),0,dt*last.boundary(u)),"BDF2 sweep history");
    for(std::size_t i=0;i<q1.nodes.size();++i) one[3*i+2]=1;
    check(m.boundary(one),deriv(older.volume,old.volume,now.volume),"BDF2 geometric conservation");
    for(double x:m.apply(q0,q1,adv,one,&qm)) check(x,0,"BDF2 constant velocity");
    rejects([&]{mesh_transport2_bdf(older,old,now,qm,q0,q1,adv,0,dt);});
    rejects([&]{mesh_transport2_bdf(older,old,now,qm,q0,q1,adv,dt/3,dt);});
    rejects([&]{m.apply(q0,q1,adv,u);});
    rejects([&]{last.apply(q0,q1,adv,u,&qm);});
    if(older.nodes!=old.nodes) rejects([&]{m.apply(q0,q1,adv,u,&q0);});
}

void axial_stretch(const std::vector<Point>& x,const std::vector<Face>& f) {
    // For u_i=x_j the mesh load is -w_j e_i. Test all virtual rows,
    // including the three eliminated divergence moments, on a warped cell.
    auto at=[&](double t) {
        auto y=x;
        for(auto& p:y) p[2]*=1+.3*t+.7*t*t;
        return element(y,f);
    };
    constexpr double h=.05,prev=.035;
    const auto am=at(-h-prev),a0=at(-h),a1=at(0);
    const auto qm=quadratic(am),q0=quadratic(a0),q1=quadratic(a1);
    const auto adv=transport2(a1);
    for(bool bdf:{false,true}) {
        const auto op=bdf?mesh_transport2_bdf(am,a0,a1,qm,q0,q1,adv,prev,h):
                          mesh_transport2(a0,a1,q0,q1,adv,h);
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            Vector u(q1.nv);
            for(std::size_t k=0;k<q1.nodes.size();++k) u[3*k+i]=q1.nodes[k][j];
            auto ref=adv.load(q1,[=](Point z) {
                Point v{};
                if(j==2) v[i]=-(bdf?.3:.3-.7*h)*z[2];
                return v;
            });
            auto actual=op.apply(q0,q1,adv,u,bdf?&qm:nullptr);
            for(std::size_t k=0;k<u.size();++k) check(actual[k],ref[k],"axial stretch of affine field");
        }
    }
}

void accelerate(const std::vector<Point>& x,const std::vector<Face>& f) {
    // A quadratic translation is differentiated exactly at the current
    // configuration, independent of the previous interval length.
    constexpr double prev=.2;
    auto at=[&](double time) {
        auto y=x;
        for(auto& p:y) for(int d=0;d<3;++d)
            p[d]+=time*(shift[d]+(1+d)*time);
        return element(y,f);
    };
    const auto am=at(-prev-dt),a0=at(-dt),a1=at(0);
    const auto qm=quadratic(am),q0=quadratic(a0),q1=quadratic(a1);
    const auto adv=transport2(a1);
    const auto op=mesh_transport2_bdf(am,a0,a1,qm,q0,q1,adv,prev,dt);
    Vector u(q1.nv);
    for(std::size_t i=0;i<q1.nodes.size();++i)
        for(int d=0;d<3;++d) {
            const double y=q1.nodes[i][(d+1)%3];
            u[3*i+d]=y*y;
        }
    const auto expected=adv.load(q1,[](Point y)->Point {
        return {-2*shift[1]*y[1],-2*shift[2]*y[2],-2*shift[0]*y[0]};
    });
    const auto actual=op.apply(q0,q1,adv,u,&qm);
    for(std::size_t i=0;i<u.size();++i) check(actual[i],expected[i],"accelerating mesh");
}
} // namespace

int main() {
    try {
        windkessel();
        quintic_flux();
        std::vector<Point> x{{0,0,0},{2,0,0},{2,1,0},{0,1,0},{0,0,1},{2,0,1},{2,1,1.2},{0,1,1}};
        const std::vector<Face> f{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
        const auto old=element(x,f);
        verify(old,old,false);
        accelerate(x,f);
        axial_stretch(x,f);
        history(old,old,old,dt);
        for(auto& p:x) for(int d=0;d<3;++d) p[d]+=shift[d];
        const auto translated=element(x,f);
        verify(old,translated,true);
        x[1][0]+=.2;
        x[6][1]-=.17;
        x[4][2]-=.08;
        const auto deformed=element(x,f);
        verify(old,deformed,false);
        history(old,deformed,translated,dt/2);
        history(deformed,old,old,2*dt);
        history(old,translated,deformed,dt);
        std::cout<<"P2 ALE BE and BDF2 work, swept flux, acceleration, deformed fan and RCR checks passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
