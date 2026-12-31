#include "eonsim/vem3d_contact.hpp"
#include "eonsim/dual.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace eonsim::vem3d {
namespace {

template<class S> using Vector=std::array<S,3>;
using Coordinates=std::array<Vec3,4>;

void finite(double v) {
    if(!std::isfinite(v))throw std::domain_error("Non-finite VEM contact state");
}

void validate(const History& committed,double area,const Law& law) {
    if(!(area>0&&law.penalty>0&&law.friction>=0&&law.tangential_penalty>=0&&
         area*law.penalty>0&&std::isfinite(area*law.penalty)&&std::isfinite(law.friction)&&
         std::isfinite(area*law.tangential_penalty)&&
         (law.friction==0||area*law.tangential_penalty>0)))
        throw std::invalid_argument("Invalid VEM contact area or constitutive coefficients");
    for(double value:committed.elastic)finite(value);
}

template<class S> Vector<S> coordinates(const Vec3& x,int node) {
    Vector<S> y;
    for(int k=0;k<3;++k) {
        finite(x[k]);
        y[k]=x[k];
        if constexpr(!std::is_same_v<S,double>)y[k].derivative[3*node+k]=1;
    }
    return y;
}

template<class S> void put(Hit& hit,int node,const Vector<S>& force) {
    for(int k=0;k<3;++k) {
        const int row=3*node+k;
        finite(primal(force[k]));
        hit.force[row]=primal(force[k]);
        if constexpr(!std::is_same_v<S,double>) {
            const auto& d=force[k].derivative;
            for(std::size_t j=0;j<d.size();++j) {
                finite(d[j]);
                hit.tangent[12*row+j]=d[j];
            }
        }
    }
}

template<class S> Vector<S> difference(Vector<S> a,const Vector<S>& b) {
    for(int i=0;i<3;++i)a[i]-=b[i];
    return a;
}
template<class S,class T> auto dot(const Vector<S>& a,const Vector<T>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
template<class S> Vector<S> cross(const Vector<S>& a,const Vector<S>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
template<class S,class T,class U> void add(Vector<S>& a,const Vector<T>& b,const U& c) {
    for(int i=0;i<3;++i)a[i]+=b[i]*c;
}
template<class S> double length(const Vector<S>& a) {
    const double v=std::hypot(primal(a[0]),primal(a[1]),primal(a[2]));
    finite(v);
    return v;
}

// The accepted elastic extension and the incremental slip are expressed
// in the current tangent plane. Only the closed part of a crossing step
// stretches the spring. The direction at zero extension needs no division.
template<class S> Vector<S> friction(Hit& hit,const Law& law,double area,const S& gap,
                                    double old_gap,const Vector<S>& carried,const Vector<S>& increment) {
    Vector<S> t{};
    const S pressure=-(area*law.penalty)*gap;
    hit.normal_force=primal(pressure);
    hit.energy=-0.5*hit.gap*hit.normal_force;
    if(law.friction>0) {
        Vector<S> trial{};
        if(old_gap>0)add(trial,increment,-gap/(old_gap-gap));
        else {
            trial=carried;
            add(trial,increment,1.);
        }
        const double stiffness=area*law.tangential_penalty;
        const S radius=law.friction*pressure/stiffness;
        const double size=length(trial);
        finite(primal(radius));
        if(size>primal(radius)) {
            // Differentiate both the direction of slip and the changing
            // Coulomb limit. The passive scale cancels from the norm.
            using std::sqrt;
            Vector<S> unit{};
            add(unit,trial,1/size);
            const S factor=radius/sqrt(dot(unit,unit));
            for(int k=0;k<3;++k)trial[k]=unit[k]*factor;
            hit.sliding=true;
            hit.dissipation=law.friction*hit.normal_force*(size-primal(radius));
        }
        add(t,trial,-stiffness);
        for(int k=0;k<3;++k)hit.history.elastic[k]=primal(trial[k]);
        hit.tangential_force=length(t);
        hit.energy+=0.5*hit.tangential_force*length(trial);
    }
    finite(hit.energy);
    finite(hit.dissipation);
    return t;
}

template<class S> Hit plane(const Vec3& now,const Vec3& before,const History& committed,double area,
                            const Law& law,const Vec3& normal,double offset) {
    Hit hit;
    hit.inside=true;
    const auto x=coordinates<S>(now,0);
    const auto old=coordinates<double>(before,0);
    const S gap=dot(x,normal)-offset;
    hit.gap=primal(gap);
    finite(hit.gap);
    if(hit.gap>=0)return hit;
    auto carried=committed.elastic;
    add(carried,normal,-dot(normal,committed.elastic));
    Vector<S> extension{},increment=x;
    add(extension,carried,1.);
    add(increment,old,-1.);
    const auto normal_motion=dot(normal,increment);
    add(increment,normal,-normal_motion);
    auto force=friction(hit,law,area,gap,dot(normal,old)-offset,extension,increment);
    add(force,normal,-(area*law.penalty)*gap);
    put(hit,0,force);
    return hit;
}

template<class S> struct Frame {
    Vector<S> a,b,r,u,v,n;
    std::array<Vector<S>,3> grad{}; // spatial gradients of barycentric coordinates
};

template<class S> Frame<S> frame(const Coordinates& p) {
    const auto x=coordinates<S>(p[1],1);
    Frame<S> f;
    f.r=difference(coordinates<S>(p[0],0),x);
    f.a=difference(coordinates<S>(p[2],2),x);
    f.b=difference(coordinates<S>(p[3],3),x);
    const double h=std::max(length(f.a),length(f.b));
    if(!(h>0))throw std::domain_error("Collapsed VEM contact triangle");
    Vector<S> a{},b{};
    add(a,f.a,1/h);
    add(b,f.b,1/h);
    auto normal=cross(a,b);
    if(length(normal)<=128*std::numeric_limits<double>::epsilon())
        throw std::domain_error("Degenerate VEM contact triangle");
    using std::sqrt;
    const auto scale=sqrt(dot(normal,normal));
    f.u={};
    f.n={};
    add(f.u,a,1/sqrt(dot(a,a)));
    add(f.n,normal,1/scale);
    f.v=cross(f.n,f.u);
    add(f.grad[1],cross(b,f.n),1/scale/h);
    add(f.grad[2],cross(f.n,a),1/scale/h);
    add(f.grad[0],f.grad[1],-1.);
    add(f.grad[0],f.grad[2],-1.);
    return f;
}

template<class S> Hit triangle(const Coordinates& now,const Coordinates& before,
                               const History& committed,double area,const Law& law) {
    const auto f=frame<S>(now);
    const S gap=dot(f.r,f.n);
    Hit hit;
    hit.gap=primal(gap);
    finite(hit.gap);
    const S b=dot(f.grad[1],f.r),c=dot(f.grad[2],f.r);
    const std::array<S,3> bary{1-b-c,b,c};
    for(const auto& w:bary) {
        finite(primal(w));
        if(primal(w)<-1e-12)return hit;
    }
    hit.inside=true;
    if(hit.gap>=0)return hit;

    Vector<S> carried{},increment{};
    double old_gap=0;
    if(law.friction>0) {
        const auto old=frame<double>(before);
        old_gap=dot(old.r,old.n);
        finite(old_gap);
        // Compare the same master material point in the two configurations
        // using today's barycentric coordinates in both. Express both gaps
        // in their local tangent frames to remove any common rigid motion.
        auto current=f.r;
        add(current,f.a,-b);
        add(current,f.b,-c);
        Vector<S> previous{};
        add(previous,old.r,1.);
        add(previous,old.a,-b);
        add(previous,old.b,-c);
        add(increment,f.u,dot(current,f.u)-dot(previous,old.u));
        add(increment,f.v,dot(current,f.v)-dot(previous,old.v));
        add(carried,f.u,dot(committed.elastic,old.u));
        add(carried,f.v,dot(committed.elastic,old.v));
    }
    const auto t=friction(hit,law,area,gap,old_gap,carried,increment);
    auto slave=t;
    add(slave,f.n,-(area*law.penalty)*gap);
    put(hit,0,slave);
    for(int i=0;i<3;++i) {
        Vector<S> master{};
        add(master,slave,-bary[i]);
        // Sum grad N_i = 0 and sum x_i (grad N_i)^T is the tangent
        // projector. The added normal forces cancel the gap*n cross t
        // moment of the separated pair without changing the resultant.
        add(master,f.n,gap*dot(f.grad[i],t));
        put(hit,i+1,master);
    }
    return hit;
}
} // namespace

Hit triangle_contact(const Coordinates& now,const Coordinates& before,const History& committed,
                     double area,const Law& law,bool tangent) {
    validate(committed,area,law);
    if(tangent)return triangle<Dual<12>>(now,before,committed,area,law);
    return triangle<double>(now,before,committed,area,law);
}

Hit plane_contact(const Vec3& now,const Vec3& before,const History& committed,double area,
                  const Law& law,const Vec3& normal,double offset,bool tangent) {
    validate(committed,area,law);
    if(!(std::abs(dot(normal,normal)-1)<1e-12)||!std::isfinite(offset))
        throw std::invalid_argument("Invalid VEM contact plane");
    if(tangent)return plane<Dual<3>>(now,before,committed,area,law,normal,offset);
    return plane<double>(now,before,committed,area,law,normal,offset);
}
} // namespace eonsim::vem3d
