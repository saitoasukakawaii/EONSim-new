#include "eonsim/vem3d_contact.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using namespace eonsim::vem3d;
using Points=std::array<Vec3,4>;
constexpr double area=.5;
constexpr Law law{1000,.3,200};
constexpr Vec3 up{0,0,1};
constexpr Points ref{{{.4,.3,-.2},{0,0,0},{2,0,0},{0,2,0}}};
double max_error=0,jac_error=0;

void check(bool value,const char* label) {
    if(!value)throw std::runtime_error(label);
}

void near(double x,double expected,const char* label,double& worst=max_error,double tol=2e-11) {
    const double error=std::abs(x-expected)/std::max(1.,std::abs(expected));
    if(!(error<=tol))throw std::runtime_error(std::string(label)+" got "+std::to_string(x)
                                             +" expected "+std::to_string(expected));
    worst=std::max(worst,error);
}

template<class Error,class Work> void rejects(Work work) {
    try {work();} catch(const Error&) {return;}
    throw std::runtime_error("Invalid VEM contact data accepted");
}

template<class Evaluate> void differentiate(const Points& x,int dofs,Evaluate evaluate,bool sliding,bool asymmetric) {
    const auto r=evaluate(x,true);
    check(r.inside&&r.gap<0&&r.sliding==sliding,"Unexpected contact branch");
    const auto plain=evaluate(x,false);
    double skew=0;
    for(int j=0;j<dofs;++j) {
        near(plain.force[j],r.force[j],"Residual and tangent evaluation");
        auto plus=x,minus=x;
        constexpr double h=1.e-6;
        plus[j/3][j%3]+=h;
        minus[j/3][j%3]-=h;
        const auto p=evaluate(plus,false),q=evaluate(minus,false);
        check(p.sliding==sliding&&q.sliding==sliding,"Difference crossed slip limit");
        for(int i=0;i<dofs;++i) {
            const auto a=r.tangent[12*i+j];
            near((p.force[i]-q.force[i])/(2*h),a,"Contact derivative",jac_error,2.e-7);
            skew=std::max(skew,std::abs(a-r.tangent[12*j+i]));
        }
    }
    if(asymmetric)check(skew>1e-4,"Missing nonsymmetric part of contact derivative");
    else near(skew,0,"Symmetry of frictionless contact");
}

void released(const Hit& h) {
    for(double v:h.force)near(v,0,"Open force");
    for(double v:h.tangent)near(v,0,"Open tangent");
    for(double v:h.history.elastic)near(v,0,"Open history");
    near(h.energy,0,"Open energy");
    near(h.dissipation,0,"Open dissipation");
}

void fixed_plane() {
    const Vec3 start{},a{.09,.12,-.2},b{.3,.4,-.2};
    const auto stick=plane_contact(a,start,{},area,law,up,0,true);
    check(stick.inside&&!stick.sliding,"Plane should stick");
    near(stick.normal_force,100,"Normal force");
    near(stick.tangential_force,15,"Elastic force");
    near(stick.force[0],-9,"Tangential force x");
    near(stick.force[1],-12,"Tangential force y");
    near(stick.force[2],100,"Outward force z");
    near(stick.energy,11.125,"Stored energy");
    near(stick.dissipation,0,"Elastic dissipation");
    for(int i=0;i<12;++i)for(int j=0;j<12;++j)
        near(stick.tangent[12*i+j],i!=j||i>2?0:(i==2?-500:-100),"Plane derivative stride");
    const auto slip=plane_contact(b,a,stick.history,area,law,up,0,false);
    check(slip.sliding,"Disk return missing");
    near(slip.force[0],-18,"Slip direction x");
    near(slip.force[1],-24,"Slip direction y");
    near(slip.tangential_force,30,"Coulomb limit");
    near(slip.energy,14.5,"Sliding energy");
    near(slip.dissipation,6,"Plastic work");
    near(stick.history.elastic[0],.09,"Committed history was modified");
    const auto unload=plane_contact({.24,.32,-.2},b,slip.history,area,law,up,0,false);
    check(!unload.sliding,"Reverse increment should unload elastically");
    near(unload.tangential_force,20,"Unloaded spring");
    const auto open=plane_contact({.4,.4,.1},b,slip.history,area,law,up,0,true);
    released(open);
    const auto close=plane_contact({.4,.4,-.1},{.4,.4,.1},open.history,area,law,up,0,false);
    near(close.tangential_force,0,"No old force on reclosure");
    const Vec3 initial{0,0,.2},final{.24,.18,-.2};
    const auto half=plane_contact(final,initial,{},area,law,up,0,true);
    near(half.tangential_force,15,"Partial closure");
    differentiate(Points{final},3,[&](const Points& p,bool t){
        return plane_contact(p[0],initial,{},area,law,up,0,t);
    },false,true);
    differentiate(Points{b},3,[&](const Points& p,bool t){
        return plane_contact(p[0],a,stick.history,area,law,up,0,t);
    },true,true);
}

void balance(const Points& p,const Hit& hit) {
    for(int i=0;i<3;++i) {
        const auto j=(i+1)%3,k=(i+2)%3;
        double sum=0,moment=0;
        for(int a=0;a<4;++a) {
            sum+=hit.force[3*a+i];
            moment+=p[a][j]*hit.force[3*a+k]-p[a][k]*hit.force[3*a+j];
        }
        near(sum,0,"Contact resultant");
        near(moment,0,"Contact moment including finite gap");
    }
}

void moving_surface() {
    const History spring{{.04,-.08,0}};
    const auto old=triangle_contact(ref,ref,spring,area,law,true);
    near(old.gap,-.2,"Signed gap");
    near(old.force[0],-4,"History x");
    near(old.force[1],8,"History y");
    balance(ref,old);
    // Cyclic permutation of axes rotates both the normal and the elastic
    // extension. The same rigid step must not cause artificial sliding.
    Points rotated{};
    for(int a=0;a<4;++a)for(int i=0;i<3;++i)rotated[a][i]=ref[a][(i+1)%3]+i-1;
    const auto moved=triangle_contact(rotated,ref,spring,area,law,true);
    check(!moved.sliding,"Spurious slip under rotation");
    near(moved.energy,old.energy,"Rigid step energy");
    for(int a=0;a<4;++a)for(int i=0;i<3;++i)
        near(moved.force[3*a+i],old.force[3*a+(i+1)%3],"Objective contact force");
    balance(rotated,moved);

    const Points trial{{{.47,.49,-.18},{.04,.02,.04},{2.23,.07,-.11},{-.09,1.9,.05}}};
    for(double mu:{0.,.025,5.}) {
        const Law rule{1000,mu,200};
        const auto r=triangle_contact(trial,ref,spring,area,rule,true);
        balance(trial,r);
        if(mu==.025) {
            near(r.tangential_force,mu*r.normal_force,"Moving slip limit");
            check(r.dissipation>0,"Moving slip dissipation");
        }
        differentiate(trial,12,[&](const Points& p,bool t){
            return triangle_contact(p,ref,spring,area,rule,t);
        },mu==.025,mu>0);
    }
    auto entering=ref;
    entering[0][2]=.16;
    differentiate(trial,12,[&](const Points& p,bool t){
        return triangle_contact(p,entering,{},area,law,t);
    },false,true);
    auto outside=ref;
    outside[0]={1.8,1.8,-.2};
    const auto miss=triangle_contact(outside,ref,spring,area,law,true);
    check(!miss.inside&&miss.gap<0,"Missed triangle footprint");
    released(miss);
    outside[0]={0,2,.15};
    const auto edge=triangle_contact(outside,ref,spring,area,law,true);
    check(edge.inside&&edge.gap>0,"Open projection at vertex");
    released(edge);
}

void invalid_inputs() {
    auto bad=ref;
    bad[2]=bad[1];
    rejects<std::domain_error>([&]{triangle_contact(bad,ref,{},area,law,true);});
    bad[1][2]=std::numeric_limits<double>::quiet_NaN();
    rejects<std::domain_error>([&]{triangle_contact(bad,ref,{},area,law,false);});
    rejects<std::invalid_argument>([]{plane_contact({}, {},{},area,law,{1,1,1},0,true);});
    rejects<std::invalid_argument>([]{plane_contact({}, {},{},area,{1,.1,0},up,0,false);});
    rejects<std::invalid_argument>([]{triangle_contact(ref,ref,{},-1,law,true);});
}
} // namespace

int main() {
    try {
        fixed_plane();
        moving_surface();
        invalid_inputs();
        std::cout<<"VEM3D contact max scaled errors: values="<<max_error
                 <<" derivative="<<jac_error<<'\n';
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
