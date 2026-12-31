#include "eonsim/vem3d_element.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using eonsim::SolidLaw;
using namespace eonsim::vem3d;
using Points=std::vector<Vec3>;
using Faces=std::vector<Face>;

const Points prism{{0,0,0},{3,0,0},{3,1,0},{1,2,0},{0,2,0},
                   {.5,-.25,2},{3.5,-.25,2},{3.5,.75,2},{1.5,1.75,2},{.5,1.75,2}};
const Faces rings{{0,1,2,3,4},{8,7,6,5,9},{0,5,6,1},{1,2,7,6},{2,3,8,7},{4,9,8,3},{4,0,5,9}};
constexpr double E=28,nu=.25;
double value_error=0,work_error=0,tangent_error=0;

void near(double actual,double expected,const char* label,double& worst=value_error,double tol=2e-11) {
    const double error=std::abs(actual-expected)/std::max(1.0,std::abs(expected));
    if(!(error<=tol))throw std::runtime_error(std::string(label)+" got "+
        std::to_string(actual)+" expected "+std::to_string(expected));
    worst=std::max(worst,error);
}

template<class Error=std::runtime_error,class Work> void rejects(Work work) {
    try {work();} catch(const Error&) {return;}
    throw std::runtime_error("Invalid input accepted");
}

void geometry() {
    // A 3x2 rectangle minus a right triangle of area 1. The prism has a
    // translated top face, so its centroid differs from the vertex average.
    auto x=prism;
    auto faces=rings;
    x.push_back({1,0,0});
    faces[0]={0,10,1,2,3,4};
    faces[2].push_back(10);
    const auto g=project(x,faces);
    near(g.volume,10,"prism volume");
    double mass=0,area=0;
    Vec3 moment{},face_moment{},sum{};
    for(std::size_t i=0;i<x.size();++i) {
        if(!(g.weights[i]>0))throw std::runtime_error("Nonpositive nodal mass");
        mass+=g.weights[i];
        for(int k=0;k<3;++k) {
            moment[k]+=g.weights[i]*x[i][k];
            sum[k]+=g.gradient[i][k];
        }
    }
    for(std::size_t i=0;i<faces[0].size();++i) {
        const double w=g.face_weights[0][i];
        if(!(w>0))throw std::runtime_error("Nonpositive area weight");
        area+=w;
        for(int k=0;k<3;++k)face_moment[k]+=w*x[faces[0][i]][k];
    }
    near(mass,10,"total weight");
    near(area,5,"base area");
    const Vec3 base{4./3,13./15,0},center{4./3+.25,13./15-.125,1};
    for(int k=0;k<3;++k) {
        near(moment[k],10*center[k],"mass moment");
        near(face_moment[k],5*base[k],"face moment");
        near(sum[k],0,"constant gradient");
        for(int j=0;j<3;++j) {
            double derivative=0;
            for(std::size_t i=0;i<x.size();++i)derivative+=g.gradient[i][k]*x[i][j];
            near(derivative,k==j?1:0,"linear gradient");
        }
    }
    for(auto& p:x)p[2]*=-1.75;
    faces[0]={2,1,10,0,4,3};
    const auto neighbor=project(x,faces);
    if(!g.reverse[0]||!neighbor.reverse[0])throw std::runtime_error("Incorrect face orientation");
    near(g.normals[0][2],-1,"bottom normal");
    near(neighbor.normals[0][2],1,"neighbor normal");
    for(std::size_t i=0;i<6;++i)
        near(g.face_weights[0][i],neighbor.face_weights[0][(9-i)%6],"shared face trace");

    x=prism;
    for(auto& p:x)for(double& v:p)v=1e12+2*v;
    near(project(x,rings).volume,80,"translated and scaled volume");
    const auto tet=project({{0,0,0},{1,0,0},{0,1,0},{0,0,1}},
                           {{0,1,2},{1,2,3},{0,2,3},{1,0,3}});
    near(tet.volume,1./6,"tetrahedron volume");
    for(double w:tet.weights)near(w,1./24,"tetrahedron weight");
    for(double r:tet.complement)near(r,0,"P1 tetrahedron complement");
}

Points rotate(const Points& u) {
    Points out=prism;
    for(std::size_t a=0;a<u.size();++a) {
        const auto& x=prism[a];
        out[a]={1-x[1]-u[a][1]-x[0],2+x[0]+u[a][0]-x[1],-1+u[a][2]};
    }
    return out;
}

void response(SolidLaw law) {
    const auto g=project(prism,rings);
    Points u(prism.size());
    for(std::size_t a=0;a<u.size();++a) {
        const auto& x=prism[a];
        u[a]={.1*x[0]+.2*x[1],-.05*x[1]-.1*x[2],.2*x[2]};
    }
    const auto affine=evaluate(g,u,E,nu,law,true);
    near(affine.jacobian,1.1*.95*1.2,"affine Jacobian");
    if(law==SolidLaw::neo_hookean) {
        const auto ref=eonsim::neo_hookean({1.1,.2,0,0,.95,-.1,0,0,1.2},E,nu);
        near(affine.energy,g.volume*ref.energy,"affine energy");
        for(int i=0;i<9;++i)near(affine.cauchy[i],ref.cauchy[i],"affine stress");
        for(std::size_t a=0;a<u.size();++a)for(int i=0;i<3;++i) {
            double expected=0;
            for(int j=0;j<3;++j)expected+=g.volume*ref.first_piola[3*i+j]*g.gradient[a][j];
            near(affine.force[3*a+i],expected,"affine force");
        }
    }
    u[2][1]+=.09;
    u[5][2]-=.04;
    const auto r=evaluate(g,u,E,nu,law,true);
    const auto m=3*u.size();
    if(r.tangent.size()!=m*m||r.force.size()!=m)throw std::runtime_error("VEM response dimensions");
    if(law!=SolidLaw::linear) {
        const auto rigid=evaluate(g,rotate(Points(u.size())),E,nu,law,false);
        near(rigid.energy,0,"finite rotation energy");
        for(double f:rigid.force)near(f,0,"finite rotation force");
        const auto q=evaluate(g,rotate(u),E,nu,law,false);
        near(r.energy,q.energy,"superposed rotation energy");
        for(std::size_t a=0;a<m;a+=3) {
            near(q.force[a],-r.force[a+1],"rotated force x");
            near(q.force[a+1],r.force[a],"rotated force y");
            near(q.force[a+2],r.force[a+2],"rotated force z");
        }
    }
    // Differentiate every energy and force component at a non-affine state.
    constexpr double step=2e-6;
    for(std::size_t j=0;j<m;++j) {
        auto plus=u,minus=u;
        plus[j/3][j%3]+=step;
        minus[j/3][j%3]-=step;
        const auto p=evaluate(g,plus,E,nu,law,false),q=evaluate(g,minus,E,nu,law,false);
        if(!p.tangent.empty())throw std::runtime_error("Unexpected VEM tangent");
        near((p.energy-q.energy)/(2*step),r.force[j],"energy derivative",work_error,5e-8);
        for(std::size_t i=0;i<m;++i) {
            near(r.tangent[i*m+j],r.tangent[j*m+i],"tangent symmetry");
            near((p.force[i]-q.force[i])/(2*step),r.tangent[i*m+j],"force derivative",tangent_error,5e-8);
        }
    }
    for(std::size_t i=0;i<u.size();++i)u[i]={0,0,-2*prism[i][2]};
    rejects<std::domain_error>([&]{evaluate(g,u,E,nu,law,false);});
}

void stabilization() {
    const Points x{{0,0,0},{2,0,0},{2,2,0},{0,2,0},{0,0,2},{2,0,2},{2,2,2},{0,2,2}};
    const auto g=project(x,{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}});
    Points u(8);
    for(int i=0;i<8;++i)u[i][0]=(i%2?-.1:.1);
    const auto r=evaluate(g,u,E,nu,SolidLaw::neo_hookean,false);
    const double alpha=2*E/(1+nu);
    near(r.energy,.5*alpha*.08,"checkerboard energy");
    for(int i=0;i<8;++i)near(r.force[3*i],alpha*u[i][0],"checkerboard restoring force");
}

void invalid_geometry() {
    auto faces=rings;
    faces.pop_back();
    rejects([&]{project(prism,faces);});
    faces=rings;
    faces.push_back(rings[0]);
    rejects([&]{project(prism,faces);});
    for(const Face& invalid:Faces{{0,1,2,3,10},{0,1,2,3,0},{0,2,1,3,4},{0,1,-1}}) {
        faces=rings;
        faces[0]=invalid;
        rejects([&]{project(prism,faces);});
    }
    auto x=prism;
    x[0][2]=0.05;
    rejects([&]{project(x,rings);});
    x=prism;
    x[1]={1,1,0};
    x[6]={1.5,.75,2};
    rejects([&]{project(x,rings);});
    x=prism;
    x[6][0]=std::numeric_limits<double>::infinity();
    rejects([&]{project(x,rings);});
    const auto g=project(prism,rings);
    rejects<std::invalid_argument>([&]{evaluate(g,prism,E,.5,SolidLaw::stvk,false);});
    rejects<std::invalid_argument>([&]{evaluate(g,prism,E,nu,SolidLaw::mooney_rivlin,false);});
}

} // namespace

int main() {
    try {
        geometry();
        stabilization();
        for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::stvk})response(law);
        invalid_geometry();
        std::cout<<"VEM3D max scaled errors: values="<<value_error<<" work="<<work_error
                 <<" tangent="<<tangent_error<<'\n';
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
