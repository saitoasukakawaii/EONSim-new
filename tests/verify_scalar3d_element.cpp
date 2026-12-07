#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace eonsim;
namespace {
void close(double actual,double expected,const char* label,double tolerance=3e-12) {
    if(!std::isfinite(actual)||std::abs(actual-expected)>tolerance*std::max({1.,std::abs(actual),std::abs(expected)}))
        throw std::runtime_error(std::string(label)+": "+std::to_string(actual)+" != "+std::to_string(expected));
}
template<class Work>void rejected(Work work) {
    try {work();}catch(const std::exception&){return;}
    throw std::runtime_error("Invalid geometry was accepted");
}
void verify(int vertices) {
    const auto& topology=cell_topology3d(vertices);const auto x=topology.reference;
    const auto q=make_scalar3d_quadrature(x,vertices);
    std::array<double,64> stiffness{};std::array<double,8> load{};double volume=0;
    for(const auto& point:q.points) {
        volume+=point.weight;double unity=0;Point gradient{};
        for(int a=0;a<vertices;++a) {
            unity+=point.value[a];load[a]+=point.weight*point.value[a];
            for(int d=0;d<3;++d)gradient[d]+=point.gradient[a][d];
            for(int b=0;b<vertices;++b)for(int d=0;d<3;++d)
                stiffness[a*vertices+b]+=point.weight*point.gradient[a][d]*point.gradient[b][d];
        }
        close(unity,1,"partition of unity");for(double value:gradient)close(value,0,"gradient partition");
    }
    close(volume,vertices==4?1./6:(vertices==6?.5:1),"reference volume");
    for(int a=0;a<vertices;++a) {
        close(load[a],volume/vertices,"unit source moment");
        for(int b=0;b<vertices;++b) {
            double expected=0;
            if(vertices==8) {
                // Analytic tensor product of the 1D linear stiffness and mass.
                for(int d=0;d<3;++d) {
                    double term=x[a][d]==x[b][d]?1:-1;
                    for(int e=0;e<3;++e)if(e!=d)term*=x[a][e]==x[b][e]?1./3:1./6;
                    expected+=term;
                }
            } else if(vertices==6) {
                constexpr double triangle_gradient[3][2]={{-1,-1},{1,0},{0,1}};
                const int ai=a%3,bi=b%3;
                const double triangle_stiffness=.5*(triangle_gradient[ai][0]*triangle_gradient[bi][0]+triangle_gradient[ai][1]*triangle_gradient[bi][1]);
                const double triangle_mass=ai==bi?1./12:1./24;
                expected=triangle_stiffness*(a/3==b/3?1./3:1./6)+triangle_mass*(a/3==b/3?1:-1);
            } else {
                constexpr double gradient[4][3]={{-1,-1,-1},{1,0,0},{0,1,0},{0,0,1}};
                for(int d=0;d<3;++d)expected+=gradient[a][d]*gradient[b][d]/6;
            }
            close(stiffness[a*vertices+b],expected,"analytic stiffness");
        }
    }
    Point area_vector{};double divergence=0,area=0;
    for(int f=0;f<topology.faces;++f)for(const auto& point:make_scalar3d_trace_quadrature(x,vertices,f).points) {
        area+=point.weight;
        for(int d=0;d<3;++d) {area_vector[d]+=point.weight*point.normal[d];divergence+=point.weight*point.position[d]*point.normal[d];}
    }
    for(double value:area_vector)close(value,0,"closed surface normal");
    close(divergence,3*volume,"divergence theorem");
    if(vertices==8)close(area,6,"cube surface");
    if(vertices==6)close(area,3+std::sqrt(2.),"prism surface");
}
void warped(int vertices) {
    auto x=cell_topology3d(vertices).reference;
    if(vertices==8)x[6][2]=1.2;else x[4][2]=1.2;
    const double expected_volume=vertices==8?1.05:8./15;
    double volume=0;
    for(const auto& point:make_scalar3d_quadrature(x,vertices).points) {
        volume+=point.weight;Point gradient{};double value=0;
        for(int a=0;a<vertices;++a) {
            const double nodal=1+x[a][0]+2*x[a][1]+3*x[a][2];value+=point.value[a]*nodal;
            for(int d=0;d<3;++d)gradient[d]+=point.gradient[a][d]*nodal;
        }
        close(value,1+point.position[0]+2*point.position[1]+3*point.position[2],"warped physical linear value");
        for(int d=0;d<3;++d)close(gradient[d],d+1,"warped physical gradient");
    }
    close(volume,expected_volume,"warped analytic volume");
    double flux=0;
    const auto& topology=cell_topology3d(vertices);
    for(int f=0;f<topology.faces;++f)for(const auto& point:make_scalar3d_trace_quadrature(x,vertices,f).points)
        for(int d=0;d<3;++d)flux+=point.weight*point.position[d]*point.normal[d];
    close(flux,3*expected_volume,"warped divergence theorem");
}
}
int main() {
    try {
        verify(4);verify(8);verify(6);warped(8);warped(6);
        auto x=cell_topology3d(8).reference;
        // z=t*(1-1.1*r*s): positive at every Gauss-4 point, negative at (1,1,1).
        x[6][2]=-.1;rejected([&]{make_scalar3d_quadrature(x,8);});
        x=cell_topology3d(8).reference;std::swap(x[0],x[1]);rejected([&]{make_scalar3d_quadrature(x,8);});
        auto p=cell_topology3d(6).reference;p[4][2]=0;rejected([&]{make_scalar3d_quadrature(p,6);});
        std::cout<<"scalar3d element reference checks passed\n";
    } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
