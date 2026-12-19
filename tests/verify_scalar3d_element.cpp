#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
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
template<class T> void verify_streamed() {
    const auto& rule=Scalar3DVolumeRule<T>::get();
    auto x=cell_topology3d(T::nodes).reference;
    for(int pass=0;pass<2;++pass) {
        // The second cell keeps the same table but has different physical
        // gradients and weights. Check both cells in exact point order.
        if(pass) {
            for(auto& p:x) p={.17+p[0]+.12*p[1],-.23+1.3*p[1],.8*p[2]+.11*p[0]};
            x[T::nodes-1][2]+=.13;
        }
        const auto expected=make_scalar3d_quadrature(x,T::nodes);
        std::size_t slot=0;
        rule.visit_validated(x,[&](const Scalar3DPoint& q) {
            const auto& point=expected.points.at(slot++);
            close(q.weight,point.weight,"streamed weight",1e-14);
            for(int d=0;d<3;++d)close(q.position[d],point.position[d],"streamed position",1e-14);
            for(int a=0;a<T::nodes;++a) {
                close(q.value[a],point.value[a],"streamed shape",1e-14);
                for(int d=0;d<3;++d)
                    close(q.gradient[a][d],point.gradient[a][d],"streamed gradient",1e-14);
            }
        });
        if(slot!=64)throw std::runtime_error("Incomplete streamed scalar volume rule");
    }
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
    double expected_volume=vertices==8?1.05:8./15;
    if(vertices==5) {
        // B=(r,s,d*r*s), A=(a,b,h). The scaled determinant is
        // h+d*(r*s-a*s-b*r), so this also tests a nonplanar base.
        const double a=.35,b=.4,h=1.2,d=.32;
        x[2][2]=d;
        x[4]={a,b,h};
        expected_volume=(h+d*(.25-.5*(a+b)))/3;
    } else if(vertices==8)x[6][2]=1.2;else x[4][2]=1.2;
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

void verify_pyramid() {
    const auto x=cell_topology3d(5).reference;
    const auto cube_mass=[&](int i,int j) {
        return (x[i][0]==x[j][0]?1./3:1./6)*(x[i][1]==x[j][1]?1./3:1./6);
    };
    for(int i=0;i<5;++i) {
        const auto basis=tabulate_scalar3d(5,x[i]);
        for(int j=0;j<5;++j)close(basis.value[j],i==j?1:0,"pyramid nodal basis");
    }
    close(tabulate_scalar3d(5,{.97,.16,1}).value[4],1,"collapsed apex");
    double volume=0,mass[5][5]{},stiffness[5][5]{};
    for(const auto& q:make_scalar3d_quadrature(x,5).points) {
        volume+=q.weight;
        for(int i=0;i<5;++i)for(int j=0;j<5;++j) {
            mass[i][j]+=q.weight*q.value[i]*q.value[j];
            stiffness[i][j]+=q.weight*volume_dot(q.gradient[i],q.gradient[j]);
        }
    }
    close(volume,1./3,"pyramid volume");
    for(int i=0;i<5;++i)for(int j=0;j<5;++j) {
        // Integrate the vertical factors against (1-t)^2 dt. For a base
        // node the physical z derivative is -1/4 + sign*(r-1/2)*(s-1/2).
        double m=0,k=0;
        if(i==4||j==4) {
            m=i==j?1./30:1./80;
            k=i==j?1./3:-1./12;
        } else {
            const int sx=x[i][0]==x[j][0]?1:-1,sy=x[i][1]==x[j][1]?1:-1;
            m=cube_mass(i,j)/5;
            k=(sx*(sy>0?1./3:1./6)+sy*(sx>0?1./3:1./6)+1./16+sx*sy/144.)/3;
        }
        close(mass[i][j],m,"pyramid mass");
        close(stiffness[i][j],k,"pyramid stiffness");
    }

    // Independent face moments check outward orientation and exactly the
    // bilinear base / linear triangular traces used by neighboring cells.
    const Point area_vector[5]={{0,0,-1},{0,-.5,.25},{.5,0,.25},{0,.5,.25},{-.5,0,.25}};
    for(int f=0;f<5;++f) {
        const double area=f?std::sqrt(5.)/4:1.;
        double surface_mass[5][5]{},total=0;
        for(const auto& q:make_scalar3d_trace_quadrature(x,5,f).points) {
            total+=q.weight;
            for(int d=0;d<3;++d)close(area*q.normal[d],area_vector[f][d],"pyramid normal");
            for(int i=0;i<5;++i)for(int j=0;j<5;++j)
                surface_mass[i][j]+=q.weight*q.value[i]*q.value[j];
        }
        close(total,area,"pyramid face area");
        const auto present=[&](int i){return f?(i==4||i==f-1||i==f%4):i<4;};
        for(int i=0;i<5;++i)for(int j=0;j<5;++j) {
            double expected=0;
            if(present(i)&&present(j))expected=f?area*(i==j?1./6:1./12):cube_mass(i,j);
            close(surface_mass[i][j],expected,"pyramid trace mass");
        }
    }

    // The scaled determinant h+d*(r*s-(r+s)/2) is negative at (1,0)
    // and (0,1), although all 64 interior Gauss samples would be positive.
    auto bad=x;
    bad[2][2]=2.05;
    rejected([&]{make_scalar3d_quadrature(bad,5);});
    rejected([&]{make_scalar3d_trace_quadrature(bad,5,2);});
    bad=x;
    std::swap(bad[1],bad[3]);
    rejected([&]{validate_scalar3d_geometry(bad,5);});
    for(double height:{0.,1.e-16,std::numeric_limits<double>::infinity()}) {
        bad=x;
        bad[4][2]=height;
        rejected([&]{validate_scalar3d_geometry(bad,5);});
    }
}
}
int main() {
    try {
        verify_streamed<Tet4Topology>();verify_streamed<Pyramid5Topology>();
        verify_streamed<Prism6Topology>();verify_streamed<Hex8Topology>();
        verify(4);verify(8);verify(6);verify_pyramid();warped(8);warped(6);warped(5);
        auto x=cell_topology3d(8).reference;
        // z=t*(1-1.1*r*s): positive at every Gauss-4 point, negative at (1,1,1).
        x[6][2]=-.1;rejected([&]{make_scalar3d_quadrature(x,8);});
        x=cell_topology3d(8).reference;std::swap(x[0],x[1]);rejected([&]{make_scalar3d_quadrature(x,8);});
        auto p=cell_topology3d(6).reference;p[4][2]=0;rejected([&]{make_scalar3d_quadrature(p,6);});
        std::cout<<"scalar3d element reference checks passed\n";
    } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
