#include "eonsim/scalar_element.hpp"
#include "eonsim/discretization.hpp"
#include "eonsim/element2d.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/tri_p2.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim {
namespace {
void finite(double value,const char* message) {
    if(!std::isfinite(value))throw std::runtime_error(message);
}

void check_basis(const ScalarBasis2D& basis) {
    for(int i=0;i<basis.dofs;++i) {
        finite(basis.value[i],"Non-finite scalar basis value");
        for(double value:basis.gradient[i])finite(value,"Non-finite scalar basis gradient");
    }
}
} // namespace

int scalar_dof_count(ScalarElementSpec spec) {
    return visit_element<2>(spec.vertices,spec.degree,[](auto fe){return fe.nodes;});
}

ScalarBasis2D tabulate_scalar_basis(ScalarElementSpec spec,double r,double s) {
    ScalarBasis2D result;result.dofs=scalar_dof_count(spec);
    finite(r,"Non-finite scalar reference coordinate");
    finite(s,"Non-finite scalar reference coordinate");
    if(spec.degree==2) {
        const auto basis=tabulate_tri_p2(r,s);
        result.value=basis.value;result.gradient=basis.gradient;
    } else if(spec.vertices==3) {
        result.value={1-r-s,r,s,0,0,0};
        result.gradient={{{-1,-1},{1,0},{0,1},{0,0},{0,0},{0,0}}};
    } else {
        result.value={(1-r)*(1-s),r*(1-s),r*s,(1-r)*s,0,0};
        result.gradient={{{s-1,r-1},{1-s,-r},{s,r},{-s,1-r},{0,0},{0,0}}};
    }
    check_basis(result);
    return result;
}

ScalarTraceBasis tabulate_scalar_trace(ScalarElementSpec spec,double t) {
    (void)scalar_dof_count(spec);
    finite(t,"Non-finite scalar trace coordinate");
    ScalarTraceBasis result;result.dofs=spec.degree==2?3:2;
    if(spec.degree==2)result.value={(1-t)*(1-2*t),t*(2*t-1),4*t*(1-t)};
    else result.value={1-t,t,0};
    for(int i=0;i<result.dofs;++i)finite(result.value[i],"Non-finite scalar trace basis");
    return result;
}

template<class FE>
static ScalarCellQuadrature integrate_scalar_cell(const std::array<Point,4>& coordinates) {
    ScalarCellQuadrature result;result.dofs=FE::nodes;
    for(int i=0;i<FE::vertices;++i)for(double x:coordinates[i])finite(x,"Non-finite scalar geometry");
    // A bilinear determinant is affine on the reference square. Its corner
    // bounds detect folded cells that could pass every interior Gauss point.
    if constexpr(FE::vertices==4)validate2d(coordinates,FE::vertices);
    for(int i=0;i<4;++i)for(int j=0;j<4;++j) {
        double r=GaussLegendre<4>::points[i],s=GaussLegendre<4>::points[j];
        double weight=GaussLegendre<4>::weights[i]*GaussLegendre<4>::weights[j];
        if constexpr(FE::vertices==3){weight*=1-r;s*=1-r;}
        const auto map=map2d(coordinates,FE::vertices,r,s);
        auto& point=result.points[4*i+j];point.position=map.position;point.weight=weight*map.determinant;
        if constexpr(FE::degree==2) {
            auto basis=tabulate_scalar_basis({FE::vertices,FE::degree},r,s);
            for(auto& gradient:basis.gradient) {
                const double dr=gradient[0],ds=gradient[1];
                gradient={dr*map.gradient[1][0]+ds*map.gradient[2][0],
                          dr*map.gradient[1][1]+ds*map.gradient[2][1]};
            }
            point.value=basis.value;point.gradient=basis.gradient;
        } else {
            for(int a=0;a<FE::vertices;++a){point.value[a]=map.shape[a];point.gradient[a]=map.gradient[a];}
        }
        finite(point.weight,"Non-finite scalar quadrature weight");
        for(double x:point.position)finite(x,"Non-finite scalar quadrature position");
        for(int a=0;a<result.dofs;++a) {
            finite(point.value[a],"Non-finite scalar basis value");
            for(double value:point.gradient[a])finite(value,"Non-finite physical scalar gradient");
        }
    }
    return result;
}

ScalarCellQuadrature make_scalar_cell_quadrature(const std::array<Point,4>& coordinates,
                                                ScalarElementSpec spec) {
    return visit_element<2>(spec.vertices,spec.degree,[&](auto fe) {
        return integrate_scalar_cell<decltype(fe)>(coordinates);
    });
}

ScalarBoundaryQuadrature make_scalar_boundary_quadrature(const std::array<Point,2>& coordinates,
                                                        ScalarElementSpec spec) {
    (void)scalar_dof_count(spec);
    for(const auto& point:coordinates)for(double x:point)finite(x,"Non-finite scalar boundary geometry");
    const auto& x=coordinates[0];const auto& y=coordinates[1];
    ScalarBoundaryQuadrature result;result.dofs=spec.degree==2?3:2;
    result.length=std::hypot(y[0]-x[0],y[1]-x[1]);
    if(!std::isfinite(result.length)||result.length<=0)throw std::runtime_error("Degenerate scalar boundary edge");
    result.normal={(y[1]-x[1])/result.length,(x[0]-y[0])/result.length};
    for(int j=0;j<4;++j) {
        const double t=GaussLegendre<4>::points[j];
        const auto trace=tabulate_scalar_trace(spec,t);
        auto& point=result.points[j];point.weight=result.length*GaussLegendre<4>::weights[j];
        for(int d=0;d<3;++d) {
            point.position[d]=(1-t)*x[d]+t*y[d];
            finite(point.position[d],"Non-finite scalar boundary quadrature position");
        }
        for(int i=0;i<trace.dofs;++i)point.value[i]=trace.value[i];
        finite(point.weight,"Non-finite scalar boundary quadrature weight");
    }
    return result;
}

} // namespace eonsim
