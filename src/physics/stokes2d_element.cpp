#include "eonsim/stokes2d_element.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim {
Stokes2DQuadrature make_stokes2d_quadrature(const std::array<Point,4>& vertices,
                                          StokesVelocityBasis basis) {
    if(basis!=StokesVelocityBasis::nodal&&basis!=StokesVelocityBasis::hierarchical)
        throw std::runtime_error("Unsupported Stokes velocity basis");
    const auto nodal=make_scalar_cell_quadrature(vertices,{3,2});
    Stokes2DQuadrature result{};
    for(std::size_t q=0;q<result.size();++q) {
        const auto& n=nodal.points[q];auto& p=result[q];
        p.position=n.position;p.weight=n.weight;p.velocity=n.value;p.gradient=n.gradient;
        for(int i=0;i<3;++i) {
            const int previous=3+(i+2)%3,next=3+i;
            p.pressure[i]=n.value[i]+.5*(n.value[previous]+n.value[next]);
            if(basis==StokesVelocityBasis::hierarchical) {
                p.velocity[i]=p.pressure[i];
                for(int d=0;d<2;++d)p.gradient[i][d]+=.5*(n.gradient[previous][d]+n.gradient[next][d]);
            }
        }
    }
    return result;
}

Stokes2DElement stokes2d_element(const Stokes2DQuadrature& quadrature,double mu,
                               const std::array<std::array<double,2>,16>& force) {
    if(!(mu>0)||!std::isfinite(mu))throw std::runtime_error("Stokes viscosity must be positive and finite");
    Stokes2DElement result;
    for(std::size_t qi=0;qi<quadrature.size();++qi) {
        const auto& q=quadrature[qi];
        for(int i=0;i<6;++i)for(int a=0;a<2;++a) {
            const int row=2*i+a;
            if(!std::isfinite(force[qi][a]))throw std::runtime_error("Non-finite Stokes body force");
            result.load[row]+=q.weight*q.velocity[i]*force[qi][a];
            for(int j=0;j<6;++j)for(int b=0;b<2;++b) {
                const double dot=q.gradient[i][0]*q.gradient[j][0]+q.gradient[i][1]*q.gradient[j][1];
                result.velocity[12*row+2*j+b]+=q.weight*mu*((a==b?dot:0.)+q.gradient[i][b]*q.gradient[j][a]);
            }
            for(int j=0;j<3;++j)result.divergence[12*j+row]-=q.weight*q.pressure[j]*q.gradient[i][a];
        }
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            result.pressure_mass[3*i+j]+=q.weight*q.pressure[i]*q.pressure[j]/mu;
    }
    for(double v:result.velocity)if(!std::isfinite(v))throw std::runtime_error("Non-finite Stokes velocity matrix");
    for(double v:result.divergence)if(!std::isfinite(v))throw std::runtime_error("Non-finite Stokes divergence matrix");
    for(double v:result.pressure_mass)if(!std::isfinite(v))throw std::runtime_error("Non-finite Stokes pressure mass");
    for(double v:result.load)if(!std::isfinite(v))throw std::runtime_error("Non-finite Stokes load vector");
    return result;
}
} // namespace eonsim
