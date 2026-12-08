#include "eonsim/stokes2d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace eonsim;
namespace {
void close(double value,double target,double tolerance=2e-13) {
    if(!std::isfinite(value)||std::abs(value-target)>tolerance)
        throw std::runtime_error("Independent Stokes element identity failed");
}
std::array<double,2> patch(double x,double y) {return {1+x*x+2*x*y,2-2*x*y-y*y};}
}
int main() {
    try {
        const std::array<Point,4> xyz{{{0,0,0},{1,0,0},{0,1,0},{0,0,0}}};
        const std::array<Point,6> nodes{{{0,0,0},{1,0,0},{0,1,0},{.5,0,0},{.5,.5,0},{0,.5,0}}};
        std::array<std::array<double,2>,16> force{};for(auto& f:force)f={-1.,4.};
        const auto qn=make_stokes2d_quadrature(xyz,StokesVelocityBasis::nodal);
        const auto qh=make_stokes2d_quadrature(xyz,StokesVelocityBasis::hierarchical);
        const auto n=stokes2d_element(qn,1.,force),h=stokes2d_element(qh,1.,force);
        // Exact barycentric moments: integral lambda_i=1/6,
        // lambda_i^2=1/12 and lambda_i*lambda_j=1/24 on this triangle.
        close(n.velocity[0],1.5);close(n.velocity[1],.5);
        close(n.divergence[0],1./6);close(n.divergence[12],0.);
        close(h.divergence[12],1./6);close(n.pressure_mass[0],1./12);
        close(n.pressure_mass[1],1./24);close(n.load[0],0.);close(h.load[0],-1./6);
        std::array<double,144> transform{};
        for(int i=0;i<12;++i)transform[12*i+i]=1.;
        for(int e=0;e<3;++e)for(int c=0;c<2;++c) {
            transform[12*(6+2*e+c)+2*e+c]=.5;
            transform[12*(6+2*e+c)+2*((e+1)%3)+c]=.5;
        }
        for(int i=0;i<12;++i)for(int j=0;j<12;++j) {
            double value=0.;for(int a=0;a<12;++a)for(int b=0;b<12;++b)
                value+=transform[12*a+i]*n.velocity[12*a+b]*transform[12*b+j];
            close(h.velocity[12*i+j],value);close(n.velocity[12*i+j],n.velocity[12*j+i]);
        }
        for(int i=0;i<3;++i)for(int j=0;j<12;++j) {
            double value=0.;for(int a=0;a<12;++a)value+=n.divergence[12*i+a]*transform[12*a+j];
            close(h.divergence[12*i+j],value);
        }
        for(int i=0;i<12;++i) {
            double value=0.;for(int a=0;a<12;++a)value+=transform[12*a+i]*n.load[a];close(h.load[i],value);
        }
        for(auto basis:{StokesVelocityBasis::nodal,StokesVelocityBasis::hierarchical}) {
            const auto& q=basis==StokesVelocityBasis::nodal?qn:qh;
            const auto& element=basis==StokesVelocityBasis::nodal?n:h;
            std::array<std::array<double,2>,6> coefficients{};
            for(int i=0;i<6;++i)coefficients[i]=patch(nodes[i][0],nodes[i][1]);
            if(basis==StokesVelocityBasis::hierarchical)for(int e=0;e<3;++e)for(int c=0;c<2;++c)
                coefficients[3+e][c]-=.5*(coefficients[e][c]+coefficients[(e+1)%3][c]);
            for(const auto& point:q) {
                std::array<double,2> value{};double divergence=0.;
                for(int i=0;i<6;++i)for(int c=0;c<2;++c) {
                    value[c]+=point.velocity[i]*coefficients[i][c];
                    divergence+=point.gradient[i][c]*coefficients[i][c];
                }
                const auto target=patch(point.position[0],point.position[1]);
                close(value[0],target[0]);close(value[1],target[1]);close(divergence,0.);
                close(point.pressure[0]+point.pressure[1]+point.pressure[2],1.);
            }
            // Rigid rotation has zero symmetric gradient, in either genuine
            // coefficient representation (hierarchical edge coefficients=0).
            std::array<double,12> rotation{};
            for(int i=0;i<6;++i)if(i<3||basis==StokesVelocityBasis::nodal) {
                rotation[2*i]=-nodes[i][1];rotation[2*i+1]=nodes[i][0];
            }
            for(int i=0;i<12;++i) {
                double value=0.;for(int j=0;j<12;++j)value+=element.velocity[12*i+j]*rotation[j];close(value,0.);
            }
        }
        bool rejected=false;try{(void)stokes2d_element(qn,0.,force);}catch(const std::exception&){rejected=true;}
        if(!rejected)throw std::runtime_error("Nonpositive Stokes viscosity accepted");
        std::cout<<"Stokes P2/P1 exact moments, basis congruence, trace representation, divergence and rigid rotation: passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
