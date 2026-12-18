#include "eonsim/hex_solid_element.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "eonsim/time_step.hpp"
#include <cmath>
#include <stdexcept>
#include <string>

namespace eonsim {
HexSolidGeometry::HexSolidGeometry(const std::array<Point,8>& coordinates):coordinates_(coordinates)
{
    const auto rule=make_scalar3d_quadrature(coordinates_,8);
    for(const auto& q:rule.points)
        for(int a=0;a<8;++a) for(int b=0;b<8;++b)
            mass_[8*a+b]+=q.weight*q.value[a]*q.value[b];
    for(double m:mass_)
        if(!(m>0)||!std::isfinite(m)) throw std::runtime_error("Invalid Hex8 solid mass");
}

HexSolidElement solid_element(const HexSolidGeometry& g,const SolidParameters& p,
    const HexSolidLayout::State<double>& x,const HexSolidLayout::State<double>& dn,
    const HexSolidLayout::State<double>& vn,bool compute_tangent)
{
    using L=HexSolidLayout;
    if(!(p.young>0 && p.poisson>-1 && p.poisson<.5 && p.density>0 && p.dt>=0 && p.displacement_dt>=0) ||
       !std::isfinite(p.young+p.poisson+p.density+p.dt+p.displacement_dt))
        throw std::runtime_error("Invalid solid material/time parameters");
    const double mu=p.young/(2*(1+p.poisson));
    const double lambda=p.young*p.poisson/((1+p.poisson)*(1-2*p.poisson));
    const double chain=p.dt>0?(p.displacement_dt>0?p.displacement_dt:p.dt):1.;
    L::State<double> d{};
    for(int i=0;i<L::dofs;++i) {
        d[i]=p.dt>0?dn[i]+chain*x[i]:x[i];
        if(!std::isfinite(d[i])) throw std::runtime_error("Nonfinite Hex8 displacement");
    }
    if(p.law!=SolidLaw::linear) {
        // A locally inverted corner can escape even high-order Gauss rules.
        // Since the certified reference map is positive, the deformed map
        // has the sign of det(F). Remove rigid translation before testing it.
        auto deformed=g.coordinates();
        for(int a=0;a<8;++a) for(int i=0;i<3;++i)
            deformed[a][i]+=d[L::dof(a,i)]-d[L::dof(0,i)];
        try { validate_scalar3d_geometry(deformed,8); }
        catch(const std::runtime_error& error) {
            throw StepRejected(std::string("Invalid Hex8 deformation: ")+error.what());
        }
    }

    HexSolidElement e;
    const auto rule=make_scalar3d_quadrature(g.coordinates(),8);
    for(const auto& q:rule.points) {
        Space3::Tensor<double> grad{};
        for(int a=1;a<8;++a) for(int i=0;i<3;++i) for(int J=0;J<3;++J)
            grad[Space3::index(i,J)]+=(d[L::dof(a,i)]-d[L::dof(0,i)])*q.gradient[a][J];
        HyperelasticResponse material;
        if(p.law==SolidLaw::linear) {
            const double trace=grad[0]+grad[4]+grad[8];
            for(int i=0;i<3;++i) for(int J=0;J<3;++J) {
                const auto ij=Space3::index(i,J);
                const double stress=mu*(grad[ij]+grad[Space3::index(J,i)])+(i==J?lambda*trace:0);
                material.first_piola[ij]=stress;
                material.energy+=.5*stress*grad[ij];
            }
        } else if(p.law==SolidLaw::neo_hookean) {
            for(int i=0;i<3;++i) grad[Space3::index(i,i)]+=1.;
            material=neo_hookean(grad,p.young,p.poisson,compute_tangent);
        } else if(p.law==SolidLaw::nhk_m94) {
            material=nhk_m94_from_displacement_gradient(grad,p.young,p.poisson,compute_tangent);
        } else throw std::runtime_error("Unsupported Hex8 solid law");

        e.strain_energy+=q.weight*material.energy;
        for(int a=0;a<8;++a) for(int i=0;i<3;++i) {
            const int row=L::dof(a,i);
            for(int J=0;J<3;++J)
                e.residual[row]+=q.weight*material.first_piola[Space3::index(i,J)]*q.gradient[a][J];
            if(!compute_tangent) continue;
            for(int b=0;b<8;++b) for(int k=0;k<3;++k) {
                double stiffness=0;
                if(p.law==SolidLaw::linear)
                    stiffness=linear_elastic_stiffness(q.gradient[a],q.gradient[b],i,k,lambda,mu);
                else for(int J=0;J<3;++J) for(int K=0;K<3;++K)
                    stiffness+=q.gradient[a][J]*material.tangent[Space3::derivative(i,J,k,K)]*q.gradient[b][K];
                e.tangent[L::matrix(row,L::dof(b,k))]+=chain*q.weight*stiffness;
            }
        }
    }
    if(p.dt>0) for(int a=0;a<8;++a) for(int b=0;b<8;++b) {
        const double mass=p.density*g.mass(a,b);
        for(int i=0;i<3;++i) {
            const int row=L::dof(a,i),col=L::dof(b,i);
            e.residual[row]+=mass*(x[col]-vn[col])/p.dt;
            e.kinetic_energy+=.5*mass*x[row]*x[col];
            if(compute_tangent) e.tangent[L::matrix(row,col)]+=mass/p.dt;
        }
    }
    if(!std::isfinite(e.strain_energy)||!std::isfinite(e.kinetic_energy))
        throw std::runtime_error("Nonfinite Hex8 solid energy");
    for(double r:e.residual) if(!std::isfinite(r)) throw std::runtime_error("Nonfinite Hex8 solid residual");
    if(compute_tangent) for(double k:e.tangent)
        if(!std::isfinite(k)) throw std::runtime_error("Nonfinite Hex8 solid tangent");
    return e;
}
} // namespace eonsim
