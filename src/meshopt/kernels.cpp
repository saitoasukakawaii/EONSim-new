#include "eonsim/meshopt_kernels.hpp"
#include "eonsim/dual.hpp"
#include "eonsim/time_step.hpp"

namespace eonsim::meshopt {
namespace {
template<class S> std::array<S,9> inverse_transpose(const std::array<S,9>& f,const S& j) {
    return {{(f[4]*f[8]-f[5]*f[7])/j,(f[5]*f[6]-f[3]*f[8])/j,(f[3]*f[7]-f[4]*f[6])/j,
             (f[2]*f[7]-f[1]*f[8])/j,(f[0]*f[8]-f[2]*f[6])/j,(f[1]*f[6]-f[0]*f[7])/j,
             (f[1]*f[5]-f[2]*f[4])/j,(f[2]*f[3]-f[0]*f[5])/j,(f[0]*f[4]-f[1]*f[3])/j}};
}
template<class S> S determinant(const std::array<S,9>& f) {
    return f[0]*(f[4]*f[8]-f[5]*f[7])-f[1]*(f[3]*f[8]-f[5]*f[6])+f[2]*(f[3]*f[7]-f[4]*f[6]);
}
SolidElement inverse_energy(const Tet4Geometry& g,const Tet4Topology::Nodal<Point>& x,bool tangent,bool huang) {
    // Inverse harmonic-map energy: J ||F^-1||^2/2 plus a positive
    // volume barrier J-1-log(J). The barrier makes this a regularized
    // Winslow functional, not Thompson's structured Poisson generator.
    using D=Dual<9>;
    std::array<D,9> f{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        double v=0; for(int a=1;a<4;++a) v+=(x[a][i]-x[0][i])*g.gradients[a][j];
        f[3*i+j]=D(v); f[3*i+j].derivative[3*i+j]=1;
    }
    const auto j=determinant(f);
    if(!(j.value>0)||!std::isfinite(j.value)) throw StepRejected("Winslow nonpositive mapping");
    const auto b=inverse_transpose(f,j); // B=F^-T
    D norm{}; for(const auto& v:b) norm+=v*v;
    std::array<D,9> p{};
    for(int i=0;i<3;++i) for(int k=0;k<3;++k) {
        D triple{};
        for(int a=0;a<3;++a) for(int l=0;l<3;++l)
            triple+=b[3*i+a]*b[3*l+a]*b[3*l+k];
        if(huang) {
            // theta*J*q^3 + 9/J + 18*J - 36, q=||F^-T||_F^2.
            // The affine volume term is constant globally with fixed exterior.
            p[3*i+k]=j*(norm*norm*norm/3.*b[3*i+k]-2.*norm*norm*triple)
                +(18.*j-9./j)*b[3*i+k];
        } else p[3*i+k]=j*(.5*norm*b[3*i+k]-triple)+(j-1.)*b[3*i+k];
    }
    SolidElement e;
    e.strain_energy=g.volume*(huang?
        j.value*norm.value*norm.value*norm.value/3.+9./j.value+18.*j.value-36.:
        .5*j.value*norm.value+j.value-1-std::log(j.value));
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        const auto row=Tet4Vector::dof(a,i);
        for(int k=0;k<3;++k) e.residual[row]+=g.volume*p[3*i+k].value*g.gradients[a][k];
        if(tangent) for(int bnode=0;bnode<4;++bnode) for(int l=0;l<3;++l) {
            double v=0;
            for(int k=0;k<3;++k) for(int m=0;m<3;++m)
                v+=p[3*i+k].derivative[3*l+m]*g.gradients[a][k]*g.gradients[bnode][m];
            e.tangent[Tet4Vector::matrix(row,Tet4Vector::dof(bnode,l))]=g.volume*v;
        }
    }
    if(!std::isfinite(e.strain_energy))throw StepRejected("Nonfinite inverse-map energy");
    for(double v:e.residual)if(!std::isfinite(v))throw StepRejected("Nonfinite inverse-map residual");
    for(double v:e.tangent)if(!std::isfinite(v))throw StepRejected("Nonfinite inverse-map tangent");
    return e;
}
} // namespace
SolidElement regularized_winslow_element(const Tet4Geometry& g,const Tet4Topology::Nodal<Point>& x,bool tangent) {
    return inverse_energy(g,x,tangent,false);
}
SolidElement huang_element(const Tet4Geometry& g,const Tet4Topology::Nodal<Point>& x,bool tangent) {
    return inverse_energy(g,x,tangent,true);
}
}
