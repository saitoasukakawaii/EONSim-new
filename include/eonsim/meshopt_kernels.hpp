#pragma once
#include "eonsim/tet4.hpp"
#include "eonsim/solid_element.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim::meshopt {
// Local kernels: no MPI, PETSc, I/O or state ownership.
inline Tet4Vector::Matrix<double> vector_laplace(const Tet4Geometry& g) {
    const auto scalar=poisson_element(g,1,0);
    Tet4Vector::Matrix<double> k{};
    for(int a=0;a<4;++a) for(int b=0;b<4;++b) for(int c=0;c<3;++c)
        k[Tet4Vector::matrix(Tet4Vector::dof(a,c),Tet4Vector::dof(b,c))]=scalar.stiffness[Tet4Scalar::matrix(a,b)];
    return k;
}
// The weight is explicit: physical reference volume for standard elasticity;
// the existing svFSI-compatible increment uses the original reference weight.
inline Tet4Vector::Matrix<double> elasticity(const Tet4Geometry& g,double lambda,double mu,double weight) {
    Tet4Vector::Matrix<double> k{};
    for(int i=0;i<Tet4Vector::dofs;++i) for(int j=0;j<Tet4Vector::dofs;++j)
        k[Tet4Vector::matrix(i,j)]=weight*linear_elastic_stiffness(
            g.gradients[Tet4Vector::node(i)],g.gradients[Tet4Vector::node(j)],
            Tet4Vector::component(i),Tet4Vector::component(j),lambda,mu);
    return k;
}
// D is row-major symmetric positive definite. Validate once outside the
// assembly loop. This is the physical-domain diffusion operator for displacement,
// NOT a static coordinate smoother on an unchanged physical domain.
inline void validate_metric(const Space3::Tensor<double>& d) {
    double l[3][3]{};
    for(int i=0;i<3;++i) for(int j=0;j<=i;++j) {
        if(!std::isfinite(d[3*i+j])||d[3*i+j]!=d[3*j+i])
            throw std::invalid_argument("Mesh metric must be finite and symmetric");
        double q=d[3*i+j];
        for(int k=0;k<j;++k) q-=l[i][k]*l[j][k];
        if(i==j) {
            if(!(q>0)||!std::isfinite(q)) throw std::invalid_argument("Mesh metric must be SPD");
            l[i][j]=std::sqrt(q);
        } else l[i][j]=q/l[j][j];
    }
}
inline Tet4Scalar::Matrix<double> scalar_tensor_diffusion(const Tet4Geometry& g,
        const Space3::Tensor<double>& d,double coefficient=1) {
    Tet4Scalar::Matrix<double> k{};
    // Fill symmetric pairs together to preserve SPD algebra under roundoff.
    for(int a=0;a<4;++a) for(int b=a;b<4;++b) {
        double value=0;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            value+=g.gradients[a][i]*d[3*i+j]*g.gradients[b][j];
        value=coefficient*g.volume*value;
        if(!std::isfinite(value))throw std::invalid_argument("Nonfinite tensor diffusion stiffness");
        k[Tet4Scalar::matrix(a,b)]=k[Tet4Scalar::matrix(b,a)]=value;
    }
    return k;
}
inline Tet4Vector::Matrix<double> tensor_diffusion(const Tet4Geometry& g,
        const Space3::Tensor<double>& d,double coefficient=1) {
    const auto scalar=scalar_tensor_diffusion(g,d,coefficient);
    Tet4Vector::Matrix<double> k{};
    for(int a=0;a<4;++a)for(int b=0;b<4;++b)for(int c=0;c<3;++c)
        k[Tet4Vector::matrix(Tet4Vector::dof(a,c),Tet4Vector::dof(b,c))]=scalar[Tet4Scalar::matrix(a,b)];
    return k;
}
// Inverse harmonic map energy and barrier, derivative w.r.t. physical
// vertex coordinates, with the target geometry fixed during the solve.
SolidElement regularized_winslow_element(const Tet4Geometry& target,
    const Tet4Topology::Nodal<Point>& coordinates,bool tangent=true);
/// Huang inverse-map energy, p=2, theta=1/3, in normalized metric coordinates.
SolidElement huang_element(const Tet4Geometry& target,
    const Tet4Topology::Nodal<Point>& coordinates,bool tangent=true);
}
