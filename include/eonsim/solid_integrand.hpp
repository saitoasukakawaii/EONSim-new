#pragma once
/** @file Common total-Lagrangian solid integration on prepared 3D volume cells. */
#include "eonsim/solid_element.hpp"
#include "eonsim/volume_fe.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace eonsim {
/** Gmsh node order, SI coordinates. Retain only the FE map and unit-density
 * consistent mass. The same mass drives transient steps and endpoint recovery. */
template<class T> class MappedSolidGeometry {
public:
    explicit MappedSolidGeometry(const std::array<Point,T::nodes>& coordinates);
    const auto& coordinates() const { return volume_.coordinates; }
    const auto& volume_geometry() const { return volume_; }
    double mass(int a,int b) const { return mass_[T::nodes*a+b]; }
private:
    VolumeGeometry<T> volume_;
    std::array<double,T::nodes*T::nodes> mass_{};
};
template<class T>
using SolidGeometry=std::conditional_t<T::affine,VolumeGeometry<T>,MappedSolidGeometry<T>>;
template<class T>
SolidGeometry<T> make_solid_geometry(const std::array<Point,T::nodes>& xyz) {
    if constexpr(T::affine) return make_volume_geometry<T>(xyz);
    else return MappedSolidGeometry<T>(xyz);
}

inline double solid_mass(const Tet4Geometry& g,double density,int a,int b) {
    return density*g.volume*Tet4Topology::mass_weight(a,b);
}
template<class T>
double solid_mass(const MappedSolidGeometry<T>& g,double density,int a,int b) {
    return density*g.mass(a,b);
}

namespace solid_detail {
template<class T>
const VolumeGeometry<T>& volume(const SolidGeometry<T>& g) {
    if constexpr(T::affine) return g;
    else return g.volume_geometry();
}
// The affine material law evaluates the single exact deformation gradient
// and checks its determinant. Preserve the direct-action arithmetic there.
inline void prepare_gradient(const Tet4Geometry&,Tet4Vector::State<double>&,bool) {}
template<class T>
void prepare_gradient(const MappedSolidGeometry<T>& g,std::array<double,3*T::nodes>& d,bool finite_strain) {
    // Remove the common translation before forming gradients. A translation
    // alone leaves the entire previously certified reference Jacobian intact.
    bool changed=false;
    for(int i=0;i<3;++i) {
        const double shift=d[i];
        for(int a=0;a<T::nodes;++a) {
            d[3*a+i]-=shift;
            changed|=d[3*a+i]!=0.;
        }
    }
    if(!finite_strain || !changed) return;
    // A local inversion near a corner can escape all volume Gauss points.
    auto deformed=g.coordinates();
    for(int a=1;a<T::nodes;++a) for(int i=0;i<3;++i) deformed[a][i]+=d[3*a+i];
    try { validate_volume_geometry<T>(deformed); }
    catch(const std::runtime_error& error) {
        throw StepRejected(std::string("Invalid solid deformation: ")+error.what());
    }
}

// Material response and element assembly share the same physical gradient and
// total-Lagrangian chain, regardless of the interpolation used by the FE layer.
template<bool Tangent,bool Cauchy=false>
inline auto solid_response(Space3::Tensor<double> grad,
    const SolidParameters& p,double lambda,double mu)
{
    using Response=std::conditional_t<Tangent||Cauchy,HyperelasticResponse,SolidPiola>;
    if(is_passive_solid(p.law)) {
        const auto r=passive_solid_from_gradient(grad,p.young,p.poisson,p.law,p.material(),Tangent);
        if constexpr(Tangent||Cauchy) return r;
        else return SolidPiola{r.energy,r.first_piola};
    }
    if(p.law!=SolidLaw::linear) {
        if constexpr(!Tangent&&!Cauchy) {
            return neo_hookean_piola(grad,p.young,p.poisson,p.law,nullptr);
        } else {
            if(is_split_nhk(p.law))
                return split_nhk_from_displacement_gradient(grad,p.young,p.poisson,p.law,Tangent);
            if(p.law!=SolidLaw::neo_hookean) throw std::runtime_error("Unsupported solid law");
            for(int i=0;i<3;++i) grad[Space3::index(i,i)]+=1.;
            return neo_hookean(grad,p.young,p.poisson,Tangent);
        }
    }
    Response material;
    const double trace=grad[0]+grad[4]+grad[8];
    for(int i=0;i<3;++i) for(int J=0;J<3;++J) {
        const auto ij=Space3::index(i,J);
        const double stress=mu*(grad[ij]+grad[Space3::index(J,i)])+(i==J?lambda*trace:0.);
        material.first_piola[ij]=stress;
        material.energy+=.5*stress*grad[ij];
    }
    if constexpr(Cauchy) {
        material.cauchy=material.first_piola;
        // This is a geometric diagnostic even when the stress law is linear.
        grad[0]+=1; grad[4]+=1; grad[8]+=1;
        const auto& f=grad;
        material.jacobian=f[0]*(f[4]*f[8]-f[5]*f[7])-f[1]*(f[3]*f[8]-f[5]*f[6])
            +f[2]*(f[3]*f[7]-f[4]*f[6]);
    }
    return material;
}

// On an affine Tet4, project the constitutive factors onto the four gradients
// once. Mass, energy, residual and finite-value checks stay in the common driver.
SolidPiola affine_material_tangent(SolidElement& e,const Tet4Geometry& g,
    const SolidParameters& p,const Space3::Tensor<double>& grad,double chain,double lambda,double mu);

template<class T>
using State=typename NodalLayout<T,3>::template State<double>;

inline double displacement_chain(const SolidParameters& p) {
    if(!(p.young>0 && p.poisson>-1 && p.poisson<.5 && p.density>0 && p.dt>=0 && p.displacement_dt>=0) ||
       !std::isfinite(p.young+p.poisson+p.density+p.dt+p.displacement_dt))
        throw std::runtime_error("Invalid solid material/time parameters");
    return p.dt>0?(p.displacement_dt>0?p.displacement_dt:p.dt):1.;
}

template<class T>
State<T> stage_displacement(const SolidGeometry<T>& g,const SolidParameters& p,
    const State<T>& x,const State<T>& dn,double chain)
{
    State<T> d{};
    for(int i=0;i<3*T::nodes;++i) {
        d[i]=p.dt>0?dn[i]+chain*x[i]:x[i];
        if(!std::isfinite(d[i])) throw std::runtime_error("Nonfinite solid displacement");
    }
    prepare_gradient(g,d,p.law!=SolidLaw::linear);
    return d;
}

template<class T,class Q>
Space3::Tensor<double> gradient(const State<T>& d,const Q& q) {
    Space3::Tensor<double> grad{};
    for(int a=0;a<T::nodes;++a) for(int i=0;i<3;++i) for(int J=0;J<3;++J)
        grad[3*i+J]+=d[3*a+i]*q.gradient[a][J];
    return grad;
}

/// Reference-volume means. Tensors use row-major xyz, shear entries are tensorial.
struct CellResponse {
    Space3::Tensor<double> stress{},strain{};
    double jacobian=0,energy=0,von_mises=0;
    double min_jacobian=std::numeric_limits<double>::infinity();
};

/** Recover Cauchy stress (Pa), Green-Lagrange strain and stored energy per
 * reference volume (J/m³) from a physical displacement, independent of dt.
 * Linear elasticity reports small strain. All laws use geometric J = det(I + grad d).
 * Evaluate von Mises before averaging. min_jacobian samples integration points.
 */
template<class T>
CellResponse cell_response(const SolidGeometry<T>& g,const SolidParameters& p,const State<T>& displacement);

template<class T> struct SolidResidual {
    State<T> residual{};
    double strain_energy=0,kinetic_energy=0;
};

/** Assemble the physical momentum, optional tangent and two energies.
 * Static x is displacement. Dynamic x is stage velocity with two distinct
 * chain factors for the rate and displacement. The reference data never mutate.
 */
template<class T,bool Tangent>
auto evaluate(const SolidGeometry<T>& g,const SolidParameters& p,
    const State<T>& x,const State<T>& dn,const State<T>& vn)
{
    using L=NodalLayout<T,3>;
    const double chain=displacement_chain(p);
    const double mu=p.young/(2*(1+p.poisson));
    const double lambda=p.young*p.poisson/((1+p.poisson)*(1-2*p.poisson));
    const auto d=stage_displacement<T>(g,p,x,dn,chain);

    // A residual callback and an endpoint evaluation never materialize a
    // dense element matrix. Both paths run the same quadrature and checks.
    std::conditional_t<Tangent,SolidElementResult<T>,SolidResidual<T>> e;
    for_each_gradient_point<T>(volume<T>(g),[&](const auto& q) {
        const auto grad=gradient<T>(d,q);
        // Existing affine laws have a cheaper factored contraction. The
        // general contraction also applies to Tet4 for the tissue laws.
        const auto material=[&]() -> SolidPiola {
            if constexpr(T::affine && Tangent) {
                if(!is_passive_solid(p.law)) return affine_material_tangent(e,g,p,grad,chain,lambda,mu);
            }
            const auto response=solid_response<Tangent>(grad,p,lambda,mu);
            if constexpr(Tangent) {
                for(int a=0;a<L::nodes;++a) for(int i=0;i<3;++i)
                for(int b=0;b<L::nodes;++b) for(int k=0;k<3;++k) {
                    double stiffness=0;
                    if(p.law==SolidLaw::linear)
                        stiffness=linear_elastic_stiffness(q.gradient[a],q.gradient[b],i,k,lambda,mu);
                    else for(int J=0;J<3;++J) for(int K=0;K<3;++K)
                        stiffness+=q.gradient[a][J]*response.tangent[Space3::derivative(i,J,k,K)]*q.gradient[b][K];
                    e.tangent[L::matrix(L::dof(a,i),L::dof(b,k))]+=chain*q.weight*stiffness;
                }
            }
            return {response.energy,response.first_piola};
        }();
        e.strain_energy+=q.weight*material.energy;
        for(int a=0;a<L::nodes;++a) for(int i=0;i<3;++i) {
            const int row=L::dof(a,i);
            for(int J=0;J<3;++J)
                e.residual[row]+=q.weight*material.first_piola[Space3::index(i,J)]*q.gradient[a][J];
        }
    });
    if(p.dt>0) for(int a=0;a<L::nodes;++a) for(int i=0;i<3;++i) for(int b=0;b<L::nodes;++b) {
        const double mass=solid_mass(g,p.density,a,b);
        const int row=L::dof(a,i),col=L::dof(b,i);
        e.residual[row]+=mass*(x[col]-vn[col])/p.dt;
        e.kinetic_energy+=.5*mass*x[row]*x[col];
        if constexpr(Tangent) e.tangent[L::matrix(row,col)]+=mass/p.dt;
    }
    if(!std::isfinite(e.strain_energy)||!std::isfinite(e.kinetic_energy))
        throw std::runtime_error("Nonfinite solid energy");
    for(double r:e.residual) if(!std::isfinite(r)) throw std::runtime_error("Nonfinite solid residual");
    if constexpr(Tangent) {
        bool finite=true;
        for(double k:e.tangent) finite&=std::isfinite(k);
        if(!finite) throw std::runtime_error("Nonfinite solid tangent");
    }
    return e;
}

// ABI-facing callers still receive a zero matrix when they ask for the residual.
template<class T>
SolidElementResult<T> integrate(const SolidGeometry<T>& g,const SolidParameters& p,
    const State<T>& x,const State<T>& dn,const State<T>& vn,bool compute_tangent)
{
    if(compute_tangent) return evaluate<T,true>(g,p,x,dn,vn);
    const auto r=evaluate<T,false>(g,p,x,dn,vn);
    return {r.residual,{},r.strain_energy,r.kinetic_energy};
}
} // namespace solid_detail

/** Shared mapped-cell entry for all supported nonaffine nodal spaces. */
template<class T>
SolidElementResult<T> solid_element(const MappedSolidGeometry<T>& g,const SolidParameters& p,
    const solid_detail::State<T>& x,const solid_detail::State<T>& dn,
    const solid_detail::State<T>& vn,bool compute_tangent=true) {
    return solid_detail::integrate<T>(g,p,x,dn,vn,compute_tangent);
}

/** Exact action of the mapped element tangent, in the same node-major layout
 * and stage variables as solid_element. Uses the consistent mass on unshifted
 * velocity increments. No dense tangent or history update is needed.
 */
template<class T>
solid_detail::State<T> solid_element_action(const MappedSolidGeometry<T>& g,const SolidParameters& p,
    const solid_detail::State<T>& state,const solid_detail::State<T>& direction,
    const solid_detail::State<T>& old_displacement);
} // namespace eonsim
