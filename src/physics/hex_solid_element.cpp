#include "eonsim/solid_integrand.hpp"

namespace eonsim {
template<class T>
MappedSolidGeometry<T>::MappedSolidGeometry(const std::array<Point,T::nodes>& coordinates)
    :volume_(make_volume_geometry<T>(coordinates))
{
    for_each_volume_point<T>(volume_,[&](const auto& q) {
        for(int a=0;a<T::nodes;++a) for(int b=0;b<T::nodes;++b)
            mass_[T::nodes*a+b]+=q.weight*q.value[a]*q.value[b];
    });
    for(double m:mass_)
        if(!(m>0)||!std::isfinite(m)) throw std::runtime_error("Invalid solid mass");
}

template class MappedSolidGeometry<Pyramid5Topology>;
template class MappedSolidGeometry<Prism6Topology>;
template class MappedSolidGeometry<Hex8Topology>;

namespace solid_detail {
namespace {
using Tensor=Space3::Tensor<double>;

Tensor piola_increment(const SolidParameters& p,const Tensor& h,const Tensor& dh,
    double lambda,double mu)
{
    if(p.law==SolidLaw::linear) return solid_response<false>(dh,p,lambda,mu).first_piola;
    if(is_passive_solid(p.law))
        return passive_solid_action(h,dh,p.young,p.poisson,p.law,p.material());

    M94TangentFactors f;
    if(is_split_nhk(p.law)) f=split_nhk_tangent_factors(h,p.young,p.poisson,p.law);
    else (void)neo_hookean_piola(h,p.young,p.poisson,p.law,&f);
    // Contract the factored nHK tangent with dF before projecting to nodes.
    // For G = F^-T, dG = -(G dF^T) G. The two cross terms vanish for
    // the unsplit model because its weighted deformation is zero.
    const auto& G=f.inverse_transpose;
    double log_change=0,cross=0;
    for(int i=0;i<9;++i) {
        log_change+=G[i]*dh[i];
        cross+=f.weighted_deformation[i]*dh[i];
    }
    Tensor left{},dp{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<3;++k)
        left[3*i+j]+=G[3*i+k]*dh[3*j+k];
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const int ij=3*i+j;
        double product=0;
        for(int k=0;k<3;++k) product+=left[3*i+k]*G[3*k+j];
        dp[ij]=f.shear*dh[ij]+(f.volume_tangent*log_change+cross)*G[ij]
            +log_change*f.weighted_deformation[ij]-f.inverse_weight*product;
    }
    return dp;
}

double von_mises(const Tensor& s) {
    // Normal differences remove hydrostatic stress without computing tr(s)^2.
    const double normal=std::hypot(s[0]-s[4],s[4]-s[8],s[8]-s[0]);
    const double shear=std::hypot(s[1],s[5],s[6]);
    return std::hypot(normal/std::sqrt(2.),std::sqrt(3.)*shear);
}
} // namespace

template<class T>
CellResponse cell_response(const SolidGeometry<T>& g,const SolidParameters& p,const State<T>& displacement)
{
    (void)displacement_chain(p);
    const auto& geometry=volume<T>(g);
    if(!(geometry.volume>0 && std::isfinite(geometry.volume)))
        throw std::runtime_error("Invalid solid reference volume");
    const double mu=p.young/(2*(1+p.poisson));
    const double lambda=p.young*p.poisson/((1+p.poisson)*(1-2*p.poisson));
    auto d=displacement;
    for(double value:d) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite solid displacement");
    prepare_gradient(g,d,p.law!=SolidLaw::linear);
    CellResponse cell;
    for_each_gradient_point<T>(geometry,[&](const auto& q) {
        const auto h=gradient<T>(d,q);
        const auto r=solid_response<false,true>(h,p,lambda,mu);
        const double weight=q.weight/geometry.volume;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            // H + H^T + H^T H retains strains too small for F^T F - I.
            double strain=h[3*i+j]+h[3*j+i];
            if(p.law!=SolidLaw::linear)
                for(int k=0;k<3;++k) strain+=h[3*k+i]*h[3*k+j];
            cell.strain[3*i+j]+=.5*weight*strain;
            cell.stress[3*i+j]+=weight*r.cauchy[3*i+j];
        }
        cell.energy+=weight*r.energy;
        cell.jacobian+=weight*r.jacobian;
        cell.min_jacobian=std::min(cell.min_jacobian,r.jacobian);
        cell.von_mises+=weight*von_mises(r.cauchy);
    });
    if(!std::isfinite(cell.jacobian)||!std::isfinite(cell.min_jacobian)||
       !std::isfinite(cell.energy)||!std::isfinite(cell.von_mises))
        throw std::runtime_error("Nonfinite solid cell response");
    for(int i=0;i<9;++i)
        if(!std::isfinite(cell.stress[i])||!std::isfinite(cell.strain[i]))
            throw std::runtime_error("Nonfinite solid cell tensor");
    return cell;
}

template CellResponse cell_response<Tet4Topology>(const Tet4Geometry&,const SolidParameters&,const State<Tet4Topology>&);
template CellResponse cell_response<Pyramid5Topology>(const SolidGeometry<Pyramid5Topology>&,
    const SolidParameters&,const State<Pyramid5Topology>&);
template CellResponse cell_response<Prism6Topology>(const SolidGeometry<Prism6Topology>&,
    const SolidParameters&,const State<Prism6Topology>&);
template CellResponse cell_response<Hex8Topology>(const SolidGeometry<Hex8Topology>&,
    const SolidParameters&,const State<Hex8Topology>&);
} // namespace solid_detail

template<class T>
solid_detail::State<T> solid_element_action(const MappedSolidGeometry<T>& g,const SolidParameters& p,
    const solid_detail::State<T>& state,const solid_detail::State<T>& direction,
    const solid_detail::State<T>& old_displacement)
{
    const double chain=solid_detail::displacement_chain(p);
    const double mu=p.young/(2*(1+p.poisson));
    const double lambda=p.young*p.poisson/((1+p.poisson)*(1-2*p.poisson));
    const auto d=solid_detail::stage_displacement<T>(g,p,state,old_displacement,chain);
    auto increment=direction;
    solid_detail::prepare_gradient(g,increment,false);
    for(double& x:increment) x*=chain;
    solid_detail::State<T> result{};
    for_each_gradient_point<T>(g.volume_geometry(),[&](const auto& q) {
        const auto h=solid_detail::gradient<T>(d,q);
        const auto dh=solid_detail::gradient<T>(increment,q);
        const auto dp=solid_detail::piola_increment(p,h,dh,lambda,mu);
        for(int a=0;a<T::nodes;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            result[3*a+i]+=q.weight*dp[3*i+j]*q.gradient[a][j];
    });
    if(p.dt>0) for(int a=0;a<T::nodes;++a) for(int b=0;b<T::nodes;++b) {
        const double mass=solid_mass(g,p.density,a,b)/p.dt;
        for(int i=0;i<3;++i) result[3*a+i]+=mass*direction[3*b+i];
    }
    for(double r:result) if(!std::isfinite(r)) throw std::runtime_error("Nonfinite solid tangent action");
    return result;
}

template solid_detail::State<Pyramid5Topology> solid_element_action(const MappedSolidGeometry<Pyramid5Topology>&,
    const SolidParameters&,const solid_detail::State<Pyramid5Topology>&,
    const solid_detail::State<Pyramid5Topology>&,const solid_detail::State<Pyramid5Topology>&);
template solid_detail::State<Prism6Topology> solid_element_action(const MappedSolidGeometry<Prism6Topology>&,
    const SolidParameters&,const solid_detail::State<Prism6Topology>&,
    const solid_detail::State<Prism6Topology>&,const solid_detail::State<Prism6Topology>&);
template solid_detail::State<Hex8Topology> solid_element_action(const MappedSolidGeometry<Hex8Topology>&,
    const SolidParameters&,const solid_detail::State<Hex8Topology>&,
    const solid_detail::State<Hex8Topology>&,const solid_detail::State<Hex8Topology>&);
} // namespace eonsim
