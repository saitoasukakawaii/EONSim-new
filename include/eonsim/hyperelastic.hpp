#pragma once
/** @file
 * @brief 可压缩 Neo-Hookean 的参考构形应力与一致材料切线。 */
#include "eonsim/discretization.hpp"
namespace eonsim {
enum class SolidLaw { linear=0, neo_hookean=1, nhk_m94=2, nhk_st91=3, nhk_quad=4 };

/// These laws share isochoric nHK shear and differ only in the dilation energy.
constexpr bool is_split_nhk(SolidLaw law) {
    return law==SolidLaw::nhk_m94||law==SolidLaw::nhk_st91||law==SolidLaw::nhk_quad;
}

template<int Dimension> struct HyperelasticResponseData {
    using Space=CartesianSpace<Dimension>;
    double energy=0,jacobian=1;
    typename Space::template Tensor<double> first_piola{},cauchy{};
    std::array<double,Space::tangent_size> tangent{};
};
using HyperelasticResponse=HyperelasticResponseData<Space3::dimension>;
/** F/应力 row-major，切线 A[(iJ)*9+kL]=dP_iJ/dF_kL。
 * W=mu/2*(tr(F^T F)-3)-mu*ln(J)+lambda/2*ln(J)^2，参考体积能量密度。
 * Cauchy=PF^T/J；J<=0 或非有限输入失败，无历史或通信。
 * compute_tangent=false 跳过材料切线，返回的 tangent 保持为零；应力与能量不变。
 */
HyperelasticResponse neo_hookean(const Space3::Tensor<double>& F,double young,double poisson,bool compute_tangent=true);

/// Directional tangent data at H=grad(d), shared with the assembled split nHK laws.
/// weighted_deformation includes the isochoric cross coefficient.
struct M94TangentFactors {
    Space3::Tensor<double> inverse_transpose, weighted_deformation;
    double shear, volume_tangent, inverse_weight;
};
M94TangentFactors nhk_m94_tangent_factors(const Space3::Tensor<double>& H,double young,double poisson);
M94TangentFactors split_nhk_tangent_factors(const Space3::Tensor<double>& H,double young,double poisson,SolidLaw law);

/// First Piola stress and energy for solid assembly. With a non-null factors
/// pointer, also return the factored tangent for the chosen Neo-Hookean law.
/// No Cauchy stress or dense material tensor is formed.
struct SolidPiola {
    double energy=0;
    Space3::Tensor<double> first_piola{};
};
SolidPiola neo_hookean_piola(const Space3::Tensor<double>& H,double young,double poisson,
    SolidLaw law,M94TangentFactors* factors);

/** svFSI nHK with M94 dilation, using W=mu/2*(J^(-2/3)*tr(F^T F)-3)
 * + kappa*(J-1-ln(J)). Stress, tangent, and Jacobian follow the conventions above.
 */
HyperelasticResponse nhk_m94(const Space3::Tensor<double>& F,double young,double poisson,bool compute_tangent=true);
/// ST91 dilation energy kappa/4 * (J^2 - 1 - 2 ln J).
HyperelasticResponse nhk_st91(const Space3::Tensor<double>& F,double young,double poisson,bool compute_tangent=true);
/// QUAD dilation energy kappa/2 * (J-1)^2.
HyperelasticResponse nhk_quad(const Space3::Tensor<double>& F,double young,double poisson,bool compute_tangent=true);
/** Evaluate the same law directly from H=grad(d), retaining strains below the
 * unit-roundoff scale of F=I+H. Its tangent is dP/dH=dP/dF.
 */
HyperelasticResponse nhk_m94_from_displacement_gradient(const Space3::Tensor<double>& H,double young,
    double poisson,bool compute_tangent=true);
HyperelasticResponse split_nhk_from_displacement_gradient(const Space3::Tensor<double>& H,double young,
    double poisson,SolidLaw law,bool compute_tangent=true);
}
