#pragma once
/** @file @brief 三维被动超弹性材料的参考体积能量、应力与一致切线。 */
#include "eonsim/discretization.hpp"
#include <cmath>
#include <stdexcept>
#include <vector>
namespace eonsim {
// Existing values are part of standalone and FSI restart signatures.
enum class SolidLaw {
    linear=0, neo_hookean=1, nhk_m94=2, nhk_st91=3, nhk_quad=4,
    stvk, modified_stvk, mooney_rivlin, hgo, hgo_ma, guccione, ho, ho_ma
};
enum class VolumeLaw { st91, quad, m94 };

/// 压力单位同 Young 模量。方向在参考构形中给定，HGO 的两族纤维允许不正交。
struct SolidCoefficients {
    VolumeLaw volume=VolumeLaw::st91;
    std::array<double,3> fiber{},sheet{};
    double c1=0,c2=0; // Mooney-Rivlin
    double a4=0,b4=0,a6=0,b6=0,kappa=0; // HGO
    double c=0,bf=0,bs=0,bfs=0; // Guccione (bfs also used by HO)
    double a=0,b=0,a4f=0,b4f=0,a4s=0,b4s=0,afs=0,k=0; // Holzapfel-Ogden
};

constexpr bool uses_solid_coefficients(SolidLaw law) {
    return law==SolidLaw::mooney_rivlin || law==SolidLaw::hgo || law==SolidLaw::hgo_ma ||
           law==SolidLaw::guccione || law==SolidLaw::ho || law==SolidLaw::ho_ma;
}
constexpr bool is_passive_solid(SolidLaw law) {
    return law==SolidLaw::stvk || law==SolidLaw::modified_stvk || uses_solid_coefficients(law);
}

inline void validate_solid_coefficients(SolidLaw law,const SolidCoefficients& p) {
    if(!uses_solid_coefficients(law)) return;
    if(p.volume!=VolumeLaw::st91 && p.volume!=VolumeLaw::quad && p.volume!=VolumeLaw::m94)
        throw std::invalid_argument("Invalid solid volume law");
    if(law==SolidLaw::mooney_rivlin) {
        if(!(p.c1>=0 && p.c2>=0 && p.c1+p.c2>0 && std::isfinite(p.c1+p.c2)))
            throw std::invalid_argument("Mooney-Rivlin needs nonnegative c1,c2 with positive sum");
        return;
    }
    const bool hgo=law==SolidLaw::hgo || law==SolidLaw::hgo_ma;
    double ff=0,ss=0,fs=0;
    for(int i=0;i<3;++i) {
        ff+=p.fiber[i]*p.fiber[i]; ss+=p.sheet[i]*p.sheet[i]; fs+=p.fiber[i]*p.sheet[i];
    }
    if(!(std::abs(ff-1)<1e-8 && std::abs(ss-1)<1e-8))
        throw std::invalid_argument("Solid fiber and sheet must be finite unit directions");
    if(!hgo && std::abs(fs)>1e-8)
        throw std::invalid_argument("Guccione and HO require orthogonal fiber and sheet");
    const auto positive=[](std::initializer_list<double> values) {
        for(double x:values) if(!(x>0 && std::isfinite(x)))
            throw std::invalid_argument("Expected finite positive solid material coefficients");
    };
    if(hgo) {
        positive({p.a4,p.b4,p.a6,p.b6});
        if(!(p.kappa>=0 && p.kappa<=1./3))
            throw std::invalid_argument("HGO dispersion kappa must lie in [0,1/3]");
    } else if(law==SolidLaw::guccione) positive({p.c,p.bf,p.bs,p.bfs});
    else positive({p.a,p.b,p.a4f,p.b4f,p.a4s,p.b4s,p.afs,p.bfs,p.k});
}

/// Append a fixed-width identity only for parameterized laws. Legacy checkpoint hashes stay unchanged.
inline void append_solid_coefficients(std::vector<double>& values,SolidLaw law,const SolidCoefficients& p) {
    if(!uses_solid_coefficients(law)) return;
    values.insert(values.end(),{double(p.volume),p.c1,p.c2,p.a4,p.b4,p.a6,p.b6,p.kappa,
        p.c,p.bf,p.bs,p.bfs,p.a,p.b,p.a4f,p.b4f,p.a4s,p.b4s,p.afs,p.k});
    values.insert(values.end(),p.fiber.begin(),p.fiber.end());
    values.insert(values.end(),p.sheet.begin(),p.sheet.end());
}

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
/// Same unsplit law evaluated from H=grad(d), preserving small normal strains when I+H rounds to I.
HyperelasticResponse neo_hookean_from_displacement_gradient(const Space3::Tensor<double>& H,
    double young,double poisson,bool compute_tangent=true);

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

/// det(I+H)−1，保留小应变时直接相减会丢失的体积增量。
double deformation_volume_change(const Space3::Tensor<double>& H);
/// Whether a finite-strain law has a separable volumetric potential U(J).
constexpr bool has_split_volume(SolidLaw law) {
    return is_split_nhk(law)||uses_solid_coefficients(law);
}
struct CondensedVolume {
    double energy,pressure,curvature; ///< U(Jbar), -U'(Jbar), U''(Jbar) in Pa.
};
/// Mean volume change is the reference average of J-1, not det(mean F)-1.
CondensedVolume condensed_volume(double mean_change,double bulk,SolidLaw law,
                                 const SolidCoefficients& coefficients);
/// Isochoric nHK energy minus p*(J-1) and its derivatives at fixed p (compression positive).
/// The caller adds the compliance term -p²/(2*K) and any pressure condensation.
HyperelasticResponse mixed_nhk_from_displacement_gradient(const Space3::Tensor<double>& H,
    double young,double poisson,double pressure,bool compute_tangent=true);

/** StVK、modified StVK、MR、HGO、Guccione 与 HO。约定同 neo_hookean。
 * 各向异性项使用参考方向，HO 平滑开关采用精确的一阶、二阶导数。
 */
HyperelasticResponse passive_solid(const Space3::Tensor<double>& F,double young,double poisson,
    SolidLaw law,const SolidCoefficients& coefficients,bool compute_tangent=true);
/// H=grad(d)；残量、牛顿切线和单方向乘法共享同一应力表达式。
HyperelasticResponse passive_solid_from_gradient(const Space3::Tensor<double>& H,double young,double poisson,
    SolidLaw law,const SolidCoefficients& coefficients,bool compute_tangent);
/// MR and tissue contributions minus p*(J-1). All fiber invariants retain
/// their original full or isochoric kinematics. Pressure is held fixed.
HyperelasticResponse mixed_passive_solid_from_gradient(const Space3::Tensor<double>& H,
    double young,double poisson,SolidLaw law,const SolidCoefficients& coefficients,
    double pressure,bool compute_tangent);
/// Fixed-pressure derivative in a single direction, without forming the 9x9 tangent.
Space3::Tensor<double> mixed_passive_solid_action(const Space3::Tensor<double>& H,
    const Space3::Tensor<double>& direction,double young,double poisson,SolidLaw law,
    const SolidCoefficients& coefficients,double pressure);
/// For MR and the fiber laws, differentiate only the terms proportional to Young's modulus.
Space3::Tensor<double> passive_young_piola(const Space3::Tensor<double>& H,double poisson,
    SolidLaw law,const SolidCoefficients& coefficients);
Space3::Tensor<double> passive_solid_action(const Space3::Tensor<double>& H,const Space3::Tensor<double>& direction,
    double young,double poisson,SolidLaw law,const SolidCoefficients& coefficients);
}
