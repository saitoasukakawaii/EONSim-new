#pragma once
/** @file
 * @brief 参考构形 Tet4 线弹性/被动超弹性 与一致质量矩阵。 */
#include "eonsim/tet4.hpp"
#include <memory>
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/hyperelastic.hpp"
namespace eonsim {
struct SolidParameters {
    double young=100, poisson=.3, density=1, dt=0;
    SolidLaw law=SolidLaw::linear;
    double displacement_dt=0; ///< 正值单独指定位移对速度的链系数；0沿用dt（BE/BDF2）。
    const SolidCoefficients* coefficients=nullptr; ///< 仅借用至本次调用结束。
    const SolidCoefficients& material() const {
        static const SolidCoefficients empty{};
        return coefficients?*coefficients:empty;
    }
};
template<class Element> struct SolidElementResult {
    using Layout=NodalLayout<Element,Element::dimension>;
    typename Layout::template State<double> residual{};
    typename Layout::template Matrix<double> tangent{};
    double strain_energy=0,kinetic_energy=0;
};
using SolidElement=SolidElementResult<Tet4Topology>;
/// One component of B(test)^T C B(trial) for 3D isotropic small-strain elasticity.
inline double linear_elastic_stiffness(const Point& test,const Point& trial,int i,int j,double lambda,double mu) {
    double dot=0;
    for(int k=0;k<Space3::dimension;++k) dot+=test[k]*trial[k];
    return lambda*test[i]*trial[j]+mu*test[j]*trial[i]+(i==j?mu*dot:0);
}
struct WallSupportBalance {
    double spring_energy=0, dissipation=0, power_on_wall=0;
};
struct WallSupportFace {
    Tri3Topology::Nodal<int> nodes;
    TriangleGeometry geometry; ///< Normal and area in the reference configuration.
    double stiffness, damping;
    bool normal_only=true;
    double projector(int i,int j) const {
        return normal_only?geometry.normal[i]*geometry.normal[j]:double(i==j);
    }
    /// d_stage = reference_displacement + displacement_dt * velocity.
    /// A supplied solid element receives the internal restoring residual and optional velocity tangent.
    WallSupportBalance evaluate(const Tet4Vector::State<double>& reference_displacement,
        const Tet4Vector::State<double>& velocity,double displacement_dt,
        SolidElement* assembly=nullptr,bool compute_tangent=false) const;
    /// Exact velocity-tangent action on the fixed reference face. No residual,
    /// energy or dense tangent is formed; callers add contributions from all faces.
    Tet4Vector::State<double> action(const Tet4Vector::State<double>& direction,
        double displacement_dt) const;
};
/** 节点优先 xyz。静力 dt=0 时 state 为位移；动态为速度，d=d_n+dt*v。
 * old_displacement/old_velocity 是只读时间参考，BE取accepted；BDF2按两层历史重建，dt为有效步长。
 * generalized-alpha的位移=old_displacement+displacement_dt*state，惯性仍=(state-old_velocity)/dt。
 * 返回原始动量残量及对 state 的导数。
 * 参考几何、SI 一致单位；无载荷、通信或历史写入。
 * compute_tangent=false 跳过材料和单元切线，返回 tangent 为零；残量、能量及有效性检查不变。
 */
SolidElement solid_element(const Tet4Geometry& geometry,const SolidParameters& p,
    const Tet4Vector::State<double>& state,const Tet4Vector::State<double>& old_displacement,
    const Tet4Vector::State<double>& old_velocity,bool compute_tangent=true);
/** Exact derivative of the same solid residual in one supplied direction.
 * Static state is displacement; dynamic state is velocity, with the same
 * displacement_dt/dt chain and consistent mass as solid_element. Accepted
 * displacement enters the finite deformation. Accepted velocity drops out
 * of its derivative. No dense material or element tangent is formed. Geometry
 * and history are read-only. Invalid Jacobians are recoverable trial failures.
 */
Tet4Vector::State<double> solid_element_action(const Tet4Geometry& geometry,const SolidParameters& p,
    const Tet4Vector::State<double>& state,const Tet4Vector::State<double>& direction,
    const Tet4Vector::State<double>& old_displacement);
/** Frozen geometry, constitutive data, time chain and mass.
 * No 9x9 or 12x12 tangent is retained.
 * Rebuild at every Newton state/time/history change. The linear material uses
 * F^-T=I and the equivalent directional expression. No material history writes.
 */
struct SolidElementLinearization {
    std::array<double,27> coefficients{};
    // The split nHK laws (M94, ST91 and QUAD) couple contractions with F and F^-T.
    Space3::Tensor<double> weighted_deformation{};
    // Slots 17..25 hold grad(d) for the general laws, F^-T otherwise.
    SolidLaw law=SolidLaw::linear;
    std::shared_ptr<const SolidCoefficients> material;
};
/// Copy borrowed coefficients unless the caller supplies the same immutable
/// snapshot as p.coefficients for sharing between cells of a uniform wall.
SolidElementLinearization solid_prepare_action(const Tet4Geometry& geometry,const SolidParameters& p,
    const Tet4Vector::State<double>& state,const Tet4Vector::State<double>& old_displacement,
    const std::shared_ptr<const SolidCoefficients>& snapshot={});
Tet4Vector::State<double> solid_element_action(const SolidElementLinearization& data,const Tet4Vector::State<double>& direction);
/// dR_internal/dYoung at fixed Poisson ratio and fixed dimensional material coefficients.
Tet4Vector::State<double> solid_young_derivative(const Tet4Geometry& geometry,double poisson,
    SolidLaw law,const SolidCoefficients& coefficients,const Tet4Vector::State<double>& displacement);
/// 1..ActionLanes::width independent cells. Linear/nHK batches use SoA, other batches use
/// individual directional derivatives. Output must not alias directions.
/// Return true for a packed evaluation, false for a scalar fallback.
bool solid_element_action_batch(const SolidElementLinearization* const* data,
    const Tet4Vector::State<double>* directions,Tet4Vector::State<double>* result,std::size_t count);
}
