#pragma once
/** @file Conforming, three-dimensional NURBS ALE/FSI in control variables. */
#include "eonsim/hyperelastic.hpp"
#include "eonsim/nurbs.hpp"
#include <memory>
#include <optional>

namespace eonsim::iga {

/// Add squared L2 norms over disjoint fluid volumes, before taking their
/// ratio. Acceleration is the unweighted ALE time derivative of velocity.
struct FsiFlowNorms {
    double acceleration2=0.,relative2=0.;
};

/// Backward Euler, SI units. SUPG/PSPG with a current-map metric, optional VMS.
/// mesh_stiffness multiplies the reference harmonic extension only.
struct FsiParameters {
    double dt=.1, fluid_density=1, viscosity=.1, solid_density=1;
    double young=10, poisson=.3, mesh_stiffness=1;
    bool vms=false;
    /// Time scale h in the 4/h^2 term of SUPG/PSPG and grad-div only.
    /// Zero follows dt unless lagged_flow is set. A positive value is prescribed, fixed within Newton.
    double stabilization_dt=0.;
    SolidLaw law=SolidLaw::neo_hookean; ///< Also nhk_m94, nhk_st91 or nhk_quad.
    /// Set to FsiFlowNorms{} on startup and to the previous accepted global
    /// norms thereafter. Mutually exclusive with a prescribed stabilization_dt.
    std::optional<FsiFlowNorms> lagged_flow{};
    /// Infinite for steady flow with nonzero relative velocity (zero frequency).
    double metric_time_step() const;
};

struct FsiHistory {
    std::vector<double> state; ///< Last accepted reduced unknowns, including interior ALE.
    std::vector<std::array<double,3>> displacement; ///< All solid controls, including the trace.
};

/// Patch-local CSR for the auxiliary trilinear operator. Sorted, zero-based
/// columns in the same reduced layout as FsiPatch, before physical constraints.
struct LowOrderPattern {
    std::vector<std::size_t> offsets,columns;
};

/// Row i evaluates a reduced coefficient field at Greville site i. The
/// test transfer excludes the prescribed interface displacement.
struct GrevilleTransfer {
    LowOrderPattern graph;
    std::vector<double> values;
};

namespace detail { struct PatchPair; struct Frozen; }

/// Immutable Newton point. Owns the shared geometry and point coefficients.
/// No element Jacobian, global matrix, differencing or reference to a live iterate.
class FsiLinearization {
public:
    std::vector<double> apply(const std::vector<double>& direction) const;
    /// Raw residual computed in the same quadrature pass as the frozen data.
    const std::vector<double>& residual() const;
    /// Positive lumped field scaling for P. This is an approximation, not diag(J).
    const std::vector<double>& diagonal() const;
    /// Assemble P on the Greville grid using frozen flow and material data.
    /// Supply the pattern from this patch. Only required on a P refresh.
    /// apply() always uses the full high-order moving-domain derivative.
    std::vector<double> low_order_values(const LowOrderPattern&) const;
private:
    friend class FsiPatch;
    friend class GrevillePreconditioner;
    explicit FsiLinearization(std::shared_ptr<const detail::Frozen> data);
    std::shared_ptr<const detail::Frozen> data_;
};

/** Fluid w-max and solid w-min must have identical oriented u,v trace spaces
 * and coincident controls. No permutation or nonmatching projection is inferred.
 * With nf fluid controls, nt interface controls and u fastest, local slots are
 * 4*a + (0,1,2,3) for fluid velocity and pressure, 4*nf + 3*a + i for
 * a < nf-nt (ALE displacement), then 4*nf + 3*(nf-nt) + 3*(b-nt) + i for
 * b >= nt (solid velocity). Solid controls b < nt share velocity and momentum
 * with fluid a = nf-nt+b. Their displacement is recovered from solid history.
 * A fluid-only core has nt=0. All nf mesh displacements are independent,
 * including those at w-max. Share them with adjacent fluid patches by layout.
 * Fluid volume quadrature uses max(p+1, fluid_min_rule) points per axis.
 * A minimum of 0 through 4 affects the fluid, ALE and their frozen Q1 samples.
 * Solid volume and fixed port quadrature are independent of this setting.
 * Raw local contributions only. Apply loads and physical Dirichlet rows outside.
 */
class FsiPatch {
public:
    /// ALE fluid volume with no structural wall and no kinematic elimination.
    explicit FsiPatch(const Patch& fluid,int fluid_min_rule=0);
    FsiPatch(const Patch& fluid,const Patch& solid,int fluid_min_rule=0);
    std::size_t size() const;
    std::size_t fluid_controls() const;
    std::size_t trace_controls() const;
    FsiHistory rest() const;
    /// A coefficient couples only to adjacent controls on the same volume
    /// and through shared wall rows. Reuse the graph across time steps.
    LowOrderPattern low_order_pattern() const;
    /// With dt=0 return the test map. Positive dt also lifts shared wall
    /// velocity into interior mesh samples for trial perturbations.
    GrevilleTransfer greville_transfer(double dt=0.) const;
    std::vector<double> residual(const FsiParameters&,const FsiHistory&,
                                 const std::vector<double>& trial) const;
    FsiLinearization linearize(const FsiParameters&,const FsiHistory&,
                               const std::vector<double>& trial) const;
    /// Build a new history only after global acceptance. Never modifies its inputs.
    /// If requested, overwrite flow with this patch's current-domain integrals.
    FsiHistory advance(const FsiParameters&,const FsiHistory&,
                       const std::vector<double>& accepted,FsiFlowNorms* flow=nullptr) const;
private:
    friend class GrevillePreconditioner;
    friend class GrevilleInverse;
    std::shared_ptr<const detail::PatchPair> pair_;
};

/** Tensor-product inverse of the rational Greville maps on one patch pair.
 * Independent of the time step. Fields are in FsiPatch order and the input
 * vector is overwritten. Apply global physical constraints separately.
 */
class GrevilleInverse {
public:
    explicit GrevilleInverse(const FsiPatch& patch);
    /// Storage of the factor arrays, excluding shared patch geometry and scratch.
    std::size_t storage_bytes() const;
    /// C_dt^{-1}, including interior mesh samples of the lifted wall (dt >= 0).
    void apply(std::vector<double>& x,double dt) const;
    /// C_0^{-T} on the dual load. Mesh reactions never enter momentum.
    void apply_transpose(std::vector<double>& x) const;
private:
    struct Data;
    std::shared_ptr<const Data> data_;
};

/** Optional assembled auxiliary operator in spline coordinates, C_0^T P_Q1 C_dt.
 * Build once per patch, then refresh only values on a P update. The graph is
 * wider than Q1. Physical constraints are imposed after global summation.
 * Copies of the original patch share the same immutable geometry.
 */
class GrevillePreconditioner {
public:
    explicit GrevillePreconditioner(const FsiPatch& patch);
    const LowOrderPattern& pattern() const { return projected_; }
    std::vector<double> values(const FsiLinearization& frozen) const;
private:
    std::shared_ptr<const detail::PatchPair> pair_;
    LowOrderPattern low_,projected_;
    GrevilleTransfer transfer_,transpose_;
};

} // namespace eonsim::iga
