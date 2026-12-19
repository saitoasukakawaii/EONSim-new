#pragma once
/** @file
 * @brief 压力驱动刚体/弹性块、流体、ALE 的单体 SNES 驱动。 */
#include "eonsim/ale.hpp"
#include "eonsim/owned_young.hpp"
#include <cmath>
#include <stdexcept>
#include <array>
#include <functional>
namespace eonsim {
/** Eliminate the capacitor equation C*(pc-reference)/effective_dt = Q-(pc-pd)/Rd
 * at the common time stage. Keep the local outlet pressure as one monolithic unknown.
 */
struct RcrStage {
    double offset,capacitance_impedance,total_impedance;

    long double rate_offset,rate_impedance;
    RcrStage(const RcrOutlet& outlet,double reference,double effective_dt,double evaluation_time=0.) {
        if(!(effective_dt>0)||!std::isfinite(effective_dt)) throw std::runtime_error("Invalid RCR time coefficient");
        const long double denominator=static_cast<long double>(outlet.distal_resistance)*outlet.compliance+effective_dt;
        const long double fraction=effective_dt/denominator;
        const double distal=outlet.distal_pressure_at(evaluation_time);
        rate_offset=(static_cast<long double>(distal)-reference)/denominator;
        rate_impedance=outlet.distal_resistance/denominator;
        offset=static_cast<double>((1-fraction)*reference+fraction*distal);
        capacitance_impedance=static_cast<double>(outlet.distal_resistance*fraction);
        total_impedance=outlet.proximal_resistance+capacitance_impedance;
        if(!std::isfinite(offset)||!std::isfinite(total_impedance)||!(total_impedance>0))
            throw std::runtime_error("Nonfinite RCR stage relation");
    }
    // Exact convolution of linear Q over dt. b-w and w weight old and new flow.
    static std::array<double,2> weights(double z) {
        if(!(z>0)||!std::isfinite(z)) throw std::runtime_error("Invalid RCR relaxation step");
        const double b=-std::expm1(-z);
        const double w=z<1.e-4?z*(.5+z*(-1./6+z*(1./24-z/120))):1.-b/z;
        return {b,w};
    }
    double previous_flow=0.,capacitor_offset=0.;
    bool endpoint=false;
    void use_endpoint(const RcrOutlet& o,double pc0,double q0,double dt,double af) {
        if(!(af>0&&af<=1)||o.moving_plane_axis>=0||o.distal_pressure_time)
            throw std::runtime_error("Invalid endpoint RCR port or stage");
        const double rd=o.distal_resistance,rp=o.proximal_resistance;
        const auto [b,w]=weights(dt/(rd*o.compliance));
        // Q1=Q0+(Qs-Q0)/af. The monolithic traction is P1, the flux is Qs.
        previous_flow=q0;
        endpoint=true;
        capacitance_impedance=rd*w/af;
        capacitor_offset=pc0+(o.distal_pressure-pc0)*b+rd*(b-w/af)*q0;
        offset=capacitor_offset+rp*(1-1/af)*q0;
        total_impedance=capacitance_impedance+rp/af;
        rate_offset=((1-1/af)*q0-(capacitor_offset-o.distal_pressure)/rd)/o.compliance;
        rate_impedance=(1/af-capacitance_impedance/rd)/o.compliance;
        if(!std::isfinite(offset)||!std::isfinite(total_impedance)||!(total_impedance>0))
            throw std::runtime_error("Invalid endpoint RCR impedance");
    }
    double flow(double outlet_pressure) const { return (outlet_pressure-offset)/total_impedance; }
    double capacitor_pressure(double outlet_pressure) const { return std::fma(capacitance_impedance,flow(outlet_pressure),endpoint?capacitor_offset:offset); }
    // Subtracting nearly equal absolute capacitor pressures before dividing by dt loses the rate on short steps.
    double capacitor_rate(double outlet_pressure) const { return static_cast<double>(rate_offset+rate_impedance*flow(outlet_pressure)); }
};

struct FsiResult { MeshPartition current_mesh,solid_mesh; std::vector<PointField> fields,solid_fields; double position=0,velocity=0,fluid_force=0,balance=0; };
/// Pressure at absolute evaluation time; no trial-state dependence.
double fsi_pressure(const FsiConfig& config,double time);
/// Collective local-piece write followed by index publication; fatal errors synchronize.
void write_fsi_fields(MPI_Comm comm,const std::filesystem::path& path,const FsiResult& result);
/// collective；界面速度/位移被消元，网格界面测试行被丢弃；仅整体收敛后提交。
FsiResult solve_fsi(MPI_Comm comm,const MeshPartition& mesh,const Config& config);
/// Collective primal solve with one positive Young modulus per locally owned
/// solid cell. Every rank supplies its own complete local field (possibly
/// empty); no replicated groups. Same partition is required for restart.
/// For a material-only derivative observer use the separate history API below.
FsiResult solve_fsi_with_owned_young(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
    const std::vector<OwnedYoungCell>& field);

/** Opt-in reference linearization of an accepted elastic FSI trial stage.
 * Parameter order: solid Young modulus, solid density, evaluated applied
 * pressure (NOT the base waveform parameter). All history, time coefficients,
 * constraints, other materials and geometry reference are frozen.
 * It is a stage partial derivative, not a total transient derivative.
 */
struct FsiStageParameters { double young,solid_density,applied_pressure; };
/** Augmented accepted history H includes physical slots, wall displacement,
 * alpha rates, older BE/BDF2 fields and RCR capacitor/older/rate state.
 * R(q,H,p)=0; H_next=G(q,H,p). All five rectangular matrices are exact
 * frozen-schedule derivatives; unused history slots have zero derivatives.
 * Parameter order: E, solid density, constant applied pressure, then
 * proximal R, distal R, C for each sorted outlet, then absolute Young-group
 * coefficients in configuration order. Initial history is fixed
 * unless the consumer supplies its own derivative. All handles borrowed.
 */
struct FsiHistoryLinearizationView {
    Vec before,after;
    Mat residual_history,residual_parameters;
    Mat endpoint_stage,endpoint_history,endpoint_parameters;
    std::vector<std::string> parameter_names;
    int time_order;
    bool alpha_stage;
    bool local_actions=false;
    unsigned long long local_entries=0,local_plan_bytes=0; ///< Rank-local retained contribution storage, not peak RSS.
    bool regenerated_actions=false; ///< History coefficients regenerated per action; indices and frozen primal data retained.
    // Owned-field mode: all parameter columns are absolute Young moduli,
    // in rank-contiguous PETSc order, local solid mesh-cell order. No
    // scalar/group/RCR parameter columns. IDs are rank-local, never gathered.
    bool owned_young_parameters=false;
    std::vector<std::int64_t> local_parameter_cell_ids;
};
struct FsiStageLinearizationView {
    int step,attempt;
    double evaluation_time,dt;
    FsiStageParameters parameters;
    const AlgebraLayout& layout;
    Vec stage,residual;
    Mat tangent; ///< Exact reduced residual Jacobian, never the reduced PC.
    std::array<Vec,3> parameter_columns;
    /// Collectively evaluate the SAME frozen stage residual at a different
    /// reduced state and/or parameter value. No time advancement or history writes.
    std::function<void(Vec,const FsiStageParameters&,Vec)> evaluate_residual;
    Mat state_action=nullptr; ///< On-demand exact element actions and transpose, no global matrix read.
    const FsiHistoryLinearizationView* history=nullptr; ///< Non-null only for history entry.
    Mat state_preconditioner=nullptr; ///< Frozen geometry P in action mode; exact J in reference mode.
};
/** All ranks must supply a collective observer, and call it in the same order.
 * Borrowed handles and callable are valid ONLY during the callback; read-only
 * except for the evaluator's caller-owned result vector. Do not retain them,
 * mutate the solve state or recursively call the physical solver. Failures are
 * fatal, not retriable time-step rejections. The observer runs after physical
 * acceptance checks and before committing the accepted history.
 *
 * This is an intentionally bounded assembled reference interface, not a
 * production matrix-free or full history adjoint API. Default solve_fsi is
 * unchanged. max_dofs limits the separately assembled reference operator.
 */
using FsiStageObserver=std::function<void(const FsiStageLinearizationView&)>;
FsiResult solve_fsi_linearized(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
    const FsiStageObserver& observer,PetscInt max_dofs=20000);
/** Fixed-schedule, bounded reference history API, including restart segments.
 * Rejects parameter-dependent pressure waveforms and step-retry schedules.
 * Supports the native elastic BE/BDF2/alpha paths; no derivative of accept/reject
 * decisions. Matrices assembled for audit; not a production scalable tape.
 */
FsiResult solve_fsi_history_linearized(MPI_Comm,const MeshPartition&,const Config&,
    const FsiStageObserver&,PetscInt max_dofs=20000);
/** Local-contribution action mode: no assembled global exact J or history
 * matrices are allocated by the observer. State shell contracts element
 * tangents on demand. History shells retain compact rank-local coefficients
 * and sparse gathers. A frozen-geometry assembled P remains available for
 * forward/transpose Krylov. The primal nonlinear solve has its own options.
 * All objects remain borrowed; max_dofs is a safety cap, not a scalability claim.
 */
FsiResult solve_fsi_history_actions(MPI_Comm,const MeshPartition&,const Config&,
    const FsiStageObserver&,PetscInt max_dofs=20000);
/** Regenerate local analytic history/endpoint contributions for every forward
 * or transpose action. Only sparse communication indices, frozen physical
 * state and small scalar-parameter columns are retained; no history entry
 * coefficients. Assembled frozen P is still provided. Not reverse-mode AD. */
FsiResult solve_fsi_history_recomputed_actions(MPI_Comm,const MeshPartition&,const Config&,
    const FsiStageObserver&,PetscInt max_dofs=20000);
/// Fixed-schedule material-only derivative view for the native owned field.
/// Every local solid cell is an independent parameter; other physical
/// coefficients are held fixed. Local IDs specify the parameter Vec order.
/// G_p is zero; residual parameter actions use the exact local unit-E
/// stress and separate test projection. No global parameter gather.
/// Same-partition restart and parameter-independent initial history.
FsiResult solve_fsi_owned_young_history_actions(MPI_Comm,const MeshPartition&,const Config&,
    const std::vector<OwnedYoungCell>&,const FsiStageObserver&,bool regenerate=true,PetscInt max_dofs=20000);

}
