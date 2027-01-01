#pragma once
#include "eonsim/vem_flow3d_mpi.hpp"
#include "eonsim/vem_flow3d_wall.hpp"
#include "eonsim/vem_flow3d_rcr.hpp"
#include "eonsim/vem_flow3d_vessel.hpp"
#include <functional>
#include <map>
#include <optional>

namespace eonsim::flow3d {
/// Input connectivity is replicated. Each rank computes only its own cells.
/// Faces use zero-based global vertex numbers. Each interior face has two
/// cyclically equivalent loops, possibly with opposite orientation.
struct Mesh {
    std::vector<Point> vertices;
    std::vector<std::vector<Face>> cells;
};

/// Conforming structured hexahedra on the unit cube, x fastest.
Mesh box(int nx,int ny,int nz);

/// Straight z-axis lumen. One polygonal prism per axial interval, or
/// triangular prism sectors around an internal axis when split=true.
Mesh tube(int sectors,int axial,double radius,double length,bool split=false);

using Field=std::function<Point(Point,double)>;
using Solver=std::function<Update(MPI_Comm,int,const std::vector<Entry>&,
                                 const std::vector<Term>&,const std::vector<int>&,double)>;

struct Problem {
    Mesh mesh;
    double density=1, viscosity=1; ///< kg/m^3, Pa s
    double dt=0; ///< default step size in seconds, zero for steady flow
    int steps=1, max_iterations=16;
    double tolerance=1e-9, linear_tolerance=1e-12;
    bool convection=true;
    Field boundary; ///< velocity at current position and time, defaults to zero
    Field initial; ///< initial velocity at physical nodes, default rest
    Field force; ///< body force per volume, evaluated in physical coordinates
    Field motion; ///< prescribed ALE position from reference point and time
    std::optional<Wall> wall; ///< unit cube top membrane, remaining walls fixed
    std::function<Vector(double)> wall_load; ///< generalized external loads in N
    bool pressure_robust=false; ///< BDM1 load instead of cell-centroid sampling
    bool rotational=false; ///< BDM1 rotation, separate mesh transport and Bernoulli pressure
    bool energy_balanced_ale=false; ///< pair old-mass inertia with swept-face mesh transport
    /// Alternative to wall. Prescribe end-cap velocities via boundary (zero
    /// at both clamped rims). wall_load acts on all free solid control DOFs.
    std::optional<Vessel> vessel;
    /// For solve_quadratic_transient only. Step sizes override dt and must
    /// have exactly steps entries. BDF2 uses BE startup and growth <= 2.
    bool bdf2=false;
    Vector step_sizes;
    /// P2 transient only. One connected, stationary maximum-z cap with
    /// natural traction -p_out n. Rim velocity remains prescribed. Supports
    /// fixed geometry or a vessel with both end rings clamped.
    std::optional<RCR> outlet;
    /// P2 with RCR only. Dimensionless coefficient of the resistive
    /// traction -rho*backflow*max(-u.n,0)*u. Zero disables the term.
    double backflow=0;
};

struct CellState {
    int id;
    Point center;
    double volume,pressure,divergence; ///< pressure is Bernoulli pressure if rotational
    double static_pressure; ///< subtract stabilized mean kinetic density, re-center only with prescribed velocity
    Point mean_velocity;
    std::array<Point,3> velocity_slope; ///< gradient of P1 L2 fit, indexed [component][direction]
    std::vector<int> ids; ///< global vertex IDs followed by shared face-center IDs
    std::vector<Point> positions,velocity;
};

struct Step {
    double time=0,residual=0,divergence_l2=0,gcl=0,volume=0;
    int iterations=0,krylov_iterations=0,jacobian_actions=0;
    Vector wall_displacement,wall_velocity,fluid_on_wall;
    double kinetic_energy=0; ///< fluid kinetic energy from the stabilized mass, J
    double viscous_dissipation=0; ///< symmetric-gradient and stabilization power, W
    double be_dissipation=0; ///< backward Euler jump norm in the inertia mass metric, W
    double convective_power=0; ///< velocity times convection, including ALE transport, W
    double rotation_power=0; ///< work rate of the BDM1 curl cross product, W
    double mesh_power=0; ///< transport by -w, W
    double boundary_power=0; ///< kinetic pressure correction in rotational form, W
    double mass_change_power=0; ///< rho/2 v^T (D_t M) v, v=new for balanced ALE, old otherwise
    double mesh_boundary_power=0; ///< kinetic energy density times swept mesh flux, W
    double grid_power_defect=0; ///< mesh transport + swept power - mass change, W
    double wall_energy=0,wall_be_dissipation=0; ///< wall energy (J), signed BE work remainder (W)
    double wall_strain_energy=0; ///< elastic part of wall_energy, J
    double wall_load_power=0,body_power=0; ///< external work rates, W
    double prescribed_power=0,pressure_power=0; ///< constraint reactions and -p^T B u, W
    double energy_residual=0; ///< signed algebraic power residual, including mesh effects, W
    bool bdf2=false; ///< true only on actual two-step updates
    double step_size=0; ///< accepted time interval of the P2 transient solver
    double energy_rate=0; ///< P2 time derivative of physical fluid + solid energy, W
    /// Signed time-discretization work remainders, not necessarily positive.
    /// On P2 BE steps these equal be_dissipation and wall_be_dissipation.
    double fluid_time_remainder=0,wall_time_remainder=0;
    /// P2 Windkessel diagnostics. Flow is positive outwards (m^3/s).
    /// Capacitor pressure is relative to the constant reference (Pa).
    double outlet_flow=0,outlet_pressure=0,capacitor_pressure=0;
    double backflow_power=0; ///< power dissipated by reverse flow traction, W
    double outlet_residual=0; ///< absolute pressure law defect in Pa
    double outlet_energy=0; ///< capacitor energy in J
    double outlet_power=0,outlet_energy_rate=0,outlet_loss=0,outlet_time_remainder=0; ///< W
    double power_defect=0; ///< absolute virtual-work mismatch at the interface, W
};
struct Result {
    std::vector<Step> history;
    std::vector<CellState> local; ///< owned cells only at the accepted final time
};

/// Collective. Identical mesh, settings and deterministic callbacks on every
/// rank. No step is committed before momentum, continuity and GCL checks pass.
/// Steady and prescribed ALE runs use full velocity data and zero-mean pressure.
/// FSI retains the pressure constant. In rotation form pressure is Bernoulli,
/// while interface forces include the boundary correction for physical traction.
Result solve(MPI_Comm comm,const Problem& p,const Solver& linear=distributed_solve);

/// Same nonlinear equations as solve(), using distributed operator actions
/// instead of assembled Jacobian entries. Keeps local geometric operators.
Result solve_matrix_free(MPI_Comm comm,const Problem& p);
} // namespace eonsim::flow3d
