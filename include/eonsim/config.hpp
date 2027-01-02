#pragma once
/** @file
 * @brief YAML 物理参数与命令行覆盖的运行控制；每个算例只选择一种入口。 */

#include "eonsim/discretization.hpp"
#include "eonsim/hyperelastic.hpp"
#include "eonsim/rheology.hpp"
#include "eonsim/thermoelastic_material.hpp"
#include "eonsim/scalar_material.hpp"
#include "eonsim/stokes2d_config.hpp"
#include "eonsim/heat_mass3d_config.hpp"
#include "eonsim/scalar3d_config.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <map>
#include <memory>
#include <string>
#include <stdexcept>
#include <filesystem>
#include <vector>

namespace eonsim {

enum class ExactSolution { affine, quadratic };

/** @brief 非线性方程字段的接受尺度；在一次 NonlinearSystem::solve 内固定。
 * residual_scale 与已装配物理方程行同单位；constraint_scale 与该字段未知量同单位。
 * 非约束行按无量纲 RMS 验收，约束替换行按无量纲最大误差单独验收。
 */
struct FieldTolerance {
    double residual_scale=1,absolute_tolerance=1e-12,relative_tolerance=1e-10;
    double constraint_scale=1,constraint_tolerance=1e-12;
};
class SolveProgress;
struct SolverConfig {
    std::string pc_recipe; ///< Empty preserves legacy/default; physics, quantity, hybrid, added_mass, monolithic_mg opt in.
    double relative_tolerance = 1e-10;
    double absolute_tolerance = 1e-12;
    int maximum_iterations = 1000;
    std::map<std::string,FieldTolerance> fields; ///< 非空时须覆盖该非线性布局的全部字段。
    int table_interval=0; ///< Same on all ranks. Zero preserves full key=value output, positive values sample the table.
    SolveProgress* progress=nullptr; ///< Borrowed for one CLI run. Absent for normal library solves.
};

using PeriodicSamples=std::vector<std::array<double,2>>;

/** @brief Periodic pressure increment and optional smooth startup time.
 * The ramp multiplies the base pressure plus the sinusoidal or tabulated increment. Time is physical solver time.
 */
struct PressureTime {
    double amplitude=0,period=1,ramp_time=0;
    PeriodicSamples offset_samples{}; ///< Time in s and additive pressure in Pa, closed at period.
    double value_at(double base,double time) const;
    void append_sample_signature(std::vector<double>& values) const;
};

struct FsiFlowRate {
    bool circular=false; ///< Circular parabolic profile; default preserves rectangle.
    Space3::Vector<double> center{};
    double radius=0;
    double mean=0, amplitude=0, period=1;
    /// Optional periodic (time in s, signed flow in m³/s) knots, closed at period.
    PeriodicSamples samples;
    double value_at(double time) const;
    int axis=0; ///< Cartesian axis, or -1 for an oriented circle with unit direction in inlet.value.
    Space3::Vector<double> lower{},upper{}; ///< Fixed axis-aligned rectangular inlet bounds.
};
/** Outward flow is positive. Rp/Rd [Pa s/m³], C [m³/Pa], pressures [Pa]. */
struct RcrOutlet {
    int tag;
    double proximal_resistance,distal_resistance,compliance,distal_pressure,initial_capacitor_pressure;
    int moving_plane_axis=-1; ///< Optional fixed normal axis 0/1/2; tangential ALE motion changes port area.
    std::optional<PressureTime> distal_pressure_time{}; ///< Reservoir pressure downstream of Rd, in Pa.
    double distal_pressure_at(double time) const {
        return distal_pressure_time?distal_pressure_time->value_at(distal_pressure,time):distal_pressure;
    }
};

/** @brief 按 physical tag 的固定网格流体边界。
 * velocity/traction: value + gradient*(x-origin)，gradient 按行存储；pressure: t=-pressure*n。
 * ramp_time=0 表示立即施加，否则乘 min(t/ramp_time,1)；稳态忽略 ramp。
 * 同一 tag 可按互不重叠的全局分量组合不同条件；所有条目均未选择的分量为零自然牵引。
 */
struct FluidBoundary {
    enum class Type { velocity, traction, pressure, follower_pressure };
    std::vector<int> components{0,1,2}; // 全局笛卡尔分量；未指定分量为零自然牵引
    int tag=0;
    Type type=Type::velocity;
    Space3::Vector<double> value{},origin{};
    Space3::Tensor<double> gradient{};
    double pressure=0,ramp_time=0;
    std::optional<PressureTime> pressure_time; ///< Transient pressure only. pressure is the base value.
    std::optional<FsiFlowRate> flow_rate{};
};
struct PressureGauge { std::int64_t node; double value; }; // 原始网格 ID，非 PETSc 编号

struct FluidMaterial {
    double density=1,viscosity=1; ///< Constant μ or high-shear reference μ for a variable law.
    Rheology rheology{};
};

/// Append only active model parameters. Preserve the checkpoint identity of scalar viscosity.
inline void append_rheology_signature(std::vector<double>& values,const Rheology& law,int region=0)
{
    if(law.model==ViscosityModel::constant) return;
    values.insert(values.end(),{20546.,double(region),double(law.model)});
    if(law.model==ViscosityModel::carreau_yasuda)
        values.insert(values.end(),{law.mu0,law.mu_inf,law.lambda,law.a,law.n});
    else
        values.insert(values.end(),{law.asymptotic_viscosity,law.yield_stress,law.shear_threshold});
}

/// 外法向 n。heat_flux 以流入为正，k ∇T·n = value。对流换热时 k ∇T·n = h (T∞ - T)。
struct FluidHeatBoundary {
    enum class Type { temperature, heat_flux, convection };
    Type type=Type::temperature;
    double value=0; ///< 定温 [K] 或向内热流密度 [W/m²]。
    double coefficient=0,ambient_temperature=0; ///< h [W/(m² K)]，T∞ [K]。
};

/// 固定网格单向传热。密度沿用各流体单元材料，热物性全域一致。
struct FluidHeatConfig {
    double specific_heat=0,conductivity=0; ///< 比热容 [J/(kg K)]，导热系数 [W/(m K)]。
    double source=0,initial_temperature=0; ///< 体热源 [W/m³]，初温 [K]。
    bool supg=true;
    bool lump_capacity=false; ///< 瞬态时对 Galerkin 热容矩阵做行和集中，保留 SUPG 时间项。
    std::map<int,FluidHeatBoundary> boundaries; ///< 按物理面标签指定，省略的面为零导热通量。
};

struct SolidMaterial {
    double young=100,poisson=.3,density=1;
    SolidLaw law=SolidLaw::linear;
    SolidCoefficients coefficients{};
};

using InitialField=std::vector<std::array<double,5>>;
struct FluidConfig {
    enum class Mode { stokes, steady, transient };
    enum class Coupling { monolithic, piso, simple, chorin, ipcs, ripcs };
    Mode mode = Mode::stokes;
    Coupling coupling=Coupling::monolithic;
    int piso_correctors=2;
    double pressure_relaxation=.3;
    std::vector<FluidBoundary> boundaries; // 空时保留内置单位通道基准
    std::optional<PressureGauge> pressure_gauge;
    bool mean_pressure=false;
    std::map<int,FluidMaterial> regions;
    bool traction_outlet=false;
    // Fixed SUPG/PSPG coefficient (units time/density) for a time-step-independent
    // spatial discretization. Unset preserves the original transient estimate.
    std::optional<double> stabilization_tau;
    std::optional<double> stabilization_time_scale; ///< Only the transient term in the SUPG/PSPG estimate, seconds.
    int checkpoint_interval=1; ///< Always publish the requested endpoint as well.
    double grad_div_viscosity=0; ///< Optional spatially uniform grad-div coefficient, Pa s.
    double density=1, viscosity=1, pressure_drop=1, dt=.05, ramp_time=.1;
    int steps=10;
    std::optional<FluidHeatConfig> heat; ///< 仅启用时跟随收敛速度场求解温度。
    std::filesystem::path initial_field_file;
    std::vector<RcrOutlet> rcr_outlets;
    bool regular_tet_stabilization=false,residual_vms=false,svfsi_grad_div=false;
    bool backflow_on_rcr=false,endpoint_rcr=false,svfsi_time_integration=false;
    double backflow_stabilization=0;
    Rheology rheology{};
};

/// Optional continuation of the initial static equilibrium, including unload preload.
struct SolidLoadControl {
    double initial_increment=1,minimum_increment=1.e-4,maximum_increment=1;
    double growth=1.5,reduction=.5;
    int max_retries=8,max_increments=1000;
};

/// Static spherical arc length. Radius and load_scale use displacement units.
struct SolidArcLength {
    double radius=.05,minimum_radius=1.e-5,maximum_radius=.1,load_scale=1,growth=1.2,reduction=.5;
    int steps=20,max_retries=8;
};

/// SIMP compliance minimization. Radii use reference mesh coordinates. Tags
/// identify volume regions held at unit or zero density, including in the budget.
struct TopologyOptimization {
    double volume_fraction=.5, filter_radius=0, penalty=3, minimum_stiffness=1.e-6;
    double move_limit=.2, change_tolerance=.001;
    int max_iterations=100;
    std::vector<int> solid_tags, void_tags;
};

struct SolidConfig {
    std::vector<FluidBoundary> boundaries; // velocity 类型在此表示位移 Dirichlet
    std::map<int,SolidMaterial> regions;
    bool transient=false;
    SolidLaw law=SolidLaw::linear;
    SolidCoefficients coefficients{};
    double young=100, poisson=.3, density=1, traction=1, dt=.01;
    int steps=20;
    bool cell_fields=false,matrix_free=false;
    std::optional<SolidLoadControl> load_control;
    std::optional<SolidArcLength> arc_length;
    std::optional<TopologyOptimization> topology_optimization;
};

struct ThermalBoundary {
    enum class Type { temperature, heat_flux, convection };
    int tag=0;
    Type type=Type::temperature;
    double value=0; ///< Prescribed or ambient temperature (K), or inward heat flux (W/m²).
    double coefficient=0; ///< Convection heat transfer coefficient (W/(m² K)).
};

/// Linear thermoelasticity, with quasi-static mechanics and optional backward Euler heat evolution.
struct ThermoelasticConfig {
    ThermoelasticMaterial material;
    double reference_temperature=0; ///< Absolute, stress-free initial temperature (K).
    bool transient=false;
    double dt=0;
    int steps=1;
    std::vector<FluidBoundary> boundaries; ///< Same displacement/traction/pressure convention as solid.
    std::vector<ThermalBoundary> thermal_boundaries; ///< Unlisted exterior faces are insulated.
};

struct MotionConfig {
    enum class Mode { uniform, shear, rigid };
    Mode mode=Mode::uniform;
    double dt=.02, speed=.1, amplitude=.02, mass=1, damping=.1, stiffness=10, force=1;
    int steps=5;
};

struct ComponentConstraint { int tag; std::vector<int> components; };
struct WallSupport {
    double stiffness=0; ///< Traction per unit supported displacement, Pa/m.
    double damping=0;   ///< Traction per unit supported velocity, Pa s/m.
    bool normal_only=true; ///< Project onto the reference normal, or support all components.
};
struct FsiDomains {
    std::filesystem::path solid_mesh;
    int fluid_region=10,solid_region=20,fluid_interface=2,solid_interface=12;
    double match_tolerance=1e-10;
    std::vector<int> pressure_tags;
    std::vector<ComponentConstraint> fluid_constraints,mesh_constraints,solid_constraints;
    std::map<int,WallSupport> wall_supports; ///< Solid exterior physical tags.
    std::vector<RcrOutlet> rcr_outlets; ///< Sorted by boundary tag for stable layout and restart.
    bool mesh_interface_overrides_constraints=false; ///< Preserve interface motion where a mesh Dirichlet face meets it.
    bool reference_projection=false; ///< Fixed reference Tri3 interpolation for geometrically compatible nonmatching traces.
};
/// Two compatible Tet4 traces. The top-level mesh is the slave; master_mesh supplies the donor mesh.
struct FixedInterfaceConfig {
    FsiDomains domains;
    bool elastic=false;
    std::map<int,double> diffusivity;
    std::map<int,SolidMaterial> materials;
    std::map<int,Space3::Vector<double>> volume_load,dirichlet,natural;
};
using FsiPressureTime=PressureTime;
/// Opt-in nonlinear ALE on the accepted mesh, independent of wall material.
struct FsiMeshHyperelasticConfig {
    double poisson=.25,weight_power=0,min_relative_volume=1e-6,min_mean_ratio=0;
    bool linear_path_guard=false;
    double soft_min_mean_ratio=0,quality_step_reduction=.5;
    bool valid() const noexcept {
        return poisson>=0&&poisson<.49&&weight_power>=0&&weight_power<=2&&
            min_relative_volume>0&&min_relative_volume<=1&&min_mean_ratio>=0&&min_mean_ratio<=1&&
             (soft_min_mean_ratio==0||(soft_min_mean_ratio>=min_mean_ratio&&soft_min_mean_ratio<=1))&&
             quality_step_reduction>0&&quality_step_reduction<1;
    }
};
struct FsiConfig {
    std::filesystem::path initial_field_file; ///< Fluid x y z u v w p and inlet profile weight.
    std::optional<FsiFlowRate> inlet_flow;
    std::optional<FluidBoundary> inlet; ///< Fixed external affine velocity, smooth startup.
    std::optional<FsiPressureTime> pressure_time;
    int output_interval=0; ///< Zero: final fields only; positive: accepted-step history and snapshot cadence.
    bool pressure_face_history=false; ///< Per-tag CSV on accepted FSI steps, independent of VTU output.
    int checkpoint_interval=1; ///< Accepted-step cadence when checkpointing; always save a successful requested endpoint.
    FsiDomains domains;
    std::optional<double> stabilization_tau;
    std::optional<double> stabilization_time_scale; ///< Fixed time in the cellwise model, in seconds.
    bool svfsi_grad_div=false; ///< Replace only the regular-Tet penalty with the four-point svFSI mean.
    bool regular_tet_stabilization=false; ///< Current, permutation-invariant metric for SUPG/PSPG and grad-div.
    bool residual_vms=false; ///< Reference-simplex metric and nonlinear fine-scale stresses.
    bool endpoint_rcr=false; ///< Fixed ports, constant Pd, piecewise linear flux over the step.
    double grad_div_viscosity=0; ///< Optional spatially uniform grad-div coefficient, Pa s.
    std::optional<FsiMeshHyperelasticConfig> mesh_hyperelastic;
    std::optional<double> mesh_elasticity_poisson; ///< Enable step-increment ALE elasticity with E=1.
    /// Alternative to increment elasticity: fixed reference ALE diffusion.
    std::optional<double> mesh_diffusion_power; ///< (mean fluid reference volume / cell volume)^power.
    std::optional<Space3::Tensor<double>> mesh_diffusion_tensor; ///< Row-major SPD tensor.
    double backflow_stabilization=0;
    bool backflow_on_rcr=false; ///< Also apply relative-velocity backflow stabilization on RCR ports.
    bool elastic=false;
    bool svfsi_time_integration=false; ///< Elastic FSI shares fluid alpha_m from the cold start, including wall displacement.
    SolidLaw solid_law=SolidLaw::linear;
    SolidCoefficients solid_coefficients{};
    double young=100, poisson=.3, solid_density=1, thickness=.25;
    // Optional bounded piecewise-constant material parameter basis, on
    // stable JOINED mesh Tet4 global IDs (not raw independent Gmsh IDs).
    // A cell belongs to at most one group. Unassigned cells use young.
    struct YoungGroup {
        double value=100;
        std::vector<std::int64_t> cells;
        std::optional<double> density{},poisson{};
        std::optional<SolidLaw> law{};
        void validate_overrides() const {
            if(density&&(!std::isfinite(*density)||*density<=0))
                throw std::runtime_error("Invalid group density, expected finite positive kg/m3");
            if(poisson&&!(*poisson>-1.&&*poisson<.5))
                throw std::runtime_error("Invalid group poisson, expected -1 < nu < 0.5");
            if(law&&*law!=SolidLaw::linear&&*law!=SolidLaw::neo_hookean&&*law!=SolidLaw::stvk)
                throw std::runtime_error("Group material requires linear, neo_hookean or stvk");
        }
    };
    std::vector<YoungGroup> young_groups;
    double dt=.02, mass=2, damping=.3, stiffness=5, pressure=1, density=1, viscosity=1;
    int steps=5;
    Rheology rheology{};
};

struct TimeControl {
    int max_retries=0; double minimum_dt=1e-10,reduction=.5;
    std::vector<double> step_sizes; ///< 候选步长按accepted步号选取，末值延续；拒绝优先缩步。
    std::vector<double> events; ///< 必须命中的不连续时刻；新格式在事件后重新启动历史。
};
enum class TimeScheme { backward_euler, bdf2, generalized_alpha };
struct TimeIntegration { TimeScheme scheme=TimeScheme::backward_euler; double rho_infinity=.5; };

/// Physical-XY polynomial times exp(rate*t), or a continuous piecewise-linear
/// time factor. The original six coefficients are ordered [1,x,y,x^2,xy,y^2];
/// cubic adds [x^3,x^2*y,x*y^2,y^3]. Validated tables start at zero and hold
/// their last value after the final sample; they are neither periodic nor steps.
struct ScalarFunction {
    std::array<double,6> polynomial{};
    double rate=0;
    std::array<double,4> cubic{};
    /// Immutable samples shared by prepared per-cell copies. Null selects exp(rate*t).
    std::shared_ptr<const ScalarTimeSeries> time_series;

    bool has_cubic() const {
        return cubic[0]!=0||cubic[1]!=0||cubic[2]!=0||cubic[3]!=0;
    }
    double time_factor(double time) const {
        if(!time_series)return std::exp(rate*time);
        return evaluate_scalar_time_series(*time_series,time);
    }
    /// Preserve the historical six-term arithmetic when cubic is all zero.
    /// Callers validate the result in their existing synchronized input stage.
    double evaluate(double x,double y,double time) const {
        const auto& c=polynomial;
        double spatial=c[0]+c[1]*x+c[2]*y+c[3]*x*x+c[4]*x*y+c[5]*y*y;
        if(has_cubic())
            spatial+=cubic[0]*x*x*x+cubic[1]*x*x*y+cubic[2]*x*y*y+cubic[3]*y*y*y;
        return spatial*time_factor(time);
    }
};
struct ScalarBoundary {
    enum class Type { dirichlet,neumann,robin };
    std::string region; ///< Numeric physical tag or unique physical name, dimension 1.
    Type type=Type::dirichlet;
    ScalarFunction value;
    ScalarRobinCoefficient2D robin_coefficient; ///< n.K.grad(u)+coefficient*u=value; non-Robin uses the zero sentinel.
};
struct Scalar2DConfig {
    int degree=1;
    bool transient=false;
    ScalarDiffusionLaw2D diffusivity;
    ScalarCapacity2D capacity;
    double dt=.01;
    ScalarReaction2D reaction; ///< Nonnegative spatial sink law with an optional nonnegative time factor.
    int steps=10;
    std::string manufactured; ///< Empty: user forcing; affine/quadratic/sine: analytical oracle.
    double manufactured_rate=0;
    ScalarFunction source,initial;
    std::vector<ScalarBoundary> boundaries;
    std::map<std::string,ScalarDiffusionLaw2D> regions; ///< Static XY diffusivity laws by dimension-2 name/tag.
    std::map<std::string,ScalarCapacity2D> capacity_regions; ///< Static XY capacity laws; unspecified tags use capacity.
    std::map<std::string,ScalarReaction2D> reaction_regions; ///< Independent reaction laws/time factors; unspecified tags use reaction.
    std::map<std::string,ScalarFunction> source_regions; ///< Independent dimension-2 source overrides; unspecified tags use source.

    /// Configuration identity, including initial data unused by a steady solve.
    bool has_cubic_data() const {
        if(source.has_cubic()||initial.has_cubic())return true;
        for(const auto& region:source_regions)if(region.second.has_cubic())return true;
        for(const auto& boundary:boundaries)if(boundary.value.has_cubic())return true;
        return false;
    }
    bool has_time_series_data() const {
        if(source.time_series||initial.time_series)return true;
        for(const auto& region:source_regions)if(region.second.time_series)return true;
        for(const auto& boundary:boundaries)if(boundary.value.time_series)return true;
        return false;
    }
    bool has_time_reaction() const {
        if(reaction.time_series())return true;
        for(const auto& region:reaction_regions)if(region.second.time_series())return true;
        return false;
    }
    bool has_time_robin() const {
        for(const auto& boundary:boundaries)
            if(boundary.type==ScalarBoundary::Type::robin&&boundary.robin_coefficient.time_series())return true;
        return false;
    }
};

/// A case has one entry model. Coupled FSI may still contain both sets of
/// material parameters, without enabling the standalone fluid/solid drivers.
enum class PhysicsModel { poisson, fluid, solid, motion, fsi, scalar2d, stokes2d, scalar3d, fixed_interface, thermoelastic, heat_mass3d };

struct Config {
    PhysicsModel model=PhysicsModel::poisson;
    bool is(PhysicsModel kind) const noexcept { return model==kind; }
    bool transient() const noexcept {
        switch(model) {
        case PhysicsModel::scalar2d: return scalar2d.transient;
        case PhysicsModel::heat_mass3d: return heat_mass3d.transient;
        case PhysicsModel::fluid: return fluid.mode==FluidConfig::Mode::transient;
        case PhysicsModel::solid: return solid.transient;
        case PhysicsModel::thermoelastic: return thermoelastic.transient;
        case PhysicsModel::fsi: return true;
        case PhysicsModel::motion: return motion.mode!=MotionConfig::Mode::rigid;
        default: return false;
        }
    }
    int partition_degree() const noexcept {
        switch(model) {
        case PhysicsModel::stokes2d: return 2;
        case PhysicsModel::scalar2d: return scalar2d.degree;
        case PhysicsModel::scalar3d: return scalar3d.degree;
        default: return 1;
        }
    }
    int dimension() const noexcept {
        return is(PhysicsModel::scalar2d)||is(PhysicsModel::stokes2d)?2:3;
    }
    bool inspect=false; ///< Runtime preflight: validate the actual native plan without advancing or publishing.
    // Independent policy declarations. Only the current policies are supported;
    // neither option requests or implies a storage permutation.
    std::string semantic_order="entity_first",storage_order="owner_node";
    Scalar2DConfig scalar2d;
    Stokes2DConfig stokes2d;
    Scalar3DConfig scalar3d;
    HeatMass3DConfig heat_mass3d;
    TimeIntegration time_integration;
    TimeControl time_control;
    std::filesystem::path checkpoint, restart;
    // Opt-in conforming elastic FSI transfer, distinct from native v3 restart.
    std::filesystem::path fsi_import_state;
    bool fsi_transfer_export=false;
    int stop_after=0;
    std::optional<FixedInterfaceConfig> fixed_interface;
    FsiConfig fsi;
    MotionConfig motion;
    SolidConfig solid;
    ThermoelasticConfig thermoelastic;
    FluidConfig fluid;
    std::filesystem::path mesh;
    std::filesystem::path output;
    double diffusivity = 1.0;
    ExactSolution exact_solution = ExactSolution::quadratic;
    std::vector<int> dirichlet_tags;
    SolverConfig solver;
};

// Relative paths are resolved against the YAML file, never the working directory.
Config read_config(const std::filesystem::path& path);
/// Load the unparsed input so an MPI driver can distribute one file snapshot.
std::string read_case_yaml(const std::filesystem::path& path);
/// Parse one immutable case snapshot. The origin still anchors relative paths.
Config parse_config(const std::filesystem::path& origin,const std::string& yaml);
/// Validate flow coupling and optional heat transport for both YAML and direct driver calls.
void validate_fluid_coupling(const Config& config);

} // namespace eonsim
