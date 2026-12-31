#pragma once
#include "rcr_coupling.hpp"
#include "eonsim/checkpoint.hpp"
#include "eonsim/motion.hpp"
#include "eonsim/time_step.hpp"

namespace eonsim::fsi_detail {
/// Owned accepted fields and their integration histories. Assembly only borrows
/// const views; the time driver remains the single commit/rollback authority.
struct FsiAcceptedState {
    std::vector<double> accepted,physical;
    std::vector<OutletState> outlet_state;
    std::vector<double> solid_d;
    RigidState body;
    std::vector<double> fluid_rate,mesh_velocity,mesh_acceleration,solid_acceleration;
    double body_acceleration=0;
    bool alpha_ready=false;
    TimeHistory physical_history,displacement_history,body_history;

    FsiAcceptedState(const MeshPartition& mesh,const ReducedLayout& reduced,
        const FsiConfig& f,bool elastic,bool bdf2,bool alpha);
    void restore(const Config& config,const MeshPartition& mesh,std::uint64_t signature,
        TimeStepper& clock,bool elastic);
    void import_transfer(MPI_Comm comm,const Config& config,const MeshPartition& mesh,
        const ReducedLayout& reduced,TimeStepper& clock,
        const std::vector<bool>& inlet_nodes,const std::vector<Point>& inlet_values,
        const std::function<double(double)>& inlet_scale);
    void checkpoint(MPI_Comm comm,const Config& config,const MeshPartition& mesh,
        const ReducedLayout& reduced,std::uint64_t signature,const TimeStepper& clock,int step,bool elastic) const;
};
/// Attempt-specific time maps. The wall and interior mesh may use different
/// generalized-alpha parameters, but each trace shares one displacement map.
struct FsiKinematics {
    const AlphaStep &fluid_map,&solid_map,&interior_mesh_map;
    bool alpha_step;
    double dt,mesh_dt,interior_mesh_dt;
};

/// Reusable scratch for one candidate. Only commit() takes a mutable accepted
/// state. BE/BDF2 borrow solved vectors directly. Alpha keeps the stage intact
/// for pressure diagnostics and uses separate endpoint buffers.
template<bool Elastic> struct FsiTrialState {
    using Layout=CoupledComponents<Space3::dimension,Elastic>;
    const bool bdf2,alpha;
    std::vector<double> effective_physical,effective_d,alpha_endpoint,alpha_reduced,next_solid;
    std::vector<double> next_fluid_rate,next_mesh_velocity,next_mesh_acceleration,next_solid_acceleration;
    RigidState reference_body,next_body;
    double next_body_acceleration=0;
    double fluid_force=0,balance=0,position=0,velocity=0;

    FsiTrialState(const FsiAcceptedState& state,TimeScheme scheme);
    void prepare(const FsiAcceptedState& state,const std::vector<bool>& interface,
        const TimeDerivative& derivative,const FsiKinematics& maps);
    void recover_endpoint(const FsiAcceptedState& state,const ReducedLayout& reduced,
        const FsiKinematics& maps,const std::vector<double>& reference_d,
        const std::vector<double>& stage,const std::vector<double>& solution);
    /// Check stage and endpoint on every rank. Fatal geometry errors outrank
    /// recoverable inversions. Return global minima in history-column order.
    std::array<double,4> validate_geometry(MPI_Comm comm,const MeshPartition& mesh,const FsiConfig& f,
        const std::vector<bool>& fluid_cell,const std::vector<bool>& solid_cell,
        const std::vector<double>& reference_d,double mesh_dt,const std::vector<double>& stage,
        const std::vector<double>& endpoint) const;
    void commit(FsiAcceptedState& state,TimeStepper& clock,std::vector<double>& next_reduced,
        std::vector<double>& next_physical,std::vector<OutletState>& next_outlet_state);
};
extern template struct FsiTrialState<false>;
extern template struct FsiTrialState<true>;

/// Preserve the existing ordered physical-parameter signature and schema.
std::uint64_t fsi_state_signature(const MeshPartition& mesh,const Config& config,bool elastic);
std::uint64_t fsi_transfer_signature(const Config& config);
} // namespace eonsim::fsi_detail
