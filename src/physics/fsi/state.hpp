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
    void checkpoint(MPI_Comm comm,const Config& config,const MeshPartition& mesh,
        std::uint64_t signature,const TimeStepper& clock,int step,bool elastic) const;
};
/// Preserve the existing ordered physical-parameter signature and schema.
std::uint64_t fsi_state_signature(const MeshPartition& mesh,const Config& config,bool elastic);
} // namespace eonsim::fsi_detail
