#pragma once
#include "eonsim/valve/model.hpp"
#include "eonsim/valve/contact.hpp"
#include "eonsim/valve/immersed.hpp"

namespace eonsim::valve {
struct State {
    double time=0;
    Points velocity, displacement, x, v;
    std::vector<double> pressure;
};
struct SurfaceFlow {
    double area=0, net=0, absolute=0;
};
struct GapFlux {
    SurfaceFlow outer,center;
};
/// Relative flow through moving strips between free edges and the central
/// tip triangle, for generated double/triple/root meshes only. A non-null
/// coverage requests local contributions; reduce them and check every face.
GapFlux gap_flux(const Anatomy& m,const State& s,int resolution,
                 std::vector<double>* coverage=nullptr);

struct Diagnostics {
    GapFlux gaps;
    IBResult ib;
    ContactResult contact;
    double load=0, flow_in=0, flow_out=0, volume_rate=0;
    // Instantaneous volume rate is integral(div w) in current geometry.
    // volume_rate uses the same BE or BDF2 derivative as the last accepted substep.
    double mesh_flux=0, last_dt=0;
    double energy=0, wall_motion=0, tip_radius=0, tip_height=0;
    double residual=0, min_volume_ratio=1;
    int iterations=0, retries=0;
};
using Observer=std::function<void(int,const Anatomy&,const State&,const Diagnostics&)>;

/// Single-process reference solver for small generated cases. One callback
/// for each accepted step; failed trials never advance time or write output.
State solve(const Parameters& p,int steps,const Observer& accepted={});

/// Centered global Jv check at a nonzero state away from contact switches.
/// For multiple patches, engage=true moves free tips into a smooth contact branch.
double check_linearization(const Parameters& p,bool engage=false);
} // namespace eonsim::valve
