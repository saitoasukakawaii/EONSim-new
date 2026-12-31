#pragma once
#include "eonsim/fsi.hpp"
#include "eonsim/reduced_layout.hpp"
#include "eonsim/time_integration.hpp"

namespace eonsim::fsi_detail {
struct OutletState {
    double capacitor=0,previous=0,rate=0;
};

// Both the explicit pressure DOF and its fixed-wall Schur condensation
// advance the same accepted capacitor state, only after convergence.
inline OutletState advance_outlet(const OutletState& h,double pc,double stage_rate,
    bool interpolate,const AlphaStep& map,double dt) {
    const double rate=interpolate?h.rate+(stage_rate-h.rate)/map.p.alpha_m:stage_rate;
    const double next=interpolate?std::fma(dt,(1-map.p.gamma)*h.rate+map.p.gamma*rate,h.capacitor):pc;
    return {next,h.capacitor,rate};
}

struct OutletObservation {
    double stage_pressure,endpoint_pressure,stage_capacitor,stage_rate;
};

// The normal mesh velocity vanishes on the prescribed plane. Its signed current
// area still changes with tangential displacement, including the shared wall trace.
template<class Visit>
void outlet_weights(const OutletTrace& trace,const std::vector<double>& state,int components,Visit visit) {
    for(const auto& [slot,weight]:trace.flux_weights) visit(slot,weight);
    for(const auto& face:trace.moving_faces) {
        const double weight=face.geometry(state,components,trace.normal_axis).weight;
        for(const auto node:face.nodes) visit(static_cast<std::size_t>(components)*node+trace.normal_axis,weight);
    }
    for(const auto& face:trace.moving_quads) {
        const auto g=face.geometry(state,components,trace.normal_axis);
        for(int a=0;a<4;++a)visit(static_cast<std::size_t>(components)*face.nodes[a]+trace.normal_axis,g.weight[a]);
    }
}

double outlet_flux(const OutletTrace& port,const std::vector<double>& state,int components);

// The same enumeration prepares COO coordinates and evaluates their values.
// A null state requests topology only; no geometry or time/history is evaluated.
template<class Add>
void outlet_jacobian_entries(const ReducedLayout& layout,const OutletTrace& trace,
    const std::vector<double>* physical,double mesh_dt,double outlet_pressure,
    double conductance,bool owns_pressure,const Add& add) {
    const auto port=trace.pressure;
    const int nc=layout.components;
    for(const auto& [slot,weight]:trace.flux_weights) {
        const auto row=layout.global[slot];
        if(row<0) continue;
        add(row,port,weight); add(port,row,-weight);
    }
    if(owns_pressure) add(port,port,conductance);
    for(const auto& face:trace.moving_faces) {
        const int axis=trace.normal_axis;
        const auto geometry=physical?face.geometry(*physical,nc,axis):PlanarOutletFace::Geometry{};
        Tri3Topology::Nodal<PetscInt> rows;
        double velocity_sum=0;
        for(int a=0;a<Tri3Topology::nodes;++a) {
            const auto slot=nc*face.nodes[a]+axis;
            rows[a]=layout.global[slot];
            if(physical) velocity_sum+=(*physical)[slot];
            if(rows[a]>=0) {
                add(rows[a],port,geometry.weight); add(port,rows[a],-geometry.weight);
            }
        }
        for(int a=0;a<Tri3Topology::nodes;++a) for(int t=0;t<2;++t) {
            const auto grid=nc*face.nodes[a]+AleComponents::mesh_offset+(axis+1+t)%3;
            const auto map=layout.slot(grid,mesh_dt);
            if(map.column<0) continue;
            const double slope=geometry.gradient[a][t]*map.trial_weight;
            add(port,map.column,-velocity_sum*slope);
            for(const auto row:rows) if(row>=0)
                add(row,map.column,outlet_pressure*slope);
        }
    }
    for(const auto& face:trace.moving_quads) {
        const int axis=trace.normal_axis;
        const auto g=physical?face.geometry(*physical,nc,axis):PlanarOutletQuad::Geometry{};
        for(int a=0;a<4;++a) {
            const auto row=layout.global[nc*face.nodes[a]+axis];
            if(row>=0) {add(row,port,g.weight[a]);add(port,row,-g.weight[a]);}
        }
        for(int b=0;b<4;++b)for(int t=0;t<2;++t) {
            const auto map=layout.slot(nc*face.nodes[b]+AleComponents::mesh_offset+(axis+1+t)%3,mesh_dt);
            if(map.column<0)continue;
            double flux_slope=0;
            for(int a=0;a<4;++a) {
                const auto slot=nc*face.nodes[a]+axis;
                const double slope=g.gradient[a][b][t]*map.trial_weight;
                if(physical)flux_slope+=(*physical)[slot]*slope;
                if(layout.global[slot]>=0)add(layout.global[slot],map.column,outlet_pressure*slope);
            }
            add(port,map.column,-flux_slope);
        }
    }
}

// Same residual ordering for symbolic setup and each numerical evaluation.
// Negative physical test rows are discarded; every rank contributes its port flux.
template<class Add>
void outlet_residual_entries(const ReducedLayout& layout,const OutletTrace& trace,
    const std::vector<double>* physical,double outlet_pressure,double owned_flow,const Add& add) {
    double flux=0;
    const auto visit=[&](std::size_t slot,double weight) {
        if(physical) flux+=weight*(*physical)[slot];
        const auto row=layout.global[slot];
        if(row>=0) add(row,weight*outlet_pressure);
    };
    for(const auto& [slot,weight]:trace.flux_weights) visit(slot,weight);
    for(const auto& face:trace.moving_faces) {
        const double weight=physical?face.geometry(*physical,layout.components,trace.normal_axis).weight:0.;
        for(const auto node:face.nodes) visit(static_cast<std::size_t>(layout.components)*node+trace.normal_axis,weight);
    }
    for(const auto& face:trace.moving_quads) {
        const auto g=physical?face.geometry(*physical,layout.components,trace.normal_axis):PlanarOutletQuad::Geometry{};
        for(int a=0;a<4;++a)visit(static_cast<std::size_t>(layout.components)*face.nodes[a]+trace.normal_axis,g.weight[a]);
    }
    add(trace.pressure,owned_flow-flux);
}


/// A trial is evaluated without mutating accepted capacitor history. The driver
/// publishes state only after all coupled fields and both geometries are valid.
struct RcrTrial {
    std::vector<double> flow;
    std::vector<OutletObservation> observations;
    std::vector<OutletState> state;
};
std::vector<RcrStage> rcr_stages(const std::vector<RcrOutlet>& outlets,
    const std::vector<OutletState>& outlet_state,bool alpha_step,const AlphaStep& fluid_map,
    const TimeDerivative& derivative,double integration_dt,double evaluation_time);
RcrTrial evaluate_rcr_trial(MPI_Comm comm,const ReducedLayout& reduced,
    const FsiConfig& f,const std::vector<OutletState>& outlet_state,
    const std::vector<RcrStage>& outlet_stages,const std::vector<double>& solved_values,
    const std::vector<double>& next,const std::vector<double>& next_physical,
    std::vector<double>& next_reduced,bool alpha_step,const AlphaStep& fluid_map,double dt,bool moving_port);

} // namespace eonsim::fsi_detail
