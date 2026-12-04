#pragma once
#include "eonsim/reduced_layout.hpp"
#include "eonsim/fsi_element.hpp"

namespace eonsim::fsi_detail {
struct OutletState {
    double capacitor=0,previous=0,rate=0;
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
            const auto grid=nc*face.nodes[a]+Tet4Ale::mesh_offset+(axis+1+t)%3;
            const auto map=layout.slot(grid,mesh_dt);
            if(map.column<0) continue;
            const double slope=geometry.gradient[a][t]*map.trial_weight;
            add(port,map.column,-velocity_sum*slope);
            for(const auto row:rows) if(row>=0)
                add(row,map.column,outlet_pressure*slope);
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
    add(trace.pressure,owned_flow-flux);
}

} // namespace eonsim::fsi_detail
