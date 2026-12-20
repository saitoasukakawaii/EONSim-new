#include "rcr_coupling.hpp"
#include "../../core/collective_stage.hpp"

namespace eonsim::fsi_detail {
double outlet_flux(const OutletTrace& port,const std::vector<double>& state,int components) {
    double flux=0;
    outlet_weights(port,state,components,[&](std::size_t slot,double weight){flux+=weight*state[slot];});
    return flux;
}


std::vector<RcrStage> rcr_stages(const std::vector<RcrOutlet>& outlets,
    const std::vector<OutletState>& outlet_state,bool alpha_step,const AlphaStep& fluid_map,
    const TimeDerivative& derivative,double integration_dt,double evaluation_time) {
    std::vector<RcrStage> outlet_stages;
    outlet_stages.reserve(outlets.size());
    for(std::size_t i=0;i<outlets.size();++i) {
        const auto& state=outlet_state[i];
        const double reference=alpha_step?fluid_map.reference(state.capacitor,state.rate):
            derivative.reference(state.capacitor,state.previous);
        outlet_stages.emplace_back(outlets[i],reference,integration_dt,evaluation_time);
    }
    return outlet_stages;
}

RcrTrial evaluate_rcr_trial(MPI_Comm comm,const ReducedLayout& reduced,
    const FsiConfig& f,const std::vector<OutletState>& outlet_state,
    const std::vector<RcrStage>& outlet_stages,const std::vector<double>& solved_values,
    const std::vector<double>& next,const std::vector<double>& next_physical,
    std::vector<double>& next_reduced,bool alpha_step,const AlphaStep& fluid_map,double dt,bool moving_port) {
    const auto& outlets=f.domains.rcr_outlets;
    const int nc=reduced.components;
    std::vector<double> outlet_flow(2*outlets.size());
    std::vector<OutletObservation> port_values;
    auto next_outlet_state=outlet_state;
    for(std::size_t i=0;i<outlets.size();++i) {
        const auto& port=reduced.outlets[i];
        const auto& state=outlet_state[i];
        const double pb=solved_values[port.local];
        const double pc=outlet_stages[i].capacitor_pressure(pb);
        const double stage_rate=outlet_stages[i].capacitor_rate(pb);
        if(f.endpoint_rcr) {
            const auto& o=outlets[i];
            const double q0=outlet_stages[i].previous_flow,qs=outlet_stages[i].flow(pb);
            const auto [b,w]=RcrStage::weights(dt*fluid_map.p.alpha_f/(o.distal_resistance*o.compliance));
            const double pcs=state.capacitor+(o.distal_pressure-state.capacitor)*b+
                o.distal_resistance*((b-w)*q0+w*qs);
            next_outlet_state[i]={pc,state.capacitor,stage_rate};
            next_reduced[port.local]=pb;
            port_values.push_back({pb,pb,pcs,(qs-(pcs-o.distal_pressure)/o.distal_resistance)/o.compliance});
        } else {
            const double rate=alpha_step?state.rate+(stage_rate-state.rate)/fluid_map.p.alpha_m:stage_rate;
            const double endpoint=alpha_step?std::fma(dt,(1-fluid_map.p.gamma)*state.rate+fluid_map.p.gamma*rate,state.capacitor):pc;
            next_outlet_state[i]={endpoint,state.capacitor,rate};
            port_values.push_back({pb,next_reduced[port.local],pc,stage_rate});
        }
        if(f.output_interval>0) outlet_flow[2*i]=outlet_flux(port,next,nc);
        if(port.normal_axis>=0||f.output_interval>0) outlet_flow[2*i+1]=outlet_flux(port,next_physical,nc);
    }
    if(!outlets.empty()&&(moving_port||f.output_interval>0))
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,outlet_flow.data(),
            static_cast<int>(outlet_flow.size()),MPI_DOUBLE,MPI_SUM,comm));
    // Q(u,d) on a moving port is nonlinear: recover endpoint pressure from the
    // actual endpoint area and velocity before checkpointing or interpolating a later step.
    for(std::size_t i=0;i<outlets.size();++i) if(reduced.outlets[i].normal_axis>=0) {
        const double endpoint=std::fma(outlets[i].proximal_resistance,outlet_flow[2*i+1],next_outlet_state[i].capacitor);
        next_reduced[reduced.outlets[i].local]=endpoint;
        port_values[i].endpoint_pressure=endpoint;
    }
    return {std::move(outlet_flow),std::move(port_values),std::move(next_outlet_state)};
}

} // namespace eonsim::fsi_detail
