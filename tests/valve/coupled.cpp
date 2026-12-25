#include "topology.hpp"
#include "bdf2_probe.hpp"
#include "retry_probe.hpp"
#include "eonsim/valve/solve.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::valve;
void require(bool condition,const char* why) {
    if(!condition) throw std::runtime_error(why);
}
void exercise(Case mode) {
    Parameters p;
    p.model=mode;
    // Retain the original BE / penalty-only branch as a control.
    p.bdf2=false; p.multiplier=false; p.normal=30.; p.metric_dt=0.;
    p.quadrature=2; p.closing_bias=0.;
    p.sectors=6;
    const bool flexible=mode==Case::root || mode==Case::elastic;
    const bool multiple=mode==Case::root || mode==Case::double_valve || mode==Case::triple;
    double peak_flow=0,wall=0,peak_gap=0,pen=0,low=1,high=0,min_z=1,max_z=0;
    int steps=0,first=0,last=0,interfaces=0;
    bool reverse=false,forward=false;
    const auto s=solve(p,48,[&](int k,const Anatomy& m,const State& y,const Diagnostics& d){
        require(k==++steps && std::abs(y.time-k*p.dt)<1e-12,"accepted times");
        require(d.residual<1.e-9 && d.min_volume_ratio>.9 && d.ib.area>0 &&
                d.ib.power>=0 && d.ib.slip<.03,"invalid trajectory");
        require(d.contact.penetration<p.thickness*.08,"excessive penetration");
        require(std::abs(d.ib.flux)<=d.ib.abs_flux+1.e-13 &&
                d.ib.abs_flux<=d.ib.area*d.ib.slip+1.e-13,"inconsistent IB flux moments");
        require(std::abs(d.flow_in-d.flow_out-d.mesh_flux)<1.e-7 && d.last_dt>0 && d.last_dt<=p.dt,
                "instantaneous flux balance or substep size");
        interfaces=std::max(interfaces,d.contact.interfaces());
        if(d.contact.active) {if(!first) first=k; last=k;}
        reverse|=d.flow_in<-.001;
        forward|=d.flow_in>.001;
        peak_flow=std::max(peak_flow,std::abs(d.flow_in));
        peak_gap=std::max(peak_gap,std::abs(d.flow_in-d.flow_out-d.volume_rate));
        wall=std::max(wall,d.wall_motion);
        pen=std::max(pen,d.contact.penetration);
        low=std::min(low,d.tip_radius);
        high=std::max(high,d.tip_radius);
        min_z=std::min(min_z,d.tip_height);
        max_z=std::max(max_z,d.tip_height);
        for(size_t i=0;i<m.seam.size();++i) {
            const auto& a=m.seam[i];
            if(a.left<0) continue;
            for(int c=0;c<3;++c) {
                const double z=y.displacement[a.left][c]*(1-a.fraction)+y.displacement[a.right][c]*a.fraction;
                require(std::abs(y.x[i][c]-m.leaf[i][c]-z)<1e-12,"annulus detached");
            }
        }
    });
    std::cout<<"case="<<int(mode)<<" wall="<<wall<<" max_flow="<<peak_flow
             <<" balance="<<peak_gap<<" z_range="<<max_z-min_z<<" radius="<<low<<".."<<high
             <<" contact="<<first<<".."<<last<<" penetration="<<pen<<'\n';
    require(steps==48 && s.time==p.period && reverse && forward,"incomplete pressure cycle");
    require(max_z-min_z>.02,"missing leaflet response");
    require(flexible?wall>1.e-5:wall==0,"wall response");
    require(peak_gap<(flexible?1.e-5:1.e-8),"flow balance");
    require(interfaces==(multiple?(mode==Case::double_valve?1:3):0),"missing leaflet pair");
    if(multiple) require(first>1 && last>first && last<48 && high-low>.01 && pen>0,
                         "missing engagement or release");
    else require(first==0,"contact in a single patch");
}
} // namespace

int main() {
    try {
        check_topology();
        check_valve_bdf2();
        check_valve_retry();
        Parameters p;
        p.sectors=6;
        const auto error=check_linearization(p);
        std::cout<<"coupled Jv="<<error<<'\n';
        require(error<1.e-6,"coupled Jacobian");
        const auto contact_error=check_linearization(p,true);
        std::cout<<"engaged Jv="<<contact_error<<'\n';
        require(contact_error<1.e-6,"active contact Jacobian");
        p.linear_multiplier=true;
        p.setback=.5;
        const auto seam=anatomy(p);
        // Two successive patches meet on opposite sides of one anchor.
        const int span=p.sectors/3;
        const auto& left=seam.leaf[span];
        const auto& right=seam.leaf[2*(span+1)+1];
        const double gap=std::hypot(left[0]-right[0],left[1]-right[1]);
        require(std::abs(gap-1.12*p.thickness)<1.e-12,"incorrect commissure clearance");
        const double linear=check_linearization(p,true);
        std::cout<<"linear engaged Jv="<<linear<<'\n';
        require(linear<1.e-6,"linear traction ALE tangent");
        p.pressure=0;
        const auto rest=solve(p,2);
        require(rest.x==anatomy(p).leaf && rest.displacement==Points(rest.displacement.size()),
                "unforced drift");
        for(Case c:{Case::single,Case::double_valve,Case::triple,Case::elastic,Case::root})
            exercise(c);
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
