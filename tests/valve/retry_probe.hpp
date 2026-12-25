#pragma once

#include "eonsim/valve/solve.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

// A large pressure pulse forces actual Newton/contact rejections before
// startup and again with two accepted history levels. Both output grids
// admit the same accepted substeps here. Trial writes into either history
// would change the endpoint, or produce an extra observer callback.
inline void check_valve_retry() {
    using namespace eonsim::valve;
    Parameters p;
    p.model=Case::root;
    p.sectors=6;
    p.pressure=.44;
    p.normal=30.;
    p.quadrature=2;
    p.closing_bias=.05;
    p.metric_dt=.125;
    p.bdf2=true;
    p.multiplier=true;
    std::array<State,2> coarse;
    std::array<Diagnostics,2> measures;
    double worst=0;
    auto compare=[&](double a,double b) {
        const double error=std::abs(a-b)/(1.+std::abs(b));
        if(!(error<1.e-10)) throw std::runtime_error("BDF2 rollback changed accepted state");
        worst=std::max(worst,error);
    };
    for(int stride:{1,2}) {
        p.dt=1./stride;
        int seen=0;
        solve(p,2*stride,[&](int k,const Anatomy&,const State& s,const Diagnostics& d) {
            if(k!=++seen || s.time!=k*p.dt || !(d.residual<1.e-9))
                throw std::runtime_error("unexpected output from BDF2 retry");
            if(k%stride) return;
            const int i=k/stride-1;
            if(stride==1) {
                if(!d.retries || !(d.last_dt<p.dt))
                    throw std::runtime_error("BDF2 rollback not exercised");
                coarse[i]=s;
                measures[i]=d;
                return;
            }
            const auto& a=coarse[i];
            const auto& b=measures[i];
            if(d.last_dt!=b.last_dt || d.contact.interfaces!=b.contact.interfaces ||
               (i==0 && (d.retries || d.last_dt!=p.dt)))
                throw std::runtime_error("different accepted substep or contact set");
            auto points=[&](const Points& x,const Points& y) {
                if(x.size()!=y.size()) throw std::runtime_error("retry changed point count");
                for(std::size_t j=0;j<x.size();++j) for(int c=0;c<3;++c) compare(x[j][c],y[j][c]);
            };
            points(s.x,a.x);
            points(s.v,a.v);
            points(s.displacement,a.displacement);
            points(s.velocity,a.velocity);
            if(s.pressure.size()!=a.pressure.size()) throw std::runtime_error("retry changed pressure size");
            for(std::size_t j=0;j<s.pressure.size();++j) compare(s.pressure[j],a.pressure[j]);
            compare(d.flow_in,b.flow_in);
            compare(d.volume_rate,b.volume_rate);
            compare(d.mesh_flux,b.mesh_flux);
            compare(d.ib.flux,b.ib.flux);
        });
        if(seen!=2*stride) throw std::runtime_error("missing accepted BDF2 output");
    }
    std::cout<<"BDF2 retries "<<measures[0].retries<<' '<<measures[1].retries
             <<", max scaled state difference "<<worst<<'\n';
}
