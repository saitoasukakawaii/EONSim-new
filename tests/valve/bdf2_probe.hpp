#pragma once
#include "eonsim/valve/solve.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

// Smooth pre-contact interval. The same VMS timescale in all three runs
// keeps a change of spatial stabilization out of a time refinement study.
inline void check_valve_bdf2() {
    using namespace eonsim::valve;
    auto response=[](int steps) {
        Parameters p;
        p.sectors=6;
        p.bdf2=true;
        p.dt=1./steps;
        p.metric_dt=.125;
        p.closing_bias=.05;
        constexpr double tolerance=2.e-11;
        State last,before;
        double height=0;
        solve(p,steps,[&](int k,const Anatomy& m,const State& s,const Diagnostics& d) {
            if (s.time!=k*p.dt || d.last_dt!=p.dt || d.retries || d.contact.active)
                throw std::runtime_error("BDF2 expected smooth equal steps before contact");
            if(k==1) {
                last.x=m.leaf;
                last.displacement.resize(m.grid.size());
            }
            auto kinematic=[&](double x,double x0,double x1,double v) {
                const double rate=k==1?(x-x0)/p.dt:(3*x-4*x0+x1)/(2*p.dt);
                if(!(std::abs(rate-v)<tolerance))
                    throw std::runtime_error("inconsistent BDF2 position/velocity histories");
            };
            for (size_t i=0;i<s.x.size();++i) for(int c=0;c<3;++c)
                kinematic(s.x[i][c],last.x[i][c],k==1?0.:before.x[i][c],s.v[i][c]);
            for (int i=0;i<int(m.grid.size());++i) if(m.boundary(i))
                for(int c=0;c<3;++c)
                    kinematic(s.displacement[i][c],last.displacement[i][c],
                              k==1?0.:before.displacement[i][c],s.velocity[i][c]);
            before=last;
            last=s;
            height=d.tip_height;
        });
        return height;
    };
    const double a=response(8),b=response(16),c=response(32);
    const double ratio=std::abs((a-b)/(b-c));
    std::cout<<"BDF2: tip height t=1 "<<a<<" "<<b<<" "<<c<<", ratio="<<ratio<<'\n';
    if(!(ratio>3. && ratio<5.5))
        throw std::runtime_error("BDF2 smooth tip response failed to refine quadratically");
}
