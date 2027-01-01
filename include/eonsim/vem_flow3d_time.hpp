#pragma once
#include <cmath>
#include <stdexcept>

namespace eonsim::flow3d {
/// Coefficients shared by the P2 ALE sweeps, fluid inertia and solid motion.
/// q is the derivative's inverse leading coefficient, in seconds.
struct FlowTime {
    double dt,previous_dt,alpha,beta,q,b;
    bool bdf2() const { return previous_dt>0; }
    double derivative(double now,double old,double older) const {
        return ((now-old)-b*(old-older))/q;
    }
};

/// previous_dt=0 requests backward Euler, including BDF2 startup. Prescribed
/// steps follow the solver's growth cap of two; invalid input is never clipped.
inline FlowTime flow_time(double dt,double previous_dt=0) {
    if(!(dt>0&&std::isfinite(dt)&&previous_dt>=0&&std::isfinite(previous_dt)))
        throw std::runtime_error("Invalid P2 time interval");
    const double r=previous_dt==0?0:dt/previous_dt;
    if(r>2||(previous_dt>0&&r==0)) throw std::runtime_error("Invalid P2 BDF2 step ratio");
    const double beta=r/(1+r),alpha=1+beta,q=dt/alpha;
    if(!(q>0&&std::isfinite(1/q))) throw std::runtime_error("Unrepresentable P2 step");
    return {dt,previous_dt,alpha,beta,q,r*r/(1+2*r)};
}
} // namespace eonsim::flow3d
