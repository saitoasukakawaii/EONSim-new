#include "eonsim/config.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eonsim {
namespace {
double interpolate_samples(const PeriodicSamples& samples,double phase) {
    // The canonicalized table includes its closing knot. The caller supplies a phase in [0,period).
    const auto next=std::upper_bound(samples.begin(),samples.end(),phase,
        [](double t,const auto& sample){return t<sample[0];});
    const auto& left=*(next-1);
    const double weight=(phase-left[0])/((*next)[0]-left[0]);
    return (1-weight)*left[1]+weight*(*next)[1];
}

} // namespace

double FsiFlowRate::value_at(double time) const {
    const double phase=std::fmod(time,period);
    if(!std::isfinite(phase)||phase<0) throw std::runtime_error("Invalid FSI inlet evaluation time");
    if(samples.empty()) return mean+amplitude*std::sin(2*std::acos(-1.)*(phase/period));
    return interpolate_samples(samples,phase);
}

double PressureTime::value_at(double base,double time) const
{
    const double x=ramp_time>0?std::clamp(time/ramp_time,0.,1.):1.;
    const double scale=x*x*x*(10+x*(-15+6*x));
    const double phase=std::fmod(time,period);
    if(!std::isfinite(phase)) throw std::runtime_error("Nonfinite periodic pressure");
    double offset;
    if(offset_samples.empty()) offset=amplitude*std::sin(2*std::acos(-1.)*(phase/period));
    else {
        // For a negative phase very close to zero, addition can round up to the period.
        const double t=phase<0?phase+period:phase;
        offset=t==period?offset_samples.front()[1]:interpolate_samples(offset_samples,t);
    }
    const double pressure=scale*(base+offset);
    if(!std::isfinite(pressure)) throw std::runtime_error("Nonfinite periodic pressure");
    return pressure;
}

void PressureTime::append_sample_signature(std::vector<double>& values) const {
    if(offset_samples.empty()) return;
    values.insert(values.end(),{20517.,double(offset_samples.size())});
    for(const auto& knot:offset_samples) values.insert(values.end(),knot.begin(),knot.end());
}

} // namespace eonsim
