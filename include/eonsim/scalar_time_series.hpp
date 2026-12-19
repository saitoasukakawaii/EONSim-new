#pragma once
/** Continuous piecewise-linear factors shared by scalar data and reaction. */
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace eonsim {

/// Validated finite samples, starting at zero with strictly increasing times.
using ScalarTimeSeries=std::vector<std::array<double,2>>;

/// Preserve exact knot values and hold endpoint values outside the table.
/// Callers own validation and check products in their synchronized local stage.
inline double evaluate_scalar_time_series(const ScalarTimeSeries& samples,double time) {
    if(!std::isfinite(time))throw std::runtime_error("Non-finite scalar time_series evaluation time");
    if(time<=samples.front()[0])return samples.front()[1];
    if(time>=samples.back()[0])return samples.back()[1];
    const auto right=std::lower_bound(samples.begin(),samples.end(),time,
        [](const auto& sample,double t){return sample[0]<t;});
    if(time==(*right)[0])return (*right)[1];
    const auto& left=*(right-1);
    const double theta=(time-left[0])/((*right)[0]-left[0]);
    const double a=left[1],b=(*right)[1];
    // Opposite-sign finite endpoints can overflow b-a. Same-sign endpoints
    // use a bounded difference and clamp rounding to the endpoint range.
    if((a<=0&&b>=0)||(a>=0&&b<=0))return (1-theta)*a+theta*b;
    const double interpolated=a+theta*(b-a);
    return b>a?std::min(b,interpolated):std::max(b,interpolated);
}

} // namespace eonsim
