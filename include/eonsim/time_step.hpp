#pragma once
/** @file @brief 时间控制与有上限的失败缩步；不持有物理状态。 */
#include "eonsim/config.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <limits>
#include <sstream>
namespace eonsim {
/// 仅可重试的数值失败；输入/通信/I/O 错误不转换为此类型。
struct StepRejected : std::runtime_error { using std::runtime_error::runtime_error; };
class TimeStepper {
public:
    TimeStepper(double dt,int steps,const TimeControl& options):next_dt(dt),end_(dt*steps),nominal_dt_(dt),options_(options) {
        if(!(dt>0&&end_>0)||!std::isfinite(end_)) throw std::runtime_error("Invalid final time");
        if(!options_.step_sizes.empty()) next_dt=options_.step_sizes.front();
        // A decimal endpoint can round one representable value away from
        // dt*steps. Normalize only that endpoint, never an early event.
        double previous=0;
        for(double& event:options_.events) {
            if(!std::isfinite(event)||!(event>0))throw std::runtime_error("Invalid time event");
            if(std::nextafter(event,end_)==end_)event=end_;
            if(event>end_)throw std::runtime_error("Time event exceeds final time");
            if(!(event>previous))throw std::runtime_error("Time events must be distinct and increasing");
            previous=event;
        }
    }
    int step=0,retries=0;
    double time=0,next_dt;
    double dt() const { return std::min(next_dt,step_limit()-time); }
    bool at_event() const {
        const auto& events=options_.events;
        const auto next=std::lower_bound(events.begin(),events.end(),time);
        return (next!=events.end()&&matches_event(*next)) ||
               (next!=events.begin()&&matches_event(*(next-1)));
    }
    bool active(int stop_after=0) const { return time<end_ && (!stop_after||step<stop_after); }
    double end_time() const { return end_; }
    double correction() const { return time_correction_; }
    /// Inspection may read the final accepted checkpoint without scheduling a step.
    void restore(int accepted_step,double accepted_time,double saved_dt,bool allow_completed=false,double saved_correction=0) {
        // Older clipped steps could round the midpoint up by one ULP. Require
        // the matching positive half-ULP correction, and only for inspection.
        if(allow_completed && accepted_step>1 && accepted_time>end_ && std::isfinite(accepted_time) &&
           accepted_time==std::nextafter(end_,accepted_time) && saved_correction>0 &&
           saved_correction==.5*(accepted_time-end_)) {
            accepted_time=end_;
            saved_correction=0;
        }
        if(accepted_step<0 || accepted_time<0 || accepted_time>end_ || (accepted_time==end_ && !allow_completed) ||
           !(saved_dt>0) || !std::isfinite(accepted_time+saved_dt) || !std::isfinite(saved_correction) ||
           std::abs(saved_correction)>std::numeric_limits<double>::epsilon()*accepted_time)
            throw std::runtime_error("Invalid restart time or final time already reached");
        step=accepted_step; time=accepted_time; next_dt=saved_dt; time_correction_=saved_correction;
    }
    void accept() {
        const double limit=step_limit(),remaining=limit-time;
        const double h=std::min(next_dt,remaining);
        if(step==std::numeric_limits<int>::max()||!(time+h>time)) throw std::runtime_error("Time or step counter cannot advance");
        // Compensated accumulation prevents O(step*epsilon) clock drift from
        // introducing an artificial near-zero final step. Preserve the correction
        // on restart so stage times follow the uninterrupted trajectory.
        const double increment=h-time_correction_;
        const double updated=time+increment;
        // A clipped step already uses the distance from the stored clock.
        // Carrying the previous summation error across this target counts it twice.
        // Snap the accepted sum to its own target when one ULP short.
        // The next target is selected by strict ordering, even after restart.
        if(h==remaining||updated>=std::nextafter(limit,0.)) {
            time=limit; time_correction_=0;
        } else {
            time_correction_=(updated-time)-increment;
            time=updated;
        }
        ++step; retries=0;
        if(!options_.step_sizes.empty()) next_dt=options_.step_sizes[std::min(std::size_t(step),options_.step_sizes.size()-1)];
    }
    void reject(const std::string& reason) {
        const double reduced=dt()*options_.reduction;
        if(retries>=options_.max_retries || reduced<options_.minimum_dt) {
            std::ostringstream message;
            message.precision(std::numeric_limits<double>::max_digits10);
            message<<"Time-step retries exhausted: "<<reason<<" (step="<<static_cast<long long>(step)+1
                   <<" accepted_time="<<time<<" attempted_dt="<<dt()<<" retries="<<retries<<')';
            throw StepRejected(message.str());
        }
        next_dt=reduced; ++retries;
    }
private:
    // An event must be classified identically when a restart extends the run.
    // Allow clock roundoff and avoid differencing rates across a residual step
    // of only a few thousand epsilons of the local scale. Capping this scale at
    // the elapsed time keeps every positive first event distinct from t = 0.
    bool matches_event(double event) const {
        constexpr double eps=std::numeric_limits<double>::epsilon();
        const double tolerance=std::max(32*eps*std::max(time,event),8192*eps*std::min(time,nominal_dt_));
        return std::abs(time-event)<=tolerance;
    }
    double end_,nominal_dt_;
    double step_limit() const {
        const auto& events=options_.events;
        auto next=std::upper_bound(events.begin(),events.end(),time);
        // A nominal step may land just before an event. Avoid a tiny
        // remainder, but never skip a distinct event after an exact hit.
        if(next!=events.end()&&matches_event(*next)&&
           (next==events.begin()||*(next-1)!=time)) ++next;
        return next==options_.events.end()?end_:*next;
    }
    double time_correction_=0;
    TimeControl options_;
};
}
