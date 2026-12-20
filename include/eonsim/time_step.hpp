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
    TimeStepper(double dt,int steps,const TimeControl& options):next_dt(dt),end_(dt*steps),options_(options) {
        if(!(dt>0&&end_>0)||!std::isfinite(end_)) throw std::runtime_error("Invalid final time");
        if(!options_.step_sizes.empty()) next_dt=options_.step_sizes.front();
        for(double event:options_.events) if(event>end_) throw std::runtime_error("Time event exceeds final time");
    }
    int step=0,retries=0;
    double time=0,next_dt;
    double dt() const {
        double h=std::min(next_dt,end_-time);
        for(double event:options_.events) if(event>time+32*std::numeric_limits<double>::epsilon()*end_) { h=std::min(h,event-time); break; }
        return h;
    }
    bool at_event() const {
        for(double event:options_.events) if(std::abs(time-event)<=32*std::numeric_limits<double>::epsilon()*end_) return true;
        return false;
    }
    bool active(int stop_after=0) const { return time<end_-32*std::numeric_limits<double>::epsilon()*end_ && (!stop_after||step<stop_after); }
    double end_time() const { return end_; }
    double correction() const { return time_correction_; }
    /// Inspection may read the final accepted checkpoint without scheduling a step.
    void restore(int accepted_step,double accepted_time,double saved_dt,bool allow_completed=false,double saved_correction=0) {
        if(accepted_step<0 || accepted_time<0 || accepted_time>end_ || (accepted_time==end_ && !allow_completed) ||
           !(saved_dt>0) || !std::isfinite(accepted_time+saved_dt) || !std::isfinite(saved_correction) ||
           std::abs(saved_correction)>std::numeric_limits<double>::epsilon()*accepted_time)
            throw std::runtime_error("Invalid restart time or final time already reached");
        step=accepted_step; time=accepted_time; next_dt=saved_dt; time_correction_=saved_correction;
    }
    void accept() {
        if(step==std::numeric_limits<int>::max()||!(time+dt()>time)) throw std::runtime_error("Time or step counter cannot advance");
        // Compensated accumulation prevents O(step*epsilon) clock drift from
        // introducing an artificial near-zero final step. Preserve the correction
        // on restart so stage times follow the uninterrupted trajectory.
        const double increment=dt()-time_correction_;
        const double updated=time+increment;
        time_correction_=(updated-time)-increment;
        time=updated; ++step; retries=0;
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
    double end_;
    double time_correction_=0;
    TimeControl options_;
};
}
