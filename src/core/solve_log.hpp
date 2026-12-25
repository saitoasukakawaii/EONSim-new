#pragma once
/** @file @brief Console progress from accepted states. No PETSc calls or collectives. */
#include "eonsim/time_step.hpp"
#include <charconv>
#include <chrono>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>

namespace eonsim::console {
using Metrics=std::initializer_list<std::pair<std::string_view,double>>;

inline void summary(std::string_view name,Metrics values) {
    std::ostringstream line;
    line<<std::left<<std::setw(6)<<name<<std::scientific<<std::setprecision(4);
    for(const auto& [label,value]:values) line<<"  |  "<<label<<' '<<value;
    std::cout<<line.str()<<'\n';
}

inline void linear(long long dofs,long long iterations,double residual) {
    std::ostringstream line;
    line<<"Solve   |  "<<dofs<<" DOFs  |  KSP "<<iterations
        <<"  |  True residual "<<std::scientific<<std::setprecision(4)<<residual;
    std::cout<<line.str()<<'\n';
}

struct Iterations {
    long long nonlinear=-1,ksp=-1;
    double residual=0;
    long long mesh_ksp=-1;
};

inline bool uses_block_iterations(const Config& config) {
    return config.is(PhysicsModel::fluid)&&config.fluid.coupling!=FluidConfig::Coupling::monolithic;
}

class StepTable {
    using Clock=std::chrono::steady_clock;
    const TimeStepper& clock_;
    const int interval_,stop_after_,initial_step_;
    const bool print_,transient_,block_;
    unsigned rows_=0;
    Clock::time_point start_;
    std::string line_;
    std::size_t step_width_=5,time_width_=10;

    void column(std::string_view text,std::size_t width) {
        if(!line_.empty()) line_+=' ';
        if(text.size()<width) line_.append(width-text.size(),' ');
        line_+=text;
    }

    // Reuse line storage. A double in general/scientific notation, an
    // iteration count or elapsed seconds easily fits the local buffer.
    template<class Number,class... Format>
    static std::string_view digits(char (&buffer)[64],Number value,Format... format) {
        const auto result=std::to_chars(buffer,buffer+sizeof(buffer),value,format...);
        if(result.ec!=std::errc{}) throw std::runtime_error("Cannot format progress value");
        return {buffer,static_cast<std::size_t>(result.ptr-buffer)};
    }

    void header(Iterations its,Metrics values) {
        column("Step",step_width_); column("Time",time_width_); column("dt",9);
        if(its.nonlinear>=0) column(block_?"Block":"SNES",block_?5:4);
        if(its.ksp>=0) { column("KSP",4); column(its.nonlinear>=0?"Residual":"True resid",10); }
        if(its.mesh_ksp>=0) column("MeshKSP",7);
        for(const auto& field:values) column(field.first,11);
        column("Wall (s)",8);
        std::cout<<'\n'<<line_<<'\n'<<std::string(line_.size(),'-')<<'\n';
        line_.clear();
    }

public:
    StepTable(const Config& config,const TimeStepper& clock,int rank)
        :clock_(clock),interval_(config.solver.table_interval),stop_after_(config.stop_after),
         initial_step_(clock.step),print_(rank==0&&interval_>0),
         transient_(config.transient()||config.is(PhysicsModel::motion)),block_(uses_block_iterations(config)) {
        if(!enabled()||!transient_) return;
        std::ostringstream info;
        info<<std::setprecision(15)<<"Time    |  Start "<<clock.time<<"  |  Target "<<clock.end_time();
        if(stop_after_) info<<"  |  Stop after step "<<stop_after_;
        if(interval_>1) info<<"  |  Show every "<<interval_<<" steps";
        std::cout<<info.str()<<std::endl;
        line_.reserve(128);
        start_=Clock::now();
    }
    bool enabled() const { return print_; }

    // Same decision on all ranks, even though only rank zero writes the table.
    // Always retain the first accepted step after restart and the final state.
    bool sampled(bool first) const {
        return interval_<=1 || first || clock_.step%interval_==0 || !clock_.active(stop_after_);
    }
    bool sampled() const { return sampled(clock_.step-initial_step_==1); }

    void retry(std::string_view reason) const {
        std::ostringstream line;
        line<<std::setprecision(15)<<"[Retry] Step "<<clock_.step+1<<" at t="<<clock_.time
            <<"  |  Retry "<<clock_.retries<<"  |  Next dt "<<clock_.next_dt<<"  |  "<<reason;
        std::cout<<line.str()<<std::endl;
    }

    /// dt is the accepted increment, which can differ from clock_.next_dt.
    void row(double dt,Iterations its,Metrics values={}) {
        if(!enabled()||!sampled(rows_==0)) return;
        if(!transient_) {
            std::ostringstream out;
            out<<"Solve   |  ";
            if(its.nonlinear>=0) out<<(block_?"Block iterations ":"SNES ")<<its.nonlinear<<"  |  ";
            out<<"KSP "<<its.ksp<<"  |  "<<(its.nonlinear>=0?"Residual ":"True residual ")
               <<std::scientific<<std::setprecision(4)<<its.residual;
            std::cout<<out.str()<<'\n';
            if(values.size()) summary("Results",values);
            return;
        }
        using Format=std::chars_format;
        const double elapsed=std::chrono::duration<double>(Clock::now()-start_).count();
        char step_buffer[64],time_buffer[64],buffer[64];
        const auto step=digits(step_buffer,clock_.step);
        // Avoid rounding consecutive accepted times to the same six digits
        // when an event, a cutback or a long trajectory makes dt small.
        const bool close=dt<clock_.time*1e-14;
        const auto time=close?digits(time_buffer,clock_.time,Format::general):
                              digits(time_buffer,clock_.time,Format::general,15);
        line_.clear();
        if(rows_%24==0 || step.size()>step_width_ || time.size()>time_width_) {
            step_width_=std::max(step_width_,step.size());
            time_width_=std::max(time_width_,time.size());
            header(its,values);
        }
        ++rows_;
        column(step,step_width_); column(time,time_width_); column(digits(buffer,dt,Format::general,4),9);
        if(its.nonlinear>=0) column(digits(buffer,its.nonlinear),block_?5:4);
        if(its.ksp>=0) {
            column(digits(buffer,its.ksp),4);
            column(digits(buffer,its.residual,Format::scientific,3),10);
        }
        if(its.mesh_ksp>=0) column(digits(buffer,its.mesh_ksp),7);
        for(const auto& field:values) column(digits(buffer,field.second,Format::scientific,4),11);
        column(digits(buffer,elapsed,Format::fixed,3),8);
        line_+='\n';
        std::cout<<line_<<std::flush;
        if(stop_after_&&clock_.step==stop_after_&&clock_.active())
            std::cout<<"Stopped at step "<<clock_.step<<" by -stop_after before the target time."<<std::endl;
    }
};
} // namespace eonsim::console
