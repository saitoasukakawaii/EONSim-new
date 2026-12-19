#pragma once
/** @file @brief Rank-zero console formatting. No collectives, solver queries or changes to cout precision. */
#include "eonsim/time_step.hpp"
#include <chrono>
#include <string>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <sstream>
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
    long long snes=-1,ksp=-1;
    double residual=0;
};

/// Read only the accepted clock, including after a restart or event cut.
class StepTable {
    using Clock=std::chrono::steady_clock;
    const TimeStepper& clock_;
    int interval_,stop_after_;
    bool transient_;
    unsigned rows_=0;
    Clock::time_point start_;
public:
    StepTable(const Config& config,const TimeStepper& clock,int rank)
        :clock_(clock),interval_(rank==0?config.solver.table_interval:0),
         stop_after_(config.stop_after),transient_(config.transient()||config.is(PhysicsModel::motion)) {
        if(!enabled()||!transient_) return;
        std::ostringstream info;
        info<<"Time    |  Start "<<clock.time<<"  |  Target "<<clock.end_time();
        if(stop_after_) info<<"  |  Stop after step "<<stop_after_;
        if(interval_>1) info<<"  |  Show every "<<interval_<<" steps";
        std::cout<<info.str()<<std::endl;
        start_=Clock::now();
    }
    bool enabled() const { return interval_>0; }

    void retry(std::string_view reason) const {
        std::ostringstream line;
        line<<"[Retry] Step "<<clock_.step+1<<" at t="<<clock_.time<<"  |  Retry "<<clock_.retries
            <<"  |  Next dt "<<clock_.next_dt<<"  |  "<<reason;
        std::cout<<line.str()<<std::endl;
    }

    /// dt is the accepted increment, which can differ from clock_.next_dt.
    void row(double dt,Iterations its,Metrics values={}) {
        if(!enabled()) return;
        std::ostringstream out;
        if(!transient_) {
            out<<"Solve   |  ";
            if(its.snes>=0) out<<"SNES "<<its.snes<<"  |  ";
            out<<"KSP "<<its.ksp<<"  |  "<<(its.snes>=0?"Residual ":"True residual ")
               <<std::scientific<<std::setprecision(4)<<its.residual;
            std::cout<<out.str()<<'\n';
            if(values.size()) summary("Results",values);
            return;
        }
        if(rows_ && clock_.step%interval_ && clock_.active(stop_after_)) return;
        const double elapsed=std::chrono::duration<double>(Clock::now()-start_).count();
        if(rows_++%24==0) {
            out<<'\n'<<std::setw(5)<<"Step"<<' '<<std::setw(10)<<"Time"<<' '<<std::setw(9)<<"dt";
            if(its.snes>=0) out<<" SNES";
            if(its.ksp>=0) out<<"  KSP "<<std::setw(10)<<(its.snes>=0?"Residual":"True resid");
            for(const auto& field:values) out<<' '<<std::setw(11)<<field.first;
            out<<' '<<std::setw(8)<<"Wall (s)";
            const auto width=out.str().size()-1;
            out<<'\n'<<std::string(width,'-')<<'\n';
        }
        out<<std::setw(5)<<clock_.step<<' '<<std::setw(10)<<std::setprecision(6)<<clock_.time
           <<' '<<std::setw(9)<<std::setprecision(4)<<dt;
        if(its.snes>=0) out<<' '<<std::setw(4)<<its.snes;
        if(its.ksp>=0) out<<' '<<std::setw(4)<<its.ksp
            <<' '<<std::scientific<<std::setprecision(3)<<std::setw(10)<<its.residual;
        out<<std::scientific<<std::setprecision(4);
        for(const auto& field:values) out<<' '<<std::setw(11)<<field.second;
        out<<' '<<std::fixed<<std::setprecision(3)<<std::setw(8)<<elapsed;
        std::cout<<out.str()<<std::endl;
    }
};
} // namespace eonsim::console
