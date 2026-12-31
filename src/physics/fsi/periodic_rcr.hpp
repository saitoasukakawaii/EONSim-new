#pragma once

#include "state.hpp"
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <stdexcept>

namespace eonsim::fsi_detail {

// A one-shot change of initial state for the next physical cycle. The original
// checkpoint, signature, committed history rows and model coefficients are immutable.
inline void apply_periodic_rcr(MPI_Comm comm, int rank, const Config& config,
                               const TimeStepper& clock, const ReducedLayout& reduced,
                               FsiAcceptedState& state, bool observer) {
    char path[PETSC_MAX_PATH_LEN]{};
    PetscBool enabled=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-fsi_periodic_update",path,sizeof path,&enabled));
    if(!enabled) return;

    const auto& f=config.fsi;
    const auto& outlets=f.domains.rcr_outlets;
    const auto count=outlets.size();
    std::vector<double> rows;
    collective::local_stage(comm,"FSI periodic RCR input",[&] {
        if(config.restart.empty()||config.inspect||observer||!f.endpoint_rcr||!f.inlet_flow||
           !state.alpha_ready||!count||count>std::numeric_limits<int>::max()/3||
           !config.time_control.events.empty()||!config.time_control.step_sizes.empty())
            throw std::runtime_error("Periodic RCR requires a fixed-step endpoint_linear FSI restart");
        const double period=f.inlet_flow->period, cycles=clock.time/period;
        if(!(period>0)||!std::isfinite(cycles)||cycles<.5||
           std::abs(cycles-std::round(cycles))>1e-9||std::abs(clock.time-clock.step*f.dt)>1e-9)
            throw std::runtime_error("Periodic RCR restart is not on a cycle boundary");
        rows.resize(3*count);
        if(rank!=0) return;
        std::ifstream input(path);
        input.imbue(std::locale::classic());
        std::string magic;
        int step=0;
        std::size_t n=0;
        double time=0,limit=0;
        if(!(input>>magic>>step>>time>>n>>limit)||magic!="EON_WK3_1"||step!=clock.step||
           !std::isfinite(time)||std::abs(time-clock.time)>1e-9||n!=count||
           !(limit>0)||!std::isfinite(limit))
            throw std::runtime_error("Wrong periodic RCR step, time, port count or limit");
        for(std::size_t i=0;i<count;++i) {
            int tag=0;
            double* r=&rows[3*i];
            if(!(input>>tag>>r[0]>>r[1]>>r[2])||tag!=outlets[i].tag||
               !std::isfinite(r[0])||!std::isfinite(r[1])||!std::isfinite(r[2])||
               std::abs(r[2])>limit*(1.+1e-12))
                throw std::runtime_error("Invalid periodic RCR tag, pressure or update");
        }
        if(!(input>>std::ws).eof()||input.bad()) throw std::runtime_error("Trailing periodic RCR data");
    });
    collective::check(comm,MPI_Bcast(rows.data(),static_cast<int>(rows.size()),MPI_DOUBLE,0,comm));
    // Validate on every rank before mutating any port. Endpoint integration
    // reconstructs q0 from the unchanged velocity; Pb and Pc shift together.
    auto rate=[&](std::size_t i) {
        const auto& o=outlets[i];
        const auto pc=state.outlet_state[i].capacitor;
        const auto pb=state.accepted[reduced.outlets[i].local];
        return ((pb-pc)/o.proximal_resistance-
                (pc+rows[3*i+2]-o.distal_pressure)/o.distal_resistance)/o.compliance;
    };
    collective::local_stage(comm,"FSI periodic RCR state",[&] {
        for(std::size_t i=0;i<count;++i) {
            const auto pc=state.outlet_state[i].capacitor;
            const auto pb=state.accepted[reduced.outlets[i].local];
            const double dx=rows[3*i+2];
            if(!std::isfinite(pc+dx)||!std::isfinite(pb+dx)||!std::isfinite(rate(i))||
               std::abs(pc-rows[3*i])>1e-5||std::abs(pb-rows[3*i+1])>1e-5)
                throw std::runtime_error("Periodic update disagrees with restored Pc or outlet pressure");
        }
    });
    for(std::size_t i=0;i<count;++i) {
        const double dx=rows[3*i+2];
        auto& port=state.outlet_state[i];
        port.rate=rate(i);
        port.capacitor+=dx;
        // previous is the real preceding accepted sample; endpoint_linear
        // does not extrapolate from it. Preserve the previous time level.
        state.accepted[reduced.outlets[i].local]+=dx;
        EONSIM_PETSC(PetscPrintf(comm,"periodic_rcr step=%d tag=%d delta_pa=%.17g pc_pa=%.17g\n",
                                 static_cast<int>(clock.step),outlets[i].tag,dx,port.capacitor));
    }
}

} // namespace eonsim::fsi_detail
