#pragma once
#include "../core/collective_stage.hpp"
#include "eonsim/checkpoint.hpp"
#include "eonsim/time_step.hpp"

namespace eonsim::standalone {

// Only rank-local work belongs here. A fatal error on any rank takes
// precedence over retry, even if another rank rejected its trial.
template<class Work>
void trial_energy(MPI_Comm comm,Work&& work) {
    int rejected=0,any=0;
    collective::local_stage(comm,"Solid endpoint energy",[&] {
        try { work(); }
        catch(const StepRejected&) { rejected=1; }
    });
    collective::check(comm,MPI_Allreduce(&rejected,&any,1,MPI_INT,MPI_MAX,comm));
    if(any) throw StepRejected("Solid endpoint energy rejected on at least one rank");
}

// The rank files contain different field slices but must describe one
// accepted clock, integration history and (solid only) global BE energy.
template<class Read>
Checkpoint restart(MPI_Comm comm,TimeScheme scheme,bool solid,Read&& read) {
    Checkpoint saved;
    double values[5]{},lo[5],hi[5];
    collective::local_stage(comm,"Standalone restart",[&] {
        saved=read();
        values[0]=saved.step;
        values[1]=saved.time;
        values[2]=saved.next_dt;
        if(scheme!=TimeScheme::backward_euler)
            values[3]=saved.fields.at("time_metadata").at(0);
        if(solid) values[4]=saved.fields.at("energy").at(0);
        for(double value:values) if(!std::isfinite(value))
            throw std::runtime_error("Nonfinite restart clock/history");
    });
    collective::check(comm,MPI_Allreduce(values,lo,5,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(values,hi,5,MPI_DOUBLE,MPI_MAX,comm));
    constexpr const char* names[]{"step","time","next_dt","time_metadata","energy"};
    for(int i=0;i<5;++i) if(lo[i]!=hi[i])
        throw std::runtime_error(std::string("Inconsistent standalone restart across ranks: ")+names[i]);
    return saved;
}
} // namespace eonsim::standalone
