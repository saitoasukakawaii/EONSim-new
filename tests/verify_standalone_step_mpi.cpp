#include "../src/physics/standalone_step.hpp"
#include "eonsim/time_integration.hpp"
#include <iostream>

using namespace eonsim;

namespace {
void require(bool condition) {
    if(!condition) throw std::runtime_error("standalone MPI regression failed");
}

template<class Work>
void expect_fatal(Work work,const std::string& reason) {
    try { work(); }
    catch(const StepRejected&) { throw; }
    catch(const std::runtime_error& e) {
        require(std::string(e.what()).find(reason)!=std::string::npos);
        return;
    }
    throw std::runtime_error("expected collective fatal error");
}

void verify(MPI_Comm comm,int rank) {
    TimeControl options;
    options.max_retries=1;
    TimeStepper clock(.25,4,options);
    clock.restore(1,.25,.25);
    TimeHistory history(1);
    history.commit({2.},.25);
    std::vector<double> accepted{3.};
    auto attempt=[&] {
        const auto trial=accepted[0]+clock.dt();
        standalone::trial_energy(comm,[&] {
            if(rank==1 && clock.dt()>.125) throw StepRejected("inverted cell");
        });
        history.commit(accepted,clock.dt());
        accepted[0]=trial;
        clock.accept();
    };
    try { attempt(); }
    catch(const StepRejected& error) { clock.reject(error.what()); }
    require(clock.step==1 && clock.time==.25 && clock.retries==1 && clock.dt()==.125);
    require(history.previous[0]==2. && history.previous_dt==.25 && accepted[0]==3.);
    attempt();
    require(clock.step==2 && clock.time==.375 && clock.retries==0 && accepted[0]==3.125);
    require(history.previous[0]==3. && history.previous_dt==.125);
    expect_fatal([&] {
        standalone::trial_energy(comm,[&] {
            if(rank==1) throw StepRejected("retry");
            if(rank==0) throw std::runtime_error("fatal material");
        });
    },"fatal material");

    for(auto scheme:{TimeScheme::backward_euler,TimeScheme::bdf2,TimeScheme::generalized_alpha}) {
        for(bool solid:{false,true}) {
            Checkpoint state{2,{{"local",{double(rank)}}},.375,.125};
            if(solid) state.fields["energy"]={1.};
            if(scheme!=TimeScheme::backward_euler)
                state.fields["time_metadata"]={scheme==TimeScheme::bdf2?.125:1.};
            auto restore=[&](const std::string& fault) {
                return standalone::restart(comm,scheme,solid,[&] {
                    auto copy=state;
                    if(rank==1) {
                        if(fault=="read") throw std::runtime_error("missing rank file");
                        if(fault=="step") ++copy.step;
                        if(fault=="time") copy.time=.5;
                        if(fault=="next_dt") copy.next_dt=.25;
                        if(fault=="energy") copy.fields.at("energy")[0]=std::nextafter(1.,2.);
                        if(fault=="time_metadata")
                            copy.fields.at("time_metadata")[0]=scheme==TimeScheme::bdf2?.25:0.;
                    }
                    return copy;
                });
            };
            require(restore("").fields.at("local")[0]==rank);
            expect_fatal([&]{restore("read");},"missing rank file");
            for(const auto* fault:{"step","time","next_dt","energy","time_metadata"}) {
                if(std::string(fault)=="energy" && !solid) continue;
                if(std::string(fault)=="time_metadata" && scheme==TimeScheme::backward_euler) continue;
                expect_fatal([&]{restore(fault);},std::string("across ranks: ")+fault);
            }
        }
    }
}
}

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank=0,size=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&size);
    try {
        require(size>=2);
        verify(MPI_COMM_WORLD,rank);
        MPI_Barrier(MPI_COMM_WORLD);
        if(rank==0) std::cout<<"standalone step MPI PASS ranks="<<size<<'\n';
    } catch(const std::exception& e) {
        std::cerr<<"rank "<<rank<<" "<<e.what()<<'\n';
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
    return 0;
}
