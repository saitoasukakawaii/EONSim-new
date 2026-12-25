/** 独立解析预期：不等距二次多项式导数与指数衰减时间阶。 */
#include "eonsim/time_integration.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/fsi.hpp"
#include <iostream>
using namespace eonsim;

static void verify_event_clock() {
    TimeControl options;
    options.events={.9};
    TimeStepper decimal(.3,3,options);
    while(decimal.active()) decimal.accept();
    if(decimal.step!=3||!decimal.at_event()) throw std::runtime_error("Lost decimal final event");
    options.events={.90001};
    bool rejected=false;
    try { (void)TimeStepper(.3,3,options); }
    catch(const std::runtime_error&) { rejected=true; }
    if(!rejected) throw std::runtime_error("Accepted event beyond final time");

    options.events={1e-8,.01000001};
    TimeStepper early(.01,1000000000,options);
    if(early.at_event()||early.dt()!=1e-8) throw std::runtime_error("Long horizon hid the first event");
    early.accept();
    if(!early.at_event()) throw std::runtime_error("Early event did not reset history");
    early.accept();
    if(!early.at_event()) throw std::runtime_error("Missed second event");

    // The next event is close to the first endpoint but separated by a
    // resolvable interval. A longer final time must not swallow this step.
    options.events={.01000001};
    TimeStepper short_run(.01,4,options),extended(.01,1000000000,options);
    short_run.accept();
    extended.restore(short_run.step,short_run.time,short_run.next_dt);
    if(short_run.at_event()||extended.at_event()||extended.dt()!=options.events[0]-.01)
        throw std::runtime_error("Extending a run changed the next event");
    options.events={.01000000000001};
    for(int steps:{4,1000}) {
        TimeStepper clock(.01,steps,options);
        clock.accept();
        if(!clock.at_event()||clock.dt()!=.01)
            throw std::runtime_error("Near-coincident event left an ill-conditioned residual step");
    }
}

// Prescribed endpoint accelerations isolate the kinematic map from the spatial system.
static void verify_svfsi_wall_step() {
    for(double rho:{0.,.5,1.}) {
        const double af=1/(1+rho),am=(3-rho)/(2*(1+rho));
        const double gamma=.5+am-af,beta=.25*std::pow(1+am-af,2);
        double d=0,v=0,a=0;
        for(double a_next:{2.,-3.}) {
            const double h=a_next>0?.025:.017;
            const double v_next=v+h*((1-gamma)*a+gamma*a_next);
            const double d_next=d+h*v+h*h*((.5-beta)*a+beta*a_next);
            const double stage_v=v+af*(v_next-v);
            const auto map=AlphaStep::svfsi_wall(h,rho);
            const double stage_d=map.displacement_reference(d,v,a)+map.displacement_dt()*stage_v;
            if(std::abs(map.endpoint(d,stage_d)-d_next)>1e-15 ||
               std::abs(map.endpoint(v,stage_v)-v_next)>1e-15 ||
               std::abs(map.endpoint_rate(v,a,stage_v)-a_next)>1e-13 ||
               std::abs((stage_v-map.reference(v,a))/map.effective_dt()-((1-am)*a+am*a_next))>1e-13)
                throw std::runtime_error("svFSI wall stage/endpoint map disagrees with the Newmark recurrence");
            if(rho==.5&&a==0&&std::abs(map.endpoint(d,stage_d)/(h*v_next)-49./96.)>1e-14)
                throw std::runtime_error("Unexpected cold-start wall coefficient");
            d=d_next; v=v_next; a=a_next;
        }
    }
}

int main() {
    verify_event_clock();
    verify_svfsi_wall_step();
    // A short capacitor step on top of a large pressure offset still has a finite rate.
    const RcrOutlet outlet{2,4.,16.,.01,100000.,100000.};
    for(double dt:{1e-12,1e-6,.1,1e4}) for(double q:{-1.,0.,1.}) {
        const double exact_rate=outlet.distal_resistance*q/(outlet.distal_resistance*outlet.compliance+dt);
        const double face=outlet.distal_pressure+dt*exact_rate+outlet.proximal_resistance*q;
        const RcrStage stage(outlet,outlet.initial_capacitor_pressure,dt);
        if(std::abs(stage.flow(face)-q)>4e-12 || std::abs(stage.capacitor_rate(face)-exact_rate)>4e-10
            || std::abs(stage.capacitor_pressure(face)-outlet.distal_pressure-dt*exact_rate)>2e-11)
            throw std::runtime_error("RCR pressure/flow/rate on a small step is inconsistent");
    }
    {
        // Reproduce the long production clock: the old continuation resets its
        // correction at 11600, then a second restart at 12400 used to lose it again.
        const double production_dt=2*std::acos(-1.)/400;
        TimeStepper warmup(production_dt,12800,TimeControl{});
        while(warmup.step<11600) warmup.accept();
        TimeStepper full(production_dt,12800,TimeControl{});
        full.restore(warmup.step,warmup.time,warmup.next_dt,0);
        while(full.step<12400) full.accept();
        if(full.correction()==0) throw std::runtime_error("Clock fixture has no correction to preserve");
        TimeStepper resumed(production_dt,12800,TimeControl{}),lost=resumed;
        resumed.restore(full.step,full.time,full.next_dt,false,full.correction());
        lost.restore(full.step,full.time,full.next_dt,0);
        bool old_clock_differs=false;
        while(full.active()) {
            if(resumed.step!=full.step||resumed.time!=full.time||resumed.dt()!=full.dt()||
               resumed.next_dt!=full.next_dt||resumed.correction()!=full.correction()||
               resumed.time+(2./3)*resumed.dt()!=full.time+(2./3)*full.dt())
                throw std::runtime_error("Restart changed an accepted or stage clock");
            old_clock_differs=old_clock_differs||lost.time!=full.time||lost.dt()!=full.dt();
            full.accept();resumed.accept();lost.accept();
        }
        if(resumed.active()||resumed.time!=full.time||resumed.correction()!=full.correction()||!old_clock_differs)
            throw std::runtime_error("Long compensated-clock restart regression failed");
        bool invalid_clock=false;
        try {resumed.restore(1,production_dt,production_dt,false,std::numeric_limits<double>::quiet_NaN());}
        catch(const std::runtime_error&) {invalid_clock=true;}
        if(!invalid_clock||resumed.time!=full.time) throw std::runtime_error("Nonfinite correction corrupted accepted clock");
    }
    {
        TimeControl options;
        options.events={1.e-5,1.1e-5};
        options.step_sizes={.1};
        TimeStepper full(1.e5,100000,options),restart=full;
        if(full.at_event()||full.dt()!=options.events[0])throw std::runtime_error("Early event skipped");
        full.accept();
        restart.restore(full.step,full.time,full.next_dt,false,full.correction());
        for(auto* clock:{&full,&restart}) {
            if(!clock->at_event()||clock->time!=options.events[0])throw std::runtime_error("Lost first event");
            clock->accept();
            if(!clock->at_event()||clock->time!=options.events[1])throw std::runtime_error("Skipped adjacent event");
            clock->accept();
            if(clock->at_event())throw std::runtime_error("Repeated event");
        }
        options.events={.9};
        options.step_sizes.clear();
        TimeStepper decimal(.3,3,options);
        for(int i=0;i<3;++i)decimal.accept();
        if(!decimal.at_event()||decimal.active()||decimal.time!=decimal.end_time())
            throw std::runtime_error("Missed decimal endpoint");
        options.events={.9001};
        bool rejected=false;
        try {(void)TimeStepper(.3,3,options);}catch(const std::runtime_error&) {rejected=true;}
        if(!rejected)throw std::runtime_error("Out-of-range event accepted");
    }
    for(bool event:{false,true}) {
        // The first two steps leave a negative correction. Applying it to
        // the remaining distance would put the clock one ULP beyond .06.
        TimeControl schedule;
        schedule.step_sizes={.018,.036};
        if(event)schedule.events={.06};
        TimeStepper clock(.03,event?3:2,schedule);
        clock.accept();clock.accept();
        if(!(clock.correction()<0))throw std::runtime_error("Missing scheduled-step compensation");
        clock.accept();
        if(clock.time!=.06 || clock.correction()!=0 || clock.at_event()!=event || clock.active()!=event)
            throw std::runtime_error("Clipped step missed its exact target");
        if(event)clock.accept();
        if(clock.time!=clock.end_time() || clock.active())throw std::runtime_error("Invalid final clock");
    }
    {
        // Legacy checkpoint after 12 steps of .015 clipped at 7*.025.
        TimeStepper clock(.025,7,TimeControl{});
        const double end=clock.end_time(),over=std::nextafter(end,1.);
        const double correction=.5*(over-end);
        clock.restore(12,over,.015,true,correction);
        if(clock.time!=end || clock.correction()!=0 || clock.active())
            throw std::runtime_error("Legacy completed clock was not normalized for inspection");
        const auto reject=[&](double time,bool inspect,double error) {
            try {clock.restore(12,time,.015,inspect,error);}
            catch(const std::runtime_error&) {return;}
            throw std::runtime_error("Accepted an invalid or completed restart clock");
        };
        reject(end,false,0.);
        reject(over,false,correction);
        reject(over,true,0.);
        reject(over,true,-correction);
        reject(std::nextafter(over,1.),true,correction);
    }
    for(int steps:{320,10000}) {
        TimeStepper clock(.2/steps,steps,TimeControl{});
        while(clock.active()) clock.accept();
        if(clock.step!=steps||std::abs(clock.time-.2)>2e-16)
            throw std::runtime_error("Roundoff introduced an artificial final step");
    }
    for(double h:{.013,.05,.2}) for(double ratio:{.1,.7,1.,2.}) {
        const double k=h/ratio,t=.4;
        const auto map=time_derivative(TimeScheme::bdf2,h,k);
        const double derivative=((t+h)*(t+h)-map.reference(t*t,(t-k)*(t-k)))/map.effective_dt;
        if(std::abs(derivative-2*(t+h))>2e-12) throw std::runtime_error("Variable-step quadratic derivative is not exact");
    }
    for(auto scheme:{TimeScheme::backward_euler,TimeScheme::bdf2}) {
        double previous_error=0;
        for(int n:{20,40,80}) {
            double y=1,older=1,previous_h=0;
            // Alternating lengths give a variable-step sequence of total length 1.
            for(int step=0;step<n;++step) {
                const double h=(step%2?.8:1.2)/n;
                const auto map=time_derivative(scheme,h,previous_h);
                const double next=map.reference(y,older)/(1+map.effective_dt);
                older=y; y=next; previous_h=h;
            }
            const double error=std::abs(y-std::exp(-1.));
            const double order=previous_error?std::log(previous_error/error)/std::log(2.):0;
            std::cout << "scheme=" << int(scheme) << " n=" << n << " error=" << error << " order=" << order << '\n';
            if(previous_error&&order<(scheme==TimeScheme::bdf2?1.9:.95))
                throw std::runtime_error("Time order below analytic expectation");
            previous_error=error;
        }
    }
    bool rejected=false;
    try { (void)time_derivative(TimeScheme::bdf2,.3,.1); }
    catch(const std::runtime_error&) { rejected=true; }
    if(!rejected) throw std::runtime_error("Unstable BDF2 growth ratio accepted");
    for(double rho:{0.,.5,1.}) for(bool second:{false,true}) {
        double previous_error=0;
        for(int n:{40,80,160}) {
            const double h=1./n;
            double y=1,v=second?0:-1,a=-1;
            for(int step=0;step<n;++step) {
                const AlphaStep map(h,rho,second);
                if(second) {
                    const double vr=map.reference(v,a),dr=map.displacement_reference(y,v,a);
                    const double vf=(vr/map.effective_dt()-dr)/(1/map.effective_dt()+map.displacement_dt());
                    const double df=dr+map.displacement_dt()*vf;
                    a=map.endpoint_rate(v,a,vf); v=map.endpoint(v,vf); y=map.endpoint(y,df);
                } else {
                    const double stage=map.reference(y,v)/(1+map.effective_dt());
                    v=map.endpoint_rate(y,v,stage); y=map.endpoint(y,stage);
                }
            }
            const double error=second?std::hypot(y-std::cos(1.),v+std::sin(1.)):std::abs(y-std::exp(-1.));
            const double order=previous_error?std::log(previous_error/error)/std::log(2.):0;
            std::cout << "alpha second=" << second << " rho=" << rho << " n=" << n << " error=" << error << " order=" << order << '\n';
            if(previous_error&&order<1.9) throw std::runtime_error("generalized-alpha analytic order failed");
            previous_error=error;
        }
    }
}
