#pragma once
#include "eonsim/config.hpp"
#include "eonsim/mesh.hpp"
#include <limits>
#include <stdexcept>

namespace eonsim {
// The circular profile is radial within its own plane. Evaluate it once per
// node before normalizing the complete discrete face flux over all ranks.
inline double inlet_profile(const FsiFlowRate& flow,const Point& x,const Point& inward) {
    if(flow.circular) {
        Point offset{};
        double distance=0,scale=std::max(1.0,flow.radius);
        for(int j=0;j<3;++j) {
            offset[j]=x[j]-flow.center[j];
            distance+=offset[j]*inward[j];
            scale=std::max({scale,std::abs(x[j]),std::abs(flow.center[j])});
        }
        const double tolerance=std::max(1e-12,32*std::numeric_limits<double>::epsilon()*scale);
        if(std::abs(distance)>tolerance) throw std::runtime_error("FSI flow inlet outside circle plane");
        double radial_square=0;
        for(int j=0;j<3;++j) {
            const double radial=(offset[j]-distance*inward[j])/flow.radius;
            radial_square+=radial*radial;
        }
        if(!std::isfinite(radial_square)||radial_square>1+1e-12) throw std::runtime_error("FSI flow inlet outside circle");
        return std::max(0.,1-radial_square);
    }
    double shape=1;
    for(int j=0;j<3;++j) {
        if(x[j]<flow.lower[j]-1e-12||x[j]>flow.upper[j]+1e-12) throw std::runtime_error("FSI flow inlet outside rectangle");
        if(j!=flow.axis) {
            const double r=std::clamp((x[j]-flow.lower[j])/(flow.upper[j]-flow.lower[j]),0.,1.);
            shape*=r*(1-r);
        }
    }
    return shape;
}

inline double flow_scale(const FluidBoundary& inlet,const FsiFlowRate& flow,double time) {
    const double x=inlet.ramp_time>0?std::clamp(time/inlet.ramp_time,0.,1.):1.;
    const double value=x*x*x*(10+x*(-15+6*x))*flow.value_at(time);
    if(!std::isfinite(value)) throw std::runtime_error("Nonfinite inlet waveform");
    return value;
}

/** Eliminate the capacitor equation C*(pc-reference)/effective_dt = Q-(pc-pd)/Rd
 * at the common time stage. Keep the local outlet pressure as one monolithic unknown.
 */
struct RcrStage {
    double offset,capacitance_impedance,total_impedance;

    long double rate_offset,rate_impedance;
    RcrStage(const RcrOutlet& outlet,double reference,double effective_dt,double evaluation_time=0.) {
        if(!(effective_dt>0)||!std::isfinite(effective_dt)) throw std::runtime_error("Invalid RCR time coefficient");
        const long double denominator=static_cast<long double>(outlet.distal_resistance)*outlet.compliance+effective_dt;
        const long double fraction=effective_dt/denominator;
        const double distal=outlet.distal_pressure_at(evaluation_time);
        rate_offset=(static_cast<long double>(distal)-reference)/denominator;
        rate_impedance=outlet.distal_resistance/denominator;
        offset=static_cast<double>((1-fraction)*reference+fraction*distal);
        capacitance_impedance=static_cast<double>(outlet.distal_resistance*fraction);
        total_impedance=outlet.proximal_resistance+capacitance_impedance;
        if(!std::isfinite(offset)||!std::isfinite(total_impedance)||!(total_impedance>0))
            throw std::runtime_error("Nonfinite RCR stage relation");
    }
    // Exact convolution of linear Q over dt. b-w and w weight old and new flow.
    static std::array<double,2> weights(double z) {
        if(!(z>0)||!std::isfinite(z)) throw std::runtime_error("Invalid RCR relaxation step");
        const double b=-std::expm1(-z);
        const double w=z<1.e-4?z*(.5+z*(-1./6+z*(1./24-z/120))):1.-b/z;
        return {b,w};
    }
    double previous_flow=0.,capacitor_offset=0.;
    bool endpoint=false;
    void use_endpoint(const RcrOutlet& o,double pc0,double q0,double dt,double af) {
        if(!(af>0&&af<=1)||o.moving_plane_axis>=0||o.distal_pressure_time)
            throw std::runtime_error("Invalid endpoint RCR port or stage");
        const double rd=o.distal_resistance,rp=o.proximal_resistance;
        const auto [b,w]=weights(dt/(rd*o.compliance));
        // Q1=Q0+(Qs-Q0)/af. The monolithic traction is P1, the flux is Qs.
        previous_flow=q0;
        endpoint=true;
        capacitance_impedance=rd*w/af;
        capacitor_offset=pc0+(o.distal_pressure-pc0)*b+rd*(b-w/af)*q0;
        offset=capacitor_offset+rp*(1-1/af)*q0;
        total_impedance=capacitance_impedance+rp/af;
        rate_offset=((1-1/af)*q0-(capacitor_offset-o.distal_pressure)/rd)/o.compliance;
        rate_impedance=(1/af-capacitance_impedance/rd)/o.compliance;
        if(!std::isfinite(offset)||!std::isfinite(total_impedance)||!(total_impedance>0))
            throw std::runtime_error("Invalid endpoint RCR impedance");
    }
    double flow(double outlet_pressure) const { return (outlet_pressure-offset)/total_impedance; }
    double capacitor_pressure(double outlet_pressure) const { return std::fma(capacitance_impedance,flow(outlet_pressure),endpoint?capacitor_offset:offset); }
    // Subtracting nearly equal absolute capacitor pressures before dividing by dt loses the rate on short steps.
    double capacitor_rate(double outlet_pressure) const { return static_cast<double>(rate_offset+rate_impedance*flow(outlet_pressure)); }
};

} // namespace eonsim
