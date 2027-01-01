#pragma once
#include "eonsim/vem_flow3d_time.hpp"

namespace eonsim::flow3d {
/// Three-element Windkessel. Resistances in Pa s/m^3, compliance in m^3/Pa.
/// Reference is the constant downstream pressure (Pa). Initial is the
/// capacitor pressure relative to that reference (Pa).
struct RCR {
    double proximal,distal,compliance,reference=0,initial=0;
};

struct RCRState {
    double pressure,capacitor; ///< outlet and excess capacitor pressures (Pa)
    double energy; ///< stored energy (J)
    double energy_rate,loss,time_remainder; ///< D_t energy, resistive loss and signed time defect (W)
};

/// Affine outlet relation for one trial step. The driver retains the
/// accepted history and commits state(flow).capacitor only on convergence.
struct RCRStep {
    double offset,impedance; ///< p_out = offset + impedance * Q
    double base,gain; ///< capacitor = base + gain * Q
    RCR model;
    FlowTime time;
    double old,older;

    /// Signed flow in m^3/s, positive out of the 3D domain.
    RCRState state(double flow) const {
        const double p=std::fma(impedance,flow,offset);
        const double s=std::fma(gain,flow,base);
        const double half=.5*model.compliance;
        const double energy=half*s*s;
        const double rate=time.derivative(energy,half*old*old,half*older*older);
        const double loss=model.proximal*flow*flow+s/model.distal*s;
        // Polarize s D_t s - D_t(s^2)/2 independently of the port power.
        // The older squared jump has a negative weight on BDF2 steps.
        const double a=s-old,b=s-older;
        const double remainder=half*((1+time.b)*a*a-time.b*b*b)/time.q;
        if(!(std::isfinite(p)&&std::isfinite(s)&&std::isfinite(energy)&&
             std::isfinite(rate)&&std::isfinite(loss)&&std::isfinite(remainder)&&
             std::isfinite(p*flow)&&std::isfinite(model.reference*flow)))
            throw std::runtime_error("Nonfinite RCR pressure or power");
        return {p,s,energy,rate,loss,remainder};
    }
};

/// Eliminate s from C D_t s + s/Rd = Q and p_out = p_ref + s + Rp Q.
/// Supply the two accepted excess pressures. BE uses only the latest one.
inline RCRStep rcr_step(const RCR& m,const FlowTime& t,double old,double older=0.) {
    if(!t.bdf2()) older=old;
    if(!(m.proximal>0&&m.distal>0&&m.compliance>0&&std::isfinite(m.proximal)&&
         std::isfinite(m.distal)&&std::isfinite(m.compliance)&&std::isfinite(m.reference)&&
         std::isfinite(m.initial)&&std::isfinite(old)&&std::isfinite(older)))
        throw std::runtime_error("Invalid RCR parameters or pressure history");
    const auto expected=flow_time(t.dt,t.previous_dt);
    if(t.q!=expected.q||t.b!=expected.b||t.alpha!=expected.alpha||t.beta!=expected.beta)
        throw std::runtime_error("Inconsistent RCR time coefficients");
    const double storage=m.compliance/t.q;
    const double gain=1/(storage+1/m.distal);
    const double base=(storage*gain)*std::fma(t.b,old-older,old);
    const double offset=m.reference+base,impedance=m.proximal+gain;
    if(!(storage>0&&gain>0&&std::isfinite(offset)&&std::isfinite(impedance)&&
         std::isfinite(1/impedance)))
        throw std::runtime_error("Unrepresentable RCR outlet law");
    return {offset,impedance,base,gain,m,t,old,older};
}
} // namespace eonsim::flow3d
