#include "eonsim/fixed_ale_flow.hpp"
#include "eonsim/vascular_boundary.hpp"
#include <iostream>
using namespace eonsim;

int main() {
    FsiElementData d({Point{0,0,0},Point{1,0,0},Point{0,1,0},Point{0,0,1}});
    d.fluid={1.2,.04,.03,.01,true,.02};
    Tet4Flow::State<double> u{};
    for(int i=0;i<16;++i) {
        u[i]=.18+.003*i;
        d.previous_fluid[i]=.11-.002*i;
    }
    const auto baseline=fluid_detail::VolumeKernel<Tet4Topology,true>::evaluate(
        d.reference_geometry,d.fluid,u,d.previous_fluid,{});
    const auto restricted=fluid_detail::fixed_ale_flow<true>(d,u);
    double error=0;
    const auto check=[&](double a,double b,double tol) {
        const double e=std::abs(a-b)/(1+std::abs(b));
        if(!(e<tol)) throw std::runtime_error("Fixed ALE mismatch: "+std::to_string(a)+" vs "+std::to_string(b));
        error=std::max(error,e);
    };
    for(int i=0;i<16;++i) check(restricted.residual[i],baseline.residual[i],1e-12);
    for(int i=0;i<256;++i) check(restricted.tangent[i],baseline.tangent[i],1e-12);
    d.rcr_backflow_faces.push_back({0,2,3});
    d.backflow_stabilization=.4;
    for(int mode=0;mode<4;++mode) {
        if(mode) {d.regular_metric_dt=.025;d.fluid.tau=0;d.fluid.grad_div_viscosity=0;}
        d.svfsi_grad_div_dt=mode==2?.03:0;
        d.residual_vms=mode==3;
        const auto a=fluid_detail::fixed_ale_flow<true>(d,u);
        if(!mode&&!(a.residual[0]>restricted.residual[0])) throw std::runtime_error("Inactive backflow");
        for(int j=0;j<16;++j) {
            auto left=u,right=u;
            const double eps=1e-6;
            left[j]-=eps;right[j]+=eps;
            const auto l=fluid_detail::fixed_ale_flow<false>(d,left);
            const auto r=fluid_detail::fixed_ale_flow<false>(d,right);
            for(int i=0;i<16;++i)
                check(a.tangent[Tet4Flow::matrix(i,j)],(r.residual[i]-l.residual[i])/(2*eps),1e-8);
        }
    }
    RcrOutlet o{2,2.,4.,.5,3.,4.};
    RcrStage s(o,4.,.1);
    const double q=.3,p=s.offset+q*s.total_impedance,pc=s.capacitor_pressure(p);
    check(pc+2*q,p,1e-13);
    check(.5*(pc-4)/.1,q-(pc-3)/4,1e-13);
    s.use_endpoint(o,4.,.1,.1,.7);
    const double pe=s.offset+s.total_impedance*q;
    check(pe-s.capacitor_pressure(pe),2*(.1+(q-.1)/.7),1e-13);
    FsiFlowRate profile;
    profile.circular=true;
    profile.radius=.5;
    profile.period=1;
    profile.samples={{0.,0.},{.5,2.},{1.,0.}};
    FluidBoundary inlet;
    inlet.ramp_time=.5;
    check(flow_scale(inlet,profile,.25),.5,1e-13);
    check(inlet_profile(profile,{0,.25,0},{1,0,0}),.75,1e-13);
    std::cout<<"fixed ALE, backflow, RCR and waveform max scaled error "<<error<<'\n';
}
