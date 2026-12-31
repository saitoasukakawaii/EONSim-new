#include "../src/physics/fsi/gpu_volume.hpp"
#include "eonsim/time_step.hpp"
#include "../src/physics/fsi/mapped_element.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

namespace {
using namespace eonsim;
using namespace eonsim::fsi_detail;
void require(bool ok,const char* reason) {
    if(!ok) throw std::runtime_error(reason);
}

void verify_mapped(bool high) {
    const int kinds[]={8,5,6,8,6,5,6,5,8,6,5,8,8,5,6};
    std::array<std::size_t,9> count{};
    for(auto n:kinds)++count[n];
    GpuVolumeBatch batch(0,0,count,high);
    double worst=0.;
    // Recreate deterministic warped cells for both packing and CPU comparison.
    const auto visit=[&](auto work) {
        int index=0;
        for(int n:kinds)on_mapped_volume(n,[&](auto tag) {
            using T=decltype(tag);
            const auto& corners=cell_topology3d(n).reference;
            std::array<Point,T::nodes> x;
            for(int a=0;a<n;++a) {
                const auto& p=corners[a];
                x[a]={p[0]+.12*p[1]*p[2],.9*p[1]+.04*p[0]*p[2],1.1*p[2]+.06*p[0]*p[1]};
            }
            MappedFlow<T> flow(x,{1.,0.,0.,0.,1.,0.,0.,0.,1.},.7,.45,high);
            flow.fluid={1.05,.04,.03,.008,true,.012};
            flow.vms=index%3==2;
            flow.metric_dt=index%3?.027:0.;
            flow.grad_div_dt=index%3==1?.035:0.;
            flow.pressure=.91;flow.pressure_faces=2;
            flow.backflow=.45;flow.backflow_faces=1;
            if(index%2)flow.prepare_elasticity({},.3);
            typename MappedFlow<T>::State state;
            for(int a=0;a<n;++a) {
                flow.inverse_mesh_dt[a]=20.+a;
                for(int i=0;i<7;++i)state[7*a+i]=(i>=4?.004:.15)*std::sin(.39*(7*a+i+index));
                for(int i=0;i<3;++i) {
                    flow.old_velocity[a][i]=.04*std::cos(a+i);
                    flow.old_mesh[a][i]=.001*(a-i);
                }
            }
            work(index++,flow,state);
        });
    };
    for(int slot=0;slot<2;++slot) {
        batch.begin(slot);
        visit([&](int index,const auto& flow,const auto& state) {
            if(!index) {
                auto inverted=state;
                for(std::size_t i=0;i<inverted.size()/7;++i)
                    inverted[7*i+4]=-2.*flow.reference.coordinates[i][0];
                bool rejected=false;
                try {batch.push(slot,flow,inverted);}catch(const StepRejected&){rejected=true;}
                require(rejected,"Inverted mapped geometry reached CUDA");
            }
            batch.push(slot,flow,state);
        });
        GpuVolumeCounters totals;
        require(batch.submit(slot,slot==1,&totals)==std::size(kinds)&&totals.mapped==std::size(kinds)
                &&totals.launches==1&&totals.upload&&totals.download,"Incomplete mapped CUDA submission");
    }
    batch.wait(1);batch.wait(0);
    visit([&](int index,const auto& flow,const auto& state) {
        const int stride=index%2?10:7;
        const int d=stride*int(state.size()/7);
        for(int slot=0;slot<2;++slot) {
            auto result=batch.result(slot,index,true);
            std::vector<double> ref(d),jac(d*d),r(d),j(d*d);
            mapped_flow_element(flow,state,stride,ref.data(),slot?jac.data():nullptr);
            finish_mapped_volume(flow,state,stride,r.data(),slot?j.data():nullptr,
                                 result.mapped_residual,result.mapped_tangent);
            const auto compare=[&](double a,double b) {
                require(std::isfinite(a)&&std::isfinite(b),"Nonfinite mapped CUDA entry");
                worst=std::max(worst,std::abs(a-b)/(1.+std::abs(b)));
            };
            for(int i=0;i<d;++i)compare(r[i],ref[i]);
            for(int i=0;i<d*d;++i)compare(j[i],jac[i]);
        }
    });
    std::printf("gpu_mapped_probe cells=%zu high=%d all_entries=%.9g\n",std::size(kinds),int(high),worst);
    require(worst<5.e-12,"Mapped CUDA volume differs from CPU kernel");
}

void verify() {
    // Odd count and mixed coefficients exercise tail lanes and independent
    // time maps. The scalar and AD paths must produce the same residual.
    constexpr int count=137;
    const Tet4Topology::Nodal<Point> points{{{.1,.2,.3},{1.1,.1,.2},{.1,1.3,.4},{.3,.1,1.2}}};
    Tet4Vector::State<double> accepted{};
    for(int i=0;i<Tet4Vector::dofs;++i) accepted[i]=.002*std::sin(i);
    FsiStepMeshElasticity elastic(points,accepted,.32);
    FsiStepMeshHyperelastic nonlinear(points,accepted,.25,.5,.01);
    std::vector<FsiElementData> data;
    std::vector<Tet4Ale::State<double>> state(count);
    for(int k=0;k<count;++k) {
        auto& d=data.emplace_back(points);
        d.fluid={1.01+.001*k,.035,.04,.006,k%11!=0,.012};
        d.mesh_dt=.043;
        d.node_mesh_dt={.031,.047,.029,.053};
        if(k%4) d.regular_metric_dt=.038;
        if(k%4==2) d.svfsi_grad_div_dt=.045;
        if(k%4==3) { d.residual_vms=true; d.fluid.convection=true; }
        if(k%3==1) d.step_mesh_elasticity=&elastic;
        if(k%3==2) d.step_mesh_hyperelastic=&nonlinear;
        if(k%5==0) {
            d.inlet_pressure=1.1;
            d.inlet_faces.push_back({0,1,2});
            d.rcr_backflow_faces.push_back({0,2,3});
            d.backflow_stabilization=.48;
        }
        for(int i=0;i<Tet4Ale::dofs;++i)
            state[k][i]=(i%7>=4?.008:.25)*std::sin(.7*i+.25*k);
        for(int i=0;i<Tet4Flow::dofs;++i) d.previous_fluid[i]=.04*std::cos(i+.1*k);
        for(int a=0;a<4;++a) for(int i=0;i<3;++i)
            d.previous_mesh[a][i]=.001*std::sin(i-.2*k+a);
    }
    GpuVolumeBatch batch(0,count);
    const auto unavailable=[&](int slot) {
        try { (void)batch.result(slot,0); }
        catch(const std::logic_error&) { return true; }
        return false;
    };
    for(int slot=0;slot<2;++slot) {
        batch.begin(slot);
        for(int k=0;k<count;++k) batch.push(slot,data[k],state[k]);
        require(unavailable(slot),"Unsubmitted CUDA volume result was readable");
        require(batch.submit(slot,slot==1)==count,"Incomplete volume submission");
        require(unavailable(slot),"In-flight CUDA volume result was readable");
    }
    double residual=0.,jacobian=0.,direction=0.;
    const auto difference=[](double a,double b) {
        require(std::isfinite(a)&&std::isfinite(b),"Nonfinite assembled value");
        return std::abs(a-b)/(1.+std::abs(b));
    };
    batch.wait(1);
    batch.wait(0);
    for(int k=0;k<count;++k) {
        const auto& d=data[k];
        const auto& x=state[k];
        auto reference=fsi_element(d,x);
        FsiElementResult gpu;
        Tet4Ale::State<double> primal{};
        finish_volume(d,x,batch.result(0,k),primal,nullptr);
        finish_volume(d,x,batch.result(1,k),gpu.residual,&gpu.tangent);
        auto plus=x,minus=x;
        Tet4Ale::State<double> v{};
        constexpr double eps=2.e-7;
        for(int i=0;i<Tet4Ale::dofs;++i) {
            v[i]=std::cos(.31*i-.05*k);
            plus[i]+=eps*v[i];
            minus[i]-=eps*v[i];
        }
        const auto left=fsi_element_residual(d,minus),right=fsi_element_residual(d,plus);
        for(int i=0;i<Tet4Ale::dofs;++i) {
            residual=std::max({residual,difference(primal[i],reference.residual[i]),
                               difference(gpu.residual[i],reference.residual[i])});
            double action=0.;
            for(int j=0;j<Tet4Ale::dofs;++j) {
                const auto ix=Tet4Ale::matrix(i,j);
                jacobian=std::max(jacobian,difference(gpu.tangent[ix],reference.tangent[ix]));
                action+=gpu.tangent[ix]*v[j];
            }
            direction=std::max(direction,difference(action,(right[i]-left[i])/(2*eps)));
        }
    }
    std::printf("gpu_volume_probe cells=%d residual=%.9g jacobian=%.9g centered=%.9g\n",
                count,residual,jacobian,direction);
    require(residual<2.e-12&&jacobian<5.e-12&&direction<2.e-7,"GPU volume disagrees with CPU element");
    // Failures must retain StepRejected for invalid geometry, must not publish
    // a stale result, and must not poison independent slots on the next trial.
    auto bad=state[0];
    bad[Tet4Ale::dof(1,4)]=-2.;
    bool rejected=false;
    batch.begin(0);
    try { batch.push(0,data[0],bad); } catch(const StepRejected&) { rejected=true; }
    require(rejected,"Inverted element was not rejected");
    bad=state[2];
    bad[0]=std::numeric_limits<double>::quiet_NaN();
    batch.push(0,data[2],bad);
    batch.submit(0,true);
    rejected=false;
    try { batch.wait(0); } catch(const std::runtime_error&) { rejected=true; }
    require(rejected,"Nonfinite device output was accepted");
    batch.begin(0);
    batch.push(0,data[1],state[1]);
    batch.submit(0,false);
    batch.wait(0);
    require(batch.result(0,0).tangent==nullptr,"Old tangent leaked across batch reuse");
}
}

int main() {
    try { verify();verify_mapped(false);verify_mapped(true); }
    catch(const std::exception& error) {
        std::fprintf(stderr,"CUDA volume probe: %s\n",error.what());
        return 1;
    }
}
