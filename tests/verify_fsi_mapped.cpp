#include "../src/physics/fsi/mapped_element.hpp"
#include "../src/physics/fsi/rcr_coupling.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim;
using namespace eonsim::fsi_detail;

double error(double a,double b) {
    if(!std::isfinite(a)||!std::isfinite(b))throw std::runtime_error("Nonfinite comparison");
    return std::abs(a-b)/(1.+std::max(std::abs(a),std::abs(b)));
}

// Test against physical moments obtained only from outward boundary
// normals. An affine velocity has zero spatial Hessian even on warped
// isoparametric maps. A missing curvature correction produces a spurious
// viscous strong residual and fails the pressure-row first moment.
template<class T> void check_moments(const std::array<Point,T::nodes>& reference) {
    constexpr int n=T::nodes;
    using State=typename MappedFlow<T>::State;
    const auto& top=cell_topology3d(n);
    auto x=reference;
    for(int a=0;a<n;++a)for(int i=0;i<3;++i)x[a][i]+=.013*std::cos(2*a+.6*i);
    double volume=0.;
    Point first{};
    for(int f=0;f<top.faces;++f) {
        const int count=top.face_vertices[f];
        std::array<Point,4> face{};
        for(int a=0;a<count;++a)face[a]=x[top.face_nodes[f][a]];
        surface_rule<true>(count,face,[&](const auto& q) {
            Point y{};
            for(int a=0;a<count;++a)for(int i=0;i<3;++i)y[i]+=q.value[a]*face[a][i];
            const double flux=q.weight*volume_dot(y,q.area);
            volume+=flux/3.;
            for(int i=0;i<3;++i)first[i]+=flux*y[i]/4.;
        });
    }
    if(!(volume>0))throw std::runtime_error("Invalid independent surface integral");
    const VolumeMatrix A{{{.3,-.1,.2},{-.4,-.5,.08},{.1,.3,.2}}};
    const Point advection{.4,-.3,.13};
    double worst=0.;
    for(bool high:{false,true})for(bool vms:{false,true}) {
        MappedFlow<T> flow(reference,{1,0,0,0,1,0,0,0,1},1.,0.,high);
        const double rho=1.2,mu=.12,tau=.043;
        flow.fluid={rho,mu,.074,tau,true,.16};
        flow.vms=vms;
        flow.metric_dt=vms?.04:0.;
        // In VMS mode the exact strong residual vanishes. In the fixed
        // stabilization case its nonzero value is spatially constant.
        const Point m=vms?Point{}:Point{.25,-.34,.18};
        const Point dp=vms?Point{}:Point{-.21,.07,.09};
        const double constant=.73;
        State state{},r{};
        for(int a=0;a<n;++a) {
            flow.inverse_mesh_dt[a]=15.+a;
            state[7*a+3]=constant+volume_dot(dp,x[a]);
            for(int i=0;i<3;++i) {
                const double u=.37+volume_dot(A[i],x[a]),d=x[a][i]-reference[a][i];
                state[7*a+i]=u;state[7*a+4+i]=d;
                flow.old_velocity[a][i]=u-flow.fluid.dt*(m[i]/rho-volume_dot(A[i],advection));
                flow.old_mesh[a][i]=d-(u-advection[i])/flow.inverse_mesh_dt[a];
            }
        }
        mapped_flow_element<T>(flow,state,7,r.data(),nullptr);
        for(int i=0;i<7;++i) {
            double sum=0.;
            for(int a=0;a<n;++a)sum+=r[7*a+i];
            worst=std::max(worst,error(sum,i<3?volume*m[i]:0.));
        }
        for(int k=0;k<3;++k)for(int i=0;i<4;++i) {
            double moment=0.;
            for(int a=0;a<n;++a)moment+=x[a][k]*r[7*a+i];
            const double exact=i==3?volume*tau*(m[k]+dp[k]):
                m[i]*first[k]+volume*(mu*(A[i][k]+A[k][i])+rho*tau*(m[i]+dp[i])*advection[k])
                -(i==k?constant*volume+volume_dot(dp,first):0.);
            worst=std::max(worst,error(moment,exact));
        }
    }
    std::cout<<"nodes="<<n<<" affine_moments="<<worst<<'\n';
    if(worst>2.e-12)throw std::runtime_error("Affine physical FSI patch failed");
}

template<class T> void check_cell(const Rheology& law={}) {
    constexpr int n=T::nodes,d=7*n;
    using State=typename MappedFlow<T>::State;
    auto const& top=cell_topology3d(n);
    std::array<Point,n> x;
    for(int a=0;a<n;++a) {
        const auto& X=top.reference[a];
        x[a]={.9*X[0]+.07*X[1]+.11*X[1]*X[2],1.1*X[1]-.04*X[2]+.08*X[0]*X[2],
              .8*X[2]+.05*X[0]*X[1]+.08*X[0]};
    }
    const bool constant=law.model==ViscosityModel::constant;
    if(constant)check_moments<T>(x);
    MappedFlow<T> cell(x,{1,.1,0,.1,1.2,.05,0,.05,.9},1.,.7,false);
    cell.fluid={1.3,.07,.043,.03,true,.11,law.variable_ptr()};
    State state{},direction{};
    for(int i=0;i<d;++i) {
        state[i]=(i%7>=4?.012:.25)*std::sin(.39*(i+2));
        direction[i]=std::cos(.27*(i+1));
    }
    for(int a=0;a<n;++a) {
        cell.inverse_mesh_dt[a]=a%2?24.:16.;
        for(int k=0;k<3;++k) {
            cell.old_velocity[a][k]=.075*std::cos(a+k);
            cell.old_mesh[a][k]=.001*(a-k);
        }
    }
    double fd=0,act=0,parity=0,packet_columns=0.;
    double prism_error=0.;
    for(int mode=0;mode<(n==6||n==8?7:5);++mode) {
        cell.high_order=mode==0||mode==5;
        cell.fluid.tau=mode==6?0.:.03;
        cell.metric_dt=mode>=2&&mode!=6?.05:0.;
        cell.grad_div_dt=mode==3?.041:0.;
        cell.vms=mode==4||mode==5;
        cell.pressure=.92;
        cell.pressure_faces=mode?((1u<<top.faces)-1u)&~1u:0;
        cell.backflow_faces=mode?1u:0;
        cell.backflow=mode?.45:0.;
        if(mode==3)cell.prepare_elasticity({},.31);
        State r{},residual{},v{},cached{},packed{};
        std::array<double,d*d> j{},diff{};
        mapped_flow_element<T>(cell,state,7,r.data(),j.data());
        State pc_residual{};
        std::array<double,d*d> pc{};
        mapped_flow_preconditioner<T>(cell,state,7,pc_residual.data(),pc.data());
        mapped_flow_element<T>(cell,state,7,residual.data(),nullptr);
        mapped_flow_element<T>(cell,state,7,v.data(),nullptr,&direction);
        std::vector<MappedActionPoint<T>> cache(MappedActionPoint<T>::count(cell.high_order));
        prepare_mapped_action(cell,state,cache.data());
        apply_mapped_action(cell,state,7,cached.data(),direction,cache.data());
        std::vector<MappedActionPacket<T>> packets(MappedActionPacket<T>::count(cell.high_order));
        if(constant) {
            prepare_mapped_packets(cell,state,packets.data());
            apply_mapped_packets(cell,state,7,packed.data(),direction,packets.data());
        } else if(!mode) {
            bool rejected=false;
            try {prepare_mapped_packets(cell,state,packets.data());}
            catch(const std::invalid_argument&) {rejected=true;}
            if(!rejected)throw std::runtime_error("Constant-only mapped packets accepted variable viscosity");
        }
        if constexpr(n==6||n==8) {
            // The contiguous explicit kernel pairs test nodes. Compare every
            // entry with the strided contraction, including accumulation into
            // nonempty buffers and the untouched structural rows and columns.
            constexpr int pitch=10*n;
            std::array<double,pitch> shared;
            std::array<double,pitch*pitch> dense;
            shared.fill(.125);
            dense.fill(.125);
            mapped_flow_element<T>(cell,state,10,shared.data(),dense.data());
            for(int row=0;row<pitch;++row) {
                const int i=7*(row/10)+row%10;
                parity=std::max(parity,error(shared[row],.125+(row%10<7?r[i]:0.)));
                for(int col=0;col<pitch;++col) {
                    const int k=7*(col/10)+col%10;
                    const double expected=row%10<7&&col%10<7?j[d*i+k]:0.;
                    parity=std::max(parity,error(dense[pitch*row+col],.125+expected));
                }
            }
            if constexpr(n==6) {
                // The ten-component path uses the original scalar sampling
                // law, including the full 3x3 physical Hessians.
                shared.fill(0.);
                dense.fill(0.);
                mapped_flow_element<T>(cell,state,10,shared.data(),dense.data());
                for(int i=0;i<d;++i) {
                    const int row=10*(i/7)+i%7;
                    prism_error=std::max(prism_error,error(shared[row],r[i]));
                    for(int k=0;k<d;++k)
                        prism_error=std::max(prism_error,error(dense[pitch*row+10*(k/7)+k%7],j[d*i+k]));
                }
            }
        }
        if constexpr(n==8)if(constant) {
            // Isolate the Q1 modes and map variations one column at a time.
            // Include the additive, strided output used by a coupled piston.
            static_assert(sizeof(MappedActionPacket<T>)<ActionLanes::width*sizeof(MappedActionPoint<T>));
            for(int col=0;col<d;++col) {
                State unit{};
                unit[col]=1.;
                std::array<double,10*n> y;
                y.fill(.125);
                apply_mapped_packets(cell,state,10,y.data(),unit,packets.data());
                for(int a=0;a<n;++a)for(int row=0;row<10;++row) {
                    const double expected=row<7?j[d*(7*a+row)+col]:0.;
                    packet_columns=std::max(packet_columns,error(y[10*a+row],.125+expected));
                }
            }
        }
        mapped_flow_difference<T>(cell,state,7,diff.data());
        for(int i=0;i<d;++i) {
            double product=0;
            for(int k=0;k<d;++k) {
                product+=j[d*i+k]*direction[k];
                const double expected=i%7<4&&k%7>=4?0.:j[d*i+k];
                parity=std::max(parity,error(expected,pc[d*i+k]));
                fd=std::max(fd,error(j[d*i+k],diff[d*i+k]));
            }
            act=std::max(act,error(product,v[i]));
            act=std::max(act,error(product,cached[i]));
            if(constant)act=std::max(act,error(product,packed[i]));
            parity=std::max(parity,error(r[i],residual[i]));
            parity=std::max(parity,error(r[i],pc_residual[i]));
        }
        if(!mode) {
            // Independent existing physical-gradient and viscous-operator implementation.
            auto current=x;
            std::array<Point,n> w{};
            std::array<double,4*n> u{},old{};
            for(int a=0;a<n;++a) {
                for(int k=0;k<3;++k) {
                    current[a][k]+=state[7*a+4+k];
                    w[a][k]=(state[7*a+4+k]-cell.old_mesh[a][k])*cell.inverse_mesh_dt[a];
                    old[4*a+k]=cell.old_velocity[a][k];
                }
                std::copy_n(state.data()+7*a,4,u.data()+4*a);
            }
            const auto ref=volume_fluid_element<T>(make_volume_geometry<T>(current),cell.fluid,u,old,w,true);
            for(int i=0;i<4*n;++i) {
                const int row=7*(i/4)+i%4;
                parity=std::max(parity,error(ref.residual[i],r[row]));
                for(int k=0;k<4*n;++k)
                    parity=std::max(parity,error(ref.tangent[i*4*n+k],j[d*row+7*(k/4)+k%4]));
            }
        }
    }
    std::cout<<"nodes="<<n<<" all_columns="<<fd<<" action="<<act<<" fixed_geometry="<<parity<<'\n';
    if constexpr(n==8)std::cout<<"hex8_tensor_columns="<<packet_columns<<'\n';
    if constexpr(n==6) {
        std::cout<<"prism6_packed_assembly="<<prism_error<<'\n';
        if(!(prism_error<2.e-14))throw std::runtime_error("Prism6 packed assembly changed the scalar law");
    }
    if(!(fd<2.e-7&&act<3.e-12&&parity<3.e-12&&packet_columns<3.e-12))
        throw std::runtime_error("Mapped ALE derivative mismatch");
    State invalid{},out{};
    for(int a=0;a<n;++a) invalid[7*a+4]=-2.*x[a][0];
    try { mapped_flow_element<T>(cell,invalid,7,out.data(),nullptr); }
    catch(const StepRejected&){return;}
    throw std::runtime_error("Inverted mapped trial accepted");
}

void check_quad() {
    constexpr int nc=7;
    PlanarOutletQuad face{{0,1,2,3},{{{0.,0.},{2.,0.},{1.6,1.},{0.,1.}}}};
    std::vector<double> state(4*nc);
    for(int i=0;i<4*nc;++i)state[i]=.07*std::sin(.53*(i+1));
    double worst=0;
    for(int axis=0;axis<3;++axis) {
        const auto g=face.geometry(state,nc,axis);
        for(int a=0;a<4;++a)for(int b=0;b<4;++b)for(int t=0;t<2;++t) {
            const int col=b*nc+4+(axis+1+t)%3;
            auto x=state;x[col]+=1.e-6;
            const double p=face.geometry(x,nc,axis).weight[a];
            x[col]-=2.e-6;
            worst=std::max(worst,error(g.gradient[a][b][t],(p-face.geometry(x,nc,axis).weight[a])/2.e-6));
        }
    }
    if(worst>2.e-9)throw std::runtime_error("Quad4 RCR moment tangent mismatch");
    std::cout<<"moving_quad_rcr="<<worst<<'\n';
}
}
int main() {
    try {
        check_cell<eonsim::Prism6Topology>();
        check_cell<eonsim::Hex8Topology>();
        check_cell<eonsim::Pyramid5Topology>();
        const Rheology cy{ViscosityModel::carreau_yasuda,.17,.07,3.,.644,.392};
        const Rheology casson{ViscosityModel::casson,0,0,0,0,0,.27,.08,.05};
        for(const auto& law:{cy,casson}) {
            std::cout<<"variable_viscosity_model="<<int(law.model)<<'\n';
            check_cell<Prism6Topology>(law);
            check_cell<Hex8Topology>(law);
            check_cell<Pyramid5Topology>(law);
        }
        check_quad();
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
