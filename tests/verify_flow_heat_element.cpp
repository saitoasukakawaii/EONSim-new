#include "eonsim/flow_heat_element.hpp"
#include <iostream>
#include <limits>

namespace {
using namespace eonsim;

void check(double actual,double expected,const char* what) {
    if(!std::isfinite(actual) || std::abs(actual-expected)>3e-12*(1+std::abs(expected)))
        throw std::runtime_error(what);
}

// 线性温度和非均匀速度。用独立边界积分核对每个节点的体残量。
template<class T> void patch() {
    const auto& topology=cell_topology3d(T::nodes);
    std::array<Point,T::nodes> x{},u{};
    std::array<double,T::nodes> next{},previous{},flux{};
    constexpr Point grad{1.,-.4,.7};
    constexpr double capacity=2.4,k=.36,source=3.,dt=.25;
    for(int a=0;a<T::nodes;++a) {
        x[a]=topology.reference[a];
        u[a]={.6+x[a][1],-.2+.1*x[a][2],.3*x[a][0]};
        next[a]=4+volume_dot(grad,x[a]);
        previous[a]=next[a]-dt*(source/capacity-volume_dot(u[a],grad));
    }
    const auto geometry=make_volume_geometry<T>(x);
    for(int face=0;face<topology.faces;++face) {
        const auto rule=make_scalar3d_trace_quadrature(topology.reference,T::nodes,face);
        for(const auto& q:rule.points)for(int a=0;a<T::nodes;++a)
            flux[a]+=q.weight*q.value[a]*k*volume_dot(q.normal,grad);
    }
    const auto gal=flow_heat_element<T>(geometry,u,previous,capacity,k,source,dt,false);
    const auto supg=flow_heat_element<T>(geometry,u,previous,capacity,k,source,dt,true);
    double changed=0;
    for(int i=0;i<T::nodes;++i) {
        double plain=-gal.load[i],stable=-supg.load[i];
        for(int j=0;j<T::nodes;++j) {
            const auto ij=i*T::nodes+j;
            plain+=gal.matrix[ij]*next[j];
            stable+=supg.matrix[ij]*next[j];
            changed+=std::abs(gal.matrix[ij]-supg.matrix[ij]);
        }
        check(plain,flux[i],"Galerkin transient patch");
        check(stable,flux[i],"SUPG transient patch");
    }
    if(!(changed>1e-6))throw std::runtime_error("SUPG inactive");

    // 零速度稳态应退化成对称扩散矩阵，与历史场无关。
    u.fill(Point{});
    const auto history=previous;
    const auto lumped=flow_heat_element<T>(geometry,u,history,capacity,k,source,dt,true,true);
    previous.fill(std::numeric_limits<double>::quiet_NaN());
    const auto steady=flow_heat_element<T>(geometry,u,previous,capacity,k,source,0,true);
    double total=0;
    for(int i=0;i<T::nodes;++i) {
        total+=steady.load[i];
        const double diagonal=capacity*steady.load[i]/(source*dt);
        check(lumped.load[i]-steady.load[i],diagonal*history[i],"lumped history");
        double sum=0;
        for(int j=0;j<T::nodes;++j) {
            sum+=steady.matrix[i*T::nodes+j];
            check(lumped.matrix[i*T::nodes+j]-steady.matrix[i*T::nodes+j],i==j?diagonal:0.,"lumped capacity");
            check(steady.matrix[i*T::nodes+j],steady.matrix[j*T::nodes+i],"symmetric diffusion");
        }
        check(sum,0,"constant temperature");
    }
    check(total,source*geometry.volume,"source integral");
}

// x=r+g*s+a*s*t, y=s+b*t, z=t, det J=1。取 T=r*s，速度 e_x。
// 以 x 为测试函数，SUPG 增量为 tau 积分 (rho cp s - k ΔT)，
// 其中 ΔT = -2(g+a*z)(1+b²) + 4*a*b*s，含映射曲率项。
void warped_hex() {
    using T=Hex8Topology;
    constexpr double a=.3,b=-.25,g=.4,capacity=2.1,k=.7;
    const auto& ref=cell_topology3d(8).reference;
    std::array<Point,8> x{},u{};
    std::array<double,8> temperature{};
    for(int i=0;i<8;++i) {
        const auto [r,s,t]=ref[i];
        x[i]={r+g*s+a*s*t,s+b*t,t};
        u[i]={1,0,0};
        temperature[i]=r*s;
    }
    const auto geometry=make_volume_geometry<T>(x);
    const auto gal=flow_heat_element<T>(geometry,u,{},capacity,k,0,0,false);
    const auto supg=flow_heat_element<T>(geometry,u,{},capacity,k,0,0,true);
    double delta=0;
    for(int i=0;i<8;++i)for(int j=0;j<8;++j)
        delta+=x[i][0]*(supg.matrix[8*i+j]-gal.matrix[8*i+j])*temperature[j];
    const double tau=1/volume_inverse_time<T>(geometry,u[0],1.,k/capacity,true);
    check(delta,tau*(capacity/2+k*(2*(g+a/2)*(1+b*b)-2*a*b)),"warped Hex8 Laplacian");
}
} // namespace

int main() {
    try {
        patch<Tet4Topology>();
        patch<Pyramid5Topology>();
        patch<Prism6Topology>();
        patch<Hex8Topology>();
        warped_hex();
        std::cout<<"flow heat element checks passed\n";
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
