/** Single-core action and explicit Prism6/Hex8 assembly on a warped ALE cell.
 * The streaming trial walks
 * distinct copies of the same frozen state to isolate coefficient traffic.
 * No mesh gather, MPI insertion, interface projection or solver time.
 * Report within-process medians, never used as an acceptance threshold.
 */
#include "../../src/physics/fsi/mapped_element.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
using namespace eonsim;
using namespace eonsim::fsi_detail;
constexpr int trials=7,iterations=30000;

template<class T,int Copies=1,bool High=false> void benchmark(bool thin=false) {
    constexpr int n=T::nodes,d=7*n;
    constexpr int steps=Copies>1?Copies:(High?iterations/8:iterations);
    using State=typename MappedFlow<T>::State;
    std::array<Point,n> x{};
    for(int a=0;a<n;++a) {
        const auto& p=cell_topology3d(n).reference[a];
        x[a]={.1*p[0]+.003*p[1]*p[2],.08*p[1]+.002*p[0]*p[2],.07*p[2]+.003*p[1]*p[0]};
        if(thin)x[a][2]*=.025;
    }
    MappedFlow<T> cell(x,{1,0,0,0,1,0,0,0,1},1.,0.,High);
    cell.fluid={1.,.04,.002,0.,true,0.};
    cell.metric_dt=.002;cell.vms=true;
    cell.inverse_mesh_dt.fill(500.);
    State state{};
    for(int i=0;i<d;++i)state[i]=(i%7>=4?.0001:.014)*std::sin(.39*(i+2));
    const auto points=MappedActionPoint<T>::count(High),blocks=MappedActionPacket<T>::count(High);
    std::vector<MappedActionPoint<T>> cache(Copies*points);
    std::vector<MappedActionPacket<T>> packets(Copies*blocks);
    prepare_mapped_action(cell,state,cache.data());
    prepare_mapped_packets(cell,state,packets.data());
    for(int c=1;c<Copies;++c) {
        std::copy_n(cache.data(),points,cache.data()+c*points);
        std::copy_n(packets.data(),blocks,packets.data()+c*blocks);
    }
    const auto apply=[&](int mode,int c) {
        State result{};
        if(mode)apply_mapped_packets(cell,state,7,result.data(),state,packets.data()+c*blocks);
        else apply_mapped_action(cell,state,7,result.data(),state,cache.data()+c*points);
        return result;
    };
    const auto a=apply(0,0),b=apply(1,Copies-1);
    for(int i=0;i<d;++i)if(!(std::abs(a[i]-b[i])<3.e-12*(1.+std::abs(a[i]))))
        throw std::runtime_error("Inconsistent matrix-free actions");
    std::array<std::array<double,trials>,2> samples{};
    std::array<double,2> checksum{};
    for(int trial=-1;trial<trials;++trial)for(int turn=0;turn<2;++turn) {
        const int mode=(trial+1+turn)%2;
        double sum=0.;
        const auto start=std::chrono::steady_clock::now();
        for(int i=0;i<steps;++i)sum+=apply(mode,Copies==1?0:i)[i%d];
        const auto elapsed=std::chrono::steady_clock::now()-start;
        checksum[mode]+=sum;
        if(trial>=0)samples[mode][trial]=std::chrono::duration<double,std::nano>(elapsed).count()/steps;
    }
    for(auto& sample:samples)std::sort(sample.begin(),sample.end());
    const double scalar=samples[0][trials/2],simd=samples[1][trials/2];
    std::cout<<"nodes="<<n<<" scalar_ns="<<scalar<<" simd_ns="<<simd<<" speedup="<<scalar/simd
             <<" scalar_bytes="<<sizeof(cache[0])*points<<" simd_bytes="<<sizeof(packets[0])*blocks
             <<" sum_scalar="<<checksum[0]<<" sum_simd="<<checksum[1]
             <<" points="<<points<<" copies="<<Copies<<'\n';
    if constexpr((n==8||n==6)&&Copies==1&&!High) {
        // Include local buffer clearing and all physical and ALE rows,
        // but exclude global sparse insertion and the Krylov solve.
        constexpr int assemblies=2000;
        std::array<double,trials> times{};
        double check=0.;
        for(int trial=-1;trial<trials;++trial) {
            const auto start=std::chrono::steady_clock::now();
            for(int i=0;i<assemblies;++i) {
                State residual{};
                std::array<double,d*d> tangent{};
                mapped_flow_element<T>(cell,state,7,residual.data(),tangent.data());
                check+=tangent[(i*37)%(d*d)]+residual[i%d];
            }
            const auto elapsed=std::chrono::steady_clock::now()-start;
            if(trial>=0)times[trial]=std::chrono::duration<double,std::nano>(elapsed).count()/assemblies;
        }
        std::sort(times.begin(),times.end());
        std::cout<<(n==6?"prism6":"hex8")<<"_assembly_ns="<<times[trials/2]
                 <<" sum_assembly="<<check<<" thin="<<thin<<'\n';
    }
}
} // namespace

int main(int argc,char** argv) {
    if(argc==2&&std::string_view(argv[1])=="--prism") {
        benchmark<Prism6Topology>();
        benchmark<Prism6Topology>(true);
        return 0;
    }
    if(argc!=1)return 2;
    benchmark<Prism6Topology>();
    benchmark<Hex8Topology>();
    benchmark<Pyramid5Topology>();
    benchmark<Hex8Topology,8192>();
    benchmark<Hex8Topology,1,true>();
}
