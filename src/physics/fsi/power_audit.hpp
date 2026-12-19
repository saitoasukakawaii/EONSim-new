#pragma once
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>

namespace eonsim::fsi_detail {
// One entry per component visit, in production accumulation order. For an
// outlet the entity is its reduced pressure DOF and only the fluid operand exists.
struct PowerOperands {
    std::int64_t entity,node;
    int component;
    bool outlet;
    double velocity,fluid_residual,solid_residual;
};

struct PowerSum {
    double sum=0,correction=0;
    void add(double x) {
        const double total=sum+x;
        correction+=std::abs(sum)>=std::abs(x)?(sum-total)+x:(x-total)+sum;
        sum=total;
    }
    double value() const { return sum+correction; }
};

inline void write_power_audit(const std::filesystem::path& prefix,int step,double time,
    double dt,double evaluation_time,int rank,int ranks,const std::vector<PowerOperands>& operands,
    const double (&local)[4],const double (&global)[4]) {
    if(!prefix.parent_path().empty()) std::filesystem::create_directories(prefix.parent_path());
    const auto open=[&](const char* suffix) {
        auto path=prefix;
        path+=suffix;
        std::ofstream out;
        out.exceptions(std::ios::failbit|std::ios::badbit);
        out.open(path);
        out<<std::setprecision(std::numeric_limits<double>::max_digits10);
        return out;
    };
    auto terms=open("_terms.csv");
    terms<<"source,entity,node,component,velocity,fluid_residual,fluid_term,solid_residual,solid_term\n";
    PowerSum sums[2],magnitudes[2];
    std::size_t counts[2]{};
    for(const auto& p:operands) {
        const double fluid=-p.fluid_residual*p.velocity;
        terms<<(p.outlet?"outlet":"cell")<<','<<p.entity<<','<<p.node<<','<<p.component<<','
             <<p.velocity<<','<<p.fluid_residual<<','<<fluid<<',';
        sums[0].add(fluid);
        magnitudes[0].add(std::abs(fluid));
        ++counts[0];
        if(p.outlet) terms<<',';
        else {
            const double solid=p.solid_residual*p.velocity;
            terms<<p.solid_residual<<','<<solid;
            sums[1].add(solid);
            magnitudes[1].add(std::abs(solid));
            ++counts[1];
        }
        terms<<'\n';
    }
    terms.close();
    auto summary=open("_sums.csv");
    summary<<"step,time,accepted_dt,evaluation_time,rank,ranks,side,count,local_fp64,local_compensated,abs_sum,mpi_fp64,mpi_net_fp64\n";
    for(int side=0;side<2;++side)
        summary<<step<<','<<time<<','<<dt<<','<<evaluation_time<<','<<rank<<','<<ranks<<','
               <<(side==0?"fluid":"solid")<<','<<counts[side]<<','<<local[2+side]<<','
               <<sums[side].value()<<','<<magnitudes[side].value()<<','<<global[2+side]<<','
               <<global[3]-global[2]<<'\n';
    summary.close();
}
} // namespace eonsim::fsi_detail
