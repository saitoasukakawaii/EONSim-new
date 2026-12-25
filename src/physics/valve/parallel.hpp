#pragma once
#include "partition.hpp"
#include "eonsim/valve/solve.hpp"
#include <map>

namespace eonsim::valve::detail {

using Values=std::vector<double>;
using Rows=std::vector<std::map<int,double>>;
enum Field {fluid,pressure,mesh,wall,leaflet,traction};
struct Unknown {
    int key=-1,owner=-1;
    Field field=fluid;
};

// The physics kernel operates in compact local order. All PETSc numbering,
// scatters and collectives live in the MPI driver. Only output gathers state.
struct Parallel {
    int rank=0,size=1;
    Partition part;
    virtual ~Parallel()=default;
    virtual void layout(const std::vector<Unknown>& dofs)=0;
    virtual void trial(const std::function<void()>& local)=0;
    virtual std::vector<unsigned char> select(const std::vector<int>& ids)=0;
    virtual double minimum_step(double local)=0;
    virtual GapFlux measure_gaps(const Anatomy&,const State&,int)=0;
    virtual void finish(const Values& local, Diagnostics& d)=0;
    virtual Values correct(const Rows& K)=0;
};
State integrate(const Parameters&,int,const Observer&,Parallel*);
} // namespace eonsim::valve::detail
