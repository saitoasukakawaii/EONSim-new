#include "partition_probe.hpp"
#include "flux_audit.hpp"
#include "eonsim/valve/distributed.hpp"
#include <petscsys.h>
#include <cmath>
#include <iostream>

namespace {
using namespace eonsim::valve;
void compare(MPI_Comm comm,Case mode,int steps,bool linear=false) {
    int rank=0,ranks=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&ranks);
    Parameters p;
    p.model=mode;
    p.sectors=6;
    p.bdf2=true;
    p.metric_dt=.125;
    p.multiplier=true;
    p.linear_multiplier=linear;
    if(linear) p.gap_resolution=4;
    p.closing_bias=.05;
    p.normal=300;
    if(mode==Case::single) p.quadrature=2;
    std::vector<State> reference;
    std::vector<Diagnostics> expected;
    eonsim::collective::local_stage(comm,"serial valve oracle",[&]{
        if(rank) return;
        solve(p,steps,[&](int,const Anatomy&,const State& s,const Diagnostics& d){
            reference.push_back(s);
            expected.push_back(d);
        });
    });
    double difference=0, face_error=0, audit_error=0;
    int seen=0,pairs=0;
    const auto stats=solve_distributed(comm,p,steps,[&](int k,const Anatomy& m,const State& s,const Diagnostics& d) {
        const auto& r=reference.at(k-1);
        const auto& e=expected.at(k-1);
        if(++seen!=k || r.time!=s.time || d.contact.pairs!=e.contact.pairs || d.contact.active!=e.contact.active ||
           d.residual>=1.e-9 || std::abs(d.flow_in-d.flow_out-d.mesh_flux)>1.e-7 ||
           std::abs(d.ib.flux)>1.e-8 || d.min_volume_ratio<.9 || s.velocity.size()!=m.grid.size())
            throw std::runtime_error("parallel valve history, contact or conservation");
        pairs=std::max(pairs,d.contact.interfaces());
        if(std::abs(d.ib.constraint_power-d.ib.moment_power)>1.e-8 ||
           d.ib.moment_power<0. || (linear && k==8 && !(d.ib.moment_power>0.)))
            throw std::runtime_error("invalid multiplier work or moment stabilization");
        if(p.quadrature==0) {
            Points grid=m.grid;
            for(std::size_t i=0;i<grid.size();++i)
                for(int c=0;c<3;++c) grid[i][c]+=s.displacement[i][c];
            const auto a=audit_flux(grid,m.fluid,s.velocity,s.x,m.faces,s.v);
            audit_error=std::max({audit_error,std::abs(a.flux-d.ib.flux),
                                  std::abs(a.abs_flux-d.ib.abs_flux),std::abs(a.area-d.ib.area)});
            double frame_peak=0.;
            for(double q:a.face_flux) frame_peak=std::max(frame_peak,std::abs(q));
            face_error=std::max(face_error,frame_peak);
            audit_error=std::max({audit_error,std::abs(a.max_linear_moment-d.ib.max_linear_moment()),
                                  std::abs(frame_peak-d.ib.max_face_flux())});
            if(audit_error>1.e-11 || face_error>1.e-9)
                throw std::runtime_error("valve: independent surface integral or face constraint");
        }
        auto scalar=[&](double v,double w) {
            const double error=std::abs(v-w)/(1+std::abs(w));
            if(!std::isfinite(error) || error>2.e-7) throw std::runtime_error("distributed/dense discrepancy");
            difference=std::max(difference,error);
        };
        auto points=[&](const Points& a,const Points& b){
            if(a.size()!=b.size()) throw std::runtime_error("valve point count");
            for(std::size_t i=0;i<a.size();++i) for(int c=0;c<3;++c) scalar(a[i][c],b[i][c]);
        };
        points(s.x,r.x); points(s.v,r.v);
        points(s.velocity,r.velocity); points(s.displacement,r.displacement);
        if(s.pressure.size()!=r.pressure.size()) throw std::runtime_error("valve pressure count");
        for(std::size_t i=0;i<s.pressure.size();++i) scalar(s.pressure[i],r.pressure[i]);
        if(linear) {
            const auto check_flow=[&](const SurfaceFlow& a,const SurfaceFlow& b){
                if(!(a.area>0 && a.absolute+1.e-13>=std::abs(a.net)))
                    throw std::runtime_error("inconsistent gap control surface");
                scalar(a.area,b.area); scalar(a.net,b.net); scalar(a.absolute,b.absolute);
            };
            check_flow(d.gaps.outer,e.gaps.outer);
            check_flow(d.gaps.center,e.gaps.center);
        }
        scalar(d.ib.abs_flux,e.ib.abs_flux); scalar(d.ib.slip,e.ib.slip);
        scalar(d.ib.constraint_power,e.ib.constraint_power);
        scalar(d.ib.moment_power,e.ib.moment_power);
        scalar(d.ib.power,e.ib.power); scalar(d.ib.area,e.ib.area);
        scalar(d.contact.penetration,e.contact.penetration);
        scalar(d.contact.energy,e.contact.energy); scalar(d.energy,e.energy);
        scalar(d.flow_in,e.flow_in); scalar(d.flow_out,e.flow_out);
        scalar(d.mesh_flux,e.mesh_flux); scalar(d.volume_rate,e.volume_rate);
    });
    int total=0;
    MPI_Allreduce(&stats.owned,&total,1,MPI_INT,MPI_SUM,comm);
    eonsim::collective::local_stage(comm,"verify valve ownership",[&]{
        if(stats.frames!=steps || total!=stats.global || stats.linear_iterations<=0 || stats.graph_builds<1 ||
           (ranks>1 && (stats.owned>=total || stats.local_nodes>=int(anatomy(p).grid.size()))))
            throw std::runtime_error("invalid distributed valve layout");
        if(rank) return;
        if(seen!=steps || (mode==Case::root && (pairs!=3 || expected.back().contact.active)))
            throw std::runtime_error("incomplete valve cycle");
        std::cout<<"mode="<<int(mode)<<" linear="<<linear<<" ranks="<<ranks<<" dofs="<<total<<" max_scaled_error="
                 <<difference<<" KSP_iterations="<<stats.linear_iterations<<" graph_builds="
                 <<stats.graph_builds<<" audit="<<audit_error<<" face_net="<<face_error
                 <<" true_relative="<<stats.worst_linear_relative_residual<<'\n';
    });
}
void check_output(MPI_Comm comm) {
    Parameters p;
    p.model=Case::single;
    p.sectors=6;
    int rank=0;
    MPI_Comm_rank(comm,&rank);
    for(int stride:{0,2}) {
        int seen=0,frames=0;
        Observer frame;
        if(!rank && stride) frame=[&](int k,const Anatomy&,const State&,const Diagnostics&){
            if(k!=++frames+1) throw std::runtime_error("incorrect valve frame cadence");
        };
        Monitor monitor;
        if(!rank) monitor=[&](int k,double t,const Diagnostics& d){
            if(++seen!=k || t!=k*p.dt || d.residual>=1.e-9)
                throw std::runtime_error("incorrect valve diagnostics");
        };
        auto stats=solve_distributed(comm,p,3,frame,stride,monitor);
        eonsim::collective::local_stage(comm,"verify valve output",[&]{
            if(stats.frames!=(stride?2:0) || (!rank && (seen!=3 || frames!=stats.frames)))
                throw std::runtime_error("incorrect valve frame count");
        });
    }
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    PetscPushErrorHandler(PetscReturnErrorHandler,nullptr);
    int rc=0;
    try {
        eonsim::valve::check_partition(PETSC_COMM_WORLD);
        check_output(PETSC_COMM_WORLD);
        compare(PETSC_COMM_WORLD,Case::single,2);
        compare(PETSC_COMM_WORLD,Case::root,48);
        compare(PETSC_COMM_WORLD,Case::root,36,true);
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        rc=1;
    }
    PetscPopErrorHandler();
    return PetscFinalize()?1:rc;
}
