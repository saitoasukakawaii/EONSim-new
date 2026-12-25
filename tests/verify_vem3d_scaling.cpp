/** Distributed sliding blocks. Report the slowest rank, never a sum of
 * per-rank wall times. No global mesh reader or file output in the timer. */
#include "../benchmarks/vem3d/blocks.hpp"
#include "../src/core/collective_stage.hpp"
#include <cmath>
#include <iomanip>
#include <limits>
#include <iostream>
#include <algorithm>
#if defined(__linux__)
#include <sys/resource.h>
#endif

using namespace eonsim;
using namespace eonsim::vem3d;

namespace {
void benchmark(MPI_Comm comm,int nx,int ny,int nz,int steps) {
    int rank,size,node_rank,nodes,node_size;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    MPI_Comm shared;
    collective::check(comm,MPI_Comm_split_type(comm,MPI_COMM_TYPE_SHARED,rank,MPI_INFO_NULL,&shared));
    collective::check(comm,MPI_Comm_rank(shared,&node_rank));
    collective::check(comm,MPI_Comm_size(shared,&node_size));
    collective::check(comm,MPI_Comm_free(&shared));
    int leader=node_rank==0;
    collective::check(comm,MPI_Allreduce(&leader,&nodes,1,MPI_INT,MPI_SUM,comm));

    collective::check(comm,MPI_Barrier(comm));
    const double start=MPI_Wtime();
    auto problem=blocks(comm,nx,ny,nz,steps);
    const auto& p=problem.mesh;
    const double ready=MPI_Wtime();
    long long newton=0,linear=0;
    double max_residual=0,dissipated=0,peak=0,peak_friction=0;
    auto last=solve(comm,problem,[&](const Step& s) {
        newton+=s.iterations;
        linear+=s.linear_iterations;
        max_residual=std::max(max_residual,s.residual);
        peak=std::max(peak,s.contact_force);
        peak_friction=std::max(peak_friction,s.friction_force);
        dissipated+=s.friction_dissipation;
    });
    const double end=MPI_Wtime();
    double local[4]={ready-start,end-ready,end-start,0},maxima[4];
#if defined(__linux__)
    rusage usage{};
    if(!getrusage(RUSAGE_SELF,&usage)) local[3]=usage.ru_maxrss/1024.;
#endif
    collective::check(comm,MPI_Allreduce(local,maxima,4,MPI_DOUBLE,MPI_MAX,comm));
    const auto owned=p.layout.owned/3;
    const long long cells=static_cast<long long>(p.cells.size());
    long long work[]={cells,owned,static_cast<long long>(p.nodes.size())-owned,
                      static_cast<long long>(p.contacts.size()),!p.contacts.empty(),node_size};
    long long counts[6],low[6],high[6];
    collective::check(comm,MPI_Allreduce(work,counts,6,MPI_LONG_LONG_INT,MPI_SUM,comm));
    collective::check(comm,MPI_Allreduce(work,low,6,MPI_LONG_LONG_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(work,high,6,MPI_LONG_LONG_INT,MPI_MAX,comm));
    double partial[7]={},balance[7];
    for(PetscInt i=0;i<owned;++i) {
        const auto& node=p.nodes[i];
        partial[0]+=node.mass;
        for(int k=0;k<3;++k) {
            partial[1+k]+=node.mass*(last.velocity[3*i+k]-node.velocity[k]);
            partial[4+k]+=last.contact[3*i+k];
        }
    }
    collective::check(comm,MPI_Allreduce(partial,balance,7,MPI_DOUBLE,MPI_SUM,comm));
    const double dp=std::hypot(balance[1],balance[2],balance[3]);
    const double df=std::hypot(balance[4],balance[5],balance[6]);
    if(counts[0]!=2LL*nx*ny*nz||counts[1]*3!=p.layout.global||counts[3]!=1LL*nx*ny||
       !low[0]||last.index!=steps||balance[0]!=counts[0]||!(dp<counts[0]*1e-10&&df<peak*1e-10&&peak>0&&
       peak_friction>0&&dissipated>0&&last.min_j>0&&linear>0))
        throw std::runtime_error("VEM3D benchmark failed coverage, mass, momentum or contact checks");
    if(rank==0)
        std::cout<<std::setprecision(16)<<"VEM3D_SCALE {\"ranks\":"<<size<<",\"nodes\":"<<nodes
            <<",\"min_node_ranks\":"<<low[5]<<",\"max_node_ranks\":"<<high[5]
            <<",\"nx\":"<<nx<<",\"ny\":"<<ny<<",\"nz\":"<<nz<<",\"steps\":"<<last.index
            <<",\"cells\":"<<counts[0]<<",\"min_cells\":"<<low[0]<<",\"max_cells\":"<<high[0]
            <<",\"min_owned\":"<<low[1]<<",\"max_owned\":"<<high[1]<<",\"max_rank_ghosts\":"<<high[2]
            <<",\"contact_ranks\":"<<counts[4]<<",\"max_rank_candidates\":"<<high[3]
            <<",\"dofs\":"<<p.layout.global<<",\"ghosts\":"<<counts[2]<<",\"candidates\":"<<counts[3]
            <<",\"mesh_s\":"<<maxima[0]<<",\"solve_s\":"<<maxima[1]<<",\"total_s\":"<<maxima[2]
            <<",\"rank_peak_mib\":"<<maxima[3]<<",\"newton\":"<<newton<<",\"krylov\":"<<linear
            <<",\"max_residual\":"<<max_residual<<",\"min_j\":"<<last.min_j<<",\"peak_N\":"<<peak
            <<",\"friction_N\":"<<last.friction_force<<",\"peak_friction_N\":"<<peak_friction
            <<",\"loss_J\":"<<dissipated
            <<",\"strain_J\":"<<last.strain<<",\"kinetic_J\":"<<last.kinetic
            <<",\"net_force_N\":"<<df<<",\"delta_p_Ns\":"<<dp<<"}\n";
}
}

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int status=0;
    try {
        PetscInt dims[]={4,4,2,3};
        const char* names[]={"-nx","-ny","-nz","-steps"};
        for(int i=0;i<4;++i) {
            EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,names[i],&dims[i],nullptr));
            if(dims[i]<=0||dims[i]>=std::numeric_limits<int>::max())
                throw std::runtime_error("Invalid block dimension or step count");
        }
        benchmark(PETSC_COMM_WORLD,dims[0],dims[1],dims[2],dims[3]);
    } catch(const std::exception& error) {
        std::cerr<<"VEM3D benchmark: "<<error.what()<<'\n';
        status=1;
    }
    if(PetscFinalize()) status=1;
    return status;
}
