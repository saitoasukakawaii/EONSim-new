/** Real fixed scalar/elastic solves through the public configurable interface API. */
#include "eonsim/reference_interface.hpp"
#include "eonsim/config.hpp"
#include "eonsim/tet4.hpp"
#include "eonsim/quadrature.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace eonsim;
namespace {
void require(bool valid,const char* message){if(!valid)throw std::runtime_error(message);}
void report(MPI_Comm comm,const char* name,const ReferenceInterfaceResult& r,double error) {
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,comm);
    require(error<2e-10,"Reference interface patch differs from analytic solution");
    require(r.trace_jump<2e-12&&r.interface_residual<2e-9&&r.virtual_work_error<2e-11,"Reference interface continuity/equilibrium/work failed");
    EONSIM_PETSC(PetscPrintf(comm,"reference_case name=%s max_error=%.17g jump=%.17g equilibrium=%.17g work_error=%.17g energy=%.17g residual=%.17g remote_requests=%llu remote_donors=%llu\n",
        name,error,r.trace_jump,r.interface_residual,r.virtual_work_error,r.strain_energy,r.linear.true_residual,
        static_cast<unsigned long long>(r.search.remote_requests),static_cast<unsigned long long>(r.search.remote_donors)));
}
void verify(MPI_Comm comm) {
    char case_path[4096]{},partition_path[4096]{};
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-case",case_path,sizeof(case_path),nullptr));
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-partition",partition_path,sizeof(partition_path),nullptr));
    require(*case_path&&*partition_path,"Provide -case and -partition");
    PetscBool require_remote=PETSC_FALSE;EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-require_remote_donors",&require_remote,nullptr));
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    const auto config=read_config(case_path);const auto mesh=read_partition(partition_path,rank,ranks);
    ReferenceScalarOptions scalar;scalar.slave_tag=config.fsi.domains.fluid_interface;scalar.master_tag=config.fsi.domains.solid_interface;
    scalar.diffusivity={{10,2.},{20,5.}};scalar.solver.relative_tolerance=1e-12;scalar.solver.absolute_tolerance=1e-13;
    const auto exact=[](const Point& p){return 1.+(p[0]<=1?p[0]/2.:.5+(p[0]-1.)/5.)+2*p[1]-.5*p[2];};
    for(int tag:{1,3,4,5,6,12,13,14,15,16})scalar.dirichlet[tag]=exact;
    auto inspection=scalar;inspection.inspect=true;
    const auto plan=solve_reference_scalar(comm,mesh,inspection);
    require(plan.values.empty()&&plan.linear.values.empty()&&plan.independent_dofs>0&&plan.graph_nonzeros>0,"Native reference API inspection advanced or omitted the actual graph");
    const auto s=solve_reference_scalar(comm,mesh,scalar);double error=0;
    for(std::size_t n=0;n<mesh.owned_nodes;++n)error=std::max(error,std::abs(s.values[n]-exact(mesh.nodes[n].position)));
    report(comm,"layered_scalar",s,error);
    if(require_remote)require(ranks>1&&s.search.remote_donors>0&&s.search.remote_requests>0,"Parallel reference interface did not exercise remote donors/search");
    // A nonzero source and natural flux: u=x^2 is represented only approximately.
    // Its Galerkin solution is checked independently by energy and residual, while
    // the convergence driver compares the L2 error on successively refined meshes.
    auto loaded=scalar;loaded.diffusivity={{10,1.},{20,1.}};loaded.source={{10,[](const Point&){return -2.;}},{20,[](const Point&){return -2.;}}};
    loaded.dirichlet.clear();loaded.dirichlet[1]=[](const Point&){return 0.;};loaded.outward_flux[12]=[](const Point&){return 2.5;};
    const auto q=solve_reference_scalar(comm,mesh,loaded);double l2=0,h1=0,volume=0;
    for(const auto& cell:mesh.cells) {
        Tet4Topology::Nodal<Point> x{};for(int a=0;a<4;++a)x[a]=mesh.nodes[cell.nodes[a]].position;
        const auto geometry=tet4_geometry(x);Point gradient{};
        for(int a=0;a<4;++a)for(int d=0;d<3;++d)gradient[d]+=q.values[cell.nodes[a]]*geometry.gradients[a][d];
        for(const auto& quad:ErrorQuadrature::points) {
            Point p{};double value=0;
            for(int a=0;a<4;++a){value+=quad.shape[a]*q.values[cell.nodes[a]];for(int d=0;d<3;++d)p[d]+=quad.shape[a]*x[a][d];}
            const double weight=geometry.volume*quad.weight;
            l2+=weight*std::pow(value-p[0]*p[0],2);
            h1+=weight*(std::pow(gradient[0]-2*p[0],2)+gradient[1]*gradient[1]+gradient[2]*gradient[2]);
        }
        volume+=geometry.volume;
    }
    double norm[3]{l2,volume,h1};MPI_Allreduce(MPI_IN_PLACE,norm,3,MPI_DOUBLE,MPI_SUM,comm);
    require(q.trace_jump<2e-12&&q.interface_residual<2e-9&&q.virtual_work_error<2e-11,"Loaded scalar trace balances failed");
    EONSIM_PETSC(PetscPrintf(comm,"reference_case name=loaded_scalar l2=%.17g h1=%.17g jump=%.17g equilibrium=%.17g work_error=%.17g volume=%.17g\n",
        std::sqrt(norm[0]),std::sqrt(norm[2]),q.trace_jump,q.interface_residual,q.virtual_work_error,norm[1]));
    ReferenceElasticOptions elastic;elastic.slave_tag=scalar.slave_tag;elastic.master_tag=scalar.master_tag;
    elastic.materials={{10,{100.,.2,1.,false}},{20,{100.,.2,1.,false}}};elastic.solver=scalar.solver;
    const auto displacement=[](const Point& p){return Point{.02*p[0]+.01*p[1],-.003*p[1],.004*p[2]};};
    for(int tag:{1,3,4,5,6,12,13,14,15,16})elastic.dirichlet.push_back({tag,{0,1,2},displacement});
    const auto e=solve_reference_elastic(comm,mesh,elastic);error=0;
    for(std::size_t n=0;n<mesh.owned_nodes;++n){const auto u=displacement(mesh.nodes[n].position);for(int c=0;c<3;++c)error=std::max(error,std::abs(e.values[3*n+c]-u[c]));}
    report(comm,"affine_elastic",e,error);
    // Corrupt only one rank. Every participant must reject before entering a solve.
    int target=mesh.trace_projection.empty()?-1:rank;MPI_Allreduce(MPI_IN_PLACE,&target,1,MPI_INT,MPI_MAX,comm);
    auto bad=mesh;if(rank==target)bad.trace_projection.front().masters[0]=-1;
    bool rejected=false;try{validate_distributed_trace(comm,bad,scalar.slave_tag,scalar.master_tag,scalar.tolerance);}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"Rank-local missing donor was not rejected collectively");
    bad=mesh;if(rank==ranks-1)++bad.ranks;
    rejected=false;try{validate_distributed_trace(comm,bad,scalar.slave_tag,scalar.master_tag,scalar.tolerance);}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"Rank-local communicator/partition mismatch was not rejected before exchange");
    auto wrong=scalar;wrong.dirichlet[3]=[](const Point& p){return p[0]+p[1]*p[1];};
    rejected=false;try{solve_reference_scalar(comm,mesh,wrong);}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"Incompatible external prescribed data accepted");
    EONSIM_PETSC(PetscPrintf(comm,"reference_collective_rejection missing_donor=1 communicator_mismatch=1 prescribed_conflict=1\n"));
}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    try{EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));verify(PETSC_COMM_WORLD);EONSIM_PETSC(PetscPopErrorHandler());}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);}
    return PetscFinalize();
}
