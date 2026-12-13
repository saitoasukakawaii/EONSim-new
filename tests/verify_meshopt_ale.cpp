#include "eonsim/meshopt_ale.hpp"
#include "eonsim/meshopt_gcl.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
using State=Tet4Vector::State<double>;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
double energy(const State& x,const AleMaterial& m) {
    // Independent unit-right-tetrahedron F from edge increments.
    double f[3][3]{},norm=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
        f[i][j]=(i==j?1.:0.)+x[3*(j+1)+i]-x[i];norm+=f[i][j]*f[i][j];
    }
    const double J=f[0][0]*(f[1][1]*f[2][2]-f[1][2]*f[2][1])-
        f[0][1]*(f[1][0]*f[2][2]-f[1][2]*f[2][0])+f[0][2]*(f[1][0]*f[2][1]-f[1][1]*f[2][0]);
    const double mu=m.young/(2*(1+m.poisson)),bulk=m.young/(3*(1-2*m.poisson));
    return (.5*mu*(norm*std::pow(J,-2./3.)-3)+bulk*(J-1-std::log(J)))/6;
}
void gcl_oracle() {
    const Tet4Topology::Nodal<Point> x{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    auto y=x;
    for(auto& p:y){p[0]=1.2*p[0]+.1*p[1]+.02;p[1]=.9*p[1]+.03;p[2]=1.1*p[2]-.01;}
    const auto g=linear_tet_gcl(x,y,1e-6);
    require(std::abs(g.before-1./6)<1e-14&&std::abs(g.after-1.2*.9*1.1/6)<1e-14,
        "GCL independent affine volumes");
    double sum=0;for(double v:g.swept)sum+=v;
    require(std::abs(sum-(g.after-g.before))<1e-14&&std::abs(g.residual)<1e-14,"GCL swept balance");
    y=x;for(auto& p:y){p[0]+=.1;p[1]+=.2;p[2]-=.3;}
    const auto translated=linear_tet_gcl(x,y);
    const double expected[]{0.,-.05,-.1,.15};
    for(int i=0;i<4;++i)require(std::abs(translated.swept[i]-expected[i])<1e-14,"GCL signed face flux");
    y=x;for(auto& p:y){p[0]=-p[0];p[1]=-p[1];}
    bool rejected=false;try{(void)linear_tet_gcl(x,y);}catch(const StepRejected&){rejected=true;}
    require(rejected,"GCL accepted an intermediate collapsed tetrahedron");
}
void local_oracle() {
    gcl_oracle();
    const Tet4Topology::Nodal<Point> x{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    const auto g=tet4_geometry(x);AleMaterial m{1.7,.23,1e-6};State d{},v{};
    for(int i=0;i<12;++i){d[i]=.08*std::sin(i+.5);v[i]=.04*std::cos(i+.3);}
    const auto e=ale_hyperelastic_element(g,d,m,true);
    require(std::abs(e.strain_energy-energy(d,m))<2e-14,"ALE independent energy");
    const double h=2e-6;auto plus=d,minus=d;double rdot=0;
    for(int i=0;i<12;++i){plus[i]+=h*v[i];minus[i]-=h*v[i];rdot+=e.residual[i]*v[i];}
    require(std::abs((energy(plus,m)-energy(minus,m))/(2*h)-rdot)<2e-9,"ALE energy directional derivative");
    const auto jp=ale_hyperelastic_element(g,plus,m,false),jm=ale_hyperelastic_element(g,minus,m,false);
    const auto action=ale_hyperelastic_action(g,d,v,m);
    for(int i=0;i<12;++i){
        double dense=0;for(int j=0;j<12;++j)dense+=e.tangent[12*i+j]*v[j];
        require(std::abs(dense-action[i])<2e-12*(1+std::abs(dense)),"ALE exact Jv");
        require(std::abs((jp.residual[i]-jm.residual[i])/(2*h)-action[i])<2e-8,"ALE tangent FD");
    }
    State translation{};for(int a=0;a<4;++a){translation[3*a]=2;translation[3*a+1]=-3;translation[3*a+2]=4;}
    const auto rest=ale_hyperelastic_element(g,translation,m,true);
    require(std::abs(rest.strain_energy)<1e-15,"ALE rigid translation energy");
    for(double r:rest.residual)require(std::abs(r)<1e-15,"ALE rigid translation residual");
    auto folded=translation;folded[3]-=2;
    bool rejected=false;try{(void)ale_hyperelastic_element(g,folded,m,false);}catch(const StepRejected&){rejected=true;}
    require(rejected,"ALE inverted map was accepted");
}
Point exact(const Point& x){return {.12*x[0]+.04*x[1]+.02,-.08*x[1]+.03*x[2],.10*x[2]};}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    int rank=0,size=0;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);MPI_Comm_size(PETSC_COMM_WORLD,&size);
    try {
        if(argc!=3)throw std::runtime_error("expected cube and partition directory");
        local_oracle();
        MeshPartition mesh;
        if(size==1)mesh=read_gmsh22(argv[1]);
        else {
            if(rank==0){std::filesystem::remove_all(argv[2]);prepare_partitions(read_gmsh22(argv[1]),size,argv[2]);}
            MPI_Barrier(PETSC_COMM_WORLD);mesh=read_partition(argv[2],rank,size);
        }
        const auto l=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
        std::vector<PetscInt> fixed;std::vector<double> values,bad;
        std::vector<Point> original;
        for(std::size_t a=0;a<mesh.nodes.size();++a) {
            original.push_back(mesh.nodes[a].position);
            if(a>=mesh.owned_nodes||mesh.node_boundary_tags[a].empty())continue;
            const auto d=exact(mesh.nodes[a].position);
            for(int c=0;c<3;++c){
                fixed.push_back(l.local_to_global[3*a+c]);values.push_back(d[c]);
                bad.push_back(c==0?-2*mesh.nodes[a].position[0]:0.);
            }
        }
        for(bool mf:{false,true}) {
            NonlinearAleOptions o;o.matrix_free=mf;o.initial_fraction=.5;
            o.solver.relative_tolerance=1e-11;o.solver.absolute_tolerance=1e-12;o.solver.maximum_iterations=100;
            const auto r=extend_hyperelastic(PETSC_COMM_WORLD,mesh,fixed,values,o);
            double error=0;for(std::size_t a=0;a<mesh.nodes.size();++a)for(int c=0;c<3;++c)
                error=std::max(error,std::abs(r.increment[3*a+c]-exact(original[a])[c]));
            MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD);
            require(error<1e-8,"Nonlinear ALE affine patch mismatch");
            require(std::abs(r.after.volume/r.before.volume-1.12*.92*1.10)<1e-8,"ALE independent volume ratio");
            require(r.accepted_stages>=2&&r.energy>0,"ALE continuation or energy missing");
        }
        // A non-affine prescribed increment makes the linear predictor
        // inexact, so the multigrid-preconditioned exact action is exercised.
        std::vector<double> nonaffine;
        for(std::size_t a=0;a<mesh.owned_nodes;++a)if(!mesh.node_boundary_tags[a].empty()) {
            const auto& x=original[a];
            nonaffine.push_back(.035*x[0]*x[1]+.012*x[2]*x[2]);
            nonaffine.push_back(-.025*x[1]*x[2]);
            nonaffine.push_back(.02*x[0]*x[2]);
        }
        NonlinearAleOptions reference;reference.linear_path_guard=true;
        reference.solver.relative_tolerance=1e-10;reference.solver.absolute_tolerance=1e-12;
        reference.solver.maximum_iterations=100;
        const auto assembled=extend_hyperelastic(PETSC_COMM_WORLD,mesh,fixed,nonaffine,reference);
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_type","gamg"));
        auto multigrid=reference;multigrid.matrix_free=true;multigrid.diffusion_pc=true;
        const auto preconditioned=extend_hyperelastic(PETSC_COMM_WORLD,mesh,fixed,nonaffine,multigrid);
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_type"));
        double pc_error=0;
        for(std::size_t i=0;i<assembled.increment.size();++i)
            pc_error=std::max(pc_error,std::abs(assembled.increment[i]-preconditioned.increment[i]));
        MPI_Allreduce(MPI_IN_PLACE,&pc_error,1,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD);
        require(pc_error<2e-8,"Diffusion GAMG PC changed exact nonlinear solution");
        require(preconditioned.linear_iterations>0&&preconditioned.matrix_free_actions>0&&
            preconditioned.pc_assemblies>0,"Diffusion GAMG PC did not exercise a nonlinear correction");
        NonlinearAleOptions reject;reject.min_relative_volume=.05;reject.minimum_fraction=.125;
        reject.maximum_attempts=16;reject.solver.maximum_iterations=100;
        bool rejected=false;
        try{(void)extend_hyperelastic(PETSC_COMM_WORLD,mesh,fixed,bad,reject);}
        catch(const StepRejected&){rejected=true;}
        require(rejected,"Inverted prescribed final geometry did not reject");
        for(std::size_t a=0;a<mesh.nodes.size();++a)require(mesh.nodes[a].position==original[a],"ALE accepted state mutated");
        if(rank==0)std::cout<<"Nonlinear ALE independent energy, Jv, MPI affine patch and rollback passed\n";
    }catch(const std::exception& e){std::cerr<<rank<<": "<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);return 1;}
    return PetscFinalize()?1:0;
}
