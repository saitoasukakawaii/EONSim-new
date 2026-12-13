#include "eonsim/meshopt.hpp"
#include "eonsim/field_layout.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
using namespace eonsim;
using namespace eonsim::meshopt;
namespace fs=std::filesystem;
double exact(const Point& x,int c) {
    return .04*(c+1)+.03*x[0]-.02*(c+1)*x[1]+.05*x[2];
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    int rank=0,size=0;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);MPI_Comm_size(PETSC_COMM_WORLD,&size);
    try {
        if(argc!=3)throw std::runtime_error("expected cube mesh and partition output");
        const fs::path dir=argv[2];
        MeshPartition m;
        if(size==1)m=read_gmsh22(argv[1]);
        else {
            if(rank==0){fs::remove_all(dir);prepare_partitions(read_gmsh22(argv[1]),size,dir);}
            MPI_Barrier(PETSC_COMM_WORLD);m=read_partition(dir,rank,size);
        }
        const auto layout=make_field_layout(m,3,{{"mesh",{0,1,2}}});
        std::vector<PetscInt> fixed;std::vector<double> values;
        for(std::size_t a=0;a<m.owned_nodes;++a)if(!m.node_boundary_tags[a].empty())
            for(int c=0;c<3;++c){fixed.push_back(layout.local_to_global[3*a+c]);values.push_back(exact(m.nodes[a].position,c));}
        for(auto method:{Options::Method::laplace,Options::Method::weighted_laplace,
                         Options::Method::metric_graph,Options::Method::linear_elasticity}) {
            Options o;o.method=method;o.metric={{3,.2,0,.2,2,.1,0,.1,1}};
            o.solver.relative_tolerance=1e-12;o.solver.absolute_tolerance=1e-14;
            std::vector<double> weights(m.cells.size(),1.);
            const auto result=extend(PETSC_COMM_WORLD,m,fixed,values,o,weights);
            double err=0;
            for(std::size_t a=0;a<m.nodes.size();++a)for(int c=0;c<3;++c)
                err=std::max(err,std::abs(result[3*a+c]-exact(m.nodes[a].position,c)));
            MPI_Allreduce(MPI_IN_PLACE,&err,1,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD);
            if(err>1e-9)throw std::runtime_error("Affine extension error");
        }
        // One-rank invalid coefficient must be a collective failure, not a hang.
        Options o;std::vector<double> weights(m.cells.size(),1.);
        if(rank==0&&!weights.empty())weights[0]=-1;
        bool failed=false;try{(void)extend(PETSC_COMM_WORLD,m,fixed,values,o,weights);}
        catch(const std::exception&){failed=true;}
        if(!failed)throw std::runtime_error("Invalid coefficient accepted");
        // Independent single interior vertex oracle: all four equal graph
        // edge multiplicities give the regular tetrahedron centroid.
        MeshPartition star;
        if(rank==0) {
            const double h=std::sqrt(3.)/2,z=std::sqrt(2./3.);
            star.nodes={{11,{0,0,0}},{19,{1,0,0}},{23,{.5,h,0}},{47,{.5,h/3,z}},{101,{.42,.06,.04}}};
            star.cells={{10,{0,1,2,4},10},{11,{1,0,3,4},10},
                        {12,{0,2,3,4},10},{13,{2,1,3,4},10}};
            star.boundary={{1,{0,2,1},3},{2,{0,1,3},3},{3,{0,3,2},3},{4,{1,2,3},3}};
            initialize_serial_partition(star);
            if(size>1){auto path=dir/"star";prepare_partitions(star,size,path);}
        }
        if(size>1){MPI_Barrier(PETSC_COMM_WORLD);star=read_partition(dir/"star",rank,size);}
        Options graph;
        const auto smooth=optimize(PETSC_COMM_WORLD,star,graph);
        const Point center{.5,std::sqrt(3.)/6,std::sqrt(2./3.)/4};
        double error=0;
        for(std::size_t a=0;a<star.nodes.size();++a)for(int c=0;c<3;++c)
            error=std::max(error,std::abs(smooth.coordinates[a][c]-
                (star.nodes[a].global_id==101?center[c]:star.nodes[a].position[c])));
        MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD);
        if(error>1e-9||smooth.after.minimum<=smooth.before.minimum+.05)
            throw std::runtime_error("Distributed static graph centroid mismatch");
        Options flow;flow.method=Options::Method::mmpde;flow.metric={{1.1,.05,0,.05,1,0,0,0,.9}};
        flow.iterations=30;
        const auto moved=optimize(PETSC_COMM_WORLD,star,flow);
        if(!(moved.objective_after<moved.objective_before)||moved.after.minimum<moved.before.minimum-1e-12)
            throw std::runtime_error("MMPDE did not decrease objective with quality acceptance");
        if(rank==0)std::cout<<"Meshopt affine extension, collective rejection, distributed graph and MMPDE passed\n";
    }catch(const std::exception& e){std::cerr<<rank<<": "<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);return 1;}
    return PetscFinalize()?1:0;
}
