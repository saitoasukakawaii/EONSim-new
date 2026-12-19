#include "eonsim/config.hpp"
#include "eonsim/stokes2d.hpp"
#include "eonsim/taylor_hood_space.hpp"
#include <petscsys.h>
#include <algorithm>
#include <iostream>
#include <map>
#include <stdexcept>

using namespace eonsim;
int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int rank=0,ranks=0;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
    try {
        if(ranks!=2)throw std::runtime_error("Stokes empty-field test requires exactly two ranks");
        char path[4096]{};PetscBool found=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-output",path,sizeof(path),&found));
        if(!found)throw std::runtime_error("Stokes empty-field test requires -output");
        MeshPartition global;global.topological_dimension=2;
        for(int j=0;j<3;++j)for(int i=0;i<3;++i)global.nodes.push_back({17+7*(3*j+i),{.5*i,.5*j,0.}});
        for(int j=0;j<2;++j)for(int i=0;i<2;++i) {
            const LocalId a=3*j+i,b=a+1,d=a+3,c=d+1;
            global.cells2.push_back({static_cast<GlobalId>(101+11*global.cells2.size()),{a,b,c,0},10,3});
            global.cells2.push_back({static_cast<GlobalId>(101+11*global.cells2.size()),{a,c,d,0},10,3});
        }
        GlobalId edge_id=1;
        for(int j=0;j<2;++j) {
            global.edges.push_back({edge_id++,{3*(j+1),3*j},1});
            global.edges.push_back({edge_id++,{3*j+2,3*(j+1)+2},2});
        }
        for(int i=0;i<2;++i) {
            global.edges.push_back({edge_id++,{i,i+1},3});
            global.edges.push_back({edge_id++,{7+i,6+i},4});
        }
        global.physical_names={{{1,1},"left"},{{1,2},"right"},{{1,3},"bottom"},{{1,4},"top"},{{2,10},"domain"}};
        initialize_serial_partition(global);
        std::vector<int> cell_owner(global.cells2.size());
        std::map<std::array<LocalId,2>,int> edge_owner;
        for(std::size_t ci=0;ci<global.cells2.size();++ci) {
            cell_owner[ci]=ci%2;
            for(int e=0;e<3;++e) {
                std::array<LocalId,2> key{global.cells2[ci].nodes[e],global.cells2[ci].nodes[(e+1)%3]};
                std::sort(key.begin(),key.end());edge_owner[key]=cell_owner[ci];
            }
        }
        auto mesh=global;mesh.rank=rank;mesh.ranks=ranks;mesh.cells2.clear();mesh.edges.clear();
        // This valid product partition deliberately gives rank 1 no pressure
        // ownership while its P2 velocity contains owned edge/vertex entities.
        // Replicated tiny geometry is fixture preparation, never a solve gather.
        mesh.owned_nodes=rank==0?global.nodes.size():0;mesh.owned_begin=rank==0?0:global.nodes.size();
        mesh.owners.assign(mesh.nodes.size(),0);
        for(std::size_t ci=0;ci<global.cells2.size();++ci)if(cell_owner[ci]==rank)mesh.cells2.push_back(global.cells2[ci]);
        for(const auto& edge:global.edges) {
            auto key=edge.nodes;std::sort(key.begin(),key.end());if(edge_owner.at(key)==rank)mesh.edges.push_back(edge);
        }
        const auto p2=prepare_scalar_p2_space(global,cell_owner,mesh);
        const auto mixed=make_taylor_hood_space(PETSC_COMM_WORLD,mesh,p2,StokesVelocityBasis::hierarchical);
        const auto pressure=mixed.layout.fields.at("pressure").size(),velocity=mixed.layout.fields.at("velocity").size();
        int bad=(rank==1&&pressure!=0)||(rank==0&&pressure!=9)||velocity==0,any=0;
        MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,PETSC_COMM_WORLD);
        if(any)throw std::runtime_error("Stokes fixture did not exercise an empty local pressure field");
        Config config;config.model=PhysicsModel::stokes2d;config.stokes2d.manufactured="patch";
        config.stokes2d.velocity_basis=StokesVelocityBasis::hierarchical;config.output=path;
        config.solver.relative_tolerance=2e-12;config.solver.absolute_tolerance=1e-12;
        solve_stokes2d(PETSC_COMM_WORLD,mesh,p2,config);
        if(rank==0)std::cout<<"stokes_empty_field pressure_owned_rank0=9 pressure_owned_rank1=0 velocity_nonempty_both=1\n";
        PetscFinalize();return 0;
    }catch(const std::exception& error) {
        std::cerr<<"Stokes layout rank "<<rank<<": "<<error.what()<<'\n';
        MPI_Abort(PETSC_COMM_WORLD,1);return 1;
    }
}
