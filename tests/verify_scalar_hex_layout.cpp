/** Q2/Q3 ghost identities must agree with the entities stored at their owners. */
#include "eonsim/scalar_hex_layout.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace eonsim;
namespace {
void require_all(MPI_Comm comm,bool valid,const char* message) {
    int local=valid?1:0,global=0;
    MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MIN,comm);
    if(!global)throw std::runtime_error(message);
}

MeshPartition geometry() {
    MeshPartition mesh;mesh.general3d=true;mesh.global_nodes=12;mesh.global_cells=2;
    // This twelve-vertex fixture is deliberately replicated in the test only.
    // Runtime field setup below still uses the true local cell and Qp ownership.
    for(int k=0;k<2;++k)for(int j=0;j<2;++j)for(int i=0;i<3;++i) {
        const auto ordinal=static_cast<GlobalId>(mesh.nodes.size());
        mesh.nodes.push_back({101+17*ordinal,{double(i),double(j),double(k)}});
    }
    const auto node=[](int i,int j,int k){return static_cast<LocalId>(i+3*(j+2*k));};
    for(int c=0;c<2;++c) {
        Cell3D cell;cell.global_id=c==0?1009:9001;cell.physical_tag=10;cell.vertices=8;
        cell.nodes={node(c,0,0),node(c+1,0,0),node(c+1,1,0),node(c,1,0),
                    node(c,0,1),node(c+1,0,1),node(c+1,1,1),node(c,1,1)};
        mesh.cells3.push_back(cell);
    }
    return mesh;
}

MeshPartition partition(const MeshPartition& global,int rank,int ranks) {
    MeshPartition local;local.general3d=true;local.rank=rank;local.ranks=ranks;
    local.global_nodes=global.global_nodes;local.global_cells=global.global_cells;
    const auto owner=[&](std::size_t i){return ranks==1||global.nodes[i].position[0]<=1.?0:1;};
    std::vector<GlobalId> algebra(global.nodes.size());GlobalId next=0;
    for(int r=0;r<ranks;++r) {
        if(r==rank)local.owned_begin=next;
        for(std::size_t i=0;i<global.nodes.size();++i)if(owner(i)==r)algebra[i]=next++;
    }
    std::vector<LocalId> indices(global.nodes.size(),-1);
    for(bool owned:{true,false})for(std::size_t i=0;i<global.nodes.size();++i) {
        if((owner(i)==rank)!=owned)continue;
        indices[i]=static_cast<LocalId>(local.nodes.size());
        local.nodes.push_back(global.nodes[i]);local.owners.push_back(owner(i));
        local.algebra_ids.push_back(algebra[i]);local.node_boundary_tags.emplace_back();
        local.node_cell_tags.push_back({10});if(owned)++local.owned_nodes;
    }
    for(std::size_t i=0;i<global.cells3.size();++i)if(ranks==1||static_cast<int>(i)==rank) {
        auto cell=global.cells3[i];for(auto& node:cell.nodes)node=indices[node];
        local.cells3.push_back(cell);
    }
    return local;
}

void verify(MPI_Comm comm) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    require_all(comm,ranks==1||ranks==2,"Hex ghost identity gate requires one or two ranks");
    const auto global=geometry(),local=partition(global,rank,ranks);
    const std::vector<int> cell_owners{0,ranks==1?0:1};
    for(int degree:{2,3}) {
        auto space=prepare_scalar_hex_space(global,cell_owners,local,degree);
        const GlobalId expected=(2*degree+1)*(degree+1)*(degree+1);
        const auto healthy=make_scalar_hex_layout(comm,local,space);
        require_all(comm,space.global==expected&&healthy.global==expected&&
            healthy.owned==static_cast<PetscInt>(space.owned)&&healthy.begin==space.begin&&
            healthy.local_to_global.size()==space.points.size(),
            "Healthy Q2/Q3 shared-face identity or local field layout is inconsistent");

        if(ranks==2) {
            const auto original=space.algebra_ids;
            bool have_pair=true;
            if(rank==1) {
                std::vector<std::size_t> ghosts;
                for(std::size_t i=space.owned;i<space.points.size();++i)
                    if(space.owners[i]==0)ghosts.push_back(i);
                have_pair=ghosts.size()>=2;
                if(have_pair) {
                    const auto first=ghosts[0],second=ghosts[1];
                    have_pair=space.algebra_ids[first]!=space.algebra_ids[second]&&
                        !(space.entities[first]==space.entities[second]);
                    // Both values remain in the same valid owner interval, so
                    // range, local uniqueness and mesh-key checks cannot catch it.
                    std::swap(space.algebra_ids[first],space.algebra_ids[second]);
                }
            }
            require_all(comm,have_pair,"Fixture lacks two distinct ghosts from the same owner");
            bool rejected=false;
            try{(void)make_scalar_hex_layout(comm,local,space);}
            catch(const std::runtime_error& error) {
                rejected=std::string(error.what()).find("Hex ghost entity does not match its algebra owner")!=std::string::npos;
            }
            require_all(comm,rejected,"A same-owner Hex ghost alias was not rejected with the collective identity error");
            space.algebra_ids=original;
            const auto recovered=make_scalar_hex_layout(comm,local,space);
            require_all(comm,recovered.owned==healthy.owned&&recovered.begin==healthy.begin&&
                recovered.global==healthy.global&&recovered.local_to_global==healthy.local_to_global&&
                recovered.fields==healthy.fields,
                "Rejected Hex ghost aliases polluted the next healthy layout setup");
        }
        if(rank==0)std::cout<<"scalar_hex_layout degree="<<degree<<" ranks="<<ranks
            <<" dofs="<<expected<<" healthy=passed same_owner_alias="
            <<(ranks==2?"rejected_collectively":"not_applicable")
            <<" recovery="<<(ranks==2?"passed":"not_applicable")<<'\n';
    }
}
}

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    try {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        verify(PETSC_COMM_WORLD);
        EONSIM_PETSC(PetscPopErrorHandler());
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);
    }
    return PetscFinalize();
}
