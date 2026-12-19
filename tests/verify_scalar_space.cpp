#include "eonsim/scalar_space.hpp"
#include "eonsim/field_layout.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace eonsim;
constexpr GlobalId large=GlobalId{1}<<53;
constexpr GlobalId A=large+3,B=large+4,C=large+7,D=large+11;

void require(bool condition,const char* message) {
    if(!condition)throw std::runtime_error(message);
}

void same_layout(const AlgebraLayout& actual,const AlgebraLayout& expected) {
    require(actual.global==expected.global&&actual.owned==expected.owned&&actual.begin==expected.begin,"P1 layout dimensions changed");
    require(actual.local_to_global==expected.local_to_global,"P1 local/ghost numbering changed");
    require(actual.diagonal==expected.diagonal&&actual.off_diagonal==expected.off_diagonal,"P1 preallocation changed");
    require(actual.fields==expected.fields,"P1 field ownership changed");
    require(actual.owned_semantics==expected.owned_semantics,"P1 semantics changed");
    require(actual.owned_interface==expected.owned_interface,"P1 interface metadata changed");
    require(actual.owned_reference_coordinates==expected.owned_reference_coordinates,"P1 reference coordinates changed");
}

void semantic(const DofKey& key,GlobalId id,DofEntity kind,int space) {
    require(key.entity==id&&key.kind==kind,"Semantic entity identity was renumbered or rounded");
    require(key.domain==DofDomain::scalar&&key.quantity==DofQuantity::scalar_value&&
            key.component==0&&key.mode==0&&key.space==space,"Scalar semantic namespace changed");
}

void mixed_p1_q1() {
    MeshPartition mesh;mesh.topological_dimension=2;
    mesh.nodes={{A,{0,0,0}},{B,{1,0,0}},{C,{1,1,0}},{D,{0,1,0}},
                {large+15,{2,0,0}},{large+19,{2,1,0}}};
    mesh.cells2={{101,{0,1,2,0},1,3},{202,{0,2,3,0},1,3},{303,{1,4,5,2},2,4}};
    mesh.edges={{401,{0,1},11},{402,{1,4},12},{403,{4,5},13},
                {404,{5,2},14},{405,{2,3},15},{406,{3,0},16}};
    mesh.global_nodes=6;mesh.global_cells=3;mesh.owned_nodes=6;
    mesh.algebra_ids={0,1,2,3,4,5};mesh.owners.assign(6,0);
    mesh.node_boundary_tags={{11,16},{11,12},{14,15},{15,16},{12,13},{13,14}};
    // This graph is written from the three cells, independently of the adapter.
    mesh.row_offsets={0,4,9,15,18,22,26};
    mesh.row_columns={0,1,2,3, 0,1,2,4,5, 0,1,2,3,4,5, 0,2,3, 1,2,4,5, 1,2,4,5};
    const ScalarSpace2D view(mesh);
    const auto layout=make_scalar_layout(MPI_COMM_SELF,view);
    require(!view.quadratic()&&view.size()==6&&view.owned_size()==6,"P1/Q1 view size");
    require(view.cell_count()==3&&view.boundary_count()==6,"P1/Q1 topology counts");
    require(layout.global==6&&layout.owned==6&&layout.begin==0,"P1/Q1 algebra dimensions");
    require(layout.local_to_global==std::vector<PetscInt>({0,1,2,3,4,5}),"P1/Q1 algebra IDs");
    require(layout.diagonal==std::vector<PetscInt>({4,5,6,3,4,4}),"P1/Q1 exact complete graph");
    require(layout.off_diagonal==std::vector<PetscInt>(6,0),"P1/Q1 serial off-diagonal graph");
    require(layout.fields.at("scalar")==std::vector<PetscInt>({0,1,2,3,4,5}),"P1/Q1 owned scalar field");
    require(layout.owned_semantics.size()==6&&layout.owned_reference_coordinates.size()==6,"P1/Q1 metadata size");
    for(std::size_t i=0;i<6;++i) {
        require(view.point(i)==mesh.nodes[i].position&&view.boundary_tags(i)==mesh.node_boundary_tags[i],"P1/Q1 source metadata");
        require(view.algebra_id(i)==static_cast<GlobalId>(i),"P1/Q1 algebra mapping");
        semantic(layout.owned_semantics[i],mesh.nodes[i].global_id,DofEntity::vertex,2);
        require(layout.owned_reference_coordinates[i]==mesh.nodes[i].position,"P1/Q1 geometry coordinates");
    }
    const std::array<std::vector<LocalId>,3> cells{{{0,1,2},{0,2,3},{1,4,5,2}}};
    for(std::size_t i=0;i<cells.size();++i) {
        const auto dofs=view.cell_dofs(i);const auto spec=view.cell_spec(i);
        require(std::vector<LocalId>(dofs.begin(),dofs.end())==cells[i],"P1/Q1 local cell order");
        require(spec.vertices==static_cast<int>(cells[i].size())&&spec.degree==1,"P1/Q1 element specification");
        require(dofs.data()==mesh.cells2[i].nodes.data(),"Cell view must borrow source storage");
    }
    for(std::size_t i=0;i<mesh.edges.size();++i) {
        const auto dofs=view.boundary_dofs(i);
        require(dofs.size()==2&&dofs[0]==mesh.edges[i].nodes[0]&&dofs[1]==mesh.edges[i].nodes[1],"P1/Q1 oriented boundary order");
    }
    // Compatibility is additional to the independent dimensions/graph above.
    same_layout(layout,make_field_layout(mesh,1,{{"scalar",{0}}},
        {{DofDomain::scalar,DofQuantity::scalar_value,0,2}}));
    require(layout.owned_semantics[0].entity!=layout.owned_semantics[1].entity,
            "Imported integer IDs above 2^53 must remain distinct");
}

MeshPartition square() {
    MeshPartition mesh;mesh.topological_dimension=2;
    mesh.nodes={{A,{0,0,0}},{B,{1,0,0}},{C,{1,1,0}},{D,{0,1,0}}};
    mesh.cells2={{101,{0,1,2,0},1,3},{202,{0,2,3,0},1,3}};
    mesh.edges={{301,{0,1},11},{302,{1,2},12},{303,{2,3},13},{304,{3,0},14}};
    mesh.global_nodes=4;mesh.global_cells=2;mesh.owned_nodes=4;
    mesh.algebra_ids={0,1,2,3};mesh.owners={0,0,0,0};
    mesh.node_boundary_tags={{11,14},{11,12},{12,13},{13,14}};
    mesh.row_offsets={0,4,7,11,14};
    mesh.row_columns={0,1,2,3, 0,1,2, 0,1,2,3, 0,2,3};
    return mesh;
}

MeshPartition local_square(const MeshPartition& global,int rank,int ranks,bool split) {
    if(ranks==1||(!split&&rank==0)) {
        auto local=global;local.rank=rank;local.ranks=ranks;return local;
    }
    MeshPartition local;local.topological_dimension=2;local.rank=rank;local.ranks=ranks;
    local.global_nodes=4;local.global_cells=2;local.row_offsets={0};
    if(!split) {local.owned_begin=4;return local;}
    if(rank==0) {
        local.nodes={global.nodes[0],global.nodes[1],global.nodes[2]};
        local.cells2={global.cells2[0]};local.edges={global.edges[0],global.edges[1]};
        local.owned_nodes=3;local.algebra_ids={0,1,2};local.owners={0,0,0};
        local.node_boundary_tags={{11,14},{11,12},{12,13}};
        local.row_offsets={0,4,7,11};local.row_columns={0,1,2,3, 0,1,2, 0,1,2,3};
    } else if(rank==ranks-1) {
        local.nodes={global.nodes[3],global.nodes[0],global.nodes[2]};
        local.cells2={{202,{1,2,0,0},1,3}};
        local.edges={{303,{2,0},13},{304,{0,1},14}};
        local.owned_begin=3;local.owned_nodes=1;
        local.algebra_ids={3,0,2};local.owners={rank,0,0};
        local.node_boundary_tags={{13,14},{11,14},{12,13}};
        local.row_offsets={0,3};local.row_columns={0,2,3};
    } else local.owned_begin=3;
    return local;
}

void p2_entities(MPI_Comm comm,int rank,int ranks,bool split) {
    const auto global=square();const auto local=local_square(global,rank,ranks,split);
    const int second_owner=split?ranks-1:0;
    const auto space=prepare_scalar_p2_space(global,{0,second_owner},local);
    const ScalarSpace2D view(local,space);
    // Every rank enters the layout collective before making local assertions.
    const auto layout=make_scalar_layout(comm,view);
    const bool partitioned=split&&ranks>1;
    const std::array<std::array<GlobalId,2>,9> keys{{
        {A,A},{A,B},{A,C},{A,D},{B,B},{B,C},{C,C},{C,D},{D,D}}};
    const std::array<Point,9> points{{{0,0,0},{.5,0,0},{.5,.5,0},{0,.5,0},
        {1,0,0},{1,.5,0},{1,1,0},{.5,1,0},{0,1,0}}};
    const std::array<GlobalId,9> identities{{A,0,1,2,B,3,C,4,D}};
    const std::array<std::vector<int>,9> tags{{{11,14},{11},{},{14},{11,12},{12},{12,13},{13},{13,14}}};
    const std::array<GlobalId,9> algebra=partitioned?
        std::array<GlobalId,9>{{0,1,2,6,3,4,5,7,8}}:
        std::array<GlobalId,9>{{0,1,2,3,4,5,6,7,8}};
    std::vector<int> order;std::size_t owned=0;GlobalId begin=0;
    if(!partitioned) {
        if(rank==0){order={0,1,2,3,4,5,6,7,8};owned=9;}
        else begin=9;
    } else if(rank==0) {order={0,1,2,4,5,6};owned=6;}
    else if(rank==ranks-1) {order={3,7,8,0,2,6};owned=3;begin=6;}
    else begin=6;
    require(view.quadratic()&&view.size()==order.size()&&view.owned_size()==owned,"P2 owned/ghost view sizes");
    require(space.global==9&&space.begin==begin&&space.owned==owned,"P2 numbering dimensions");
    require(layout.global==9&&layout.begin==begin&&layout.owned==static_cast<PetscInt>(owned),"P2 algebra dimensions");
    require(layout.local_to_global.size()==order.size()&&layout.owned_semantics.size()==owned,"P2 layout metadata sizes");
    require(layout.diagonal.size()==owned&&layout.off_diagonal.size()==owned,"P2 graph row count");
    require(layout.owned_reference_coordinates.empty(),"P2 must retain existing optional-coordinate contract");
    std::vector<PetscInt> expected_field;
    for(std::size_t i=0;i<order.size();++i) {
        const int e=order[i];const int owner=partitioned&&(e==3||e==7||e==8)?ranks-1:0;
        require(space.entities[i]==keys[e]&&space.entity_ids[i]==identities[e],"P2 integer entity key/stable ID");
        require(space.owners[i]==owner&&view.algebra_id(i)==algebra[e]&&layout.local_to_global[i]==algebra[e],"P2 owned/ghost algebra mapping");
        require(view.point(i)==points[e]&&view.boundary_tags(i)==tags[e],"P2 midpoint or remote boundary metadata");
        if(i>=owned)continue;
        expected_field.push_back(algebra[e]);
        semantic(layout.owned_semantics[i],identities[e],keys[e][0]==keys[e][1]?DofEntity::vertex:DofEntity::edge,3);
        // The two six-node cell cliques share A, C and AC. Shared rows need
        // all nine columns, including entities absent from this local mesh.
        const std::vector<int> neighbors=(e==0||e==2||e==6)?
            std::vector<int>{0,1,2,3,4,5,6,7,8}:(e==1||e==4||e==5)?
            std::vector<int>{0,1,2,4,5,6}:std::vector<int>{0,2,3,6,7,8};
        std::vector<GlobalId> columns;for(int n:neighbors)columns.push_back(algebra[n]);
        std::sort(columns.begin(),columns.end());
        const std::vector<GlobalId> actual(space.row_columns.begin()+space.row_offsets[i],space.row_columns.begin()+space.row_offsets[i+1]);
        require(actual==columns,"P2 owned row lost remote-cell adjacency");
        const auto diagonal=std::count_if(columns.begin(),columns.end(),[&](GlobalId id){return id>=begin&&id<begin+static_cast<GlobalId>(owned);});
        require(layout.diagonal[i]==diagonal&&layout.off_diagonal[i]==static_cast<PetscInt>(columns.size())-diagonal,"P2 exact diagonal/off-diagonal preallocation");
    }
    const auto field=layout.fields.find("scalar");
    require((field==layout.fields.end()?std::vector<PetscInt>{}:field->second)==expected_field,"P2 scalar field includes ghosts or loses owned rows");
    require(view.cell_count()==local.cells2.size()&&view.boundary_count()==local.edges.size(),"P2 topology count");
    auto local_index=[&](int entity) {
        const auto found=std::find(order.begin(),order.end(),entity);
        require(found!=order.end(),"Oracle fixture lacks local entity");
        return static_cast<LocalId>(found-order.begin());
    };
    for(std::size_t c=0;c<local.cells2.size();++c) {
        const std::array<int,6> expected=local.cells2[c].global_id==101?
            std::array<int,6>{{0,4,6,1,5,2}}:std::array<int,6>{{0,6,8,2,7,3}};
        const auto dofs=view.cell_dofs(c);const auto spec=view.cell_spec(c);
        require(dofs.size()==6&&spec.vertices==3&&spec.degree==2,"P2 cell shape");
        for(int j=0;j<6;++j)require(dofs[j]==local_index(expected[j]),"P2 shared-edge orientation/local order");
        require(dofs.data()==space.cells[c].data(),"P2 view must borrow source connectivity");
        const auto shared=dofs[local.cells2[c].global_id==101?5:3];
        require(view.algebra_id(shared)==2,"Opposite traversals of AC must share one midpoint DoF");
    }
    const std::array<std::array<int,3>,4> boundary_entities{{{0,4,1},{4,6,5},{6,8,7},{8,0,3}}};
    for(std::size_t b=0;b<local.edges.size();++b) {
        const auto dofs=view.boundary_dofs(b);const auto& expected=boundary_entities.at(local.edges[b].global_id-301);
        require(dofs.size()==3,"P2 trace size");
        for(int j=0;j<3;++j)require(dofs[j]==local_index(expected[j]),"P2 boundary endpoint/midpoint order");
    }
    require(space.row_offsets.size()==owned+1&&space.row_offsets.back()==static_cast<GlobalId>(space.row_columns.size()),"P2 CSR extent including empty rank");
}

void empty_cells_with_ghosts(MPI_Comm comm,int rank,int ranks) {
    MeshPartition mesh;mesh.topological_dimension=2;mesh.rank=rank;mesh.ranks=ranks;
    mesh.global_nodes=ranks;mesh.owned_begin=rank;mesh.owned_nodes=1;
    mesh.nodes={{large+100+rank,{static_cast<double>(rank),0,0}}};
    mesh.algebra_ids={rank};mesh.owners={rank};mesh.node_boundary_tags={{}};
    mesh.row_columns={rank};
    if(ranks>1) {
        const int next=(rank+1)%ranks;
        mesh.nodes.push_back({large+100+next,{static_cast<double>(next),0,0}});
        mesh.algebra_ids.push_back(next);mesh.owners.push_back(next);mesh.node_boundary_tags.push_back({});
        mesh.row_columns.push_back(next);std::sort(mesh.row_columns.begin(),mesh.row_columns.end());
    }
    mesh.row_offsets={0,static_cast<GlobalId>(mesh.row_columns.size())};
    const ScalarSpace2D view(mesh);const auto layout=make_scalar_layout(comm,view);
    require(view.cell_count()==0&&view.boundary_count()==0&&view.owned_size()==1,"Empty-cell P1 view");
    require(view.size()==static_cast<std::size_t>(ranks>1?2:1),"Empty-cell ghost storage");
    require(layout.diagonal==std::vector<PetscInt>{1}&&layout.off_diagonal==std::vector<PetscInt>{ranks>1?1:0},"Empty-cell complete row graph");
    require(layout.fields.at("scalar")==std::vector<PetscInt>{rank},"Empty-cell owned field");
    require(layout.local_to_global.front()==rank&&(ranks==1||layout.local_to_global.back()==(rank+1)%ranks),"Empty-cell ghost numbering");
    semantic(layout.owned_semantics.front(),large+100+rank,DofEntity::vertex,2);
    same_layout(layout,make_field_layout(mesh,1,{{"scalar",{0}}},{{DofDomain::scalar,DofQuantity::scalar_value,0,2}}));
}

template<class Work> bool collective_stage(MPI_Comm comm,int rank,const char* name,Work work) {
    int local_error=0;
    try {work();}catch(const std::exception& error) {
        std::cerr<<"rank "<<rank<<" "<<name<<": "<<error.what()<<'\n';local_error=1;
    }
    int any_error=0;MPI_Allreduce(&local_error,&any_error,1,MPI_INT,MPI_MAX,comm);
    return any_error==0;
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    int rank=0,ranks=1;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
    bool ok=collective_stage(PETSC_COMM_WORLD,rank,"P1/Q1 mixed cells",[]{mixed_p1_q1();});
    if(ok)ok=collective_stage(PETSC_COMM_WORLD,rank,"P2 split entities",[&]{p2_entities(PETSC_COMM_WORLD,rank,ranks,true);});
    if(ok)ok=collective_stage(PETSC_COMM_WORLD,rank,"P2 empty ranks",[&]{p2_entities(PETSC_COMM_WORLD,rank,ranks,false);});
    if(ok)ok=collective_stage(PETSC_COMM_WORLD,rank,"P1 empty cells and ghosts",[&]{empty_cells_with_ghosts(PETSC_COMM_WORLD,rank,ranks);});
    if(ok&&rank==0)std::cout<<"Scalar space independent entity/layout oracles passed on "<<ranks<<" rank(s)\n";
    const auto finalize_error=PetscFinalize();return ok&&finalize_error==0?0:1;
}
