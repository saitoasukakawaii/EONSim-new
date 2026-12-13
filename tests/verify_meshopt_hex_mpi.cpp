#include "eonsim/meshopt_hex.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
void require_all(MPI_Comm comm,bool ok,const char* message) {
    int a=ok?1:0,b=0;MPI_Allreduce(&a,&b,1,MPI_INT,MPI_MIN,comm);
    if(!b)throw std::runtime_error(message);
}
constexpr int fixture_cells=8;
MeshPartition geometry(bool multi) {
    MeshPartition m;m.general3d=true;
    const auto node=[](int i,int j,int k){return static_cast<LocalId>(i+(fixture_cells+1)*(j+2*k));};
    for(int k=0;k<2;++k)for(int j=0;j<2;++j)for(int i=0;i<=fixture_cells;++i)
        m.nodes.push_back({101+17*static_cast<GlobalId>(m.nodes.size()),{double(i),double(j),double(k)}});
    for(int c=0;c<fixture_cells;++c) {
        Cell3D cell;cell.global_id=1009+800*c;cell.vertices=8;cell.physical_tag=multi&&c>=fixture_cells/2?20:10;
        cell.nodes={node(c,0,0),node(c+1,0,0),node(c+1,1,0),node(c,1,0),
                    node(c,0,1),node(c+1,0,1),node(c+1,1,1),node(c,1,1)};
        m.cells3.push_back(cell);
    }
    const auto& top=cell_topology3d(8);
    std::map<std::array<LocalId,4>,std::pair<int,BoundaryFace3D>> faces;
    GlobalId id=8000;
    for(const auto& cell:m.cells3)for(int f=0;f<6;++f) {
        BoundaryFace3D face;face.global_id=id++;face.physical_tag=1;face.vertices=4;
        for(int a=0;a<4;++a)face.nodes[a]=cell.nodes[top.face_nodes[f][a]];
        auto key=face.nodes;std::sort(key.begin(),key.end());
        auto& v=faces[key];++v.first;v.second=face;
    }
    for(const auto& v:faces)if(v.second.first==1)m.faces3.push_back(v.second.second);
    initialize_serial_partition(m);return m;
}
std::vector<Point> perturb(const ScalarHexSpace& s) {
    auto x=s.points;
    for(std::size_t a=0;a<x.size();++a)if(s.boundary_tags[a].empty()) {
        const auto& p=s.points[a];
        x[a][0]+=.02*std::sin(3*p[0]+p[1]);
        x[a][1]+=.015*std::sin(2*p[1]+p[2]);
    }
    return x;
}
void verify(MPI_Comm comm,const std::filesystem::path& root) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    require_all(comm,ranks==2,"Hex MPI contract requires two ranks");
    for(int degree:{2,3})for(bool multi:{false,true}) {
        const auto global=geometry(multi);
        const auto path=root/(std::to_string(degree)+(multi?"-multi":"-single"));
        if(rank==0)prepare_partitions(global,ranks,path,degree);
        MPI_Barrier(comm);
        const auto m=read_partition(path,rank,ranks);
        const auto space=read_scalar_hex_space(path,m,degree);
        require_all(comm,!space.cells.empty(),"Fixture needs a cell on each rank");
        const auto sx=prepare_scalar_hex_space(global,std::vector<int>(fixture_cells,0),global,degree);
        HexOptions o;o.matrix_free=degree==3;
        const auto serial=optimize_hex(PETSC_COMM_SELF,global,sx,perturb(sx),o);
        const auto x=perturb(space);
        const auto distributed=optimize_hex(comm,m,space,x,o);
        std::map<GlobalId,Point> expected;
        for(std::size_t a=0;a<sx.points.size();++a)expected.emplace(sx.entity_ids[a],serial.coordinates[a]);
        bool valid=distributed.energy_after<=distributed.energy_before+1e-12&&
            std::abs(distributed.energy_after-serial.energy_after)<1e-9&&
            std::abs(distributed.after.volume-serial.after.volume)<1e-10;
        for(std::size_t a=0;a<space.points.size();++a) {
            if(!space.boundary_tags[a].empty()||(multi&&space.points[a][0]==double(fixture_cells/2)))
                valid=valid&&distributed.coordinates[a]==x[a];
            for(int c=0;c<3;++c)valid=valid&&
                std::abs(distributed.coordinates[a][c]-expected.at(space.entity_ids[a])[c])<2e-7;
        }
        require_all(comm,valid,"Distributed Hex geometry differs from serial or changed a fixed entity");
        auto bad=x;bool changed=false;
        if(rank==1&&space.owned<bad.size()){bad[space.owned][0]+=.01;changed=true;}
        require_all(comm,rank!=1||changed,"Fixture lacks a ghost");
        bool rejected=false;
        try{(void)optimize_hex(comm,m,space,bad,o);}catch(const std::runtime_error& e){
            rejected=std::string(e.what()).find("ghost geometry")!=std::string::npos;
        }
        require_all(comm,rejected,"Inconsistent Hex ghost geometry not collectively rejected");
        if(rank==0)std::cout<<"hex MPI degree="<<degree<<" multi_material="<<multi
            <<" energy="<<distributed.energy_before<<" -> "<<distributed.energy_after<<'\n';
    }
}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    try {
        if(argc!=2)throw std::runtime_error("Expected Hex test partition directory");
        int rank=0;MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
        if(rank==0){std::filesystem::remove_all(argv[1]);std::filesystem::create_directories(argv[1]);}
        MPI_Barrier(PETSC_COMM_WORLD);verify(PETSC_COMM_WORLD,argv[1]);
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);}
    return PetscFinalize();
}
