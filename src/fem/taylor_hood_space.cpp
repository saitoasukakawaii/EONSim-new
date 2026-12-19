#include "eonsim/taylor_hood_space.hpp"
#include <limits>
#include <map>
#include <stdexcept>

namespace eonsim {
namespace {
void collectively_require(MPI_Comm comm,bool valid,const char* message) {
    int local=valid?0:1,global=0;MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);
    if(global)throw std::runtime_error(message);
}
}
TaylorHoodSpace2D make_taylor_hood_space(MPI_Comm comm,const MeshPartition& mesh,
                                       const ScalarP2Space& s,StokesVelocityBasis basis) {
    int rank=0,ranks=1;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    bool valid=mesh.topological_dimension==2&&mesh.rank==rank&&mesh.ranks==ranks&&
        s.cells.size()==mesh.cells2.size()&&s.boundaries.size()==mesh.edges.size()&&
        s.points.size()==s.algebra_ids.size()&&s.points.size()==s.owners.size()&&
        s.points.size()==s.entities.size()&&s.points.size()==s.entity_ids.size()&&
        mesh.nodes.size()==mesh.algebra_ids.size()&&mesh.nodes.size()==mesh.owners.size()&&
        s.owned<=s.points.size()&&mesh.owned_nodes<=mesh.nodes.size()&&
        (basis==StokesVelocityBasis::nodal||basis==StokesVelocityBasis::hierarchical);
    for(const auto& cell:mesh.cells2)valid=valid&&cell.vertices==3;
    collectively_require(comm,valid,"Taylor-Hood requires matching Tri3/P2 velocity and P1 pressure partitions");
    std::vector<GlobalId> counts(2*ranks),uoffset(ranks+1),poffset(ranks+1),offset(ranks+1);
    const GlobalId local[2]{static_cast<GlobalId>(s.owned),static_cast<GlobalId>(mesh.owned_nodes)};
    MPI_Allgather(local,2,MPI_INT64_T,counts.data(),2,MPI_INT64_T,comm);
    for(int r=0;r<ranks;++r) {
        uoffset[r+1]=uoffset[r]+counts[2*r];poffset[r+1]=poffset[r]+counts[2*r+1];
        offset[r+1]=offset[r]+2*counts[2*r]+counts[2*r+1];
    }
    valid=s.begin==uoffset[rank]&&s.global==uoffset.back()&&mesh.owned_begin==poffset[rank]&&
        mesh.global_nodes==poffset.back()&&offset.back()<=std::numeric_limits<PetscInt>::max()&&
        2*s.points.size()+mesh.nodes.size()<=static_cast<std::size_t>(std::numeric_limits<LocalId>::max());
    for(std::size_t i=0;i<s.points.size();++i) {
        const int owner=s.owners[i];valid=valid&&owner>=0&&owner<ranks;
        if(owner>=0&&owner<ranks)valid=valid&&s.algebra_ids[i]>=uoffset[owner]&&
            s.algebra_ids[i]<uoffset[owner+1]&&((i<s.owned)==(owner==rank));
    }
    for(std::size_t i=0;i<mesh.nodes.size();++i) {
        const int owner=mesh.owners[i];valid=valid&&owner>=0&&owner<ranks;
        if(owner>=0&&owner<ranks)valid=valid&&mesh.algebra_ids[i]>=poffset[owner]&&
            mesh.algebra_ids[i]<poffset[owner+1]&&((i<mesh.owned_nodes)==(owner==rank));
    }
    collectively_require(comm,valid,"Inconsistent Taylor-Hood ownership or index range");
    TaylorHoodSpace2D result;auto& layout=result.layout;
    layout.owned=2*s.owned+mesh.owned_nodes;layout.begin=offset[rank];layout.global=offset.back();
    layout.fields["velocity"]={};layout.fields["pressure"]={};
    result.velocity_local.resize(s.points.size());result.pressure_local.resize(mesh.nodes.size());
    for(bool owned:{true,false}) {
        for(std::size_t i=0;i<s.points.size();++i)if((i<s.owned)==owned)for(int c=0;c<2;++c) {
            const int owner=s.owners[i];const auto global=offset[owner]+2*(s.algebra_ids[i]-uoffset[owner])+c;
            result.velocity_local[i][c]=layout.local_to_global.size();layout.local_to_global.push_back(global);
            if(owned) {
                layout.fields["velocity"].push_back(global);
                const bool vertex=s.entities[i][0]==s.entities[i][1];
                layout.owned_semantics.push_back({s.entity_ids[i],DofDomain::fluid,DofQuantity::velocity,
                    vertex?DofEntity::vertex:DofEntity::edge,static_cast<std::uint16_t>(c),
                    static_cast<std::uint16_t>(!vertex&&basis==StokesVelocityBasis::hierarchical),
                    static_cast<std::uint16_t>(basis==StokesVelocityBasis::nodal?3:4)});
                layout.owned_reference_coordinates.push_back(s.points[i]);
            }
        }
        for(std::size_t i=0;i<mesh.nodes.size();++i)if((i<mesh.owned_nodes)==owned) {
            const int owner=mesh.owners[i];const auto global=offset[owner]+2*counts[2*owner]+mesh.algebra_ids[i]-poffset[owner];
            result.pressure_local[i]=layout.local_to_global.size();layout.local_to_global.push_back(global);
            if(owned) {
                layout.fields["pressure"].push_back(global);
                layout.owned_semantics.push_back({mesh.nodes[i].global_id,DofDomain::fluid,DofQuantity::pressure,DofEntity::vertex,0,0,2});
                layout.owned_reference_coordinates.push_back(mesh.nodes[i].position);
            }
        }
    }
    for(std::size_t ci=0;ci<mesh.cells2.size();++ci) {
        std::array<PetscInt,12> u{};std::array<PetscInt,3> p{};
        for(int i=0;i<6;++i)for(int c=0;c<2;++c)u[2*i+c]=layout.local_to_global.at(result.velocity_local.at(s.cells[ci][i])[c]);
        for(int i=0;i<3;++i)p[i]=layout.local_to_global.at(result.pressure_local.at(mesh.cells2[ci].nodes[i]));
        result.velocity_cells.push_back(u);result.pressure_cells.push_back(p);
    }
    return result;
}

std::vector<std::array<double,2>> sample_stokes_velocity(const MeshPartition& mesh,
    const ScalarP2Space& s,const TaylorHoodSpace2D& space,const std::vector<double>& coefficients,
    StokesVelocityBasis basis) {
    (void)mesh;std::map<GlobalId,std::size_t> vertices;
    for(std::size_t i=0;i<s.entities.size();++i)if(s.entities[i][0]==s.entities[i][1])vertices[s.entities[i][0]]=i;
    std::vector<std::array<double,2>> result(s.points.size());
    for(std::size_t i=0;i<s.points.size();++i)for(int c=0;c<2;++c) {
        result[i][c]=coefficients.at(space.velocity_local[i][c]);
        if(basis==StokesVelocityBasis::hierarchical&&s.entities[i][0]!=s.entities[i][1])
            for(auto id:s.entities[i])result[i][c]+=.5*coefficients.at(space.velocity_local.at(vertices.at(id))[c]);
    }
    return result;
}

std::vector<double> sample_stokes_pressure(const MeshPartition& mesh,const ScalarP2Space& s,
    const TaylorHoodSpace2D& space,const std::vector<double>& coefficients) {
    std::map<GlobalId,std::size_t> vertices;
    for(std::size_t i=0;i<mesh.nodes.size();++i)vertices[mesh.nodes[i].global_id]=i;
    std::vector<double> result(s.points.size());
    for(std::size_t i=0;i<s.points.size();++i)
        for(auto id:s.entities[i])result[i]+=.5*coefficients.at(space.pressure_local.at(vertices.at(id)));
    return result;
}
} // namespace eonsim
