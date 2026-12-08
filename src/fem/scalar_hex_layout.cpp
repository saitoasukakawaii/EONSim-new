#include "eonsim/scalar_hex_layout.hpp"
#include <cmath>
#include <limits>
#include <set>

namespace eonsim {
AlgebraLayout make_scalar_hex_layout(MPI_Comm comm,const MeshPartition& mesh,const ScalarHexSpace& s) {
    int rank=0,ranks=1;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    bool valid=mesh.rank==rank&&mesh.ranks==ranks&&mesh.general3d&&mesh.topological_dimension==3&&
        (s.degree==2||s.degree==3)&&s.cells.size()==mesh.cells3.size()&&s.boundaries.size()==mesh.faces3.size()&&
        s.owned<=s.points.size()&&s.points.size()==s.algebra_ids.size()&&s.points.size()==s.owners.size()&&
        s.points.size()==s.entities.size()&&s.points.size()==s.entity_ids.size()&&s.points.size()==s.boundary_tags.size()&&
        s.global>0&&s.global<=std::numeric_limits<PetscInt>::max()&&s.points.size()<=static_cast<std::size_t>(std::numeric_limits<LocalId>::max());
    int local=valid?0:1,failed=0;MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm);
    if(failed)throw std::runtime_error("Invalid high-order Hex partition layout");
    std::vector<GlobalId> counts(ranks),offsets(ranks+1);const GlobalId owned=s.owned;
    MPI_Allgather(&owned,1,MPI_INT64_T,counts.data(),1,MPI_INT64_T,comm);
    for(int r=0;r<ranks;++r)offsets[r+1]=offsets[r]+counts[r];
    valid=s.begin==offsets[rank]&&s.global==offsets.back();
    std::set<GlobalId> algebra;std::set<HexDofKey> keys;
    for(std::size_t i=0;i<s.points.size();++i) {
        const auto owner=s.owners[i];valid=valid&&owner>=0&&owner<ranks&&s.entities[i].dimension<=3&&
            algebra.insert(s.algebra_ids[i]).second&&keys.insert(s.entities[i]).second;
        if(owner>=0&&owner<ranks)valid=valid&&s.algebra_ids[i]>=offsets[owner]&&s.algebra_ids[i]<offsets[owner+1]&&
            ((i<s.owned)==(owner==rank));
        if(i<s.owned)valid=valid&&s.algebra_ids[i]==s.begin+static_cast<GlobalId>(i);
        for(double x:s.points[i])valid=valid&&std::isfinite(x);
    }
    const int n=s.degree+1;
    for(const auto& cell:mesh.cells3)valid=valid&&cell.vertices==8;
    for(const auto& cell:s.cells) {
        valid=valid&&cell.size()==static_cast<std::size_t>(n*n*n);
        for(auto i:cell)valid=valid&&i>=0&&static_cast<std::size_t>(i)<s.points.size();
    }
    for(const auto& face:s.boundaries) {
        valid=valid&&face.size()==static_cast<std::size_t>(n*n);
        for(auto i:face)valid=valid&&i>=0&&static_cast<std::size_t>(i)<s.points.size();
    }
    local=valid?0:1;MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm);
    if(failed)throw std::runtime_error("Inconsistent high-order Hex ownership, connectivity or index range");
    // Owner ranges alone do not establish identity: permuting two ghost rows
    // within one owner range would silently connect distinct Qp entities.
    // Ask each owner only for the keys of its requested ghost rows.
    constexpr int record=19;const auto ghosts=s.points.size()-s.owned;
    valid=ghosts<=static_cast<std::size_t>(std::numeric_limits<int>::max()/record);
    local=valid?0:1;MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm);
    if(failed)throw std::runtime_error("Hex ghost identity exchange exceeds MPI count range");
    std::vector<int> send(ranks),receive(ranks),send_offset(ranks),receive_offset(ranks);
    for(std::size_t i=s.owned;i<s.points.size();++i)++send[s.owners[i]];
    MPI_Alltoall(send.data(),1,MPI_INT,receive.data(),1,MPI_INT,comm);
    GlobalId received=0,sent=0;
    for(int r=0;r<ranks;++r) {
        send_offset[r]=sent;
        if(received<=std::numeric_limits<int>::max())receive_offset[r]=received;
        sent+=send[r];received+=receive[r];
    }
    valid=received<=std::numeric_limits<int>::max()/record;
    local=valid?0:1;MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm);
    if(failed)throw std::runtime_error("Hex ghost identity exchange exceeds MPI count range");
    std::vector<GlobalId> requests(ghosts),incoming(received);std::vector<std::size_t> positions(ghosts);
    auto cursor=send_offset;
    for(std::size_t i=s.owned;i<s.points.size();++i) {
        const auto at=cursor[s.owners[i]]++;requests[at]=s.algebra_ids[i];positions[at]=i;
    }
    MPI_Alltoallv(requests.data(),send.data(),send_offset.data(),MPI_INT64_T,
                  incoming.data(),receive.data(),receive_offset.data(),MPI_INT64_T,comm);
    const auto pack=[&](std::size_t i,GlobalId* out) {
        const auto& key=s.entities[i];out[0]=key.dimension;out[1]=key.cell;
        for(int v=0;v<8;++v){out[2+v]=key.vertices[v];out[10+v]=key.weights[v];}
        out[18]=s.entity_ids[i];
    };
    std::vector<GlobalId> answers(record*received),replies(record*ghosts);
    for(std::size_t i=0;i<incoming.size();++i) {
        if(incoming[i]<s.begin||incoming[i]>=s.begin+static_cast<GlobalId>(s.owned))valid=false;
        else pack(incoming[i]-s.begin,answers.data()+record*i);
    }
    local=valid?0:1;MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm);
    if(failed)throw std::runtime_error("Hex ghost request does not belong to its algebra owner");
    for(int r=0;r<ranks;++r){send[r]*=record;receive[r]*=record;send_offset[r]*=record;receive_offset[r]*=record;}
    MPI_Alltoallv(answers.data(),receive.data(),receive_offset.data(),MPI_INT64_T,
                  replies.data(),send.data(),send_offset.data(),MPI_INT64_T,comm);
    for(std::size_t i=0;i<ghosts;++i) {
        std::array<GlobalId,record> expected{};pack(positions[i],expected.data());
        for(int v=0;v<record;++v)valid=valid&&expected[v]==replies[record*i+v];
    }
    local=valid?0:1;MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm);
    if(failed)throw std::runtime_error("Hex ghost entity does not match its algebra owner");
    AlgebraLayout result;result.owned=s.owned;result.begin=s.begin;result.global=s.global;
    result.local_to_global.assign(s.algebra_ids.begin(),s.algebra_ids.end());result.fields["scalar"]={};
    const DofEntity kinds[4]{DofEntity::vertex,DofEntity::edge,DofEntity::face,DofEntity::cell};
    for(std::size_t i=0;i<s.owned;++i) {
        result.fields["scalar"].push_back(s.algebra_ids[i]);
        result.owned_semantics.push_back({s.entity_ids[i],DofDomain::scalar,DofQuantity::scalar_value,kinds[s.entities[i].dimension],
            0,0,static_cast<std::uint16_t>(s.degree+3)});
        result.owned_reference_coordinates.push_back(s.points[i]);
    }
    return result;
}
} // namespace eonsim
