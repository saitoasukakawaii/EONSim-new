#include "eonsim/scalar_hex_space.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

namespace eonsim {
int hex_tensor_index(int n,int i,int j,int k) {return i+n*(j+n*k);}
HexDofKey make_hex_dof_key(const std::array<GlobalId,8>& vertices,GlobalId cell,int p,
                          const std::array<int,3>& node) {
    if(p!=2&&p!=3)throw std::runtime_error("Hex field degree must be 2 or 3");
    HexDofKey key;for(int x:node) {
        if(x<0||x>p)throw std::runtime_error("Invalid Hex tensor node");
        if(x>0&&x<p)++key.dimension;
    }
    if(key.dimension==3)key.cell=cell;
    const auto& topology=cell_topology3d(8);std::vector<std::pair<GlobalId,int>> terms;
    int divisor=0;
    for(int v=0;v<8;++v) {
        int weight=1;
        for(int d=0;d<3;++d)weight*=topology.reference[v][d]==0?p-node[d]:node[d];
        if(weight) {terms.emplace_back(vertices[v],weight);divisor=std::gcd(divisor,weight);}
    }
    std::sort(terms.begin(),terms.end());
    if(terms.size()!=static_cast<std::size_t>(1<<key.dimension))throw std::runtime_error("Invalid Hex entity support");
    for(std::size_t i=0;i<terms.size();++i) {
        key.vertices[i]=terms[i].first;key.weights[i]=terms[i].second/divisor;
        if(i&&terms[i-1].first==terms[i].first)throw std::runtime_error("Repeated Hex geometry vertex");
    }
    return key;
}
std::vector<int> hex_face_dofs(int p,int face) {
    if((p!=2&&p!=3)||face<0||face>=6)throw std::runtime_error("Invalid Hex field face");
    const int n=p+1;std::vector<int> result;
    for(int b=0;b<n;++b)for(int a=0;a<n;++a) {
        const int i=face==3?p:face==5?0:a;
        const int j=face==2?0:face==4?p:(face==3||face==5?a:b);
        const int k=face==0?0:face==1?p:b;
        result.push_back(hex_tensor_index(n,i,j,k));
    }
    return result;
}
ScalarHexSpace prepare_scalar_hex_space(const MeshPartition& mesh,const std::vector<int>& owners,
                                        const MeshPartition& local,int p) {
    if(!mesh.general3d||owners.size()!=mesh.cells3.size()||local.rank<0||local.rank>=local.ranks||(p!=2&&p!=3))
        throw std::runtime_error("Invalid high-order Hex preparation input");
    const int n=p+1;
    struct Entity {Point point{};int owner=0;GlobalId stable=0,algebra=0;std::set<int> tags;};
    std::map<HexDofKey,Entity> entities;
    std::map<GlobalId,std::vector<HexDofKey>> cells,boundaries;
    std::map<std::vector<GlobalId>,std::pair<GlobalId,int>> faces;
    std::map<GlobalId,Point> vertices;
    for(const auto& node:mesh.nodes)vertices.emplace(node.global_id,node.position);
    for(std::size_t ci=0;ci<mesh.cells3.size();++ci) {
        const auto& cell=mesh.cells3[ci];const int owner=owners[ci];
        if(cell.vertices!=8||owner<0||owner>=local.ranks)throw std::runtime_error("Q2/Q3 requires only Hex8 cells and valid owners");
        std::array<GlobalId,8> ids{};for(int i=0;i<8;++i)ids[i]=mesh.nodes.at(cell.nodes[i]).global_id;
        std::vector<HexDofKey> keys;
        for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i) {
            const auto key=make_hex_dof_key(ids,cell.global_id,p,{i,j,k});keys.push_back(key);
            Point position{};int denominator=0;
            for(int v=0;v<(1<<key.dimension);++v)denominator+=key.weights[v];
            for(int v=0;v<(1<<key.dimension);++v)for(int d=0;d<3;++d)
                position[d]+=double(key.weights[v])/denominator*vertices.at(key.vertices[v])[d];
            auto found=entities.emplace(key,Entity{position,owner,0,0,{}}).first;
            found->second.owner=std::min(found->second.owner,owner);
            for(int d=0;d<3;++d)if(!std::isfinite(position[d])||std::abs(position[d]-found->second.point[d])>1e-13*std::max(1.,std::abs(position[d])))
                throw std::runtime_error("Shared Hex entity geometry disagrees");
        }
        if(!cells.emplace(cell.global_id,std::move(keys)).second)throw std::runtime_error("Duplicate Hex cell identity");
        const auto& topology=cell_topology3d(8);
        for(int face=0;face<6;++face) {
            std::vector<GlobalId> key;for(int v:topology.face_nodes[face])key.push_back(ids[v]);
            std::sort(key.begin(),key.end());faces[key]={cell.global_id,face};
        }
    }
    for(const auto& face:mesh.faces3) {
        if(face.vertices!=4)throw std::runtime_error("High-order Hex boundary must be a quadrilateral");
        std::vector<GlobalId> key;for(int v:face.nodes)key.push_back(mesh.nodes.at(v).global_id);
        std::sort(key.begin(),key.end());const auto adjacent=faces.at(key);std::vector<HexDofKey> keys;
        for(int i:hex_face_dofs(p,adjacent.second)) {
            const auto& entity=cells.at(adjacent.first)[i];keys.push_back(entity);entities.at(entity).tags.insert(face.physical_tag);
        }
        if(!boundaries.emplace(face.global_id,std::move(keys)).second)throw std::runtime_error("Duplicate Hex boundary identity");
    }
    GlobalId stable=0;for(auto& item:entities)item.second.stable=stable++;
    ScalarHexSpace result;result.degree=p;
    for(int rank=0;rank<local.ranks;++rank) {
        if(rank==local.rank)result.begin=result.global;
        for(auto& item:entities)if(item.second.owner==rank) {
            item.second.algebra=result.global++;if(rank==local.rank)++result.owned;
        }
    }
    std::set<HexDofKey> needed;
    for(const auto& cell:local.cells3) {const auto& keys=cells.at(cell.global_id);needed.insert(keys.begin(),keys.end());}
    for(const auto& item:entities)if(item.second.owner==local.rank)needed.insert(item.first);
    if(needed.size()>static_cast<std::size_t>(std::numeric_limits<LocalId>::max()))throw std::runtime_error("Hex local field exceeds LocalId");
    std::map<HexDofKey,LocalId> indices;
    for(bool owned:{true,false})for(const auto& key:needed) {
        const auto& entity=entities.at(key);if((entity.owner==local.rank)!=owned)continue;
        indices[key]=result.points.size();result.entities.push_back(key);result.points.push_back(entity.point);
        result.owners.push_back(entity.owner);result.entity_ids.push_back(entity.stable);result.algebra_ids.push_back(entity.algebra);
        result.boundary_tags.emplace_back(entity.tags.begin(),entity.tags.end());
    }
    for(const auto& cell:local.cells3) {
        std::vector<LocalId> dofs;for(const auto& key:cells.at(cell.global_id))dofs.push_back(indices.at(key));
        result.cells.push_back(std::move(dofs));
    }
    for(const auto& face:local.faces3) {
        std::vector<LocalId> dofs;for(const auto& key:boundaries.at(face.global_id))dofs.push_back(indices.at(key));
        result.boundaries.push_back(std::move(dofs));
    }
    return result;
}
} // namespace eonsim
