#include "eonsim/mesh_import.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>

namespace eonsim {
namespace {
using FaceKey=std::vector<LocalId>;
struct FaceOccurrence { std::size_t cell;FaceKey oriented; };
bool opposite_cycle(const FaceKey& a,const FaceKey& b) {
    if(a.size()!=b.size())return false;
    const auto n=a.size();
    for(std::size_t shift=0;shift<n;++shift) {
        bool opposite=true;
        for(std::size_t i=0;i<n;++i)opposite&=a[i]==b[(shift+n-i)%n];
        if(opposite)return true;
    }
    return false;
}
} // namespace

MeshPartition read_gmsh3d(const std::filesystem::path& path) {
    return build_general3d(read_gmsh(path));
}

MeshPartition build_general3d(const MeshImportData& input,bool allow_disjoint) {
    if(input.topological_dimension!=3)throw std::runtime_error("Scalar 3D requires three-dimensional volume cells");
    MeshPartition mesh;mesh.general3d=true;mesh.nodes=input.nodes;mesh.physical_names=input.physical_names;
    std::map<FaceKey,std::vector<FaceOccurrence>> faces;
    std::set<FaceKey> unique_cells;
    std::vector<bool> used(mesh.nodes.size(),false);
    for(const auto& e:input.elements) {
        if(cell_dimension(e.type)<2)continue;
        if(e.physical_tags.size()!=1)throw std::runtime_error("Scalar 3D cells and exterior faces require exactly one physical group");
        const int vertices=cell_vertices(e.type),tag=e.physical_tags.front();
        if(tag<=0 || e.nodes.size()!=static_cast<std::size_t>(vertices) ||
           std::any_of(e.nodes.begin(),e.nodes.end(),[&](LocalId n) {
               return n<0 || static_cast<std::size_t>(n)>=input.nodes.size();
           }))
            throw std::runtime_error("Invalid general 3D connectivity or physical tag");
        if(cell_dimension(e.type)==2) {
            BoundaryFace3D face;face.global_id=e.source_id;face.physical_tag=tag;face.vertices=vertices;
            std::copy(e.nodes.begin(),e.nodes.end(),face.nodes.begin());mesh.faces3.push_back(face);continue;
        }
        Cell3D cell;cell.global_id=e.source_id;cell.physical_tag=tag;cell.vertices=vertices;
        std::copy(e.nodes.begin(),e.nodes.end(),cell.nodes.begin());
        auto key=e.nodes;std::sort(key.begin(),key.end());
        if(!unique_cells.insert(key).second)throw std::runtime_error("Duplicate scalar 3D volume cell");
        std::array<Point,8> xyz{};
        for(int a=0;a<vertices;++a) {used[cell.nodes[a]]=true;xyz[a]=mesh.nodes[cell.nodes[a]].position;}
        validate_scalar3d_geometry(xyz,vertices);
        const auto& topology=cell_topology3d(vertices);
        for(int f=0;f<topology.faces;++f) {
            FaceKey oriented;
            for(int a=0;a<topology.face_vertices[f];++a)oriented.push_back(cell.nodes[topology.face_nodes[f][a]]);
            auto sorted=oriented;std::sort(sorted.begin(),sorted.end());
            auto& adjacent=faces[sorted];adjacent.push_back({mesh.cells3.size(),oriented});
            if(adjacent.size()>2||(adjacent.size()==2&&!opposite_cycle(adjacent[0].oriented,adjacent[1].oriented)))
                throw std::runtime_error("Non-manifold, overlapping or inconsistently oriented scalar 3D face");
        }
        mesh.cells3.push_back(cell);
    }
    if(mesh.cells3.empty()||std::find(used.begin(),used.end(),false)!=used.end())
        throw std::runtime_error("Scalar 3D requires volume cells and no unused vertices");
    // A quadrilateral and its diagonal triangles are not one conforming facet.
    // Reject this common Tet/Hex mismatch even if both sides were tagged as an
    // exterior surface; a boundary label cannot turn it into a shared trace.
    for(const auto& entry:faces)if(entry.first.size()==4&&entry.second.size()==1) {
        for(int omitted=0;omitted<4;++omitted) {
            FaceKey triangle;
            for(int a=0;a<4;++a)if(a!=omitted)triangle.push_back(entry.first[a]);
            if(faces.count(triangle))throw std::runtime_error("Nonconforming quadrilateral-versus-triangle volume interface");
        }
    }
    std::set<FaceKey> boundary;
    for(auto& face:mesh.faces3) {
        FaceKey key(face.nodes.begin(),face.nodes.begin()+face.vertices);std::sort(key.begin(),key.end());
        const auto found=faces.find(key);
        if(found==faces.end()||found->second.size()!=1||!boundary.insert(key).second)
            throw std::runtime_error("Scalar 3D boundary face is duplicate or is not exterior");
        const auto& oriented=found->second.front().oriented;
        // Gmsh may list the boundary with either normal or a shifted first
        // vertex. A crossing Quad4 has different edges despite the same IDs.
        FaceKey supplied(face.nodes.begin(),face.nodes.begin()+face.vertices);
        if(!opposite_cycle(oriented,supplied)) {
            std::reverse(supplied.begin(),supplied.end());
            if(!opposite_cycle(oriented,supplied))
                throw std::runtime_error("Scalar 3D boundary face has invalid cyclic connectivity");
        }
        std::copy(oriented.begin(),oriented.end(),face.nodes.begin());
    }
    std::vector<std::vector<std::size_t>> neighbors(mesh.cells3.size());
    for(const auto& face:faces) {
        if(face.second.size()==1&&!boundary.count(face.first))
            throw std::runtime_error("Every scalar 3D exterior face needs a tag; nonconforming faces are unsupported");
        if(face.second.size()==2) {
            const auto a=face.second[0].cell,b=face.second[1].cell;
            neighbors[a].push_back(b);neighbors[b].push_back(a);
        }
    }
    std::vector<std::size_t> pending,vertex_domain;
    std::vector<bool> visited(mesh.cells3.size(),false);
    for(std::size_t seed=0;seed<mesh.cells3.size();++seed) if(!visited[seed]) {
        pending.clear();pending.push_back(seed);visited[seed]=true;
        for(std::size_t i=0;i<pending.size();++i)for(auto cell:neighbors[pending[i]])if(!visited[cell]) {
            visited[cell]=true;pending.push_back(cell);
        }
        if(pending.size()==mesh.cells3.size())break;
        if(!allow_disjoint)throw std::runtime_error("Scalar 3D currently requires one face-connected volume domain");
        // Two domains touching only along an edge or vertex would share nodal
        // unknowns. Only genuinely disjoint components admit independent fields.
        mesh.disjoint_volumes=true;
        if(vertex_domain.empty())vertex_domain.assign(mesh.nodes.size(),mesh.cells3.size());
        for(auto index:pending) {
            const auto& cell=mesh.cells3[index];
            for(int a=0;a<cell.vertices;++a) {
                auto& domain=vertex_domain[cell.nodes[a]];
                if(domain!=mesh.cells3.size()&&domain!=seed)
                    throw std::runtime_error("Disjoint volume domains must not share vertices");
                domain=seed;
            }
        }
    }
    initialize_serial_partition(mesh);
    return mesh;
}
} // namespace eonsim
