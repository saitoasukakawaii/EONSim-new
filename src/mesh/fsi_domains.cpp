#include "eonsim/fsi_domains.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/tet4.hpp"
#include "eonsim/reference_projection.hpp"
#include "eonsim/mesh_import.hpp"
#include "eonsim/volume_view.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
namespace eonsim {
namespace {
std::pair<MeshPartition,MeshPartition> read_pair(const std::filesystem::path& path,const FsiDomains& config) {
    auto fluid=read_gmsh(path),solid=read_gmsh(config.solid_mesh);
    const auto mapped=[](const MeshImportData& input) {
        return std::any_of(input.elements.begin(),input.elements.end(),[](const ImportElement& e) {
            return cell_dimension(e.type)==3&&e.type!=CellType::tet4;
        });
    };
    // Both sides must use the same representation, even for a purely
    // tetrahedral wall on a prismatic fluid boundary layer.
    if(mapped(fluid)||mapped(solid)) {
        if(config.reference_projection)throw std::runtime_error("Nonmatching interfaces currently require Tet4 domains");
        return {build_general3d(fluid),build_general3d(solid)};
    }
    return {build_tet4(fluid),build_tet4(solid)};
}

void match_faces(const MeshPartition& fluid,const MeshPartition& solid,const FsiDomains& config,
                 const std::vector<LocalId>& mapping) {
    std::map<VolumeFaceKey,BoundaryFace3D> faces;
    for(const auto& face:fluid.faces3) if(face.physical_tag==config.fluid_interface)
        faces.emplace(volume_face_key(face),face);
    for(auto face:solid.faces3) if(face.physical_tag==config.solid_interface) {
        const int n=face.vertices;
        for(int a=0;a<n;++a)face.nodes[a]=mapping[face.nodes[a]];
        const auto found=faces.find(volume_face_key(face));
        if(found==faces.end())throw std::runtime_error("Nonconforming FSI interface face (expected complete Tri3 or Quad4)");
        // Both inputs have outward cycles. Opposite cycles guarantee the same
        // bilinear trace (including warped quads) and opposite area vectors
        // everywhere after the shared coordinates are identified.
        const auto& other=found->second.nodes;
        int shift=0;
        while(shift<n&&other[shift]!=face.nodes[0])++shift;
        for(int a=0;a<n;++a)if(other[(shift+n-a)%n]!=face.nodes[a])
            throw std::runtime_error("FSI interface faces require opposite outward cycles");
        faces.erase(found);
    }
    if(!faces.empty())throw std::runtime_error("Incomplete FSI interface faces");
}
} // namespace
bool node_in_region(const MeshPartition& mesh,std::size_t node,int tag) {
    const auto& tags=mesh.node_cell_tags.at(node); return std::find(tags.begin(),tags.end(),tag)!=tags.end();
}
MeshPartition read_fsi_domains(const std::filesystem::path& path,const FsiDomains& config)
{
    const auto [fluid,solid]=read_pair(path,config);
    std::set<LocalId> fn,sn;
    std::set<int> ft,st;
    const auto collect=[](const MeshPartition& mesh,int tag,auto& tags,auto& nodes) {
        for(std::size_t i=0;i<exterior_size(mesh);++i) {
            const auto face=exterior_face(mesh,i);
            tags.insert(face.physical_tag);
            if(face.physical_tag==tag)nodes.insert(face.nodes.begin(),face.nodes.end());
        }
    };
    collect(fluid,config.fluid_interface,ft,fn);
    collect(solid,config.solid_interface,st,sn);
    if(fn.empty()||sn.empty()||(!config.reference_projection&&fn.size()!=sn.size())) throw std::runtime_error("FSI interface node count mismatch");
    for(int t:ft) if(st.count(t)) throw std::runtime_error("Independent FSI boundary tags must be disjoint");
    for(int t:config.pressure_tags) if(!ft.count(t)) throw std::runtime_error("FSI pressure tag missing");
    for(const auto& support:config.wall_supports) if(!st.count(support.first))
        throw std::runtime_error("FSI wall support requires a solid exterior tag: "+std::to_string(support.first));
    auto check_tags=[](const auto& entries,const auto& tags) { for(const auto& c:entries) if(!tags.count(c.tag)) throw std::runtime_error("FSI constraint tag missing"); };
    check_tags(config.fluid_constraints,ft); check_tags(config.mesh_constraints,ft); check_tags(config.solid_constraints,st);
    std::vector<LocalId> mapping(solid.nodes.size(),-1);
    if(!config.reference_projection) {
    using Bin=Space3::Vector<long long>;
    auto bin=[&](const Point& p) { Bin b{}; for(int c=0;c<Space3::dimension;++c) {
        const double v=std::floor(p[c]/config.match_tolerance);
        if(!std::isfinite(v)||std::abs(v)>double(std::numeric_limits<long long>::max()/2)) throw std::runtime_error("Interface coordinates/tolerance exceed search index range");
        b[c]=static_cast<long long>(v);
    } return b; };
    std::map<Bin,std::vector<LocalId>> bins;
    for(auto n:fn) bins[bin(fluid.nodes[n].position)].push_back(n);
    std::set<LocalId> used;
    for(auto n:sn) {
        const auto& x=solid.nodes[n].position; const auto center=bin(x); LocalId match=-1;
        for(int i=-1;i<=1;++i) for(int j=-1;j<=1;++j) for(int k=-1;k<=1;++k) {
            const auto found=bins.find({center[0]+i,center[1]+j,center[2]+k}); if(found==bins.end()) continue;
            for(auto m:found->second) {
                double distance=0; for(int c=0;c<Space3::dimension;++c) distance=std::max(distance,std::abs(x[c]-fluid.nodes[m].position[c]));
                if(distance<=config.match_tolerance) { if(match>=0) throw std::runtime_error("Ambiguous FSI interface match"); match=m; }
            }
        }
        if(match<0||!used.insert(match).second) throw std::runtime_error("Unmatched or non-bijective FSI interface");
        mapping[n]=match;
    }
    if(fluid.general3d) match_faces(fluid,solid,config,mapping);
    else {
    const auto ff=build_boundary_facets(fluid),sf=build_boundary_facets(solid);
    std::map<Tri3Topology::Nodal<LocalId>,TriangleGeometry> faces;
    for(std::size_t f=0;f<fluid.boundary.size();++f) if(fluid.boundary[f].physical_tag==config.fluid_interface) {
        auto key=fluid.boundary[f].nodes; std::sort(key.begin(),key.end()); faces.emplace(key,boundary_geometry(fluid,f,ff[f]));
    }
    std::set<Tri3Topology::Nodal<LocalId>> matched;
    for(std::size_t f=0;f<solid.boundary.size();++f) if(solid.boundary[f].physical_tag==config.solid_interface) {
        auto key=solid.boundary[f].nodes; for(auto& n:key) n=mapping[n]; std::sort(key.begin(),key.end());
        const auto found=faces.find(key); if(found==faces.end()||!matched.insert(key).second) throw std::runtime_error("Nonconforming FSI interface triangulation");
        const auto g=boundary_geometry(solid,f,sf[f]); double dot=0;
        for(int c=0;c<Space3::dimension;++c) dot+=g.normal[c]*found->second.normal[c];
        if(dot> -1+1e-8 || std::abs(g.area-found->second.area)>1e-8*std::max(g.area,found->second.area)) throw std::runtime_error("FSI interface normals/areas mismatch");
    }
    if(matched.size()!=faces.size()) throw std::runtime_error("Incomplete FSI interface faces");
    }
    }
    MeshPartition joined; joined.nodes=fluid.nodes;joined.general3d=fluid.general3d;
    for(std::size_t n=0;n<solid.nodes.size();++n) if(mapping[n]<0) {
        if(joined.nodes.size()>=static_cast<std::size_t>(std::numeric_limits<LocalId>::max())) throw std::runtime_error("Joined mesh exceeds local index range");
        mapping[n]=joined.nodes.size(); joined.nodes.push_back(solid.nodes[n]);
    }
    for(std::size_t n=0;n<joined.nodes.size();++n) joined.nodes[n].global_id=n+1;
    for(bool is_solid:{false,true}) {
        const auto& mesh=is_solid?solid:fluid;
        if(joined.general3d) {
            for(auto cell:mesh.cells3) {
                if(cell.physical_tag!=(is_solid?config.solid_region:config.fluid_region))
                    throw std::runtime_error("Unexpected independent FSI volume tag");
                if(is_solid) {
                    std::array<Point,8> x{};
                    bool changed=false;
                    for(int a=0;a<cell.vertices;++a) {
                        const auto n=cell.nodes[a];
                        cell.nodes[a]=mapping[n];
                        x[a]=joined.nodes[cell.nodes[a]].position;
                        changed|=x[a]!=mesh.nodes[n].position;
                    }
                    if(changed)validate_scalar3d_geometry(x,cell.vertices);
                }
                cell.global_id=joined.cells3.size()+1; joined.cells3.push_back(cell);
            }
            for(auto face:mesh.faces3) if(face.physical_tag!=(is_solid?config.solid_interface:config.fluid_interface)) {
                if(is_solid)for(int a=0;a<face.vertices;++a)face.nodes[a]=mapping[face.nodes[a]];
                face.global_id=joined.faces3.size()+1;joined.faces3.push_back(face);
            }
            continue;
        }
        for(auto cell:mesh.cells) {
            if(cell.physical_tag!=(is_solid?config.solid_region:config.fluid_region)) throw std::runtime_error("Unexpected independent FSI volume tag");
            Tet4Topology::Nodal<Point> x; for(int a=0;a<Tet4Topology::nodes;++a) x[a]=mesh.nodes[cell.nodes[a]].position;
            (void)tet4_geometry(x);
            if(is_solid) for(auto& n:cell.nodes) n=mapping[n];
            cell.global_id=joined.cells.size()+1; joined.cells.push_back(cell);
        }
        for(auto f:mesh.boundary) if(config.reference_projection||f.physical_tag!=(is_solid?config.solid_interface:config.fluid_interface)) {
            if(is_solid) for(auto& n:f.nodes) n=mapping[n];
            f.global_id=joined.boundary.size()+1; joined.boundary.push_back(f);
        }
    }
    if(config.reference_projection)build_reference_projection(joined,config.fluid_interface,config.solid_interface,config.match_tolerance);
    initialize_serial_partition(joined); return joined;
}
}
