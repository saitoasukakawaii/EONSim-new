#include "eonsim/fsi.hpp"
#include "eonsim/vtu.hpp"
#include "eonsim/sampled_output.hpp"
#include "fsi_output_stage.hpp"
#include "fsi/snapshot.hpp"
#include "fsi/state.hpp"
#include "eonsim/fsi_domains.hpp"
#include "eonsim/volume_view.hpp"
#include <algorithm>

namespace eonsim {
namespace fsi_detail {
namespace {
void filter_snapshot_region(MeshPartition& mesh,int region) {
    if(mesh.general3d) {
        const auto facets=volume_boundary_incidence(mesh);
        std::size_t used=0;
        for(std::size_t i=0;i<facets.size();++i)
            if(mesh.cells3[facets[i].cell].physical_tag==region)mesh.faces3[used++]=mesh.faces3[i];
        mesh.faces3.resize(used);
        mesh.cells3.erase(std::remove_if(mesh.cells3.begin(),mesh.cells3.end(),
            [&](const Cell3D& cell){return cell.physical_tag!=region;}),mesh.cells3.end());
        return;
    }
    const auto outside=[&](const BoundaryTriangle& face) {
        return std::any_of(face.nodes.begin(),face.nodes.end(),
            [&](LocalId node){return !node_in_region(mesh,node,region);});
    };
    mesh.cells.erase(std::remove_if(mesh.cells.begin(),mesh.cells.end(),
        [&](const Tet4& cell){return cell.physical_tag!=region;}),mesh.cells.end());
    mesh.boundary.erase(std::remove_if(mesh.boundary.begin(),mesh.boundary.end(),outside),mesh.boundary.end());
}
}

template<bool Elastic>
void extract_snapshot(const MeshPartition& mesh,const FsiConfig& config,bool alpha,
                      const FsiAcceptedState& state,FsiResult& result) {
    using Layout=CoupledComponents<Space3::dimension,Elastic>;
    const bool dual=!config.domains.solid_mesh.empty();
    const auto nodes=mesh.nodes.size();
    if(result.fields.empty()) {
        result.current_mesh=mesh;
        if(dual) filter_snapshot_region(result.current_mesh,config.domains.fluid_region);
        auto add_field=[&](std::vector<PointField>& fields,const char* name,int components) {
            fields.push_back({name,components,std::vector<double>(nodes*components)});
        };
        add_field(result.fields,"velocity",3);
        add_field(result.fields,"pressure",1);
        add_field(result.fields,"mesh_displacement",3);
        if(alpha) {
            add_field(result.fields,"mesh_velocity",3);
            add_field(result.fields,"fluid_algorithmic_acceleration",3);
            add_field(result.fields,"mesh_algorithmic_acceleration",3);
        }
        if constexpr(Elastic) {
            result.solid_mesh=mesh;
            if(dual) filter_snapshot_region(result.solid_mesh,config.domains.solid_region);
            else if(mesh.general3d) {
                for(auto& cell:result.solid_mesh.cells3) {
                    const auto nodes=cell.nodes;
                    for(int a=0;a<cell.vertices;++a)cell.nodes[a]=nodes[reflected_vertex(cell.vertices,a)];
                }
                for(auto& face:result.solid_mesh.faces3)std::reverse(face.nodes.begin()+1,face.nodes.begin()+face.vertices);
            }
            else for(auto& cell:result.solid_mesh.cells) std::swap(cell.nodes[1],cell.nodes[2]);
            add_field(result.solid_fields,"velocity",3);
            add_field(result.solid_fields,"displacement",3);
            if(alpha) add_field(result.solid_fields,"algorithmic_acceleration",3);
        }
    }
    for(std::size_t n=0;n<nodes;++n) {
        const auto& reference=mesh.nodes[n].position;
        result.fields[1].values[n]=state.physical[Layout::dof(n,Layout::pressure)];
        for(int c=0;c<3;++c) {
            const auto i=Space3::dimension*n+c;
            const auto displacement=state.physical[Layout::dof(n,Layout::mesh_offset+c)];
            result.fields[0].values[i]=state.physical[Layout::dof(n,c)];
            result.fields[2].values[i]=displacement;
            result.current_mesh.nodes[n].position[c]=reference[c]+displacement;
            if constexpr(Elastic) {
                result.solid_fields[0].values[i]=state.physical[Layout::dof(n,Layout::structure_offset+c)];
                const auto solid_reference=(!dual&&c==0)?1+config.thickness*(1-reference[0]):reference[c];
                result.solid_mesh.nodes[n].position[c]=solid_reference+state.solid_d[i];
            }
        }
    }
    if constexpr(Elastic) result.solid_fields[1].values=state.solid_d;
    if(alpha) {
        result.fields[3].values=state.mesh_velocity;
        result.fields[4].values=state.fluid_rate;
        result.fields[5].values=state.mesh_acceleration;
        if constexpr(Elastic) result.solid_fields[2].values=state.solid_acceleration;
    }
}
template void extract_snapshot<true>(const MeshPartition&,const FsiConfig&,bool,const FsiAcceptedState&,FsiResult&);
template void extract_snapshot<false>(const MeshPartition&,const FsiConfig&,bool,const FsiAcceptedState&,FsiResult&);
} // namespace fsi_detail

using fsi_output_detail::output_stage;
void write_fsi_fields(MPI_Comm comm,const std::filesystem::path& path,const FsiResult& result) {
    const auto solid=path.parent_path()/(path.stem().string()+"_solid.vtu");
    if(result.current_mesh.reference_projection&&!hdf5_output_enabled()) {
        SampledGrid fluid_grid,solid_grid;
        output_stage(comm,"projected snapshot sampling",[&] {
            fluid_grid=sample_tet_grid(result.current_mesh);
            if(!result.solid_fields.empty())solid_grid=sample_tet_grid(result.solid_mesh);
        });
        // Each writer is itself collective. Both stable entries are published
        // before the caller adds the accepted pair to its time-series indices.
        write_sampled_fields(comm,path,fluid_grid,result.fields);
        if(!result.solid_fields.empty())write_sampled_fields(comm,solid,solid_grid,result.solid_fields);
        return;
    }
    output_stage(comm,"piece write",[&] {
        write_fields(path,result.current_mesh,result.fields);
        if(!result.solid_fields.empty()) write_fields(solid,result.solid_mesh,result.solid_fields);
    });
    output_stage(comm,"index publication",[&] {
        if(result.current_mesh.rank!=0) return;
        write_field_index(path,result.current_mesh.ranks,result.fields);
        if(!result.solid_fields.empty()) write_field_index(solid,result.current_mesh.ranks,result.solid_fields);
    });
}

} // namespace eonsim
