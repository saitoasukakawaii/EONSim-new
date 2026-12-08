#include "eonsim/fsi.hpp"
#include "eonsim/vtu.hpp"
#include "eonsim/sampled_output.hpp"
#include "fsi_output_stage.hpp"

namespace eonsim {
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
