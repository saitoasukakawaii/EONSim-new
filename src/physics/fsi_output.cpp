#include "eonsim/fsi.hpp"
#include "eonsim/vtu.hpp"
#include "fsi_output_stage.hpp"

namespace eonsim {
using fsi_output_detail::output_stage;
void write_fsi_fields(MPI_Comm comm,const std::filesystem::path& path,const FsiResult& result) {
    const auto solid=path.parent_path()/(path.stem().string()+"_solid.vtu");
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
