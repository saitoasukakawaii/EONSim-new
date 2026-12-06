#pragma once
#include "eonsim/config.hpp"
#include "eonsim/mesh.hpp"
#include "eonsim/solid_element.hpp"
#include <mpi.h>
#include <ostream>

namespace eonsim::fsi_detail {
struct TaggedPressureFace {
    std::size_t cell,tag_index;
    int opposite;
};

struct CellWallSupport {
    std::size_t cell;
    WallSupportFace face;
};

double inlet_profile(const FsiFlowRate& flow,const Point& x,const Point& inward);

template<class Layout>
WallSupportBalance observe_wall_support(const MeshPartition& mesh,const CellWallSupport& support,
    const std::vector<double>& displacement,const std::vector<double>& state,double displacement_dt)
{
    Tet4Vector::State<double> d{},v{};
    const auto& cell=mesh.cells[support.cell];
    for(int a:support.face.nodes) for(int i=0;i<Space3::dimension;++i) {
        const auto node=cell.nodes[a];
        d[Tet4Vector::dof(a,i)]=displacement[Tet4Vector::dof(node,i)];
        v[Tet4Vector::dof(a,i)]=state[Layout::dof(node,Layout::structure_offset+i)];
    }
    return support.face.evaluate(d,v,displacement_dt);
}

template<class Layout>
void write_pressure_faces(MPI_Comm comm,const MeshPartition& mesh,const std::vector<int>& tags,
    const std::vector<TaggedPressureFace>& faces,const std::vector<double>& stage,
    const std::vector<double>& endpoint,bool distinct_stage,double viscosity,
    int step,double time,double dt,double stage_time,const std::vector<std::array<double,2>>& pressures,std::ostream& out);

} // namespace eonsim::fsi_detail
