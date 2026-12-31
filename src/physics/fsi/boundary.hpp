#pragma once
#include "eonsim/config.hpp"
#include "eonsim/mesh.hpp"
#include "eonsim/solid_element.hpp"
#include "mapped_assembly.hpp"
#include <mpi.h>
#include <ostream>

namespace eonsim::fsi_detail {
struct TaggedPressureFace {
    std::size_t cell,tag_index;
    int local_face; ///< On a Tet4 this is the opposite vertex.
};

enum MassFace : unsigned char { interior=0, inward_inlet=1, outward_outlet=2, outward_wall=3 };
using MassFaces=std::array<MassFace,6>;
void add_mapped_mass(const MeshPartition&,VolumeView,int components,const std::vector<double>&,
                     const MassFaces*,std::array<double,5>&);
void add_quad_observation(const MeshPartition&,const BoundaryFace3D&,int components,
                          const std::vector<double>& state,double* totals);

struct CellWallSupport {
    std::size_t cell;
    WallSupportFace face;
    std::shared_ptr<const MappedWall> mapped{};
};

double inlet_profile(const FsiFlowRate& flow,const Point& x,const Point& inward);

template<class Layout>
WallSupportBalance observe_wall_support(const MeshPartition& mesh,const CellWallSupport& support,
    const std::vector<double>& displacement,const std::vector<double>& state,double displacement_dt)
{
    const auto cell=volume_cell(mesh,support.cell);
    if(support.mapped) {
        std::array<double,24> d{},v{};
        for(int a=0;a<cell.nodes.size();++a)for(int i=0;i<3;++i) {
            d[3*a+i]=displacement[3*cell.nodes[a]+i];
            v[3*a+i]=state[Layout::dof(cell.nodes[a],Layout::structure_offset+i)];
        }
        return support.mapped->apply(d.data(),v.data(),displacement_dt);
    }
    Tet4Vector::State<double> d{},v{};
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
