#include "eonsim/fluid_residual.hpp"
#include "boundary.hpp"
#include "../../core/collective_stage.hpp"
#include "../fsi_output_stage.hpp"
#include "eonsim/fsi_diagnostics.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::fsi_detail {
using fsi_output_detail::output_stage;

void add_quad_observation(const MeshPartition& mesh,const BoundaryFace3D& face,int nc,
                          const std::vector<double>& state,double* totals) {
    std::array<Point,4> x,current;
    for(int a=0;a<4;++a)for(int k=0;k<3;++k) {
        const auto n=face.nodes[a];
        x[a][k]=mesh.nodes[n].position[k];
        current[a][k]=x[a][k]+state[nc*n+4+k];
    }
    surface_rule(4,x,[&](const SurfaceSample& q) {
        const double w=q.weight*q.measure();
        totals[0]+=w;
        for(int a=0;a<4;++a)for(int k=0;k<3;++k) {
            const auto n=face.nodes[a];
            totals[2+k]+=w*q.value[a]*state[nc*n+4+k];
            totals[5+k]+=w*q.value[a]*state[nc*n+k];
        }
    });
    surface_rule(4,current,[&](const SurfaceSample& q) {totals[1]+=q.weight*q.measure();});
}

void add_mapped_mass(const MeshPartition& mesh,VolumeView cell,int nc,const std::vector<double>& state,
                     const MassFaces* roles,std::array<double,5>& totals) {
    on_mapped_volume(cell.nodes.size(),[&](auto tag) {
        using T=decltype(tag);
        MappedGeometry<T> g;
        std::array<Point,T::nodes> u;
        for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i) {
            const auto n=cell.nodes[a];
            g.coordinates[a][i]=mesh.nodes[n].position[i]+state[nc*n+4+i];
            u[a][i]=state[nc*n+i];
        }
        // The state has passed the full cell validity check. This integral
        // is independent of the exterior-face fluxes below.
        for(const auto& ref:fe_detail::reference_rule<T,true>()) {
            Scalar3DPoint q;
            const double w=ref.weight*map_volume_basis(g.coordinates,T::nodes,ref.basis,q,nullptr,nullptr);
            totals[0]+=w;
            for(int a=0;a<T::nodes;++a)totals[4]+=w*volume_dot(q.gradient[a],u[a]);
        }
        if(!roles)return;
        const auto& top=cell_topology3d(T::nodes);
        for(int f=0;f<top.faces;++f)if((*roles)[f]!=interior) {
            const int count=top.face_vertices[f];
            const auto& nodes=top.face_nodes[f];
            std::array<Point,4> face{};
            for(int a=0;a<count;++a)face[a]=g.coordinates[nodes[a]];
            const auto role=(*roles)[f];
            surface_rule(count,face,[&](const SurfaceSample& q) {
                for(int a=0;a<count;++a)totals[role]+=(role==inward_inlet?-1.:1.)*
                    q.weight*q.value[a]*volume_dot(q.area,u[nodes[a]]);
            });
        }
    });
}

static std::array<double,4> mapped_pressure(const MeshPartition& mesh,VolumeView cell,int f,
        const std::vector<double>& state,int nc,const FluidParameters& fluid) {
    std::array<Point,8> current{};
    for(int a=0;a<cell.nodes.size();++a)for(int k=0;k<3;++k)
        current[a][k]=mesh.nodes[cell.nodes[a]].position[k]+state[nc*cell.nodes[a]+4+k];
    const auto rule=make_scalar3d_trace_quadrature(current,cell.nodes.size(),f);
    std::array<double,4> result{};
    for(const auto& q:rule.points) {
        double p=0,normal_strain=0,flux=0;
        VolumeMatrix grad{};
        for(int a=0;a<cell.nodes.size();++a) {
            const auto slot=nc*cell.nodes[a];
            double speed=0;
            for(int k=0;k<3;++k)speed+=state[slot+k]*q.normal[k];
            p+=state[slot+3]*q.value[a];
            flux+=speed*q.value[a];
            normal_strain+=speed*volume_dot(q.gradient[a],q.normal);
            if(fluid.rheology.model!=ViscosityModel::constant)
                for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                    grad[i][j]+=(state[slot+i]-state[nc*cell.nodes[0]+i])*q.gradient[a][j];
        }
        result[0]+=q.weight;
        result[1]+=q.weight*p;
        result[2]+=q.weight*(2.*fluid_detail::effective_viscosity(fluid,grad)*normal_strain-p);
        result[3]+=q.weight*flux;
    }
    return result;
}

template<class Layout>
void write_pressure_faces(MPI_Comm comm,const MeshPartition& mesh,const std::vector<int>& tags,
    const std::vector<TaggedPressureFace>& faces,const std::vector<double>& stage,
    const std::vector<double>& endpoint,bool distinct_stage,const FluidParameters& fluid,
    int step,double time,double dt,double stage_time,const std::vector<std::array<double,2>>& pressures,std::ostream& out)
{
    constexpr std::size_t integrals_per_face=4;
    const std::size_t stride=tags.size()*integrals_per_face;
    const int samples=distinct_stage?2:1;
    std::vector<double> local(samples*stride,0.),total(local.size());
    output_stage(comm,"pressure face integration",[&] {
        for(int s=0;s<samples;++s) {
            const auto& state=s==0?stage:endpoint;
            for(const auto& face:faces) {
                const auto cell=volume_cell(mesh,face.cell);
                const auto offset=s*stride+integrals_per_face*face.tag_index;
                if(cell.nodes.size()!=4) {
                    const auto values=mapped_pressure(mesh,cell,face.local_face,state,Layout::components,fluid);
                    for(std::size_t i=0;i<values.size();++i)local[offset+i]+=values[i];
                    continue;
                }
                Tet4Topology::Nodal<Point> current,velocity;
                Tet4Topology::Nodal<double> pressure;
                for(int a=0;a<Tet4Topology::nodes;++a) {
                    const auto n=cell.nodes[a];
                    for(int c=0;c<Space3::dimension;++c) {
                        current[a][c]=mesh.nodes[n].position[c]+state[Layout::dof(n,Layout::mesh_offset+c)];
                        velocity[a][c]=state[Layout::dof(n,c)];
                    }
                    pressure[a]=state[Layout::dof(n,Layout::pressure)];
                }
                const double viscosity=fluid.rheology.model==ViscosityModel::constant ? fluid.viscosity :
                    fluid_detail::lagged_viscosity<Tet4Topology>(fluid,tet4_geometry(current),
                        [&](int a,int i){return velocity[a][i];});
                const auto values=fsi_pressure_face_integrals(current,velocity,pressure,face.local_face,viscosity);
                for(std::size_t i=0;i<values.size();++i) local[offset+i]+=values[i];
            }
        }
    });
    collective::check(comm,MPI_Reduce(local.data(),total.data(),static_cast<int>(total.size()),MPI_DOUBLE,MPI_SUM,0,comm));
    output_stage(comm,"pressure face history row",[&] {
        if(mesh.rank!=0) return;
        for(std::size_t i=0;i<tags.size();++i) {
            out<<step<<','<<time<<','<<dt<<','<<stage_time<<','<<tags[i];
            for(int s=0;s<2;++s) {
                const auto offset=(distinct_stage?s*stride:0)+i*integrals_per_face;
                const double area=total[offset],flow=total[offset+3];
                if(!(area>0)) throw std::runtime_error("Empty FSI pressure face tag "+std::to_string(tags[i]));
                const double load=pressures[i][s];
                for(double value:{area,total[offset+1]/area,total[offset+2]/area,flow,load,-load*flow}) {
                    if(!std::isfinite(value)) throw std::runtime_error("Nonfinite FSI pressure face observation");
                    out<<','<<value;
                }
            }
            out<<'\n';
        }
        out.flush();
    });
}
template void write_pressure_faces<AleComponents>(MPI_Comm,const MeshPartition&,const std::vector<int>&,
    const std::vector<TaggedPressureFace>&,const std::vector<double>&,const std::vector<double>&,
    bool,const FluidParameters&,int,double,double,double,const std::vector<std::array<double,2>>&,std::ostream&);
template void write_pressure_faces<ElasticComponents>(MPI_Comm,const MeshPartition&,const std::vector<int>&,
    const std::vector<TaggedPressureFace>&,const std::vector<double>&,const std::vector<double>&,
    bool,const FluidParameters&,int,double,double,double,const std::vector<std::array<double,2>>&,std::ostream&);

} // namespace eonsim::fsi_detail
