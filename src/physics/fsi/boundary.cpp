#include "boundary.hpp"
#include "../../core/collective_stage.hpp"
#include "../fsi_output_stage.hpp"
#include "eonsim/fsi_diagnostics.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::fsi_detail {
using fsi_output_detail::output_stage;
// The circular profile is radial within its own plane. Evaluate it once per
// node before normalizing the complete discrete face flux over all ranks.
double inlet_profile(const FsiFlowRate& flow,const Point& x,const Point& inward) {
    if(flow.circular) {
        Point offset{};
        double distance=0,scale=std::max(1.0,flow.radius);
        for(int j=0;j<3;++j) {
            offset[j]=x[j]-flow.center[j];
            distance+=offset[j]*inward[j];
            scale=std::max({scale,std::abs(x[j]),std::abs(flow.center[j])});
        }
        const double tolerance=std::max(1e-12,32*std::numeric_limits<double>::epsilon()*scale);
        if(std::abs(distance)>tolerance) throw std::runtime_error("FSI flow inlet outside circle plane");
        double radial_square=0;
        for(int j=0;j<3;++j) {
            const double radial=(offset[j]-distance*inward[j])/flow.radius;
            radial_square+=radial*radial;
        }
        if(!std::isfinite(radial_square)||radial_square>1+1e-12) throw std::runtime_error("FSI flow inlet outside circle");
        return std::max(0.,1-radial_square);
    }
    double shape=1;
    for(int j=0;j<3;++j) {
        if(x[j]<flow.lower[j]-1e-12||x[j]>flow.upper[j]+1e-12) throw std::runtime_error("FSI flow inlet outside rectangle");
        if(j!=flow.axis) {
            const double r=std::clamp((x[j]-flow.lower[j])/(flow.upper[j]-flow.lower[j]),0.,1.);
            shape*=r*(1-r);
        }
    }
    return shape;
}

template<class Layout>
void write_pressure_faces(MPI_Comm comm,const MeshPartition& mesh,const std::vector<int>& tags,
    const std::vector<TaggedPressureFace>& faces,const std::vector<double>& stage,
    const std::vector<double>& endpoint,bool distinct_stage,double viscosity,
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
                const auto& cell=mesh.cells[face.cell];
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
                const auto values=fsi_pressure_face_integrals(current,velocity,pressure,face.opposite,viscosity);
                const auto offset=s*stride+integrals_per_face*face.tag_index;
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
template void write_pressure_faces<Tet4Ale>(MPI_Comm,const MeshPartition&,const std::vector<int>&,
    const std::vector<TaggedPressureFace>&,const std::vector<double>&,const std::vector<double>&,
    bool,double,int,double,double,double,const std::vector<std::array<double,2>>&,std::ostream&);
template void write_pressure_faces<Tet4Elastic>(MPI_Comm,const MeshPartition&,const std::vector<int>&,
    const std::vector<TaggedPressureFace>&,const std::vector<double>&,const std::vector<double>&,
    bool,double,int,double,double,double,const std::vector<std::array<double,2>>&,std::ostream&);

} // namespace eonsim::fsi_detail
