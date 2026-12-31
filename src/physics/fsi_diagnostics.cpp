#include "eonsim/fsi_diagnostics.hpp"
#include "eonsim/volume_view.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
namespace eonsim {
std::vector<Tri3Topology::Nodal<LocalId>> fsi_interface_faces(MPI_Comm comm,
    const MeshPartition& mesh,const std::vector<bool>& trace,int fluid_region,int projected_fluid_tag)
{
    if(mesh.general3d)throw std::invalid_argument("Use fsi_interface_surfaces for general volume partitions");
    std::vector<Tri3Topology::Nodal<LocalId>> triangles;
    for(const auto& f:fsi_interface_surfaces(comm,mesh,trace,fluid_region,projected_fluid_tag))
        triangles.push_back({f.nodes[0],f.nodes[1],f.nodes[2]});
    return triangles;
}
std::vector<BoundaryFace3D> fsi_interface_surfaces(MPI_Comm comm,
    const MeshPartition& mesh,const std::vector<bool>& trace,int fluid_region,int projected_fluid_tag)
{
    using Face=BoundaryFace3D;
    if(mesh.reference_projection) {
        if(projected_fluid_tag<=0)throw std::runtime_error("Projected FSI observations require the fluid trace tag");
        std::vector<Face> faces;
        for(const auto& f:mesh.boundary)if(f.physical_tag==projected_fluid_tag)
            faces.push_back({f.global_id,{f.nodes[0],f.nodes[1],f.nodes[2]},f.physical_tag,3});
        return faces;
    }
    using Key=std::array<GlobalId,4>;
    std::vector<Face> candidates;
    std::vector<std::vector<GlobalId>> buckets(mesh.ranks);
    for(std::size_t e=0;e<volume_size(mesh);++e) {
        const auto cell=volume_cell(mesh,e);
        if(std::count_if(cell.nodes.begin(),cell.nodes.end(),[&](auto n){return trace[n];})<3)continue;
        const auto& top=cell_topology3d(cell.nodes.size());
        for(int f=0;f<top.faces;++f) {
            auto face=volume_face(cell,f);
            if(!std::all_of(face.nodes.begin(),face.nodes.begin()+face.vertices,[&](auto n){return trace[n];}))continue;
            Key key{{-1,-1,-1,-1}};
            for(int a=0;a<face.vertices;++a)key[a]=mesh.nodes[face.nodes[a]].global_id;
            std::sort(key.begin(),key.end());
            // Stable routing; local cell ownership guarantees each incident cell sends once.
            std::uint64_t hash=1469598103934665603ULL;
            for(auto id:key) {hash^=static_cast<std::uint64_t>(id);hash*=1099511628211ULL;}
            auto& bucket=buckets[hash%mesh.ranks];
            bucket.insert(bucket.end(),key.begin(),key.end());bucket.push_back(candidates.size());bucket.push_back(fluid_region==0||cell.physical_tag==fluid_region?0:1);
            candidates.push_back(face);
        }
    }
    std::vector<int> send_count(mesh.ranks),recv_count(mesh.ranks),send_offset(mesh.ranks),recv_offset(mesh.ranks);
    for(int r=0;r<mesh.ranks;++r) send_count[r]=buckets[r].size();
    collective::check(comm,MPI_Alltoall(send_count.data(),1,MPI_INT,recv_count.data(),1,MPI_INT,comm));
    for(int r=1;r<mesh.ranks;++r) {send_offset[r]=send_offset[r-1]+send_count[r-1];recv_offset[r]=recv_offset[r-1]+recv_count[r-1];}
    std::vector<GlobalId> sent;for(const auto& b:buckets) sent.insert(sent.end(),b.begin(),b.end());
    std::vector<GlobalId> received(std::accumulate(recv_count.begin(),recv_count.end(),0));
    collective::check(comm,MPI_Alltoallv(sent.data(),send_count.data(),send_offset.data(),MPI_INT64_T,
        received.data(),recv_count.data(),recv_offset.data(),MPI_INT64_T,comm));
    std::map<Key,std::array<int,2>> incidence;
    const auto face_key=[&](std::size_t i) {return Key{received[i],received[i+1],received[i+2],received[i+3]};};
    for(std::size_t i=0;i<received.size();i+=6)++incidence[face_key(i)][received[i+5]];
    for(std::size_t i=0;i<received.size();i+=6) {
        const auto count=incidence.at(face_key(i));
        received[i]=received[i+5]==0&&count[0]==1&&(fluid_region==0||count[1]==1)?1:0;
    }
    std::vector<GlobalId> reply(sent.size());
    collective::check(comm,MPI_Alltoallv(received.data(),recv_count.data(),recv_offset.data(),MPI_INT64_T,
        reply.data(),send_count.data(),send_offset.data(),MPI_INT64_T,comm));
    std::vector<Face> result;
    for(std::size_t i=0;i<reply.size();i+=6) if(reply[i]) result.push_back(candidates.at(reply[i+4]));
    return result;
}
std::array<double,6> fsi_tet_mass_observation(const Tet4Topology::Nodal<Point>& current,
    const Tet4Topology::Nodal<Point>& velocity)
{
    const auto g=tet4_geometry(current);
    std::array<double,6> result{};result[0]=g.volume;
    for(int a=0;a<4;++a) for(int c=0;c<3;++c) result[1]+=g.volume*g.gradients[a][c]*velocity[a][c];
    for(int skip=0;skip<4;++skip) {
        Tri3Topology::Nodal<Point> face,u;int k=0;
        for(int a=0;a<4;++a) if(a!=skip) {face[k]=current[a];u[k++]=velocity[a];}
        const auto fg=triangle_geometry(face,current[skip]);
        for(int a=0;a<3;++a) for(int c=0;c<3;++c) result[2+skip]+=fg.area*fg.normal[c]*u[a][c]/3;
    }
    return result;
}
std::array<double,4> fsi_pressure_face_integrals(const Tet4Topology::Nodal<Point>& current,
    const Tet4Topology::Nodal<Point>& velocity,const Tet4Topology::Nodal<double>& pressure,
    int opposite,double viscosity)
{
    const auto& inside=current.at(opposite);
    Tri3Topology::Nodal<Point> face;
    int vertex=0;
    for(int a=0;a<Tet4Topology::nodes;++a) if(a!=opposite) face[vertex++]=current[a];
    const auto surface=triangle_geometry(face,inside);
    const auto geometry=tet4_geometry(current);
    double mean_pressure=0,mean_normal_velocity=0,normal_strain_rate=0;
    for(int a=0;a<Tet4Topology::nodes;++a) {
        const double normal_velocity=std::inner_product(velocity[a].begin(),velocity[a].end(),surface.normal.begin(),0.);
        const auto& grad=geometry.gradients[a];
        normal_strain_rate+=normal_velocity*std::inner_product(grad.begin(),grad.end(),surface.normal.begin(),0.);
        if(a!=opposite) {
            mean_pressure+=Tri3Topology::mean_weight*pressure[a];
            mean_normal_velocity+=Tri3Topology::mean_weight*normal_velocity;
        }
    }
    const double normal_traction=-mean_pressure+2*viscosity*normal_strain_rate;
    return {surface.area,surface.area*mean_pressure,surface.area*normal_traction,surface.area*mean_normal_velocity};
}
double fsi_volume_ratio(const Tet4Topology::Nodal<Point>& reference,const Tet4Topology::Nodal<Point>& current) {
    return tet4_geometry(current).volume/tet4_geometry(reference).volume;
}
std::array<double,8> fsi_surface_observation(const Tri3Topology::Nodal<Point>& reference,
    const Tri3Topology::Nodal<Point>& current,const Tri3Topology::Nodal<Point>& displacement,
    const Tri3Topology::Nodal<Point>& velocity)
{
    const auto area=[](const auto& x) {
        Point u{},v{},cross{};
        for(int c=0;c<3;++c){u[c]=x[1][c]-x[0][c];v[c]=x[2][c]-x[0][c];}
        for(int c=0;c<3;++c) cross[c]=u[(c+1)%3]*v[(c+2)%3]-u[(c+2)%3]*v[(c+1)%3];
        const double a=.5*std::sqrt(cross[0]*cross[0]+cross[1]*cross[1]+cross[2]*cross[2]);
        if(!(a>0)||!std::isfinite(a)) throw std::runtime_error("Invalid FSI observation face");
        return a;
    };
    std::array<double,8> result{};result[0]=area(reference);result[1]=area(current);
    for(int a=0;a<3;++a) for(int c=0;c<3;++c) {
        result[2+c]+=result[0]*displacement[a][c]/3;
        result[5+c]+=result[0]*velocity[a][c]/3;
    }
    return result;
}
}
