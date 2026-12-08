#include "eonsim/scalar_hex_space.hpp"
#include <hdf5.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace eonsim {
namespace {
template<herr_t (*Close)(hid_t)> struct Handle {
    hid_t id;
    explicit Handle(hid_t value):id(value){if(id<0)throw std::runtime_error("Hex space HDF5 operation failed");}
    ~Handle(){Close(id);}
    Handle(const Handle&)=delete;
};
template<class T> hid_t type();
template<> hid_t type<double>(){return H5T_NATIVE_DOUBLE;}
template<> hid_t type<GlobalId>(){return H5T_NATIVE_INT64;}
template<> hid_t type<std::uint64_t>(){return H5T_NATIVE_UINT64;}
template<> hid_t type<int>(){return H5T_NATIVE_INT;}
template<class T> void write(hid_t group,const char* name,const std::vector<T>& values) {
    hsize_t n=values.size();Handle<H5Sclose> space(H5Screate_simple(1,&n,nullptr));
    Handle<H5Dclose> data(H5Dcreate2(group,name,type<T>(),space.id,H5P_DEFAULT,H5P_DEFAULT,H5P_DEFAULT));
    if(n&&H5Dwrite(data.id,type<T>(),H5S_ALL,H5S_ALL,H5P_DEFAULT,values.data())<0)
        throw std::runtime_error("Hex space HDF5 write failed");
}
template<class T> std::vector<T> read(hid_t group,const char* name) {
    Handle<H5Dclose> data(H5Dopen2(group,name,H5P_DEFAULT));Handle<H5Sclose> space(H5Dget_space(data.id));
    hsize_t n=0;
    if(H5Sget_simple_extent_ndims(space.id)!=1||H5Sget_simple_extent_dims(space.id,&n,nullptr)<0||
       n>static_cast<hsize_t>(std::numeric_limits<int>::max()))throw std::runtime_error("Invalid Hex space HDF5 extent");
    std::vector<T> values(n);
    if(n&&H5Dread(data.id,type<T>(),H5S_ALL,H5S_ALL,H5P_DEFAULT,values.data())<0)
        throw std::runtime_error("Hex space HDF5 read failed");
    return values;
}
void require(bool valid){if(!valid)throw std::runtime_error("Invalid or mismatching scalar_hex_qp partition data");}
void validate(const MeshPartition& mesh,const ScalarHexSpace& s) {
    const auto size=s.points.size();const int p=s.degree,n=p+1;
    require(mesh.general3d&&(p==2||p==3)&&s.global>0&&s.begin>=0&&s.begin<=s.global&&s.owned<=size&&
        s.owned<=static_cast<std::size_t>(s.global-s.begin)&&s.entities.size()==size&&
        s.entity_ids.size()==size&&s.algebra_ids.size()==size&&s.owners.size()==size&&
        s.boundary_tags.size()==size&&s.cells.size()==mesh.cells3.size()&&s.boundaries.size()==mesh.faces3.size());
    std::set<GlobalId> algebra,stable;std::set<HexDofKey> keys;std::map<GlobalId,Point> vertices;
    for(const auto& vertex:mesh.nodes)vertices.emplace(vertex.global_id,vertex.position);
    for(std::size_t i=0;i<size;++i) {
        const auto& key=s.entities[i];require(key.dimension<=3&&(key.dimension==3||key.cell==0));
        require(s.owners[i]>=0&&s.owners[i]<mesh.ranks&&((i<s.owned)==(s.owners[i]==mesh.rank))&&
            s.entity_ids[i]>=0&&s.entity_ids[i]<s.global&&s.algebra_ids[i]>=0&&s.algebra_ids[i]<s.global&&
            stable.insert(s.entity_ids[i]).second&&algebra.insert(s.algebra_ids[i]).second&&keys.insert(key).second);
        if(i<s.owned)require(s.algebra_ids[i]==s.begin+static_cast<GlobalId>(i));
        int sum=0;Point point{};
        for(int v=0;v<8;++v) {
            if(v<(1<<key.dimension)) {
                require(key.weights[v]>0&&(v==0||key.vertices[v]>key.vertices[v-1])&&vertices.count(key.vertices[v]));
                sum+=key.weights[v];
            } else require(key.vertices[v]==0&&key.weights[v]==0);
        }
        for(int v=0;v<(1<<key.dimension);++v)for(int d=0;d<3;++d)
            point[d]+=double(key.weights[v])/sum*vertices.at(key.vertices[v])[d];
        for(int d=0;d<3;++d)require(std::isfinite(s.points[i][d])&&
            std::abs(s.points[i][d]-point[d])<=1e-13*std::max(1.,std::abs(point[d])));
        require(std::is_sorted(s.boundary_tags[i].begin(),s.boundary_tags[i].end())&&
            std::adjacent_find(s.boundary_tags[i].begin(),s.boundary_tags[i].end())==s.boundary_tags[i].end());
    }
    for(std::size_t ci=0;ci<s.cells.size();++ci) {
        const auto& cell=mesh.cells3[ci];require(cell.vertices==8&&s.cells[ci].size()==static_cast<std::size_t>(n*n*n));
        std::array<GlobalId,8> ids{};for(int v=0;v<8;++v)ids[v]=mesh.nodes.at(cell.nodes[v]).global_id;
        for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i) {
            const auto local=s.cells[ci][hex_tensor_index(n,i,j,k)];require(local>=0&&static_cast<std::size_t>(local)<size);
            require(s.entities[local]==make_hex_dof_key(ids,cell.global_id,p,{i,j,k}));
        }
    }
    for(std::size_t fi=0;fi<s.boundaries.size();++fi) {
        const auto& face=mesh.faces3[fi];require(face.vertices==4&&s.boundaries[fi].size()==static_cast<std::size_t>(n*n));
        std::set<GlobalId> face_vertices;for(auto v:face.nodes)face_vertices.insert(mesh.nodes.at(v).global_id);
        std::set<LocalId> unique;
        for(auto local:s.boundaries[fi]) {
            require(local>=0&&static_cast<std::size_t>(local)<size&&unique.insert(local).second);
            const auto& key=s.entities[local];require(key.dimension<=2);
            for(int v=0;v<(1<<key.dimension);++v)require(face_vertices.count(key.vertices[v]));
            require(std::binary_search(s.boundary_tags[local].begin(),s.boundary_tags[local].end(),face.physical_tag));
        }
    }
}
}
void save_scalar_hex_space(const std::filesystem::path& directory,const MeshPartition& mesh,const ScalarHexSpace& s) {
    validate(mesh,s);
    Handle<H5Fclose> file(H5Fopen((directory/("rank_"+std::to_string(mesh.rank)+".h5")).string().c_str(),H5F_ACC_RDWR,H5P_DEFAULT));
    Handle<H5Gclose> group(H5Gcreate2(file.id,"scalar_hex_qp",H5P_DEFAULT,H5P_DEFAULT,H5P_DEFAULT));
    write<GlobalId>(group.id,"meta",{1,s.degree,s.global,s.begin,static_cast<GlobalId>(s.owned)});
    write<std::uint64_t>(group.id,"fingerprint",{mesh.fingerprint});
    write(group.id,"entity_ids",s.entity_ids);write(group.id,"algebra",s.algebra_ids);write(group.id,"owners",s.owners);
    std::vector<GlobalId> keys;std::vector<double> points;std::vector<int> offsets{0},tags,cells,boundaries;
    for(std::size_t i=0;i<s.points.size();++i) {
        const auto& key=s.entities[i];keys.insert(keys.end(),{key.dimension,key.cell});
        keys.insert(keys.end(),key.vertices.begin(),key.vertices.end());keys.insert(keys.end(),key.weights.begin(),key.weights.end());
        points.insert(points.end(),s.points[i].begin(),s.points[i].end());
        tags.insert(tags.end(),s.boundary_tags[i].begin(),s.boundary_tags[i].end());offsets.push_back(tags.size());
    }
    for(const auto& c:s.cells)cells.insert(cells.end(),c.begin(),c.end());
    for(const auto& f:s.boundaries)boundaries.insert(boundaries.end(),f.begin(),f.end());
    write(group.id,"keys",keys);write(group.id,"points",points);write(group.id,"tag_offsets",offsets);write(group.id,"tags",tags);
    write(group.id,"cells",cells);write(group.id,"boundaries",boundaries);
}
ScalarHexSpace read_scalar_hex_space(const std::filesystem::path& directory,const MeshPartition& mesh,int expected_degree) {
    Handle<H5Fclose> file(H5Fopen((directory/("rank_"+std::to_string(mesh.rank)+".h5")).string().c_str(),H5F_ACC_RDONLY,H5P_DEFAULT));
    if(H5Lexists(file.id,"scalar_hex_qp",H5P_DEFAULT)<=0)throw std::runtime_error("Prepared partition lacks scalar_hex_qp; prepare with the requested degree");
    Handle<H5Gclose> group(H5Gopen2(file.id,"scalar_hex_qp",H5P_DEFAULT));
    const auto meta=read<GlobalId>(group.id,"meta");const auto fingerprint=read<std::uint64_t>(group.id,"fingerprint");
    require(meta.size()==5&&meta[0]==1&&meta[1]==expected_degree&&(expected_degree==2||expected_degree==3)&&meta[4]>=0&&
        fingerprint.size()==1&&fingerprint[0]==mesh.fingerprint);
    ScalarHexSpace s;s.degree=meta[1];s.global=meta[2];s.begin=meta[3];s.owned=meta[4];
    s.entity_ids=read<GlobalId>(group.id,"entity_ids");s.algebra_ids=read<GlobalId>(group.id,"algebra");s.owners=read<int>(group.id,"owners");
    const auto keys=read<GlobalId>(group.id,"keys");const auto points=read<double>(group.id,"points");
    const auto offsets=read<int>(group.id,"tag_offsets"),tags=read<int>(group.id,"tags"),cells=read<int>(group.id,"cells"),boundaries=read<int>(group.id,"boundaries");
    const auto size=s.entity_ids.size();const int n=s.degree+1;
    require(keys.size()==18*size&&points.size()==3*size&&offsets.size()==size+1&&offsets[0]==0&&
        offsets.back()==static_cast<int>(tags.size())&&std::is_sorted(offsets.begin(),offsets.end())&&
        cells.size()==mesh.cells3.size()*n*n*n&&boundaries.size()==mesh.faces3.size()*n*n);
    for(std::size_t i=0;i<size;++i) {
        HexDofKey key;require(keys[18*i]>=0&&keys[18*i]<=3);key.dimension=keys[18*i];key.cell=keys[18*i+1];
        for(int v=0;v<8;++v) {
            key.vertices[v]=keys[18*i+2+v];require(keys[18*i+10+v]>=0&&keys[18*i+10+v]<=27);key.weights[v]=keys[18*i+10+v];
        }
        s.entities.push_back(key);s.points.push_back({points[3*i],points[3*i+1],points[3*i+2]});
        s.boundary_tags.emplace_back(tags.begin()+offsets[i],tags.begin()+offsets[i+1]);
    }
    for(std::size_t i=0;i<mesh.cells3.size();++i)s.cells.emplace_back(cells.begin()+i*n*n*n,cells.begin()+(i+1)*n*n*n);
    for(std::size_t i=0;i<mesh.faces3.size();++i)s.boundaries.emplace_back(boundaries.begin()+i*n*n,boundaries.begin()+(i+1)*n*n);
    validate(mesh,s);return s;
}
} // namespace eonsim
