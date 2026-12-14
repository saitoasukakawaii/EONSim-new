#include "eonsim/meshopt_metric.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <fstream>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <stdexcept>

namespace eonsim::meshopt {
namespace {
using Tensor=Space3::Tensor<double>;
template<class T> T get(std::istream& in) {
    T value{};if(!(in>>value))throw std::runtime_error("Malformed or truncated EONMETRIC deck");
    return value;
}
void word(std::istream& in,const char* expected) {
    if(get<std::string>(in)!=expected)throw std::runtime_error("Unexpected EONMETRIC section");
}
void integer(std::istream& in,GlobalId expected,const char* msg) {
    if(get<GlobalId>(in)!=expected)throw std::runtime_error(msg);
}
std::map<GlobalId,Tensor> read_deck(const std::filesystem::path& path,const MeshPartition& mesh) {
    std::ifstream in(path);if(!in)throw std::runtime_error("Cannot open EONMETRIC deck");
    in.imbue(std::locale::classic());
    const auto nc=mesh.general3d?mesh.cells3.size():mesh.cells.size();
    if(mesh.ranks!=1||mesh.topological_dimension!=3||!nc||mesh.reference_projection)
        throw std::runtime_error("EONMETRIC requires complete Tet4 or mixed root mesh");
    word(in,"EONMETRIC");
    integer(in,mesh.general3d?2:1,"Unsupported EONMETRIC version for mesh topology");
    word(in,"nodes");integer(in,mesh.nodes.size(),"EONMETRIC node count mismatch");
    std::map<GlobalId,Point> points;
    for(const auto& n:mesh.nodes)
        if(!points.emplace(n.global_id,n.position).second)throw std::runtime_error("Duplicate mesh node ID");
    std::set<GlobalId> seen;
    for(std::size_t i=0;i<mesh.nodes.size();++i) {
        const auto id=get<GlobalId>(in);Point x{};for(auto& v:x)v=get<double>(in);
        if(!seen.insert(id).second||!points.count(id)||points.at(id)!=x)
            throw std::runtime_error("EONMETRIC node identity or coordinate mismatch");
    }
    word(in,"cells");integer(in,nc,"EONMETRIC cell count mismatch");
    struct Cell {int tag;std::vector<GlobalId> vertices;};
    std::map<GlobalId,Cell> cells;
    const auto insert=[&](GlobalId id,int tag,const auto& nodes,int n) {
        Cell c{tag,{}};
        for(int a=0;a<n;++a)c.vertices.push_back(mesh.nodes.at(nodes[a]).global_id);
        std::sort(c.vertices.begin(),c.vertices.end());
        if(!cells.emplace(id,std::move(c)).second)throw std::runtime_error("Duplicate mesh cell ID");
    };
    if(mesh.general3d)for(const auto& c:mesh.cells3) {
        if(c.vertices!=4&&c.vertices!=6)throw std::runtime_error("EONMETRIC 2 supports Tet4/Prism6 only");
        insert(c.global_id,c.physical_tag,c.nodes,c.vertices);
    }else for(const auto& c:mesh.cells)insert(c.global_id,c.physical_tag,c.nodes,4);
    std::map<GlobalId,Tensor> metric;
    for(std::size_t i=0;i<nc;++i) {
        const auto id=get<GlobalId>(in),tag=get<GlobalId>(in);
        const auto it=cells.find(id);
        if(it==cells.end()||tag!=it->second.tag||metric.count(id))
            throw std::runtime_error("EONMETRIC cell identity or physical tag mismatch");
        const auto width=mesh.general3d?get<GlobalId>(in):4;
        if(width!=static_cast<GlobalId>(it->second.vertices.size()))
            throw std::runtime_error("EONMETRIC cell topology width mismatch");
        std::vector<GlobalId> actual(static_cast<std::size_t>(width));
        for(auto& v:actual)v=get<GlobalId>(in);
        std::sort(actual.begin(),actual.end());
        if(actual!=it->second.vertices)throw std::runtime_error("EONMETRIC cell vertex identity mismatch");
        Tensor m{};for(auto& v:m)v=get<double>(in);validate_metric(m);
        metric.emplace(id,m);
    }
    word(in,"end");in>>std::ws;
    if(!in.eof()||in.bad())throw std::runtime_error("Unexpected EONMETRIC trailing records");
    return metric;
}
}
std::vector<Tensor> load_cell_metric_deck(MPI_Comm comm,const std::filesystem::path& path,
    const MeshPartition& root,const MeshPartition& local) {
    int rank=0,size=0;collective::check(comm,MPI_Comm_rank(comm,&rank));collective::check(comm,MPI_Comm_size(comm,&size));
    std::map<GlobalId,Tensor> metric;
    std::vector<GlobalId> ids,all_ids;
    std::vector<int> counts,offsets,counts9,offsets9;
    int n=0;
    collective::local_stage(comm,"EONMETRIC input",[&] {
        if(local.rank!=rank||local.ranks!=size||
           (local.general3d?local.cells3.size():local.cells.size())>static_cast<std::size_t>(std::numeric_limits<int>::max()/9))
            throw std::runtime_error("Invalid EONMETRIC local ownership or MPI count");
        counts.resize(size);offsets.resize(size);counts9.resize(size);offsets9.resize(size);
        n=static_cast<int>(local.general3d?local.cells3.size():local.cells.size());ids.reserve(n);
        if(local.general3d)for(const auto& cell:local.cells3)ids.push_back(cell.global_id);
        else for(const auto& cell:local.cells)ids.push_back(cell.global_id);
        if(rank==0)metric=read_deck(path,root);
    });
    collective::check(comm,MPI_Gather(&n,1,MPI_INT,counts.data(),1,MPI_INT,0,comm));
    collective::local_stage(comm,"EONMETRIC partition counts",[&] {
        if(rank!=0)return;
        std::int64_t total=0;
        for(int i=0;i<size;++i) {
            if(counts[i]<0||total+counts[i]>std::numeric_limits<int>::max()/9)
                throw std::runtime_error("EONMETRIC MPI count limit");
            offsets[i]=static_cast<int>(total);counts9[i]=9*counts[i];offsets9[i]=9*offsets[i];total+=counts[i];
        }
        if(static_cast<std::size_t>(total)!=metric.size())throw std::runtime_error("EONMETRIC owner count mismatch");
        all_ids.resize(total);
    });
    collective::check(comm,MPI_Gatherv(ids.data(),n,MPI_INT64_T,all_ids.data(),counts.data(),offsets.data(),MPI_INT64_T,0,comm));
    std::vector<double> send,receive;
    std::vector<Tensor> result;
    collective::local_stage(comm,"EONMETRIC identity distribution",[&] {
        receive.resize(9*static_cast<std::size_t>(n));result.resize(n);
        if(rank!=0)return;
        std::set<GlobalId> seen;
        send.reserve(9*all_ids.size());
        for(auto id:all_ids) {
            if(!seen.insert(id).second||!metric.count(id))throw std::runtime_error("EONMETRIC invalid cell owner identity");
            const auto& m=metric.at(id);send.insert(send.end(),m.begin(),m.end());
        }
    });
    collective::check(comm,MPI_Scatterv(send.data(),counts9.data(),offsets9.data(),MPI_DOUBLE,receive.data(),9*n,MPI_DOUBLE,0,comm));
    for(int i=0;i<n;++i)std::copy_n(receive.begin()+9*i,9,result[i].begin());
    return result;
}
}
