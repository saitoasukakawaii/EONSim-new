#include "eonsim/trace_search.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <type_traits>

namespace eonsim {
namespace {
void check(MPI_Comm comm,bool valid,const char* message) {
    int bad=valid?0:1,any=0;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
    if(any)throw std::runtime_error(message);
}
template<class T> std::vector<std::vector<T>> exchange_trace_messages(MPI_Comm comm,const std::vector<std::vector<T>>& outgoing) {
    static_assert(std::is_trivially_copyable<T>::value);
    const int ranks=outgoing.size();std::vector<int> send(ranks),receive(ranks),sp(ranks),rp(ranks);
    std::size_t total=0;bool valid=true;
    for(int r=0;r<ranks;++r){valid&=outgoing[r].size()<=static_cast<std::size_t>(std::numeric_limits<int>::max())/sizeof(T);total+=outgoing[r].size();}
    valid&=total<=static_cast<std::size_t>(std::numeric_limits<int>::max())/sizeof(T);
    check(comm,valid,"Reference projection candidate exchange exceeds MPI count range");
    for(int r=0;r<ranks;++r)send[r]=outgoing[r].size()*sizeof(T);
    MPI_Alltoall(send.data(),1,MPI_INT,receive.data(),1,MPI_INT,comm);
    std::int64_t received=0;for(auto n:receive){valid&=n>=0&&n%sizeof(T)==0;received+=n;}
    valid&=received<=std::numeric_limits<int>::max();
    check(comm,valid,"Invalid reference projection candidate response extent");
    for(int r=1;r<ranks;++r){sp[r]=sp[r-1]+send[r-1];rp[r]=rp[r-1]+receive[r-1];}
    std::vector<T> packed;packed.reserve(total);for(const auto& v:outgoing)packed.insert(packed.end(),v.begin(),v.end());
    std::vector<T> incoming(received/sizeof(T));
    MPI_Alltoallv(packed.data(),send.data(),sp.data(),MPI_BYTE,incoming.data(),receive.data(),rp.data(),MPI_BYTE,comm);
    std::vector<std::vector<T>> result(ranks);
    for(int r=0;r<ranks;++r)result[r].assign(incoming.begin()+rp[r]/sizeof(T),incoming.begin()+(rp[r]+receive[r])/sizeof(T));
    return result;
}
std::array<GlobalId,3> key(const ReferenceTriangle& t){auto k=t.nodes;std::sort(k.begin(),k.end());return k;}
struct Query { int kind=0;ReferenceTriangle triangle{}; }; // kind 0 point, 1 face
struct Reply { int kind=0;GlobalId id=0;ReferenceTriangle master{};std::array<double,3> weights{}; };
}
TraceSearchReport validate_distributed_trace(MPI_Comm comm,const MeshPartition& mesh,int slave_tag,int master_tag,double tolerance) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    TraceSearchReport report;bool valid=mesh.reference_projection&&mesh.ranks==ranks&&mesh.rank==rank;
    std::vector<ReferenceTriangle> master,slave;
    try {validate_reference_projection(mesh,tolerance);master=reference_triangles(mesh,master_tag);slave=reference_triangles(mesh,slave_tag);}
    catch(const std::exception&){valid=false;}
    check(comm,valid,"Invalid local reference projection geometry/support");
    report.local_master_faces=master.size();report.local_slave_faces=slave.size();report.local_rows=mesh.trace_projection.size();
    const double inf=std::numeric_limits<double>::infinity();
    std::array<double,6> box{{inf,inf,inf,-inf,-inf,-inf}};
    for(const auto& t:master)for(const auto& p:t.points)for(int d=0;d<3;++d){box[d]=std::min(box[d],p[d]);box[3+d]=std::max(box[3+d],p[d]);}
    std::vector<double> boxes(6*mesh.ranks);MPI_Allgather(box.data(),6,MPI_DOUBLE,boxes.data(),6,MPI_DOUBLE,comm);
    std::vector<std::vector<Query>> requests(mesh.ranks);
    const auto send=[&](const Query& q) {
        std::array<double,6> b{{inf,inf,inf,-inf,-inf,-inf}};
        for(int a=0;a<(q.kind?3:1);++a)for(int d=0;d<3;++d){b[d]=std::min(b[d],q.triangle.points[a][d]);b[3+d]=std::max(b[3+d],q.triangle.points[a][d]);}
        for(int rank=0;rank<mesh.ranks;++rank) {
            bool overlaps=true;for(int d=0;d<3;++d)overlaps&=b[d]<=boxes[6*rank+3+d]+tolerance&&b[3+d]>=boxes[6*rank+d]-tolerance;
            if(overlaps){requests[rank].push_back(q);++report.candidate_requests;if(rank!=mesh.rank)++report.remote_requests;}
        }
    };
    for(const auto& r:mesh.trace_projection){Query q;q.triangle.id=mesh.nodes[r.slave].global_id;q.triangle.points[0]=mesh.nodes[r.slave].position;send(q);}
    for(const auto& t:slave){Query q;q.kind=1;q.triangle=t;send(q);}
    const auto incoming=exchange_trace_messages(comm,requests);
    std::vector<std::vector<Reply>> replies(mesh.ranks);
    std::vector<std::vector<ReferenceTriangle>> coverage(master.size());
    try {
        for(int origin=0;origin<mesh.ranks;++origin)for(const auto& q:incoming[origin]) {
            if(q.kind==0) {
                const ReferenceTriangle* selected=nullptr;std::array<double,3> weights{};
                for(const auto& t:master)if(const auto w=reference_coordinates(t,q.triangle.points[0],tolerance))
                    if(!selected||key(t)<key(*selected)){selected=&t;weights=*w;}
                if(selected)replies[origin].push_back({0,q.triangle.id,*selected,weights});
            } else {
                for(std::size_t m=0;m<master.size();++m)if(reference_contains(master[m],q.triangle,tolerance)) {
                    coverage[m].push_back(q.triangle);replies[origin].push_back({1,q.triangle.id,master[m],{}});
                }
            }
        }
    } catch(const std::exception&){valid=false;}
    check(comm,valid,"Reference projection candidate geometry failed");
    const auto matched=exchange_trace_messages(comm,replies);
    std::map<GlobalId,Reply> points;std::map<GlobalId,int> faces;
    for(const auto& from:matched)for(const auto& r:from) {
        if(r.kind)++faces[r.id];
        else {const auto it=points.find(r.id);if(it==points.end()||key(r.master)<key(it->second.master))points[r.id]=r;}
    }
    try {
        for(const auto& r:mesh.trace_projection) {
            const auto it=points.find(mesh.nodes[r.slave].global_id);if(it==points.end()){valid=false;continue;}
            std::map<GlobalId,double> expected,stored;
            for(int a=0;a<3;++a){expected[it->second.master.nodes[a]]+=it->second.weights[a];stored[mesh.nodes[r.masters[a]].global_id]+=r.weights[a];
                if(r.weights[a]!=0&&mesh.owners[r.masters[a]]!=mesh.rank)++report.remote_donors;}
            for(const auto& p:expected)if(std::abs(stored[p.first]-p.second)>1e-10)valid=false;
            for(const auto& p:stored)if(std::abs(expected[p.first]-p.second)>1e-10)valid=false;
        }
        for(const auto& t:slave)if(faces[t.id]!=1)valid=false;
        for(std::size_t m=0;m<master.size();++m) {
            double area=0;for(const auto& t:coverage[m])area+=t.area;
            if(std::abs(area-master[m].area)>1e-9*master[m].area)valid=false;
            for(std::size_t i=0;i<coverage[m].size();++i)for(std::size_t j=0;j<i;++j)
                if(reference_overlap_area(coverage[m][i],coverage[m][j],master[m])>1e-10*master[m].area)valid=false;
        }
    } catch(const std::exception&){valid=false;}
    check(comm,valid,"Distributed reference projection has missing/overlapping coverage or inconsistent donor support");
    std::uint64_t sums[3]{report.candidate_requests,report.remote_requests,report.remote_donors};
    MPI_Allreduce(MPI_IN_PLACE,sums,3,MPI_UINT64_T,MPI_SUM,comm);
    report.candidate_requests=sums[0];report.remote_requests=sums[1];report.remote_donors=sums[2];
    return report;
}
}
