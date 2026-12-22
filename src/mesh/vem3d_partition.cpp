#include "eonsim/vem3d_partition.hpp"
#include "../core/collective_stage.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace eonsim::vem3d {
namespace {

int checked_count(std::size_t n) {
    if(n>std::numeric_limits<int>::max())
        throw std::runtime_error("VEM3D partition exceeds MPI int count range");
    return static_cast<int>(n);
}

// Use typed streams so neither struct padding nor the host's byte order
// becomes part of the wire format. Each rank receives just its two slices.
template<class T>
struct Stream {
    std::vector<T> data;
    std::vector<int> start,count;

    void finish_rank() {
        const int begin=start.empty()?0:start.back()+count.back();
        start.push_back(begin);
        count.push_back(checked_count(data.size())-begin);
    }

    std::vector<T> scatter(MPI_Comm comm,MPI_Datatype type) const {
        int n=0;
        collective::check(comm,MPI_Scatter(count.data(),1,MPI_INT,&n,1,MPI_INT,0,comm));
        std::vector<T> local;
        collective::local_stage(comm,"VEM3D receive allocation",[&] { local.resize(n); });
        collective::check(comm,MPI_Scatterv(data.data(),count.data(),start.data(),type,
                                            local.data(),n,type,0,comm));
        return local;
    }
};

void unique_sorted(std::vector<int>& v) {
    std::sort(v.begin(),v.end());
    v.erase(std::unique(v.begin(),v.end()),v.end());
}

void pack(const Mesh& mesh,int ranks,Stream<int>& topology,Stream<double>& state) {
    const int nn=checked_count(mesh.nodes.size()),ne=checked_count(mesh.cells.size());
    if(nn==0||ne==0||nn>std::numeric_limits<PetscInt>::max()/3)
        throw std::runtime_error("Invalid VEM3D mesh size or PETSc index overflow");

    // Retain incidence, not the dense vertex graph of every polyhedron.
    std::vector<std::vector<int>> vertices(ne),incident(nn);
    for(int e=0;e<ne;++e) {
        auto& v=vertices[e];
        const auto& faces=mesh.cells[e];
        if(faces.size()<4)throw std::runtime_error("Too few VEM3D faces");
        for(const auto& f:faces) {
            if(f.size()<3)throw std::runtime_error("Too few VEM3D face vertices");
            v.insert(v.end(),f.begin(),f.end());
        }
        unique_sorted(v);
        if(v.front()<0||v.back()>=nn)throw std::runtime_error("Invalid VEM3D vertex index");
        for(int i:v)incident[i].push_back(e);
    }

    auto& t=topology.data;
    auto& s=state.data;
    std::vector<int> algebra(nn,-1),local(nn),seen(nn,-1);
    int first=0,next=0;
    for(int rank=0;rank<ranks;++rank) {
        // Contiguous balanced ranges retain input cell order. The first
        // incident rank owns a vertex. Number owners in original-ID order.
        const int end=first+ne/ranks+(rank<ne%ranks);
        std::vector<int> ids;
        for(int e=first;e<end;++e)
            ids.insert(ids.end(),vertices[e].begin(),vertices[e].end());
        unique_sorted(ids);
        std::stable_partition(ids.begin(),ids.end(),[&](int i){return algebra[i]<0;});
        const int begin=next;
        for(std::size_t i=0;i<ids.size();++i) {
            local[ids[i]]=static_cast<int>(i);
            if(algebra[ids[i]]<0)algebra[ids[i]]=next++;
        }
        t.insert(t.end(),{nn,begin,next-begin,checked_count(ids.size()),end-first});
        for(int i:ids) {
            const auto& node=mesh.nodes[i];
            t.insert(t.end(),{i,algebra[i]});
            t.insert(t.end(),node.mask.begin(),node.mask.end());
            for(const auto* values:{&node.x,&node.load,&node.velocity,&node.fixed})
                s.insert(s.end(),values->begin(),values->end());
            s.push_back(node.contact_area);
            s.push_back(node.mass);

            if(algebra[i]<begin)continue;
            // Count each distinct neighbor once, including columns appearing
            // only on a later rank (algebra[j] still -1). A row tag avoids
            // clearing the full seen array for each owned vertex.
            int diagonal=0,other=0;
            for(int e:incident[i])for(int j:vertices[e])if(seen[j]!=i) {
                seen[j]=i;
                if(algebra[j]>=begin)++diagonal;
                else ++other;
            }
            t.insert(t.end(),{diagonal,other});
        }
        for(int e=first;e<end;++e) {
            const auto& v=vertices[e];
            t.insert(t.end(),{e,checked_count(v.size()),checked_count(mesh.cells[e].size())});
            for(int i:v)t.push_back(local[i]);
            for(const auto& f:mesh.cells[e]) {
                t.push_back(checked_count(f.size()));
                for(int i:f)t.push_back(static_cast<int>(std::lower_bound(v.begin(),v.end(),i)-v.begin()));
            }
        }
        topology.finish_rank();
        state.finish_rank();
        first=end;
    }
    if(next!=nn)throw std::runtime_error("Unused VEM3D vertex");
}

void unpack(Partition& p,const std::vector<int>& topology,const std::vector<double>& state) {
    auto t=topology.begin();
    auto s=state.begin();
    auto& layout=p.layout;
    layout.global=3*PetscInt(*t++);
    layout.begin=3*PetscInt(*t++);
    const int owned=*t++,n=*t++,ne=*t++;
    layout.owned=3*PetscInt(owned);
    layout.local_to_global.resize(3*std::size_t(n));
    auto& displacement=layout.fields["displacement"];
    displacement.resize(layout.owned);
    std::iota(displacement.begin(),displacement.end(),layout.begin);
    p.ids.resize(n);
    p.nodes.resize(n);
    for(int i=0;i<n;++i) {
        auto& node=p.nodes[i];
        p.ids[i]=*t++;
        const PetscInt row=3*PetscInt(*t++);
        for(int j=0;j<3;++j) {
            layout.local_to_global[3*std::size_t(i)+j]=row+j;
            node.mask[j]=*t++;
        }
        for(auto* values:{&node.x,&node.load,&node.velocity,&node.fixed})
            for(double& x:*values)x=*s++;
        node.contact_area=*s++;
        node.mass=*s++;
        if(i<owned) {
            layout.diagonal.insert(layout.diagonal.end(),3,3*PetscInt(*t++));
            layout.off_diagonal.insert(layout.off_diagonal.end(),3,3*PetscInt(*t++));
        }
    }
    p.cells.resize(ne);
    for(auto& cell:p.cells) {
        cell.id=*t++;
        cell.nodes.resize(*t++);
        cell.faces.resize(*t++);
        for(int& i:cell.nodes)i=*t++;
        for(auto& face:cell.faces) {
            face.resize(*t++);
            for(int& i:face)i=*t++;
        }
    }
}

} // namespace

Partition distribute(MPI_Comm comm,const Mesh& root) {
    int rank=0,ranks=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    Stream<int> topology;
    Stream<double> state;
    collective::local_stage(comm,"VEM3D partition",[&] {
        if(rank==0)pack(root,ranks,topology,state);
    });
    const auto t=topology.scatter(comm,MPI_INT);
    const auto s=state.scatter(comm,MPI_DOUBLE);
    Partition p;
    collective::local_stage(comm,"VEM3D local numbering",[&] { unpack(p,t,s); });
    return p;
}

} // namespace eonsim::vem3d
