#include "eonsim/vem3d_partition.hpp"
#include "../core/collective_stage.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <set>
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

// Use the same member order on both sides of the typed MPI streams.
// Only the unique materials used by a rank travel with its cell slice.
template<class M,class Visit>
void material_values(M& m,Visit visit) {
    visit(m.young); visit(m.poisson); visit(m.density);
    if(!uses_solid_coefficients(m.law)) return;
    auto& p=m.coefficients;
    for(auto& x:p.fiber) visit(x);
    for(auto& x:p.sheet) visit(x);
    visit(p.c1); visit(p.c2);
    visit(p.a4); visit(p.b4); visit(p.a6); visit(p.b6); visit(p.kappa);
    visit(p.c); visit(p.bf); visit(p.bs); visit(p.bfs);
    visit(p.a); visit(p.b); visit(p.a4f); visit(p.b4f); visit(p.a4s); visit(p.b4s);
    visit(p.afs); visit(p.k);
}

void pack(const Mesh& mesh,int ranks,Stream<int>& topology,Stream<double>& state) {
    const int nn=checked_count(mesh.nodes.size()),ne=checked_count(mesh.cells.size());
    if(nn==0||ne==0||nn>std::numeric_limits<PetscInt>::max()/3)
        throw std::runtime_error("Invalid VEM3D mesh size or PETSc index overflow");

    if(mesh.materials.empty()!=mesh.cell_materials.empty()||
       (!mesh.materials.empty()&&mesh.cell_materials.size()!=mesh.cells.size()))
        throw std::runtime_error("Invalid VEM3D cell_materials size");

    // Contiguous, balanced cell ranges. A master may be needed on a rank
    // preceding its owner, so number all owners before packing any ghosts.
    std::vector<int> first(ranks+1),begin(ranks+1),owner(nn,-1);
    for(int r=0;r<ranks;++r)first[r+1]=first[r]+ne/ranks+(r<ne%ranks);
    // Only store incidence, not the dense graph of every element and face.
    std::vector<Face> blocks(ne);
    std::vector<std::vector<int>> incident(nn);
    for(int e=0,r=0;e<ne;++e) {
        if(e==first[r+1])++r;
        auto& v=blocks[e];
        const auto& faces=mesh.cells[e];
        if(faces.size()<4)throw std::runtime_error("Too few VEM3D faces");
        for(const auto& f:faces) {
            if(f.size()<3)throw std::runtime_error("Too few VEM3D face vertices");
            v.insert(v.end(),f.begin(),f.end());
        }
        unique_sorted(v);
        if(v.front()<0||v.back()>=nn)throw std::runtime_error("Invalid VEM3D vertex index");
        for(int i:v) {
            if(owner[i]<0) {
                owner[i]=r;
                ++begin[r+1];
            }
            incident[i].push_back(e);
        }
    }
    std::partial_sum(begin.begin(),begin.end(),begin.begin());
    if(begin.back()!=nn)throw std::runtime_error("Unused VEM3D vertex");
    std::vector<int> algebra(nn);
    auto next=begin;
    for(int i=0;i<nn;++i)algebra[i]=next[owner[i]]++;

    // A candidate is evaluated by the slave owner once. All rows, including
    // remote master rows, need the union of the individual face blocks.
    std::vector<std::vector<int>> assigned(ranks);
    std::vector<bool> slave(mesh.contacts.empty()?0:nn);
    const int nc=checked_count(mesh.contacts.size());
    for(int k=0;k<nc;++k) {
        const auto& c=mesh.contacts[k];
        if(c.slave<0||c.slave>=nn||slave[c.slave])
            throw std::runtime_error("Invalid or repeated VEM3D slave node");
        slave[c.slave]=true;
        assigned[owner[c.slave]].push_back(k);
        for(const auto& f:c.masters) {
            if(f.size()<3)throw std::runtime_error("Too few VEM3D master vertices");
            const int id=checked_count(blocks.size());
            auto& block=blocks.emplace_back();
            block.reserve(f.size()+1);
            block.push_back(c.slave);
            block.insert(block.end(),f.begin(),f.end());
            for(int i:block) {
                if(i<0||i>=nn)throw std::runtime_error("Invalid VEM3D master vertex index");
                incident[i].push_back(id);
            }
        }
    }

    auto& t=topology.data;
    auto& s=state.data;
    std::vector<int> local(nn,-1),seen(nn,-1);
    for(int rank=0;rank<ranks;++rank) {
        const int owned=begin[rank+1]-begin[rank];
        std::vector<int> ids;
        auto add=[&](int i) {
            if(local[i]<0) {
                local[i]=static_cast<int>(ids.size());
                ids.push_back(i);
            }
        };
        for(int e=first[rank];e<first[rank+1];++e)
            for(int i:blocks[e])add(i);
        std::sort(ids.begin(),ids.end());
        std::stable_partition(ids.begin(),ids.end(),[&](int i){return owner[i]==rank;});
        const int cell_nodes=checked_count(ids.size());
        for(int i=0;i<cell_nodes;++i)local[ids[i]]=i;
        for(int k:assigned[rank])
            for(const auto& f:mesh.contacts[k].masters)for(int i:f)add(i);

        t.insert(t.end(),{nn,begin[rank],owned,checked_count(ids.size()),first[rank+1]-first[rank],
                          cell_nodes,checked_count(assigned[rank].size())});
        std::set<int> used;
        if(!mesh.materials.empty()) for(int e=first[rank];e<first[rank+1];++e)
            used.insert(mesh.cell_materials[e]);
        t.push_back(checked_count(used.size()));
        for(int id:used) {
            if(id<0||std::size_t(id)>=mesh.materials.size())
                throw std::runtime_error("Invalid VEM3D material ID");
            const auto& m=mesh.materials[id];
            t.insert(t.end(),{id,static_cast<int>(m.law),static_cast<int>(m.coefficients.volume)});
            material_values(m,[&](double x){s.push_back(x);});
        }
        for(int i:ids) {
            const auto& node=mesh.nodes[i];
            t.insert(t.end(),{i,algebra[i],node.contact_master});
            t.insert(t.end(),node.mask.begin(),node.mask.end());
            for(const auto* values:{&node.x,&node.load,&node.velocity,&node.fixed})
                s.insert(s.end(),values->begin(),values->end());
            s.push_back(node.contact_area);
            s.push_back(node.mass);

            if(owner[i]!=rank)continue;
            // A row tag counts each neighbor once without clearing the
            // entire seen array for each owned vertex.
            int diagonal=0,other=0;
            for(int e:incident[i])for(int j:blocks[e])if(seen[j]!=i) {
                seen[j]=i;
                if(owner[j]==rank)++diagonal;
                else ++other;
            }
            t.insert(t.end(),{diagonal,other});
        }
        for(int e=first[rank];e<first[rank+1];++e) {
            const auto& v=blocks[e];
            t.insert(t.end(),{e,checked_count(v.size()),checked_count(mesh.cells[e].size())});
            if(!used.empty()) t.push_back(mesh.cell_materials[e]);
            for(int i:v)t.push_back(local[i]);
            for(const auto& f:mesh.cells[e]) {
                t.push_back(checked_count(f.size()));
                for(int i:f)t.push_back(static_cast<int>(std::lower_bound(v.begin(),v.end(),i)-v.begin()));
            }
        }
        for(int k:assigned[rank]) {
            const auto& c=mesh.contacts[k];
            t.insert(t.end(),{local[c.slave],checked_count(c.masters.size())});
            for(const auto& f:c.masters) {
                t.push_back(checked_count(f.size()));
                for(int i:f)t.push_back(local[i]);
            }
        }
        for(int i:ids)local[i]=-1;
        topology.finish_rank();
        state.finish_rank();
    }
}

void unpack(Partition& p,const std::vector<int>& topology,const std::vector<double>& state) {
    auto t=topology.begin();
    auto s=state.begin();
    auto& layout=p.layout;
    layout.global=3*PetscInt(*t++);
    layout.begin=3*PetscInt(*t++);
    const int owned=*t++,n=*t++,ne=*t++;
    p.cell_nodes=*t++;
    p.contacts.resize(*t++);
    const int materials=*t++;
    for(int i=0;i<materials;++i) {
        auto& m=p.materials[*t++];
        m.law=static_cast<SolidLaw>(*t++);
        m.coefficients.volume=static_cast<VolumeLaw>(*t++);
        material_values(m,[&](double& x){x=*s++;});
    }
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
        node.contact_master=*t++;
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
    auto read_faces=[&](std::vector<Face>& faces) {
        for(auto& face:faces) {
            face.resize(*t++);
            for(int& i:face)i=*t++;
        }
    };
    p.cells.resize(ne);
    for(auto& cell:p.cells) {
        cell.id=*t++;
        cell.nodes.resize(*t++);
        cell.faces.resize(*t++);
        if(materials) cell.material_id=*t++;
        for(int& i:cell.nodes)i=*t++;
        read_faces(cell.faces);
    }
    for(auto& c:p.contacts) {
        c.slave=*t++;
        c.masters.resize(*t++);
        read_faces(c.masters);
    }
    if(t!=topology.end()||s!=state.end()) throw std::runtime_error("Inconsistent VEM3D partition stream");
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
