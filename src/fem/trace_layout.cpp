#include "eonsim/trace_layout.hpp"
#include "eonsim/form_graph.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace eonsim {
std::vector<double> WeightedTraceLayout::expand(const std::vector<double>& q) const {
    std::vector<double> v;v.reserve(slots.size());for(const auto& s:slots)v.push_back(s.value(q));return v;
}
WeightedTraceLayout make_weighted_trace_layout(MPI_Comm comm,const MeshPartition& mesh,int components,
    const std::vector<unsigned char>& prescribed,const std::vector<double>& values) {
    int bad=(!mesh.reference_projection||(components!=1&&components!=3)||
        prescribed.size()!=components*mesh.nodes.size()||values.size()!=prescribed.size());
    int any=0;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
    if(any)throw std::runtime_error("Invalid weighted trace layout input");
    std::vector<const TraceProjectionRow*> slaves(mesh.nodes.size(),nullptr);
    for(const auto& r:mesh.trace_projection)slaves.at(r.slave)=&r;
    WeightedTraceLayout result;result.components=components;auto& l=result.algebra;
    result.slots.resize(values.size());
    for(std::size_t n=0;n<mesh.owned_nodes;++n)for(int c=0;c<components;++c)if(!slaves[n]&&!prescribed[components*n+c])++l.owned;
    std::vector<PetscInt> counts(mesh.ranks);MPI_Allgather(&l.owned,1,MPIU_INT,counts.data(),1,MPIU_INT,comm);
    std::int64_t total=0;for(auto n:counts)total+=n;
    if(total<1||total>std::numeric_limits<PetscInt>::max()||mesh.global_nodes>std::numeric_limits<PetscInt>::max()/components)
        throw std::runtime_error("Weighted trace layout is empty or exceeds PetscInt");
    l.global=total;l.begin=std::accumulate(counts.begin(),counts.begin()+mesh.rank,PetscInt(0));
    std::vector<PetscInt> nodal_ghosts;
    for(std::size_t n=mesh.owned_nodes;n<mesh.nodes.size();++n)for(int c=0;c<components;++c)nodal_ghosts.push_back(components*mesh.algebra_ids[n]+c);
    PetscOwner<Vec,VecDestroy> ids;EONSIM_PETSC(VecCreateGhost(comm,components*mesh.owned_nodes,
        components*mesh.global_nodes,nodal_ghosts.size(),nodal_ghosts.data(),ids.put()));
    PetscScalar* data;EONSIM_PETSC(VecGetArray(ids.get(),&data));PetscInt next=l.begin;
    for(std::size_t n=0;n<mesh.owned_nodes;++n)for(int c=0;c<components;++c) {
        const auto i=components*n+c;data[i]=-1;
        if(!slaves[n]&&!prescribed[i]) {
            data[i]=next++;l.fields[components==1?"scalar":"displacement"].push_back(data[i]);
            l.owned_semantics.push_back({mesh.nodes[n].global_id,components==1?DofDomain::scalar:DofDomain::solid,
                components==1?DofQuantity::scalar_value:DofQuantity::displacement,DofEntity::vertex,static_cast<std::uint16_t>(c),0,1});
            l.owned_reference_coordinates.push_back(mesh.nodes[n].position);
        }
    }
    EONSIM_PETSC(VecRestoreArray(ids.get(),&data));EONSIM_PETSC(VecGhostUpdateBegin(ids.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(ids.get(),INSERT_VALUES,SCATTER_FORWARD));
    Vec local;const PetscScalar* read;EONSIM_PETSC(VecGhostGetLocalForm(ids.get(),&local));EONSIM_PETSC(VecGetArrayRead(local,&read));
    std::vector<PetscInt> ghosts;
    for(std::size_t n=0;n<mesh.nodes.size();++n)for(int c=0;c<components;++c) {
        const auto i=components*n+c;auto& s=result.slots[i];
        const auto append=[&](LocalId donor,double weight) {
            if(weight==0)return;
            const auto j=components*donor+c;
            if(prescribed[j])s.lifting+=weight*values[j];
            else {
                const auto column=static_cast<PetscInt>(read[j]);if(column<0){bad=1;return;}
                s.terms[s.count++]={column,-1,weight};
                if(column<l.begin||column>=l.begin+l.owned)ghosts.push_back(column);
            }
        };
        if(slaves[n]) {
            for(int a=0;a<3;++a)append(slaves[n]->masters[a],slaves[n]->weights[a]);
            if(prescribed[i]&&(s.count||!std::isfinite(values[i])||std::abs(s.lifting-values[i])>1e-10*std::max({1.,std::abs(s.lifting),std::abs(values[i])})))bad=1;
        } else if(prescribed[i])s.lifting=values[i];else append(n,1.);
        if(!std::isfinite(s.lifting))bad=1;
    }
    EONSIM_PETSC(VecRestoreArrayRead(local,&read));EONSIM_PETSC(VecGhostRestoreLocalForm(ids.get(),&local));
    MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);if(any)throw std::runtime_error("Incompatible weighted trace Dirichlet data or missing donor algebra");
    std::sort(ghosts.begin(),ghosts.end());ghosts.erase(std::unique(ghosts.begin(),ghosts.end()),ghosts.end());
    for(PetscInt i=0;i<l.owned;++i)l.local_to_global.push_back(l.begin+i);
    l.local_to_global.insert(l.local_to_global.end(),ghosts.begin(),ghosts.end());
    for(auto& s:result.slots)for(int a=0;a<s.count;++a) {
        auto& t=s.terms[a];t.local=t.column>=l.begin&&t.column<l.begin+l.owned?t.column-l.begin:
            l.owned+static_cast<PetscInt>(std::lower_bound(ghosts.begin(),ghosts.end(),t.column)-ghosts.begin());
    }
    std::vector<FormSupport> forms;forms.reserve(mesh.cells.size());
    for(const auto& cell:mesh.cells) {
        FormSupport f;for(auto node:cell.nodes)for(int c=0;c<components;++c)
            result.slots[components*node+c].each([&](const auto& t){f.rows.push_back(t.column);});
        f.columns=f.rows;forms.push_back(std::move(f));
    }
    const auto graph=build_form_graph(comm,l,forms);l.diagonal=graph.diagonal;l.off_diagonal=graph.off_diagonal;
    return result;
}
WeightedElement project_trace_element(const std::vector<WeightedConstraint<PetscInt>>& slots,
    const std::vector<double>& stiffness,const std::vector<double>& load) {
    const auto n=slots.size();if(stiffness.size()!=n*n||load.size()!=n)throw std::logic_error("Invalid trace element dimensions");
    WeightedElement e;for(const auto& s:slots)s.each([&](const auto& t){e.indices.push_back(t.column);});
    std::sort(e.indices.begin(),e.indices.end());e.indices.erase(std::unique(e.indices.begin(),e.indices.end()),e.indices.end());
    const auto m=e.indices.size();e.matrix.assign(m*m,0.);e.load.assign(m,0.);
    const auto index=[&](PetscInt id){return std::lower_bound(e.indices.begin(),e.indices.end(),id)-e.indices.begin();};
    for(std::size_t i=0;i<n;++i) {
        double rhs=load[i];for(std::size_t j=0;j<n;++j)rhs-=stiffness[n*i+j]*slots[j].lifting;
        slots[i].each([&](const auto& row) {
            const auto r=index(row.column);e.load[r]+=row.weight*rhs;
            for(std::size_t j=0;j<n;++j)slots[j].each([&](const auto& col){e.matrix[m*r+index(col.column)]+=row.weight*stiffness[n*i+j]*col.weight;});
        });
    }
    return e;
}
}
