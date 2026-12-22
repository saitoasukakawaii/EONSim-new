#pragma once
#include "eonsim/field_layout.hpp"
#include "../core/collective_stage.hpp"
#include <petscsf.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <type_traits>

namespace eonsim::solid_detail {
namespace rigid_check {

// Each prescribed Cartesian component c imposes t_c + (x × e_c)·omega = 0
// on a rigid variation. Keep one pivot point per translation and subtract
// that row from all others of the same component. The remaining rows span
// a space of at most three rotations, independent of the coordinate origin.
struct Constraints {
    std::array<Point,3> pivot{},basis{};
    Point present{};

    void add_rotation(Point row) {
        const auto norm=[](const Point& q) { return std::hypot(q[0],q[1],q[2]); };
        const double scale=norm(row);
        if(!std::isfinite(scale)) throw std::runtime_error("Invalid solid support coordinate range");
        if(scale==0) return;
        for(auto& x:row) x/=scale;
        // Reorthogonalize normalized rows to test angular independence
        // without squaring the condition number in a Gram matrix.
        for(int pass=0;pass<2;++pass) for(const auto& q:basis) {
            const double dot=std::inner_product(row.begin(),row.end(),q.begin(),0.);
            for(int i=0;i<3;++i) row[i]-=dot*q[i];
        }
        const double length=norm(row);
        if(length<=256*std::numeric_limits<double>::epsilon()) return;
        for(auto& q:basis) if(q==Point{}) {
            for(int i=0;i<3;++i) q[i]=row[i]/length;
            break;
        }
    }
    void add(int c,const Point& x) {
        if(!present[c]) { present[c]=1; pivot[c]=x; return; }
        if(basis.back()!=Point{}) return;
        const int a=(c+1)%3,b=(c+2)%3;
        Point row{};
        row[a]=x[b]-pivot[c][b];
        row[b]=pivot[c][a]-x[a];
        add_rotation(row);
    }
    void merge(const Constraints& other) {
        for(int c=0;c<3;++c) if(other.present[c]) add(c,other.pivot[c]);
        for(const auto& q:other.basis) add_rotation(q);
    }
    void check(GlobalId node) const {
        int rank=0;
        for(int c=0;c<3;++c) rank+=(present[c]!=0)+(basis[c]!=Point{});
        if(rank!=6) throw std::runtime_error("Underconstrained solid component containing mesh node "+
            std::to_string(node)+": rigid-body constraint rank "+std::to_string(rank)+"/6");
    }
};

// Collapse each rank's cells first. Propagate the smallest algebra node ID
// only across shared nodes, including ranks with no local displacement BCs.
inline std::vector<PetscInt> components(MPI_Comm comm,const MeshPartition& mesh,PetscLayout nodes) {
    const auto n=mesh.nodes.size(),owned=mesh.owned_nodes;
    std::vector<PetscInt> parent,minimum,ghost;
    collective::local_stage(comm,"Solid local connectivity",[&] {
        parent.resize(n);
        std::iota(parent.begin(),parent.end(),PetscInt{0});
        const auto root=[&](PetscInt i) {
            while(parent[i]!=i) { parent[i]=parent[parent[i]]; i=parent[i]; }
            return i;
        };
        const auto join=[&](const auto& cell,int count) {
            for(int a=1;a<count;++a) {
                const auto i=root(cell.nodes[0]),j=root(cell.nodes[a]);
                parent[std::max(i,j)]=std::min(i,j);
            }
        };
        if(mesh.general3d) for(const auto& cell:mesh.cells3) join(cell,cell.vertices);
        else for(const auto& cell:mesh.cells) join(cell,4);
        minimum.assign(mesh.algebra_ids.begin(),mesh.algebra_ids.end());
        for(std::size_t i=0;i<n;++i) {
            parent[i]=root(parent[i]);
            auto& label=minimum[parent[i]];
            label=std::min(label,minimum[i]);
        }
        ghost.assign(mesh.algebra_ids.begin()+owned,mesh.algebra_ids.end());
    });
    if(mesh.ranks>1) {
        PetscOwner<PetscSF,PetscSFDestroy> halo;
        EONSIM_PETSC(PetscSFCreate(comm,halo.put()));
        EONSIM_PETSC(PetscSFSetGraphLayout(halo.get(),nodes,ghost.size(),nullptr,PETSC_COPY_VALUES,ghost.data()));
        const PetscInt* degree=nullptr;
        EONSIM_PETSC(PetscSFComputeDegreeBegin(halo.get(),&degree));
        EONSIM_PETSC(PetscSFComputeDegreeEnd(halo.get(),&degree));
        std::vector<PetscInt> shared,values;
        collective::local_stage(comm,"Solid shared nodes",[&] {
            values.resize(owned);
            for(std::size_t i=0;i<owned;++i) if(degree[i]) shared.push_back(i);
        });
        int any=0;
        do {
            for(auto i:shared) values[i]=minimum[parent[i]];
            for(std::size_t i=0;i<ghost.size();++i) ghost[i]=minimum[parent[owned+i]];
            EONSIM_PETSC(PetscSFReduceBegin(halo.get(),MPIU_INT,ghost.data(),values.data(),MPI_MIN));
            EONSIM_PETSC(PetscSFReduceEnd(halo.get(),MPIU_INT,ghost.data(),values.data(),MPI_MIN));
            EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPIU_INT,values.data(),ghost.data(),MPI_REPLACE));
            EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPIU_INT,values.data(),ghost.data(),MPI_REPLACE));
            int changed=0;
            const auto update=[&](std::size_t i,PetscInt value) {
                auto& label=minimum[parent[i]];
                if(value<label) { label=value; changed=1; }
            };
            for(auto i:shared) update(i,values[i]);
            for(std::size_t i=0;i<ghost.size();++i) update(owned+i,ghost[i]);
            collective::check(comm,MPI_Allreduce(&changed,&any,1,MPI_INT,MPI_MAX,comm));
        } while(any);
    }
    parent.resize(owned);
    for(auto& i:parent) i=minimum[i];
    return parent;
}
} // namespace rigid_check

/// Collective preflight for the initial static equilibrium. Only owned
/// physical rows enter the rank test. One compact row basis per participating
/// rank goes to each component's representative, never the global mesh.
inline void check_rigid_constraints(MPI_Comm comm,const MeshPartition& mesh,const AlgebraLayout& layout,
                                    const std::vector<PetscInt>& bc) {
    using rigid_check::Constraints;
    PetscOwner<PetscLayout,PetscLayoutDestroy> nodes;
    EONSIM_PETSC(PetscLayoutCreateFromSizes(comm,mesh.owned_nodes,mesh.global_nodes,1,nodes.put()));
    const auto labels=rigid_check::components(comm,mesh,nodes.get());
    std::vector<PetscInt> representatives;
    std::vector<Constraints> local,received;
    collective::local_stage(comm,"Solid support rows",[&] {
        std::map<PetscInt,Constraints> groups;
        for(auto id:labels) groups.try_emplace(id); // Include entirely free components.
        for(auto id:bc) {
            if(id<layout.begin||id>=layout.begin+layout.owned) throw std::runtime_error("Expected owned solid constraint");
            const auto dof=id-layout.begin;
            groups.at(labels[dof/3]).add(dof%3,mesh.nodes[dof/3].position);
        }
        for(const auto& [id,rows]:groups) {
            if(mesh.ranks==1) rows.check(mesh.nodes[id].global_id);
            else { representatives.push_back(id); local.push_back(rows); }
        }
    });
    if(mesh.ranks==1) return;
    PetscOwner<PetscSF,PetscSFDestroy> components;
    EONSIM_PETSC(PetscSFCreate(comm,components.put()));
    EONSIM_PETSC(PetscSFSetGraphLayout(components.get(),nodes.get(),representatives.size(),nullptr,
                                       PETSC_COPY_VALUES,representatives.data()));
    const PetscInt* degree=nullptr;
    EONSIM_PETSC(PetscSFComputeDegreeBegin(components.get(),&degree));
    EONSIM_PETSC(PetscSFComputeDegreeEnd(components.get(),&degree));
    collective::local_stage(comm,"Solid component storage",[&] {
        std::size_t count=0;
        for(std::size_t n=0;n<mesh.owned_nodes;++n) count+=degree[n];
        received.resize(count);
    });
    static_assert(std::is_trivially_copyable_v<Constraints> && sizeof(Constraints)==21*sizeof(double));
    struct RowType {
        MPI_Datatype type=MPI_DATATYPE_NULL;
        ~RowType() { if(type!=MPI_DATATYPE_NULL) MPI_Type_free(&type); }
    } row;
    collective::check(comm,MPI_Type_contiguous(21,MPI_DOUBLE,&row.type));
    collective::check(comm,MPI_Type_commit(&row.type));
    EONSIM_PETSC(PetscSFGatherBegin(components.get(),row.type,local.data(),received.data()));
    EONSIM_PETSC(PetscSFGatherEnd(components.get(),row.type,local.data(),received.data()));
    collective::local_stage(comm,"Solid support rank",[&] {
        std::size_t offset=0;
        for(std::size_t n=0;n<mesh.owned_nodes;++n) if(degree[n]) {
            Constraints combined;
            for(PetscInt i=0;i<degree[n];++i) combined.merge(received[offset++]);
            combined.check(mesh.nodes[n].global_id);
        }
    });
}
} // namespace eonsim::solid_detail
