#include "vem3d_interface.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::vem3d {
namespace {
Vec3 position(const Partition& m,int i,const std::vector<double>& u) {
    auto x=m.nodes[i].x;
    for(int k=0;k<3;++k) x[k]+=u[3*i+k];
    return x;
}

Vec3 center(const Partition& m,const Face& face,const std::vector<double>& u) {
    Vec3 p{};
    for(int i:face) {
        auto x=position(m,i,u);
        for(int k=0;k<3;++k) p[k]+=x[k]/face.size();
    }
    return p;
}

// The cell's mean J can stay positive when part of a master face folds.
// Check each sector against the current area vector, invariant to rigid spin.
void check_fan(const Partition& m,const Face& face,const std::vector<double>& u,const Vec3& mid) {
    auto sector=[&](std::size_t j) {
        auto a=position(m,face[j],u),b=position(m,face[(j+1)%face.size()],u);
        for(int d=0;d<3;++d) { a[d]-=mid[d]; b[d]-=mid[d]; }
        return Vec3{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
    };
    Vec3 sum{};
    for(std::size_t i=0;i<face.size();++i) {
        auto n=sector(i);
        for(int d=0;d<3;++d) sum[d]+=n[d];
    }
    for(std::size_t i=0;i<face.size();++i) {
        auto n=sector(i);
        if(!(n[0]*sum[0]+n[1]*sum[1]+n[2]*sum[2]>0))
            throw std::domain_error("Folded contact master fan");
    }
}

bool adjacent(const Face& a,const Face& b) {
    for(std::size_t i=0;i<a.size();++i) for(std::size_t j=0;j<b.size();++j)
        if(a[i]==b[(j+1)%b.size()]&&a[(i+1)%a.size()]==b[j]) return true;
    return false;
}

// x_local = T x, where the polygonal face center in slot 3 has no
// independent unknown. Pull back both force and tangent with the same T.
template<class Apply>
void weights(const Face* f,std::size_t edge,int slot,Apply apply) {
    if(!slot) apply(0,1.);
    else {
        const auto size=f->size();
        if(size==3) apply(slot,1.);
        else if(slot<3) apply(1+(edge+slot-1)%size,1.);
        else for(std::size_t a=1;a<=size;++a) apply(a,1./size);
    }
}
} // namespace

Interface::Interface(MPI_Comm comm,const Problem& problem):comm_(comm),p_(problem) {
    const auto& plane=p_.options.contact;
    if(!plane.penalty) return;
    law_={plane.penalty,plane.friction,plane.tangential_penalty};
    const auto& m=p_.mesh;
    const auto& l=m.layout;
    collective::local_stage(comm,"VEM3D contact layout",[&] {
        if(p_.options.search_distance) {
            for(const auto& c:m.contacts) points_.push_back({c.slave,&c.masters});
        } else for(int i=0;i<l.owned/3;++i)
            if(m.nodes[i].contact_area) points_.push_back({i,nullptr});
    });
    const auto ghosts=static_cast<PetscInt>(l.local_to_global.size())-l.owned;
    EONSIM_PETSC(VecCreateGhost(comm,l.owned,l.global,ghosts,
                ghosts?l.local_to_global.data()+l.owned:nullptr,forces_.put()));
}

Interface::ProjectionHit Interface::search(const Point& point,const std::vector<double>& u,
        const std::vector<double>& old,bool tangent) const {
    const auto& m=p_.mesh;
    const int i=point.slave;
    const double area=m.nodes[i].contact_area;
    Coordinates now{},before{};
    now[0]=position(m,i,u);
    before[0]=position(m,i,old);
    if(!point.masters) {
        const auto& p=p_.options.contact;
        return {plane_contact(now[0],before[0],point.history,area,law_,p.normal,p.offset,tangent)};
    }
    ProjectionHit best;
    double distance=std::numeric_limits<double>::infinity();
    for(const auto& face:*point.masters) {
        const auto n=face.size();
        now[3]=n==3?position(m,face[2],u):center(m,face,u);
        if(n>3) check_fan(m,face,u,now[3]);
        before[3]=n==3?position(m,face[2],old):center(m,face,old);
        for(std::size_t edge=0;edge<(n==3?1:n);++edge) {
            for(int k=0;k<2;++k) {
                const int j=face[(edge+k)%n];
                now[k+1]=position(m,j,u);
                before[k+1]=position(m,j,old);
            }
            auto trial=triangle_contact(now,before,point.history,area,law_,false);
            // A single winner at a vertex, edge or fan center. On an exact
            // tie the original master list and oriented ring break the tie.
            if(!trial.inside||std::abs(trial.gap)>=distance) continue;
            distance=std::abs(trial.gap);
            if(tangent&&trial.gap<0)
                trial=triangle_contact(now,before,point.history,area,law_,true);
            best={trial,&face,edge};
        }
    }
    if(law_.friction&&best.hit.normal_force&&point.previous_face&&best.face!=point.previous_face&&
       !adjacent(*point.previous_face,*best.face))
        throw std::domain_error("Friction jumped across nonadjacent master faces; reduce the step");
    return best;
}

void Interface::set_equations(std::vector<PetscInt> ids) {
    if(seeded_||ids.size()!=p_.mesh.layout.local_to_global.size())
        throw std::invalid_argument("Invalid VEM3D contact equation map");
    equations_=std::move(ids);
}

void Interface::seed(Mat matrix) {
    // Final AIJ assembly can discard unused preallocation. Include every
    // possible off-body entry on the first assembly, even across an open gap.
    for(const auto& point:points_) if(point.masters) for(const auto& f:*point.masters) {
        const auto& ids=equations_.empty()?p_.mesh.layout.local_to_global:equations_;
        const auto n=3*(1+f.size());
        dofs_.resize(n);
        for(std::size_t a=0;a<=f.size();++a) {
            const int i=a?f[a-1]:point.slave;
            std::copy_n(&ids[3*i],3,&dofs_[3*a]);
        }
        matrix_.assign(n*n,0.);
        EONSIM_PETSC(MatSetValues(matrix,n,dofs_.data(),n,dofs_.data(),matrix_.data(),ADD_VALUES));
    }
    seeded_=true;
}

void Interface::assemble(const std::vector<double>& current,const std::vector<double>& previous,
                         Vec residual,Mat jacobian,double du,Vec diagonal) {
    if(jacobian&&diagonal) throw std::invalid_argument("Choose one contact tangent storage");
    if(jacobian&&!seeded_) seed(jacobian);
    contribute(current,previous,residual,du,jacobian,diagonal,nullptr);
}

void Interface::apply_tangent(const std::vector<double>& current,const std::vector<double>& previous,
                              const std::vector<double>& direction,Vec out,double du) {
    contribute(current,previous,out,du,nullptr,nullptr,&direction);
}

void Interface::contribute(const std::vector<double>& current,const std::vector<double>& previous,
                           Vec out,double du,Mat jacobian,Vec diagonal,const std::vector<double>* direction) {
    const auto& ids=equations_.empty()?p_.mesh.layout.local_to_global:equations_;
    if(p_.options.search_distance) for(int i=0;i<p_.mesh.layout.owned/3;++i) {
        const auto& n=p_.mesh.nodes[i];
        if(n.contact_master||n.contact_area) for(int k=0;k<3;++k)
            if(std::abs(current[3*i+k])>p_.options.search_distance)
                throw StepRejected("Trial motion exceeded contact search_distance");
    }
    for(const auto& point:points_) {
        ProjectionHit winner;
        try {
            winner=search(point,current,previous,jacobian||diagonal||direction);
        } catch(const std::domain_error& error) {
            throw StepRejected(error.what());
        }
        const auto& h=winner.hit;
        if(!h.normal_force) continue;
        const int slots=winner.face?4:1;
        // Residual contributions are -T^T f and -du T^T (df/dx) T.
        const auto node=[&](std::size_t a){return a?(*winner.face)[a-1]:point.slave;};
        const auto n=winner.face?3*(winner.face->size()+1):3;
        dofs_.resize(n);
        rhs_.assign(n,0.);
        if(jacobian) matrix_.assign(n*n,0.);
        if(diagonal) matrix_.assign(n,0.);
        for(std::size_t a=0;a<n/3;++a) std::copy_n(&ids[3*node(a)],3,&dofs_[3*a]);

        // First gather T v, then differentiate the selected triangle (or
        // plane) before scattering. The contact law always has stride 12.
        auto local=h.force;
        if(direction) {
            std::array<double,12> v{};
            for(int s=0;s<slots;++s) weights(winner.face,winner.edge,s,[&](std::size_t a,double w) {
                for(int k=0;k<3;++k) v[3*s+k]+=w*(*direction)[3*node(a)+k];
            });
            local.fill(0.);
            for(int i=0;i<3*slots;++i) for(int j=0;j<3*slots;++j)
                local[i]+=du*h.tangent[12*i+j]*v[j];
        }
        for(int r=0;r<slots;++r) weights(winner.face,winner.edge,r,[&](std::size_t a,double wa) {
            for(int c=0;c<3;++c) rhs_[3*a+c]-=wa*local[3*r+c];
            if(diagonal) for(int c=0;c<3;++c) {
                const int i=3*r+c,mid=9+c;
                double value=wa*wa*h.tangent[12*i+i];
                // An endpoint also contributes to the virtual face center.
                // Both cross terms are needed even for nonsymmetric friction.
                if(r>0&&r<3&&winner.face->size()>3)
                    value+=wa*(h.tangent[12*i+mid]+h.tangent[12*mid+i])/winner.face->size();
                matrix_[3*a+c]-=du*value;
            }
            if(jacobian) for(int s=0;s<slots;++s) weights(winner.face,winner.edge,s,[&](std::size_t b,double wb) {
                for(int c=0;c<3;++c) for(int k=0;k<3;++k)
                    matrix_[(3*a+c)*n+3*b+k]-=du*wa*wb*h.tangent[(3*r+c)*12+3*s+k];
            });
        });
        EONSIM_PETSC(VecSetValues(out,n,dofs_.data(),rhs_.data(),ADD_VALUES));
        if(diagonal) EONSIM_PETSC(VecSetValues(diagonal,n,dofs_.data(),matrix_.data(),ADD_VALUES));
        if(jacobian) EONSIM_PETSC(MatSetValues(jacobian,n,dofs_.data(),n,dofs_.data(),matrix_.data(),ADD_VALUES));
    }
}

void Interface::sync(std::vector<double>& values) {
    Vec v=forces_.get(),local;
    EONSIM_PETSC(VecGhostGetLocalForm(v,&local));
    PetscScalar* data=nullptr;
    EONSIM_PETSC(VecGetArray(local,&data));
    std::copy(values.begin(),values.end(),data);
    EONSIM_PETSC(VecRestoreArray(local,&data));
    EONSIM_PETSC(VecGhostRestoreLocalForm(v,&local));
    EONSIM_PETSC(VecGhostUpdateBegin(v,ADD_VALUES,SCATTER_REVERSE));
    EONSIM_PETSC(VecGhostUpdateEnd(v,ADD_VALUES,SCATTER_REVERSE));
    EONSIM_PETSC(VecGhostUpdateBegin(v,INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(v,INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostGetLocalForm(v,&local));
    const PetscScalar* read=nullptr;
    EONSIM_PETSC(VecGetArrayRead(local,&read));
    if(!values.empty()) std::copy_n(read,values.size(),values.begin());
    EONSIM_PETSC(VecRestoreArrayRead(local,&read));
    EONSIM_PETSC(VecGhostRestoreLocalForm(v,&local));
}

void Interface::accept(Step& state,const std::vector<double>& previous) {
    const auto& m=p_.mesh;
    const auto& u=state.displacement;
    if(!forces_.get()) return;
    if(p_.options.search_distance) {
        double bounds[2]={},limit[2];
        for(int i=0;i<m.layout.owned/3;++i) {
            const auto& node=m.nodes[i];
            if(!node.contact_master&&!node.contact_area) continue;
            auto& bound=bounds[node.contact_master?1:0];
            for(int c=0;c<3;++c) bound=std::max(bound,std::abs(u[3*i+c]));
        }
        collective::check(comm_,MPI_Allreduce(bounds,limit,2,MPI_DOUBLE,MPI_MAX,comm_));
        if(limit[0]+limit[1]>p_.options.search_distance)
            throw StepRejected("Contact motion exceeded search_distance; enlarge the reference search bound");
    }
    double sums[6]={},total[6];
    collective::local_stage(comm_,"VEM3D contact state",[&] {
        std::fill(state.contact.begin(),state.contact.end(),0.);
        for(auto& p:points_) {
            auto winner=search(p,u,previous,false);
            const auto& h=winner.hit;
            p.history=h.history;
            p.previous_face=h.normal_force?winner.face:nullptr;
            if(!h.normal_force) continue;
            sums[0]+=h.energy;
            sums[1]+=h.normal_force;
            sums[2]+=h.tangential_force;
            sums[3]+=h.dissipation;
            ++sums[4];
            sums[5]+=h.sliding;
            for(int slot=0;slot<(winner.face?4:1);++slot)
                weights(winner.face,winner.edge,slot,[&](std::size_t a,double w) {
                    const int i=a?(*winner.face)[a-1]:p.slave;
                    for(int k=0;k<3;++k) state.contact[3*i+k]+=w*h.force[3*slot+k];
                });
        }
    });
    sync(state.contact);
    collective::check(comm_,MPI_Allreduce(sums,total,6,MPI_DOUBLE,MPI_SUM,comm_));
    for(double x:total) if(!std::isfinite(x)) throw std::runtime_error("Non-finite contact total");
    state.contact_energy=total[0];
    state.contact_force=total[1];
    state.friction_force=total[2];
    state.friction_dissipation=total[3];
    state.active_nodes=static_cast<int>(total[4]);
    state.sliding_nodes=static_cast<int>(total[5]);
}
} // namespace eonsim::vem3d
