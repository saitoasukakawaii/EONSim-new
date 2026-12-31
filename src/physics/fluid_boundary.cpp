#include "eonsim/vascular_boundary.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <petscsf.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
namespace eonsim {
namespace {
Point cross(const Point& a,const Point& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double dot(const Point& a,const Point& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
// Return an area vector at the origin for reference orientation. Only relative
// coordinates enter this test, so neither translation nor the length unit matters.
Point validate_pressure_face(std::array<Point,4> x,int count) {
    double scale=0;
    for(int a=1;a<count;++a) for(double v:x[a]) {
        if(!std::isfinite(v)) throw StepRejected("Nonfinite follower pressure geometry");
        scale=std::max(scale,std::abs(v));
    }
    if(!(scale>0)) throw StepRejected("Collapsed follower pressure face");
    for(int a=1;a<count;++a) for(double& v:x[a]) v/=scale;
    constexpr double tol=128*std::numeric_limits<double>::epsilon();
    const auto normal=cross(x[1],x[count-1]);
    const double norm=std::sqrt(dot(normal,normal));
    if(!(norm>tol)) throw StepRejected("Degenerate follower pressure face");
    if(count==4) {
        // For x=r*u+s*v+r*s*w, A=x_r × x_s is affine and A·w is constant.
        // A nonzero component along w certifies the whole warped patch.
        // On a flat patch all four corner areas must have the same sign.
        Point w{},top{},right{};
        for(int i=0;i<3;++i) {
            top[i]=x[2][i]-x[3][i]; right[i]=x[2][i]-x[1][i];
            w[i]=top[i]-x[1][i];
        }
        if(std::abs(dot(normal,w))<=tol*std::sqrt(dot(w,w)))
            for(auto corner:{cross(x[1],right),cross(top,x[3]),cross(top,right)})
                if(dot(normal,corner)<=tol*norm) throw StepRejected("Folded Quad4 follower pressure face");
    }
    return normal;
}

std::array<double,12> pressure_integral(const FollowerPressureLoad& face,const std::vector<double>& x,
    double factor,std::array<double,144>* tangent,const std::vector<double>* direction)
{
    if(face.dofs!=9&&face.dofs!=12) throw std::runtime_error("Expected Tri3 or Quad4 follower pressure");
    const int count=face.dofs/3;
    const bool quad=count==4;
    const double weight=face.pressure*factor/(quad?4.:6.);
    if(!std::isfinite(weight)) throw std::runtime_error("Nonfinite follower pressure");
    auto current=face.reference;
    std::array<Point,4> change{};
    for(int a=1;a<count;++a) for(int i=0;i<3;++i) {
        const auto slot=3*std::size_t(face.nodes[a])+i,origin=3*std::size_t(face.nodes[0])+i;
        current[a][i]+=x.at(slot)-x.at(origin);
        if(direction) change[a][i]=direction->at(slot)-direction->at(origin);
    }
    validate_pressure_face(current,count);
    std::array<double,12> result{};
    for(int a=0;a<count;++a) {
        // Exact moments: Tri3 area vector is constant. On Quad4 the vector
        // is affine, so its N_a-weighted mean is its value at the N_a centroid.
        const double r=(a==1||a==2)?2./3:1./3,s=a>=2?2./3:1./3;
        using Shape=std::array<double,4>;
        const Shape dr=quad?Shape{s-1,1-s,s,-s}:Shape{-1,1,0,0};
        const Shape ds=quad?Shape{r-1,-r,r,1-r}:Shape{-1,0,1,0};
        Point u{},v{};
        for(int b=1;b<count;++b) for(int i=0;i<3;++i) {
            u[i]+=dr[b]*current[b][i];
            v[i]+=ds[b]*current[b][i];
        }
        if(!direction) {
            const auto area=cross(u,v);
            for(int i=0;i<3;++i) result[3*a+i]=weight*area[i];
        }
        if(tangent||direction) for(int b=0;b<count;++b) for(int k=0;k<3;++k) {
            // Each (test,trial) block maps h_b to h_b × (N_b,r v - N_b,s u).
            // An open pressurized patch generally has a nonsymmetric tangent.
            const double entry=weight*(dr[b]*v[k]-ds[b]*u[k]);
            const int i=(k+1)%3,j=(k+2)%3;
            if(tangent) {
                (*tangent)[(3*a+i)*face.dofs+3*b+j]=entry;
                (*tangent)[(3*a+j)*face.dofs+3*b+i]=-entry;
            }
            if(direction) {
                result[3*a+i]+=entry*change[b][j];
                result[3*a+j]-=entry*change[b][i];
            }
            if(!std::isfinite(entry)) throw std::runtime_error("Nonfinite follower pressure tangent");
        }
    }
    for(double value:result) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite follower pressure integral");
    return result;
}

// Only exchange distinct local (domain, tag) or (domain, ramp) pairs.
// Never allocate the Cartesian product of two global inventories.
using DomainKey=std::array<int,2>;
std::vector<DomainKey> global_keys(MPI_Comm comm,const std::vector<DomainKey>& local) {
    static_assert(sizeof(DomainKey)==2*sizeof(int));
    int ranks=0;
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    if(ranks==1)return local;
    const std::int64_t count=local.size();
    std::vector<std::int64_t> sizes(ranks);
    collective::check(comm,MPI_Allgather(&count,1,MPI_INT64_T,sizes.data(),1,MPI_INT64_T,comm));
    std::vector<int> counts(ranks),offsets(ranks);
    int total=0;
    for(int r=0;r<ranks;++r) {
        if(sizes[r]>std::numeric_limits<int>::max()-total)
            throw std::runtime_error("Too many fluid domain keys for MPI");
        offsets[r]=total;
        counts[r]=static_cast<int>(sizes[r]);
        total+=counts[r];
    }
    std::vector<DomainKey> keys(total);
    collective::check(comm,MPI_Allgatherv(local.data(),static_cast<int>(count),MPI_2INT,
        keys.data(),counts.data(),offsets.data(),MPI_2INT,comm));
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    return keys;
}

// Pressure is continuous across shared nodes, including material and rank
// interfaces. Collapse local cells first, then propagate only across the halo.
using NodeHalo=PetscOwner<PetscSF,PetscSFDestroy>;
FluidDomains fluid_domains(MPI_Comm comm,const MeshPartition& mesh,NodeHalo& halo) {
    FluidDomains result;
    auto& parent=result.node;
    parent.resize(mesh.nodes.size());
    std::iota(parent.begin(),parent.end(),0);
    const auto root=[&](LocalId n) {
        while(parent[n]!=n) {
            parent[n]=parent[parent[n]];
            n=parent[n];
        }
        return n;
    };
    const auto join=[&](const auto& nodes,int count) {
        auto a=root(nodes[0]);
        for(int i=1;i<count;++i) {
            auto b=root(nodes[i]);
            if(mesh.nodes[a].global_id>mesh.nodes[b].global_id)std::swap(a,b);
            parent[b]=a;
        }
    };
    for(const auto& cell:mesh.cells)join(cell.nodes,Tet4Topology::nodes);
    for(const auto& cell:mesh.cells3)join(cell.nodes,cell.vertices);
    std::vector<GlobalId> labels(parent.size());
    for(std::size_t i=0;i<parent.size();++i) {
        parent[i]=root(i);
        labels[i]=mesh.nodes[parent[i]].global_id;
    }
    if(mesh.ranks>1) {
        // Keep original 64-bit IDs exact, even when PETSc uses 32-bit indices.
        PetscOwner<PetscLayout,PetscLayoutDestroy> layout;
        EONSIM_PETSC(PetscLayoutCreateFromSizes(comm,mesh.owned_nodes,mesh.global_nodes,1,layout.put()));
        EONSIM_PETSC(PetscSFCreate(comm,halo.put()));
        std::vector<PetscInt> ghosts(mesh.algebra_ids.begin()+mesh.owned_nodes,mesh.algebra_ids.end());
        EONSIM_PETSC(PetscSFSetGraphLayout(halo.get(),layout.get(),ghosts.size(),nullptr,PETSC_COPY_VALUES,ghosts.data()));
        auto* leaf=ghosts.empty()?nullptr:labels.data()+mesh.owned_nodes;
        int changed;
        do {
            EONSIM_PETSC(PetscSFReduceBegin(halo.get(),MPI_INT64_T,leaf,labels.data(),MPI_MIN));
            EONSIM_PETSC(PetscSFReduceEnd(halo.get(),MPI_INT64_T,leaf,labels.data(),MPI_MIN));
            EONSIM_PETSC(PetscSFBcastBegin(halo.get(),MPI_INT64_T,labels.data(),leaf,MPI_REPLACE));
            EONSIM_PETSC(PetscSFBcastEnd(halo.get(),MPI_INT64_T,labels.data(),leaf,MPI_REPLACE));
            int mismatch=0;
            for(std::size_t i=0;i<parent.size();++i) {
                auto& label=labels[parent[i]];
                if(label!=labels[i]) {
                    mismatch=1;
                    label=std::min(label,labels[i]);
                }
            }
            if(mismatch)for(std::size_t i=0;i<parent.size();++i)labels[i]=labels[parent[i]];
            collective::check(comm,MPI_Allreduce(&mismatch,&changed,1,MPI_INT,MPI_MAX,comm));
        } while(changed);
    }
    // Only the owner of the minimum node announces each component.
    std::vector<GlobalId> owned;
    for(std::size_t i=0;i<mesh.owned_nodes;++i)
        if(labels[i]==mesh.nodes[i].global_id)owned.push_back(labels[i]);
    const int count=static_cast<int>(owned.size());
    std::vector<int> counts(mesh.ranks),offsets(mesh.ranks+1,0);
    collective::check(comm,MPI_Allgather(&count,1,MPI_INT,counts.data(),1,MPI_INT,comm));
    std::partial_sum(counts.begin(),counts.end(),offsets.begin()+1);
    auto& ids=result.minimum;
    ids.resize(offsets.back());
    collective::check(comm,MPI_Allgatherv(owned.data(),count,MPI_INT64_T,ids.data(),counts.data(),offsets.data(),MPI_INT64_T,comm));
    std::sort(ids.begin(),ids.end());
    collective::local_stage(comm,"Fluid domain numbering",[&] {
        if(std::adjacent_find(ids.begin(),ids.end())!=ids.end())
            throw std::runtime_error("Duplicate fluid domain representative");
        for(std::size_t i=0;i<labels.size();++i) {
            const auto it=std::lower_bound(ids.begin(),ids.end(),labels[i]);
            if(it==ids.end()||*it!=labels[i])throw std::runtime_error("Missing fluid domain representative");
            parent[i]=it-ids.begin();
        }
    });
    return result;
}

// A constant pressure acts on a free velocity row through the assembled
// integral of N_a n_c. Opposite contributions may cancel even across ranks.
void classify_domains(MPI_Comm comm,const MeshPartition& mesh,PetscSF halo,
                      const std::vector<BoundaryMoment>& moments,
                      const std::vector<Space3::Vector<bool>>& fixed,FluidDomains& domains) {
    std::vector<int> open(domains.minimum.size());
    std::vector<double> projected(mesh.nodes.size()),scale(mesh.nodes.size());
    const auto sum_on_owner=[&](std::vector<double>& values) {
        if(!halo)return;
        const auto* leaf=values.size()==mesh.owned_nodes?nullptr:values.data()+mesh.owned_nodes;
        EONSIM_PETSC(PetscSFReduceBegin(halo,MPI_DOUBLE,leaf,values.data(),MPI_SUM));
        EONSIM_PETSC(PetscSFReduceEnd(halo,MPI_DOUBLE,leaf,values.data(),MPI_SUM));
    };
    constexpr double tol=128*std::numeric_limits<double>::epsilon();
    for(int c=0;c<Space3::dimension;++c) {
        std::fill(projected.begin(),projected.end(),0.);
        std::fill(scale.begin(),scale.end(),0.);
        for(const auto& m:moments) {
            // Ignore roundoff on a tangential face without masking a smaller
            // adjacent opening at the same node.
            if(std::abs(m.outward[c])<=tol*m.weight)continue;
            projected[m.node]+=m.outward[c];
            scale[m.node]+=std::abs(m.outward[c]);
        }
        sum_on_owner(projected);
        sum_on_owner(scale);
        for(std::size_t n=0;n<mesh.owned_nodes;++n)
            if(!fixed[n][c]&&std::abs(projected[n])>tol*scale[n])open[domains.node[n]]=1;
    }
    domains.open.resize(open.size());
    collective::check(comm,MPI_Allreduce(open.data(),domains.open.data(),open.size(),MPI_INT,MPI_MAX,comm));
}

struct DomainBox { Point low,high; };
std::vector<DomainBox> domain_boxes(MPI_Comm comm,const MeshPartition& mesh,const FluidDomains& domains) {
    const auto count=domains.minimum.size();
    if(!count)return {};
    if(count>std::numeric_limits<int>::max()/6)throw std::runtime_error("Too many fluid domains");
    std::vector<double> extrema(6*count,std::numeric_limits<double>::infinity());
    for(std::size_t n=0;n<mesh.owned_nodes;++n) {
        auto* e=extrema.data()+6*domains.node[n];
        for(int j=0;j<3;++j) {
            const double x=mesh.nodes[n].position[j];
            e[j]=std::min(e[j],x);
            e[3+j]=std::min(e[3+j],-x);
        }
    }
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,extrema.data(),static_cast<int>(extrema.size()),MPI_DOUBLE,MPI_MIN,comm));
    std::vector<DomainBox> boxes(count);
    for(std::size_t d=0;d<count;++d)for(int j=0;j<3;++j) {
        boxes[d].low[j]=extrema[6*d+j];
        boxes[d].high[j]=-extrema[6*d+3+j];
    }
    return boxes;
}

// Recover the low parts of the coordinate difference, product and sum.
// For example, x=1 must survive evaluating 2^60 - (x + 2^60).
double add_with_error(double a,double b,double& error) {
    const double sum=a+b,part=sum-a;
    error+=(a-(sum-part))+(b-part);
    return sum;
}
Point evaluate(const FluidBoundary& b,const Point& x,const DomainBox* box=nullptr,Point* roundoff=nullptr) {
    Point v=b.value;
    for(int i=0;i<3;++i) {
        double error=0,scale=0;
        for(int j=0;j<3;++j) {
            const double g=b.gradient[Space3::index(i,j)];
            if(!g)continue;
            double tail=0;
            const double dx=add_with_error(x[j],-b.origin[j],tail);
            const double term=g*dx;
            error+=std::fma(g,dx,-term)+g*tail;
            v[i]=add_with_error(v[i],term,error);
            // A distant affine origin cannot increase the admissible error
            // beyond the profile variation across this fluid domain.
            if(box)scale=std::max(scale,std::abs(g)*std::min(std::abs(dx),box->high[j]-box->low[j]));
        }
        v[i]+=error;
        if(!std::isfinite(v[i]))throw std::runtime_error("Nonfinite evaluated boundary value");
        if(roundoff)(*roundoff)[i]=std::min(std::abs(v[i]),16*std::numeric_limits<double>::epsilon()*scale);
    }
    return v;
}
struct NodalBoundary {
    int flow_index=-1;
    Space3::Vector<bool> fixed{};
    Point value{},ramp{},roundoff{};
};
NodalBoundary merged_boundary(const MeshPartition& mesh,std::size_t node,const std::vector<FluidBoundary>& boundaries,
                              const std::map<int,std::vector<std::size_t>>& lookup,bool transient,const DomainBox* box,const InitialField& initial) {
    const bool fluid=box!=nullptr;
    NodalBoundary result;
    for(int tag:mesh.node_boundary_tags[node]) if(!lookup.count(tag))
        throw std::runtime_error("Missing condition for boundary tag "+std::to_string(tag));
    for(int tag:mesh.node_boundary_tags[node]) for(auto index:lookup.at(tag)) {
        const auto& b=boundaries.at(index);
        if(b.type!=FluidBoundary::Type::velocity) continue;
        Point roundoff{};
        auto value=evaluate(b,mesh.nodes[node].position,box,fluid?&roundoff:nullptr);
        if(b.flow_rate) {
            if(result.flow_index>=0) throw std::runtime_error("Flow inlets may not intersect");
            result.flow_index=static_cast<int>(index);
            const double shape=!initial.empty()?initial[node][4]:inlet_profile(*b.flow_rate,mesh.nodes[node].position,b.value);
            for(auto& v:value) v*=shape;
        }
        for(int c:b.components) {
            if(result.fixed[c]) {
                const double scale=std::max({fluid?0.:1.,std::abs(value[c]),std::abs(result.value[c])});
                const double tolerance=1e-12*scale+roundoff[c]+result.roundoff[c];
                const bool nonzero=std::abs(value[c])>roundoff[c]||(fluid&&std::abs(result.value[c])>result.roundoff[c]);
                if((result.flow_index>=0&&nonzero)||std::abs(value[c]-result.value[c])>tolerance||(transient&&nonzero&&result.ramp[c]!=b.ramp_time))
                    throw std::runtime_error("Conflicting velocity/displacement conditions at mesh node "+std::to_string(mesh.nodes[node].global_id));
            }
            result.fixed[c]=true; result.value[c]=value[c]; result.ramp[c]=b.ramp_time; result.roundoff[c]=roundoff[c];
        }
    }
    return result;
}

// The symmetric velocity gradient annihilates u = t + omega x r. Each fixed
// component contributes a row in these six unknowns. A pressure datum never
// removes a velocity mode. Test the row span directly, without squaring the
// condition number in a Gram matrix or gathering all boundary coordinates.
void check_rigid_modes(MPI_Comm comm,const MeshPartition& mesh,const FluidDomains& domains,
                       const std::vector<DomainBox>& boxes,const std::vector<Space3::Vector<bool>>& fixed,const char* field) {
    using Row=std::array<double,6>;
    struct Pivot { double norm2; int rank; };
    const auto count=boxes.size();
    if(count>std::numeric_limits<int>::max()/6)throw std::runtime_error("Too many domains for velocity constraints");
    std::vector<double> length(count);
    for(std::size_t d=0;d<count;++d)for(int c=0;c<3;++c)
        length[d]=std::max(length[d],boxes[d].high[c]-boxes[d].low[c]);
    std::vector<std::array<Row,6>> basis(count);
    std::vector<Pivot> best(count);
    std::vector<double> rows(6*count);
    // At most six pivots per domain. Only the winning rank contributes the
    // new direction. Reorthogonalize to resolve small independent constraints.
    for(int k=0;k<6;++k) {
        std::fill(best.begin(),best.end(),Pivot{0.,mesh.rank});
        for(std::size_t n=0;n<mesh.owned_nodes;++n)for(int c=0;c<3;++c)if(fixed[n][c]) {
            const auto d=domains.node[n];
            const auto& x=mesh.nodes[n].position;
            const int i=(c+1)%3,j=(c+2)%3;
            Row row{};
            row[c]=1;
            row[3+i]=(x[j]-boxes[d].low[j])/length[d];
            row[3+j]=-(x[i]-boxes[d].low[i])/length[d];
            for(int pass=0;pass<2;++pass)for(int p=0;p<k;++p) {
                const auto& q=basis[d][p];
                const auto product=std::inner_product(row.begin(),row.end(),q.begin(),0.);
                for(int a=0;a<6;++a)row[a]-=product*q[a];
            }
            const auto norm2=std::inner_product(row.begin(),row.end(),row.begin(),0.);
            if(norm2>best[d].norm2) {
                best[d].norm2=norm2;
                std::copy(row.begin(),row.end(),rows.begin()+6*d);
            }
        }
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,best.data(),static_cast<int>(count),MPI_DOUBLE_INT,MPI_MAXLOC,comm));
        constexpr double tol=128*std::numeric_limits<double>::epsilon();
        for(std::size_t d=0;d<count;++d) {
            if(!(best[d].norm2>tol*tol))
                throw std::runtime_error(std::string("Underconstrained ")+field+": domain_min_node="+
                    std::to_string(domains.minimum[d])+" rigid_mode_rank="+std::to_string(k)+
                    "/6 unconstrained_rigid_modes="+std::to_string(6-k));
            if(best[d].rank!=mesh.rank)std::fill_n(rows.begin()+6*d,6,0.);
        }
        if(k==5)break;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,rows.data(),static_cast<int>(rows.size()),MPI_DOUBLE,MPI_SUM,comm));
        for(std::size_t d=0;d<count;++d) {
            const double norm=std::sqrt(best[d].norm2);
            for(int a=0;a<6;++a)basis[d][k][a]=rows[6*d+a]/norm;
        }
    }
}
}
FollowerPressureResult FollowerPressureLoad::evaluate(const std::vector<double>& x,double factor,bool tangent) const {
    FollowerPressureResult result;
    result.residual=pressure_integral(*this,x,factor,tangent?&result.tangent:nullptr,nullptr);
    return result;
}
std::array<double,12> FollowerPressureLoad::action(const std::vector<double>& x,
    const std::vector<double>& direction,double factor) const {
    return pressure_integral(*this,x,factor,nullptr,&direction);
}
double boundary_scale(double ramp_time,double t,bool transient) { return transient&&ramp_time>0?std::min(t/ramp_time,1.):1.; }
static FluidBoundaryPlan vector_boundary_plan(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const std::vector<FluidBoundary>& boundaries,
    int stride,bool transient,std::optional<PressureGauge> gauge,bool mean_pressure,bool thermoelastic,const InitialField& initial)
{
    if(stride!=FlowNode::components&&(gauge||mean_pressure))
        throw std::runtime_error("Pressure normalization requires a fluid velocity-pressure layout");
    if(gauge&&mean_pressure)throw std::runtime_error("Choose pressure gauge or mean normalization");
    FluidBoundaryPlan plan;
    auto& domains=plan.domains;
    NodeHalo halo;
    std::vector<Space3::Vector<bool>> fixed;
    if(stride==FlowNode::components) {
        domains=fluid_domains(comm,mesh,halo);
        fixed.resize(mesh.owned_nodes);
    }
    const auto count=domains.minimum.size();
    const auto boxes=domain_boxes(comm,mesh,domains);
    std::vector<int> points(count),point_count(count);
    std::map<int,std::vector<std::size_t>> lookup;
    for(std::size_t i=0;i<boundaries.size();++i) lookup[boundaries[i].tag].push_back(i);
    std::vector<int> seen(boundaries.size(),0),all(seen.size());
    std::map<double,int> ramps;
    if(gauge||mean_pressure) for(const auto& b:boundaries) if(b.type==FluidBoundary::Type::velocity)
        ramps.emplace(transient?b.ramp_time:0,0);
    std::vector<double> ramp_times;
    for(auto& [time,index]:ramps) {
        index=static_cast<int>(ramp_times.size());
        ramp_times.push_back(time);
    }
    // A single domain or a single ramp already has a compact global numbering.
    // For multiple domains with different ramps, only store actual contributions.
    const bool sparse=count>1&&ramps.size()>1;
    std::map<DomainKey,std::array<long double,3>> contributions;
    std::vector<long double> local(sparse?0:3*count*ramps.size(),0);
    collective::local_stage(comm,"Vector boundary preparation",[&] {
        visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
            const auto matches=lookup.find(face.physical_tag);
            if(matches==lookup.end()) throw std::runtime_error("Missing condition for boundary tag "+std::to_string(face.physical_tag));
            const int nodes=static_cast<int>(face.nodes.size());
            for(int a=0;a<nodes;++a) {
                // A shared edge can combine several component constraints. Use
                // the final nodal data to test each independent ramp's net flux.
                BoundaryMoment moment{face.physical_tag,face.nodes[a]};
                for(const auto& q:rule) {
                    const double w=q.weight*q.value[a];
                    moment.weight+=w;
                    for(int c=0;c<3;++c)moment.outward[c]+=w*q.normal[c];
                }
                plan.moments.push_back(moment);
                if(ramps.empty())continue;
                const auto domain=domains.node[face.nodes[a]];
                const auto b=merged_boundary(mesh,face.nodes[a],boundaries,lookup,transient,&boxes[domain],initial);
                for(int c=0;c<3;++c) if(b.fixed[c]) {
                    const auto ramp=ramps.at(transient?b.ramp[c]:0);
                    auto* sums=sparse?contributions[{domain,ramp}].data():local.data()+3*(domain*ramps.size()+ramp);
                    const long double weight=moment.outward[c],flux=weight*b.value[c];
                    sums[0]+=flux;
                    sums[1]+=std::abs(flux);
                    sums[2]+=std::abs(weight)*b.roundoff[c];
                }
            }
            for(auto index:matches->second) {
                seen[index]=1;
                const auto& b=boundaries[index];
                if(b.type==FluidBoundary::Type::velocity) continue;
                if(b.type==FluidBoundary::Type::follower_pressure) {
                    constexpr std::array<int,3> xyz{0,1,2};
                    if(stride!=3||b.ramp_time!=0||b.pressure_time||!std::isfinite(b.pressure)||
                       !std::is_permutation(b.components.begin(),b.components.end(),xyz.begin(),xyz.end()))
                        throw std::runtime_error("Follower pressure requires a finite constant solid load on all components");
                    FollowerPressureLoad load;
                    load.dofs=3*nodes;
                    load.pressure=b.pressure;
                    std::copy(face.nodes.begin(),face.nodes.end(),load.nodes.begin());
                    const auto& origin=mesh.nodes.at(load.nodes[0]).position;
                    for(int a=1;a<nodes;++a) for(int i=0;i<3;++i)
                        load.reference[a][i]=mesh.nodes.at(load.nodes[a]).position[i]-origin[i];
                    const auto normal=validate_pressure_face(load.reference,nodes);
                    // Legacy Tri3 connectivity can be reversed. Fix its orientation
                    // once from the owner cell, then let the face rotate freely.
                    if(nodes==3&&dot(normal,rule.front().normal)<0) {
                        std::swap(load.nodes[1],load.nodes[2]);
                        std::swap(load.reference[1],load.reference[2]);
                    }
                    for(int a=0;a<nodes;++a) for(int i=0;i<3;++i)
                        load.ids[3*a+i]=layout.local_to_global.at(3*std::size_t(load.nodes[a])+i);
                    plan.followers.push_back(load);
                    continue;
                }
                SurfaceLoad load{};
                load.boundary_index=index;
                load.dofs=3*nodes;
                for(int a=0;a<nodes;++a) for(int c=0;c<3;++c)
                    load.ids[3*a+c]=layout.local_to_global[stride*face.nodes[a]+c];
                // An affine traction has the same interpolation as the face
                // geometry. Subtract its origin at the nodes, before any
                // quadrature interpolation can round a large common offset.
                std::array<Point,4> nodal{};
                if(b.type==FluidBoundary::Type::traction) for(int a=0;a<nodes;++a)
                    nodal[a]=evaluate(b,mesh.nodes[face.nodes[a]].position);
                for(const auto& q:rule) {
                    Point traction{};
                    if(b.type==FluidBoundary::Type::pressure) {
                        // Integrate the unit shape for a time-varying pressure.
                        // Its absolute value is supplied at the time integrator stage.
                        const double pressure=b.pressure_time?1.:b.pressure;
                        for(int c=0;c<3;++c) traction[c]=-pressure*q.normal[c];
                    } else {
                        traction=nodal[0];
                        for(int a=1;a<nodes;++a) for(int c:b.components)
                            traction[c]+=q.value[a]*(nodal[a][c]-nodal[0][c]);
                    }
                    for(int a=0;a<nodes;++a) for(int c:b.components)
                        load.residual[3*a+c]-=q.weight*q.value[a]*traction[c];
                }
                for(double value:load.residual) if(!std::isfinite(value))
                    throw std::runtime_error("Nonfinite integrated surface load");
                plan.loads.push_back(load);
            }
        });
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            const auto b=merged_boundary(mesh,n,boundaries,lookup,transient,boxes.empty()?nullptr:&boxes[domains.node[n]],initial);
            if(stride==FlowNode::components)fixed[n]=b.fixed;
            for(int c=0;c<Space3::dimension;++c) if(b.fixed[c])
                plan.constraints.push_back({layout.local_to_global[stride*n+c],b.value[c],b.ramp[c],b.flow_index});
            if(gauge&&mesh.nodes[n].global_id==gauge->node) {
                ++points[domains.node[n]];
                plan.constraints.push_back({layout.local_to_global[FlowNode::dof(n,FlowNode::pressure)],gauge->value,0});
            }
        }
    });
    MPI_Allreduce(seen.data(),all.data(),static_cast<int>(all.size()),MPI_INT,MPI_MAX,comm);
    for(std::size_t i=0;i<all.size();++i) if(!all[i]) throw std::runtime_error("Configured boundary tag not found: "+std::to_string(boundaries[i].tag));
    if(stride!=FlowNode::components)return plan;
    if(thermoelastic) {
        check_rigid_modes(comm,mesh,domains,boxes,fixed,"thermoelastic displacement");
        return plan;
    }
    classify_domains(comm,mesh,halo.get(),plan.moments,fixed,domains);
    if(gauge) {
        collective::check(comm,MPI_Allreduce(points.data(),point_count.data(),count,MPI_INT,MPI_SUM,comm));
        if(std::accumulate(point_count.begin(),point_count.end(),0)!=1)
            throw std::runtime_error("Pressure gauge must name exactly one mesh node");
        for(std::size_t d=0;d<count;++d) if(domains.open[d]&&point_count[d])
            throw std::runtime_error("Pressure gauge conflicts with free normal boundary");
    }
    if(mean_pressure&&std::all_of(domains.open.begin(),domains.open.end(),[](int v){return v!=0;}))
        throw std::runtime_error("Pressure gauge conflicts with free normal boundary");
    for(std::size_t d=0;d<count;++d) if(!domains.open[d]) {
        if(!mean_pressure&&!point_count[d])
            throw std::runtime_error("Closed normal-velocity boundary requires pressure_gauge or pressure_normalization: mean (domain_min_node="+std::to_string(domains.minimum[d])+")");
    }
    std::vector<DomainKey> keys;
    if(sparse) {
        for(const auto& entry:contributions)if(!domains.open[entry.first[0]])keys.push_back(entry.first);
        keys=global_keys(comm,keys);
        local.resize(3*keys.size());
        for(std::size_t k=0;k<keys.size();++k) {
            const auto it=contributions.find(keys[k]);
            if(it!=contributions.end())std::copy_n(it->second.data(),3,local.data()+3*k);
        }
    }
    if(local.size()>std::numeric_limits<int>::max())throw std::runtime_error("Too many fluid boundary fluxes for MPI");
    if(!local.empty())
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,local.data(),static_cast<int>(local.size()),MPI_LONG_DOUBLE,MPI_SUM,comm));
    for(std::size_t k=0;k<local.size()/3;++k) {
        const auto d=sparse?keys[k][0]:k/ramps.size();
        const auto ramp=sparse?keys[k][1]:k%ramps.size();
        if(domains.open[d])continue;
        const auto net=local[3*k],magnitude=local[3*k+1],roundoff=local[3*k+2];
        if(!std::isfinite(net)||!std::isfinite(magnitude)||!std::isfinite(roundoff)||
           std::abs(net)>1e-11L*magnitude+roundoff) {
            std::ostringstream reason;
            reason<<"Incompatible prescribed net boundary flux: ramp_time="<<ramp_times[ramp]
                  <<" net_flux="<<net<<" sum_abs_flux="<<magnitude<<" domain_min_node="<<domains.minimum[d];
            throw std::runtime_error(reason.str());
        }
    }
    if(mean_pressure) for(std::size_t n=0;n<mesh.owned_nodes;++n) {
        const auto d=domains.node[n];
        if(!domains.open[d]&&mesh.nodes[n].global_id==domains.minimum[d])
            plan.constraints.push_back({layout.local_to_global[FlowNode::dof(n,FlowNode::pressure)],0,0});
    }
    if(!transient)check_rigid_modes(comm,mesh,domains,boxes,fixed,"steady fluid velocity");
    return plan;
}
FluidBoundaryPlan prepare_vector_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const std::vector<FluidBoundary>& boundaries,
    int stride,bool transient,std::optional<PressureGauge> gauge,bool mean_pressure,const InitialField& initial)
{
    return vector_boundary_plan(comm,mesh,layout,boundaries,stride,transient,gauge,mean_pressure,false,initial);
}
FluidBoundaryPlan prepare_thermoelastic_displacements(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const std::vector<FluidBoundary>& boundaries)
{
    return vector_boundary_plan(comm,mesh,layout,boundaries,4,false,std::nullopt,false,true,{});
}
FluidBoundaryPlan prepare_fluid_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const FluidConfig& config,const InitialField& initial)
{
    if(config.boundaries.empty()) {
        NodeHalo halo;
        if(fluid_domains(comm,mesh,halo).minimum.size()!=1)
            throw std::runtime_error("Channel requires a single connected fluid domain");
        return {};
    }
    auto plan=prepare_vector_boundaries(comm,mesh,layout,config.boundaries,FlowNode::components,
        config.mode==FluidConfig::Mode::transient,config.pressure_gauge,config.mean_pressure,initial);
    for(std::size_t i=0;i<config.boundaries.size();++i) {
        const auto& b=config.boundaries[i];
        if(!b.flow_rate) continue;
        double flux=0;
        collective::local_stage(comm,"Flow inlet normalization",[&] {
            for(const auto& m:plan.moments) if(m.tag==b.tag) {
                if(!plan.domains.open[plan.domains.node[m.node]])
                    throw std::runtime_error("Flow inlet requires an open outlet");
                double inward=0;
                for(int k=0;k<3;++k) inward-=m.outward[k]*b.value[k];
                if(std::abs(inward-m.weight)>1e-10*m.weight)
                    throw std::runtime_error("Flow direction must oppose face normal");
                flux+=inward*(!initial.empty()?initial[m.node][4]:inlet_profile(*b.flow_rate,mesh.nodes[m.node].position,b.value));
            }
        });
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&flux,1,MPI_DOUBLE,MPI_SUM,comm));
        if(!(flux>0)||!std::isfinite(flux)) throw std::runtime_error("Zero or invalid discrete inlet flux");
        for(auto& c:plan.constraints) if(c.flow_index==static_cast<int>(i)) c.value/=flux;
    }
    return plan;
}
std::vector<double> fluid_boundary_signature(const FluidConfig& config)
{
    std::vector<double> values{double(config.boundaries.size())};
    for(const auto& b:config.boundaries) {
        values.insert(values.end(),{double(b.tag),double(b.type),b.pressure,b.ramp_time,double(b.components.size())});
        for(int c:b.components) values.push_back(c);
        values.insert(values.end(),b.value.begin(),b.value.end());
        values.insert(values.end(),b.origin.begin(),b.origin.end());
        values.insert(values.end(),b.gradient.begin(),b.gradient.end());
        if(b.flow_rate) {
            const auto& q=*b.flow_rate;
            values.insert(values.end(),{20512.,double(q.circular),q.radius,q.mean,q.amplitude,q.period,double(q.axis),double(q.samples.size())});
            for(const auto& x:{q.lower,q.upper,q.center}) values.insert(values.end(),x.begin(),x.end());
            for(const auto& sample:q.samples) values.insert(values.end(),sample.begin(),sample.end());
        }
        if(b.pressure_time) {
            const auto& p=*b.pressure_time;
            values.insert(values.end(),{20505.,p.amplitude,p.period,p.ramp_time});
            p.append_sample_signature(values);
        }
    }
    values.push_back(config.mean_pressure?1:0);
    values.push_back(config.pressure_gauge?1:0);
    if(config.pressure_gauge) {
        const auto id=static_cast<std::uint64_t>(config.pressure_gauge->node);
        values.insert(values.end(),{double(id>>32),double(id&0xffffffffULL),config.pressure_gauge->value});
    }
    return values;
}
void prepare_fluid_domain_report(MPI_Comm comm,FluidBoundaryPlan& plan)
{
    const auto key=[&](const BoundaryMoment& m) { return DomainKey{plan.domains.node[m.node],m.tag}; };
    std::set<DomainKey> local;
    for(const auto& m:plan.moments)local.insert(key(m));
    auto& keys=plan.domain_tags;
    keys=global_keys(comm,{local.begin(),local.end()});
    if(keys.size()>std::numeric_limits<int>::max()/3)
        throw std::runtime_error("Too many fluid domain boundary tags for MPI");
    plan.moment_slots.resize(plan.moments.size());
    for(std::size_t i=0;i<plan.moments.size();++i)
        plan.moment_slots[i]=std::lower_bound(keys.begin(),keys.end(),key(plan.moments[i]))-keys.begin();
}

std::vector<BoundarySummary> summarize_fluid_boundaries(MPI_Comm comm,const FluidBoundaryPlan& plan,
    const FluidConfig& config,const std::vector<double>& state,std::vector<FluidDomainSummary>* domains)
{
    std::map<int,std::size_t> offsets;
    for(const auto& b:config.boundaries) offsets.emplace(b.tag,3*offsets.size());
    std::vector<double> local(3*(domains?plan.domain_tags.size():offsets.size()),0),sum(local.size());
    collective::local_stage(comm,"Fluid boundary diagnostics",[&] {
        for(std::size_t k=0;k<plan.moments.size();++k) {
            const auto& m=plan.moments[k];
            const auto i=domains?3*plan.moment_slots.at(k):offsets.at(m.tag);
            local[i]+=m.weight;
            for(int c=0;c<3;++c)local[i+1]+=m.outward[c]*state[FlowNode::dof(m.node,c)];
            local[i+2]+=m.weight*state[FlowNode::dof(m.node,FlowNode::pressure)];
        }
    });
    collective::check(comm,MPI_Allreduce(local.data(),sum.data(),static_cast<int>(sum.size()),MPI_DOUBLE,MPI_SUM,comm));
    const auto summary=[&](int tag,std::size_t i) {
        if(!(sum[i]>0)||!std::isfinite(sum[i])||!std::isfinite(sum[i+1])||!std::isfinite(sum[i+2]/sum[i]))
            throw std::runtime_error("Invalid boundary integral for tag "+std::to_string(tag));
        return BoundarySummary{tag,sum[i],sum[i+1],sum[i+2]/sum[i]};
    };
    if(domains) {
        domains->resize(plan.domains.minimum.size());
        for(std::size_t d=0;d<domains->size();++d) {
            auto& row=(*domains)[d];
            row.minimum=plan.domains.minimum[d];
            row.closed=!plan.domains.open[d];
            row.flow=0;
            row.boundaries.clear();
        }
        // Combine pressure integrals, not the means of different-sized faces.
        std::vector<double> totals(3*offsets.size());
        for(std::size_t j=0;j<plan.domain_tags.size();++j) {
            const auto [d,tag]=plan.domain_tags[j];
            auto& row=(*domains)[d];
            row.boundaries.push_back(summary(tag,3*j));
            row.flow+=sum[3*j+1];
            const auto i=offsets.at(tag);
            for(int c=0;c<3;++c)totals[i+c]+=sum[3*j+c];
        }
        sum.swap(totals);
    }
    std::vector<BoundarySummary> result;
    for(const auto& [tag,i]:offsets)result.push_back(summary(tag,i));
    return result;
}

void write_fluid_domain_report(std::ostream& out,const std::vector<FluidDomainSummary>& domains,int step,double time)
{
    if(domains.empty())return;
    const auto precision=out.precision(17);
    for(const auto& d:domains) {
        const auto prefix=[&] {
            if(step)out<<"fluid_domain_step="<<step<<" time="<<time<<' ';
            out<<"fluid_domain_min_node="<<d.minimum;
        };
        for(const auto& b:d.boundaries) {
            prefix();
            out<<" tag="<<b.tag<<" area="<<b.area<<" outward_flow="<<b.flow<<" mean_pressure="<<b.pressure<<'\n';
        }
        prefix();
        out<<" closed="<<int(d.closed)<<" volume="<<d.volume<<" net_outward_flow="<<d.flow
           <<" divergence_l2="<<d.divergence<<'\n';
    }
    out.precision(precision);
}
}
