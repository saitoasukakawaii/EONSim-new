#pragma once
#include "pc_internal.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace eonsim::pc_detail {
// Groups refer to B's compact local trace. Their P1 components may be
// permuted, constrained or absent. No ghost or global field is replicated.
class TraceRegions {
    using Point=std::array<double,3>;
    struct Node {
        std::array<PetscInt,3> rows{}; // compact global trace indices
        Point normal{};
        int n=0,region=0;
    };
    MPI_Comm comm=MPI_COMM_NULL;
    PetscInt begin=0,end=0,pbegin=0,pend=0,pressures=0;
    int regions=1;
    bool directional=false;
    std::vector<Node> nodes;
    std::vector<Point> points;
    std::vector<unsigned char> vertex;
    std::vector<int> axes;
    Point lower{},span{};

public:
    // Collective. A constant pressure load supplies a normal proxy in the
    // active components of each node. Re-evaluate when refreshing B.
    void setup(MPI_Comm communicator,const PcBlock& fluid,Mat b,int parts,bool split) {
        comm=communicator;
        regions=parts;
        directional=split;
        EONSIM_PETSC(MatGetOwnershipRange(b,&begin,&end));
        EONSIM_PETSC(MatGetOwnershipRangeColumn(b,&pbegin,&pend));
        EONSIM_PETSC(MatGetSize(b,nullptr,&pressures));
        const auto nt=static_cast<std::size_t>(end-begin),np=static_cast<std::size_t>(pend-pbegin);
        const auto& trace=fluid.trace_reference_coordinates;
        const auto& components=fluid.trace_components;
        points=fluid.trace_pressure_coordinates;
        vertex=fluid.trace_pressure_vertex;
        bool valid=regions>=1&&regions<=4&&pressures>0&&
            (components.empty()||components.size()==nt)&&(trace.empty()||trace.size()==nt)&&
            (points.empty()||points.size()==np)&&vertex.size()==points.size();
        std::vector<unsigned char> covered(nt,0);
        nodes.clear();
        nodes.reserve(fluid.trace_groups.size());
        if(valid) for(const auto& group:fluid.trace_groups) {
            if(group.empty()||group.size()>3) { valid=false; break; }
            auto& node=nodes.emplace_back();
            unsigned mask=0;
            for(auto row:group) {
                if(row<begin||row>=end||covered[row-begin]++) { valid=false; break; }
                const auto i=row-begin;
                if(!components.empty()) {
                    const auto k=components[i];
                    if(k>=3||(mask&(1u<<k))) { valid=false; break; }
                    mask|=1u<<k;
                }
                if(!trace.empty()&&node.n&&trace[i]!=trace[node.rows[0]-begin]) { valid=false; break; }
                node.rows[node.n++]=row;
            }
            if(!valid) break;
        }
        valid=valid&&std::all_of(covered.begin(),covered.end(),[](auto i){return i==1;});
        // Reduce only Cartesian extents, independently of MPI partitioning.
        // Non-geometric boundary rows have placeholders, never include those.
        constexpr double inf=std::numeric_limits<double>::infinity();
        double bounds[12];
        std::fill_n(bounds,12,-inf);
        auto extend=[&](const Point& x,int offset) {
            for(int j=0;j<3;++j) {
                valid=valid&&std::isfinite(x[j]);
                bounds[offset+j]=std::max(bounds[offset+j],x[j]);
                bounds[offset+j+3]=std::max(bounds[offset+j+3],-x[j]);
            }
        };
        if(valid) {
            for(const auto& x:trace) extend(x,0);
            for(std::size_t i=0;i<points.size();++i) if(vertex[i]) extend(points[i],6);
        }
        // Missing geometry on a nonempty owner disables geometric modes
        // everywhere. Multi-region fits must never use numbered partitions.
        // Include the choice in this vote before any directional MatMult.
        // Multiple bits in choices indicate inconsistent options.
        int vote[2]={(!valid?1:0)|(trace.size()!=nt?2:0)|(points.size()!=np?4:0),
                     valid?1<<(2*(regions-1)+int(directional)):0};
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,vote,2,MPI_INT,MPI_BOR,comm));
        const int flags=vote[0],choices=vote[1];
        if((flags&1)||(choices&(choices-1)))
            throw std::runtime_error("Invalid trace groups, reference coordinates or inconsistent regions");
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,bounds,12,MPI_DOUBLE,MPI_MAX,comm));
        Point width{};
        for(int j=0;j<3;++j) {
            width[j]=bounds[j]+bounds[j+3];
            lower[j]=-bounds[j+9];
            span[j]=bounds[j+6]-lower[j];
        }
        std::array<int,3> order{0,1,2};
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){return width[i]>width[j];});
        const int axis=order.front();
        if(regions>1) {
            if((flags&2)||!(width[axis]>0.)||!std::isfinite(width[axis]))
                throw std::runtime_error("Trace regions require nondegenerate reference geometry");
            for(auto& node:nodes) {
                const double x=trace[node.rows[0]-begin][axis];
                const double fraction=(x+bounds[axis+3])/width[axis];
                node.region=std::clamp(static_cast<int>(regions*fraction),0,regions-1);
            }
        }
        axes.clear();
        if(!flags) for(auto j:order)
            if(width[j]>0.&&std::isfinite(width[j])&&span[j]>0.&&std::isfinite(span[j])) axes.push_back(j);
        if(!directional) return;
        PetscOwner<Vec,VecDestroy> q,load;
        EONSIM_PETSC(MatCreateVecs(b,q.put(),load.put()));
        EONSIM_PETSC(VecSet(q.get(),1.));
        EONSIM_PETSC(MatMult(b,q.get(),load.get()));
        PetscReal scale=0.;
        EONSIM_PETSC(VecNorm(load.get(),NORM_INFINITY,&scale));
        const PetscScalar* a=nullptr;
        EONSIM_PETSC(VecGetArrayRead(load.get(),&a));
        for(auto& node:nodes) {
            double length=0.;
            for(int j=0;j<node.n;++j) length=std::hypot(length,a[node.rows[j]-begin]);
            valid=valid&&std::isfinite(length);
            // No reliable normal implies an all-tangential projector pair
            // (0,I), so that the sum of the components still equals I.
            if(length>64.*std::numeric_limits<double>::epsilon()*scale)
                for(int j=0;j<node.n;++j) node.normal[j]=a[node.rows[j]-begin]/length;
        }
        EONSIM_PETSC(VecRestoreArrayRead(load.get(),&a));
        common_check(comm,valid&&std::isfinite(scale),"nonfinite interface normal proxy");
    }

    int count() const { return regions*(directional?2:1); }
    bool geometric() const { return !axes.empty(); }

    // Constant first, then cos(k*pi*xi) with axes ordered by decreasing
    // interface extent. Cycle all resolved axes before increasing k.
    void pressure(Vec q,int mode) const {
        if(mode==0) { EONSIM_PETSC(VecSet(q,1.)); return; }
        PetscInt lo,hi;
        EONSIM_PETSC(VecGetOwnershipRange(q,&lo,&hi));
        if(mode<0||lo!=pbegin||hi!=pend) throw std::runtime_error("Invalid trace pressure probe layout or mode");
        const int n=static_cast<int>(axes.size());
        const int axis=n?axes[(mode-1)%n]:0;
        const double phase=std::acos(-1.)*(n?1+(mode-1)/n:mode);
        PetscScalar* x=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(q,&x));
        for(PetscInt i=0;i<hi-lo;++i) {
            if(!n) x[i]=std::cos(phase*((lo+i+.5)/pressures));
            else x[i]=vertex[i]?std::cos(phase*((points[i][axis]-lower[axis])/span[axis])):0.;
        }
        EONSIM_PETSC(VecRestoreArrayWrite(q,&x));
    }

    // Return Pi_i x. Split components in each region are ordered normal,
    // tangent, and each pair sums to the projector onto its spatial slab.
    void component(Vec input,Vec output,int i) const {
        PetscInt a,b,c,d;
        EONSIM_PETSC(VecGetOwnershipRange(input,&a,&b));
        EONSIM_PETSC(VecGetOwnershipRange(output,&c,&d));
        if(i<0||i>=count()||a!=begin||b!=end||c!=begin||d!=end)
            throw std::runtime_error("Invalid trace component or vector layout");
        const int region=directional?i/2:i;
        const PetscScalar* x=nullptr;
        PetscScalar* y=nullptr;
        if(input==output) {
            EONSIM_PETSC(VecGetArray(output,&y));
            x=y;
        } else {
            EONSIM_PETSC(VecGetArrayRead(input,&x));
            EONSIM_PETSC(VecGetArrayWrite(output,&y));
        }
        for(const auto& node:nodes) {
            double dot=0.;
            if(directional&&node.region==region)
                for(int k=0;k<node.n;++k) dot+=node.normal[k]*x[node.rows[k]-begin];
            for(int k=0;k<node.n;++k) {
                const auto j=node.rows[k]-begin;
                const double normal=node.normal[k]*dot;
                y[j]=node.region!=region?0.:!directional?x[j]:i%2?x[j]-normal:normal;
            }
        }
        if(input!=output) {
            EONSIM_PETSC(VecRestoreArrayRead(input,&x));
            EONSIM_PETSC(VecRestoreArrayWrite(output,&y));
        } else EONSIM_PETSC(VecRestoreArray(output,&y));
    }

    // Left-scale each full nodal block. Read everything before writing:
    // MatSetValues puts the matrix in an unassembled state. Do not assume
    // the nonsymmetric local inverse commutes with the normal projector.
    void apply(Mat h,const std::vector<double>& gains) const {
        PetscInt a,b,c,d;
        EONSIM_PETSC(MatGetOwnershipRange(h,&a,&b));
        EONSIM_PETSC(MatGetOwnershipRangeColumn(h,&c,&d));
        common_check(comm,a==begin&&b==end&&c==begin&&d==end&&
                     gains.size()==static_cast<std::size_t>(count())&&
                     std::all_of(gains.begin(),gains.end(),[](double g){return std::isfinite(g)&&g>0.;}),
                     "invalid trace impedance gains or matrix layout");
        if(count()==1) { EONSIM_PETSC(MatScale(h,gains.front())); return; }
        std::vector<std::array<PetscScalar,9>> blocks;
        collective::local_stage(comm,"Project nodal trace blocks",[&] {
            blocks.resize(nodes.size());
            for(std::size_t i=0;i<nodes.size();++i) {
                const auto& node=nodes[i];
                const auto n=node.n;
                auto* z=blocks[i].data();
                EONSIM_PETSC(MatGetValues(h,n,node.rows.data(),n,node.rows.data(),z));
                const double tangent=gains[directional?2*node.region+1:node.region];
                const double delta=directional?gains[2*node.region]-tangent:0.;
                for(int j=0;j<n;++j) {
                    double dot=0.;
                    for(int k=0;k<n;++k) dot+=node.normal[k]*z[k*n+j];
                    for(int k=0;k<n;++k) {
                        auto& entry=z[k*n+j];
                        entry=tangent*entry+delta*node.normal[k]*dot;
                        if(!std::isfinite(entry)) throw std::runtime_error("nonfinite scaled trace inverse");
                    }
                }
            }
        });
        collective::local_stage(comm,"Store nodal trace blocks",[&] {
            for(std::size_t i=0;i<nodes.size();++i) {
                const auto& node=nodes[i];
                EONSIM_PETSC(MatSetValues(h,node.n,node.rows.data(),node.n,node.rows.data(),
                                          blocks[i].data(),INSERT_VALUES));
            }
        });
        EONSIM_PETSC(MatAssemblyBegin(h,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(h,MAT_FINAL_ASSEMBLY));
    }
};
} // namespace eonsim::pc_detail
