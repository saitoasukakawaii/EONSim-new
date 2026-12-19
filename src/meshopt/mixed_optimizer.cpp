#include "eonsim/meshopt_mixed.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace eonsim::meshopt {
namespace {
using Geometry=std::array<Point,8>;
Point sub(const Point& a,const Point& b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
Point cross(const Point& a,const Point& b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double dot(const Point& a,const Point& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double norm(const Point& a){return std::hypot(a[0],a[1],a[2]);}
Geometry gather(const Cell3D& c,const std::vector<Point>& x){
    Geometry g{};for(int a=0;a<c.vertices;++a)g[a]=x.at(c.nodes[a]);return g;
}
struct Measure {double volume=0,ratio=0,jacobian=0;std::array<double,3> height{};};
Measure measure(const Geometry& x,int vertices){
    Measure q;
    if(vertices==4){
        Tet4Topology::Nodal<Point> a{};std::copy_n(x.begin(),4,a.begin());
        q.volume=tet4_geometry(a).volume;q.jacobian=6*q.volume;
        double e=0;for(int i=0;i<4;++i)for(int j=0;j<i;++j){auto d=sub(x[i],x[j]);e+=dot(d,d);}
        q.ratio=std::min(1.,12*std::pow(3*q.volume,2./3.)/e);
    }else{
        // A first-order prism determinant is affine in triangle coordinates
        // and quadratic in the extrusion coordinate. Check the closed
        // interval at all three triangle vertices, including its stationary
        // points. Shape is dimensionless and separates thin layer height
        // from tangential edge size, rather than penalizing anisotropy itself.
        const auto e=sub(x[1],x[0]),f=sub(x[2],x[0]);
        std::array<Point,3> lift{};
        double span=0,hmax=0;
        for(int a=0;a<3;++a){
            lift[a]=sub(x[a+3],x[a]);q.height[a]=norm(lift[a]);hmax=std::max(hmax,q.height[a]);
            for(int b=0;b<a;++b){
                span=std::max(span,norm(sub(x[a],x[b])));
                span=std::max(span,norm(sub(x[a+3],x[b+3])));
            }
        }
        const auto de=sub(lift[1],lift[0]),df=sub(lift[2],lift[0]);
        const auto a=cross(de,df),c=cross(e,f),p=cross(de,f),r=cross(e,df);
        const Point b{p[0]+r[0],p[1]+r[1],p[2]+r[2]};
        q.jacobian=std::numeric_limits<double>::infinity();
        for(const auto& l:lift){
            const double A=dot(l,a),B=dot(l,b),C=dot(l,c);
            double minimum=std::min(C,A+B+C);
            if(A>0&&B<0&&-B<2*A){const double t=-B/(2*A);minimum=std::min(minimum,C+t*(B+t*A));}
            q.jacobian=std::min(q.jacobian,minimum);
            q.volume+=(A/3+B/2+C)/6;
        }
        q.ratio=q.jacobian/(span*span*hmax);
        for(double h:q.height)if(!(h>0)||!std::isfinite(h))throw StepRejected("Invalid prism lift edge");
    }
    if(!(q.volume>0&&q.ratio>0&&q.jacobian>0)||!std::isfinite(q.volume)||
       !std::isfinite(q.ratio)||!std::isfinite(q.jacobian))
        throw StepRejected("Invalid mixed-cell geometry");
    return q;
}
std::vector<int> materials(MPI_Comm comm,const MeshPartition& mesh,int ranks){
    std::vector<int> local,counts,offsets,all;
    collective::local_stage(comm,"Mixed mesh material list",[&]{
        std::set<int> tags;for(const auto& cell:mesh.cells3)tags.insert(cell.physical_tag);
        if(tags.size()>64)throw std::invalid_argument("Mixed mesh supports at most 64 material tags");
        local.assign(tags.begin(),tags.end());counts.resize(ranks);offsets.resize(ranks);
    });
    int n=static_cast<int>(local.size());
    collective::check(comm,MPI_Allgather(&n,1,MPI_INT,counts.data(),1,MPI_INT,comm));
    collective::local_stage(comm,"Mixed mesh material allocation",[&]{
        int total=0;for(int r=0;r<ranks;++r){
            if(counts[r]<0||counts[r]>std::numeric_limits<int>::max()-total)
                throw std::runtime_error("Mixed mesh material count overflow");
            offsets[r]=total;total+=counts[r];
        }
        all.resize(total);
    });
    collective::check(comm,MPI_Allgatherv(local.data(),n,MPI_INT,all.data(),counts.data(),
        offsets.data(),MPI_INT,comm));
    std::sort(all.begin(),all.end());all.erase(std::unique(all.begin(),all.end()),all.end());
    if(all.empty()||all.size()>64)throw std::invalid_argument("Invalid global mixed material tags");
    return all;
}
struct Prepared {
    int group=0;
    Measure original;
    std::array<double,36> stiffness{}; // compact n*n, actual cell topology
};
struct Statistics {
    std::vector<GlobalId> count;
    std::vector<double> lows,sums;
    explicit Statistics(std::size_t groups):count(groups),lows(2*groups,std::numeric_limits<double>::infinity()),sums(2*groups){}
    void add(int g,const Measure& q){
        ++count[g];lows[2*g]=std::min(lows[2*g],q.ratio);
        lows[2*g+1]=std::min(lows[2*g+1],q.jacobian);
        sums[2*g]+=q.ratio;sums[2*g+1]+=q.volume;
    }
    void reduce(MPI_Comm comm){
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,count.data(),static_cast<int>(count.size()),MPI_INT64_T,MPI_SUM,comm));
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,lows.data(),static_cast<int>(lows.size()),MPI_DOUBLE,MPI_MIN,comm));
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,sums.data(),static_cast<int>(sums.size()),MPI_DOUBLE,MPI_SUM,comm));
        for(std::size_t i=0;i<count.size();++i)if(count[i]>0&&
           (!(lows[2*i]>0&&lows[2*i+1]>0&&sums[2*i]>0&&sums[2*i+1]>0)||
            !std::isfinite(lows[2*i])||!std::isfinite(lows[2*i+1])||
            !std::isfinite(sums[2*i])||!std::isfinite(sums[2*i+1])))
            throw std::runtime_error("Invalid global mixed quality statistics");
    }
    std::vector<MixedRegionQuality> report(const std::vector<int>& tags,double scale)const{
        std::vector<MixedRegionQuality> q;
        for(std::size_t i=0;i<count.size();++i)if(count[i]){
            const double volume=sums[2*i+1]*scale*scale*scale,jac=lows[2*i+1]*scale*scale*scale;
            if(!(volume>0&&jac>0)||!std::isfinite(volume)||!std::isfinite(jac))
                throw std::runtime_error("Physical mixed volume is not representable");
            q.push_back({tags[i/2],i%2?6:4,count[i],lows[2*i],sums[2*i]/count[i],volume,jac});
        }
        return q;
    }
};
double total(MPI_Comm comm,double value){
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_SUM,comm));
    if(!std::isfinite(value))throw std::runtime_error("Nonfinite global mixed energy");return value;
}
double energy(MPI_Comm comm,const MeshPartition& mesh,const std::vector<Prepared>& cells,const std::vector<Point>& x){
    double local=0.;
    collective::local_stage(comm,"Mixed frozen energy",[&]{
        for(std::size_t i=0;i<cells.size();++i){
            const auto& c=mesh.cells3[i];const auto g=gather(c,x);
            for(int a=1;a<c.vertices;++a)for(int b=1;b<c.vertices;++b)
                local+=.5*cells[i].stiffness[a*c.vertices+b]*dot(sub(g[a],g[0]),sub(g[b],g[0]));
        }
        if(!std::isfinite(local))throw std::runtime_error("Nonfinite local mixed energy");
    });
    return total(comm,local);
}
}

MixedResult optimize_mixed(MPI_Comm comm,const MeshPartition& mesh,const MixedOptions& o){
    int rank=0,ranks=0;collective::check(comm,MPI_Comm_rank(comm,&rank));collective::check(comm,MPI_Comm_size(comm,&ranks));
    const double params[]{o.weight_power,o.min_relative_volume,o.max_layer_change,o.min_tet_ratio,o.min_prism_quality,
        double(o.backtracks),o.solver.relative_tolerance,o.solver.absolute_tolerance,double(o.solver.maximum_iterations),
        o.metric[0],o.metric[1],o.metric[2],o.metric[3],o.metric[4],o.metric[5],o.metric[6],o.metric[7],o.metric[8]};
    double canonical[18];std::copy(params,params+18,canonical);
    collective::check(comm,MPI_Bcast(canonical,18,MPI_DOUBLE,0,comm));
    int variable=!o.cell_metrics.empty();collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&variable,1,MPI_INT,MPI_MAX,comm));
    AlgebraLayout layout;std::vector<Point> physical,x;std::vector<unsigned char> locked;
    Point low,high;low.fill(std::numeric_limits<double>::infinity());high.fill(-std::numeric_limits<double>::infinity());
    collective::local_stage(comm,"Mixed elliptic input",[&]{
        if(!std::equal(params,params+18,canonical)||mesh.rank!=rank||mesh.ranks!=ranks||
           !mesh.general3d||mesh.reference_projection||mesh.topological_dimension!=3||
           mesh.global_nodes<=0||mesh.global_cells<=0||mesh.owned_nodes>mesh.nodes.size()||
           mesh.algebra_ids.size()!=mesh.nodes.size()||mesh.node_boundary_tags.size()!=mesh.nodes.size()||
           mesh.node_cell_tags.size()!=mesh.nodes.size()||(variable&&o.cell_metrics.size()!=mesh.cells3.size())||
           !(o.weight_power>=0&&o.weight_power<=2)||!(o.min_relative_volume>0&&o.min_relative_volume<=1)||
           !(o.max_layer_change>=0&&o.max_layer_change<=.5)||!(o.min_tet_ratio>=0&&o.min_tet_ratio<=1)||
           !(o.min_prism_quality>=0&&o.min_prism_quality<=1)||o.backtracks<1||o.backtracks>60||
           !(o.solver.relative_tolerance>0)||!std::isfinite(o.solver.relative_tolerance)||
           !(o.solver.absolute_tolerance>0)||!std::isfinite(o.solver.absolute_tolerance)||
           o.solver.maximum_iterations<1||!o.solver.fields.empty()||!o.solver.pc_recipe.empty())
            throw std::invalid_argument("Invalid or inconsistent mixed elliptic controls");
        validate_metric(o.metric);for(const auto& d:o.cell_metrics)validate_metric(d);
        for(const auto& c:mesh.cells3)if((c.vertices!=4&&c.vertices!=6)||c.physical_tag<=0)
            throw std::invalid_argument("Mixed elliptic supports Tet4/Prism6 only");
        layout=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
        physical.reserve(mesh.nodes.size());locked.resize(mesh.nodes.size());
        for(std::size_t i=0;i<mesh.nodes.size();++i){
            const auto& p=mesh.nodes[i].position;physical.push_back(p);
            if(mesh.node_cell_tags[i].empty())throw std::runtime_error("Missing mixed node material incidence");
            locked[i]=!mesh.node_boundary_tags[i].empty()||mesh.node_cell_tags[i].size()!=1;
            for(int c=0;c<3;++c){
                if(!std::isfinite(p[c]))throw std::invalid_argument("Nonfinite mixed coordinate");
                if(i<mesh.owned_nodes){low[c]=std::min(low[c],p[c]);high[c]=std::max(high[c],p[c]);}
            }
        }
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,low.data(),3,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,high.data(),3,MPI_DOUBLE,MPI_MAX,comm));
    double scale=0;for(int i=0;i<3;++i)scale=std::max(scale,high[i]-low[i]);
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("Invalid mixed mesh extent");
    const auto normalized=[&](const std::vector<Point>& p){auto q=p;for(auto& a:q)for(int c=0;c<3;++c)a[c]=(a[c]-low[c])/scale;return q;};
    x=normalized(physical);
    const auto tags=materials(comm,mesh,ranks);
    std::vector<Prepared> cells;
    Statistics before(2*tags.size());
    std::vector<PetscInt> fixed;std::vector<double> zeros;
    collective::local_stage(comm,"Mixed geometry and frozen coefficients",[&]{
        for(std::size_t a=0;a<mesh.owned_nodes;++a)if(locked[a])for(int c=0;c<3;++c){
            fixed.push_back(layout.local_to_global.at(3*a+c));zeros.push_back(0.);
        }
        cells.reserve(mesh.cells3.size());
        for(std::size_t i=0;i<mesh.cells3.size();++i){
            const auto& c=mesh.cells3[i];const auto g=gather(c,x);const auto q=measure(g,c.vertices);
            Prepared a;a.original=q;
            a.group=2*static_cast<int>(std::lower_bound(tags.begin(),tags.end(),c.physical_tag)-tags.begin())+(c.vertices==6);
            const auto quad=make_scalar3d_quadrature(g,c.vertices); // full reference-cell certificate
            const auto& d=variable?o.cell_metrics[i]:o.metric;
            double integral=0;
            for(const auto& qp:quad.points){
                integral+=qp.weight;
                for(int r=0;r<c.vertices;++r)for(int s=r;s<c.vertices;++s){
                    double k=0;for(int u=0;u<3;++u)for(int v=0;v<3;++v)k+=qp.gradient[r][u]*d[3*u+v]*qp.gradient[s][v];
                    a.stiffness[r*c.vertices+s]+=qp.weight*k;
                }
            }
            if(std::abs(integral-q.volume)>1e-10*q.volume)throw std::runtime_error("Mixed quadrature and analytic volume differ");
            for(int r=0;r<c.vertices;++r)for(int s=r+1;s<c.vertices;++s)
                a.stiffness[s*c.vertices+r]=a.stiffness[r*c.vertices+s];
            before.add(a.group,q);cells.push_back(a);
        }
    });
    before.reduce(comm);
    GlobalId counts[3]{0,0,static_cast<GlobalId>(fixed.size())};
    double volume=0.;for(std::size_t i=0;i<before.count.size();++i){counts[i%2]+=before.count[i];volume+=before.sums[2*i+1];}
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&counts[2],1,MPI_INT64_T,MPI_SUM,comm));
    if(!counts[0]||!counts[1]||counts[0]+counts[1]!=mesh.global_cells||!counts[2]||
       !(volume>0)||!std::isfinite(volume))throw std::invalid_argument("Mixed elliptic requires both cell types and fixed boundaries");
    const double mean=volume/mesh.global_cells;
    LinearSystem system(comm,layout);
    collective::local_stage(comm,"Mixed coordinate diffusion assembly",[&]{
        for(std::size_t i=0;i<cells.size();++i){
            auto& a=cells[i];const auto& c=mesh.cells3[i];const int n=c.vertices,nd=3*n;
            const auto w=std::pow(mean/a.original.volume,o.weight_power);
            std::array<PetscInt,18> ids{};std::array<double,324> matrix{};std::array<double,18> load{};
            for(int r=0;r<n;++r)for(int k=0;k<3;++k)ids[3*r+k]=layout.local_to_global.at(3*c.nodes[r]+k);
            for(int r=0;r<n;++r)for(int s=0;s<n;++s){
                const double v=a.stiffness[r*n+s]*=w;
                if(!std::isfinite(v))throw std::runtime_error("Nonfinite mixed diffusion stiffness");
                for(int k=0;k<3;++k){
                    matrix[(3*r+k)*nd+3*s+k]=v;
                    load[3*r+k]-=v*(x[c.nodes[s]][k]-x[c.nodes[0]][k]);
                }
            }
            for(int k=0;k<nd;++k)if(!std::isfinite(load[k]))throw std::runtime_error("Nonfinite mixed coordinate residual");
            system.add(nd,ids.data(),matrix.data(),load.data());
        }
    });
    MixedResult result;result.coordinates=physical;result.before=before.report(tags,scale);result.after=result.before;
    result.energy_before=result.energy_after=energy(comm,mesh,cells,x);
    system.constrain(fixed,zeros);
    const auto solved=system.solve(o.solver,false);result.linear_iterations=solved.iterations;
    std::vector<Point> direction;double move=0.;
    collective::local_stage(comm,"Mixed coordinate update",[&]{
        if(solved.values.size()!=3*x.size())throw std::runtime_error("Mixed solution layout mismatch");
        direction.resize(x.size());
        for(std::size_t i=0;i<x.size();++i)if(!locked[i]){
            for(int k=0;k<3;++k)direction[i][k]=solved.values[3*i+k];
            const double length=norm(direction[i]);
            if(!std::isfinite(length))throw std::runtime_error("Nonfinite mixed displacement");
            if(i<mesh.owned_nodes)move=std::max(move,length);
        }
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&move,1,MPI_DOUBLE,MPI_MAX,comm));
    const auto floors=[&](const Statistics& q){
        for(std::size_t i=0;i<q.count.size();++i)if(q.count[i]&&q.lows[2*i]<(i%2?o.min_prism_quality:o.min_tet_ratio))return false;
        return true;
    };
    result.status=counts[2]==layout.global?"all_nodes_fixed":(move<1e-12?"stationary":"quality_stalled");
    for(int k=0;k<o.backtracks&&move>=1e-12;++k){
        const double alpha=std::ldexp(1.,-k);std::vector<Point> next,y;
        Statistics after(2*tags.size());double height_change=0.;
        try{
            collective::trial_stage<StepRejected>(comm,"Mixed trial geometry",[&]{
                next=physical;
                for(std::size_t i=0;i<x.size();++i)if(!locked[i])for(int c=0;c<3;++c)next[i][c]+=alpha*scale*direction[i][c];
                y=normalized(next);
                for(std::size_t i=0;i<cells.size();++i){
                    const auto& c=mesh.cells3[i];const auto g=gather(c,y);
                    // Existing interval certificate covers the complete cell;
                    // geometry-domain failures are retryable candidate rejections.
                    try{validate_scalar3d_geometry(g,c.vertices);}
                    catch(const std::runtime_error& e){throw StepRejected(e.what());}
                    const auto q=measure(g,c.vertices);const auto& old=cells[i].original;
                    if(q.volume<o.min_relative_volume*old.volume||q.jacobian<o.min_relative_volume*old.jacobian)
                        throw StepRejected("Mixed relative volume or Jacobian floor");
                    if(c.vertices==6)for(int a=0;a<3;++a){
                        const double change=std::abs(q.height[a]/old.height[a]-1);
                        if(!std::isfinite(change)||change>o.max_layer_change+1e-13)
                            throw StepRejected("Mixed prism lift-edge bound");
                        height_change=std::max(height_change,change);
                    }
                    after.add(cells[i].group,q);
                }
            });
            after.reduce(comm);
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&height_change,1,MPI_DOUBLE,MPI_MAX,comm));
            bool valid=floors(after)&&after.count==before.count;
            for(std::size_t i=0;i<after.count.size();++i)if(after.count[i]&&
                (after.lows[2*i]+1e-13<before.lows[2*i]||
                 after.sums[2*i]/after.count[i]+1e-13<before.sums[2*i]/before.count[i]))valid=false;
            for(std::size_t i=0;i<tags.size();++i){
                const double a=before.sums[4*i+1]+before.sums[4*i+3],b=after.sums[4*i+1]+after.sums[4*i+3];
                if(std::abs(a-b)>1e-10*a)valid=false;
            }
            const double objective=energy(comm,mesh,cells,y);
            if(valid&&objective<=result.energy_before+1e-13*std::max(1.,std::abs(result.energy_before))){
                result.coordinates=std::move(next);result.after=after.report(tags,scale);result.energy_after=objective;
                result.max_relative_layer_change=height_change;result.step_fraction=alpha;
                result.status=k?"damped_solution":"stationary_solution";return result;
            }
        }catch(const StepRejected&){}
        ++result.rejected_steps;
    }
    if(!floors(before))throw StepRejected("Mixed final quality floor");
    return result;
}
}
