#include "eonsim/meshopt.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::meshopt {
namespace {
using Matrix=Tet4Vector::Matrix<double>;
using State=Tet4Vector::State<double>;
using Geometry=Tet4Topology::Nodal<Point>;
using Ids=Tet4Vector::State<PetscInt>;
using Method=Options::Method;
Geometry local(const Tet4& cell,const std::vector<Point>& x) {
    Geometry out{};
    for(int a=0;a<4;++a) out[a]=x.at(cell.nodes[a]);
    return out;
}
Ids indices(const Tet4& cell,const AlgebraLayout& l) {
    Ids out{};
    for(int a=0;a<4;++a) for(int c=0;c<3;++c)
        out[Tet4Vector::dof(a,c)]=l.local_to_global.at(3*cell.nodes[a]+c);
    return out;
}
std::vector<Point> coordinates(const MeshPartition& mesh) {
    std::vector<Point> x; x.reserve(mesh.nodes.size());
    for(const auto& n:mesh.nodes) x.push_back(n.position);
    return x;
}
void validate(const Options& o) {
    validate_metric(o.metric);
    for(const auto& m:o.cell_metrics)validate_metric(m);
    if(o.matrix_free&&o.method!=Method::hyperelastic&&o.method!=Method::tmop_tet4)
        throw std::invalid_argument("Exact matrix-free action is available only for M94 target models");
    if(!std::isfinite(o.weight_power)||o.weight_power<0||o.weight_power>2||
       !(o.poisson>=0&&o.poisson<.49)||!(o.min_ratio>=0&&o.min_ratio<=1)||
       !(o.min_relative_volume>0&&o.min_relative_volume<=1)||
       o.iterations<1||o.iterations>10000||o.backtracks<1||o.backtracks>60)
        throw std::invalid_argument("Invalid meshopt controls");
}
double squared_edge(const Point& a,const Point& b) {
    double q=0; for(int c=0;c<3;++c) {const auto d=a[c]-b[c];q+=d*d;} return q;
}
double ratio(const Geometry& x,const Tet4Geometry& g) {
    double sum=0; for(int a=0;a<4;++a) for(int b=a+1;b<4;++b) sum+=squared_edge(x[a],x[b]);
    const double q=12*std::pow(3*g.volume,2./3.)/sum;
    if(!(q>0)||!std::isfinite(q)) throw StepRejected("Invalid Tet4 mean ratio");
    return std::min(1.,q);
}
Matrix graph(const Geometry& x,double w,const Options& o,const Space3::Tensor<double>& metric) {
    Matrix k{};
    for(int a=0;a<4;++a) for(int b=a+1;b<4;++b) {
        double v=w;
        if(o.method==Method::metric_graph) {
            double d[3],q=0;for(int c=0;c<3;++c) d[c]=x[a][c]-x[b][c];
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) q+=d[i]*metric[3*i+j]*d[j];
            v*=q/squared_edge(x[a],x[b]);
        }
        if(!(v>0)||!std::isfinite(v)) throw std::runtime_error("Invalid graph coefficient");
        for(int c=0;c<3;++c) {
            const auto i=Tet4Vector::dof(a,c),j=Tet4Vector::dof(b,c);
            k[Tet4Vector::matrix(i,i)]+=v;k[Tet4Vector::matrix(j,j)]+=v;
            k[Tet4Vector::matrix(i,j)]-=v;k[Tet4Vector::matrix(j,i)]-=v;
        }
    }
    return k;
}
struct MetricFactor {
    double lower[3][3]{};
    double inverse_density=1;
};
MetricFactor factor(const Space3::Tensor<double>& metric) {
    MetricFactor f;
    for(int i=0;i<3;++i)for(int j=0;j<=i;++j) {
        double q=metric[3*i+j];
        for(int k=0;k<j;++k)q-=f.lower[i][k]*f.lower[j][k];
        f.lower[i][j]=i==j?std::sqrt(q):q/f.lower[j][j];
    }
    f.inverse_density=1/(f.lower[0][0]*f.lower[1][1]*f.lower[2][2]);
    if(!(f.inverse_density>0)||!std::isfinite(f.inverse_density))
        throw std::invalid_argument("Mesh metric density outside finite range");
    return f;
}
Geometry target(double volume) {
    // Regular, positive oriented Tet4 of the requested target volume.
    const double h=std::cbrt(6*std::sqrt(2.)*volume);
    return {{{0,0,0},{h,0,0},{h/2,h*std::sqrt(3.)/2,0},
             {h/2,h*std::sqrt(3.)/6,h*std::sqrt(2./3.)}}};
}
// C = det(L)^(-1/3) L^T, det(C)=1. Apply C on the LEFT of
// the physical map, not on the right: a right target alone with an
// objective isotropic material is invariant under physical rotation.
Space3::Tensor<double> metric_transform(const MetricFactor& f) {
    Space3::Tensor<double> c{};
    const double scale=std::cbrt(f.inverse_density);
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)c[3*i+j]=scale*f.lower[j][i];
    return c;
}
Point transform(const Space3::Tensor<double>& c,const Point& x,bool transpose=false) {
    Point y{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)y[i]+=(transpose?c[3*j+i]:c[3*i+j])*x[j];
    return y;
}
// Freeze a proper polar rotation of the original map. A regular target
// in the global canonical orientation would otherwise penalize rigid rotation.
Geometry polar_target(Geometry t,const Geometry& x) {
    const auto g=tet4_geometry(t);
    double r[3][3]{};
    double scale=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
        for(int a=1;a<4;++a)r[i][j]+=(x[a][i]-x[0][i])*g.gradients[a][j];
        scale=std::max(scale,std::abs(r[i][j]));
    }
    if(!(scale>0)||!std::isfinite(scale))throw std::runtime_error("Invalid polar map");
    for(auto& row:r)for(auto& v:row)v/=scale;
    bool converged=false;
    for(int iter=0;iter<80;++iter) {
        double cof[3][3];
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            cof[i][j]=r[(i+1)%3][(j+1)%3]*r[(i+2)%3][(j+2)%3]-
                      r[(i+1)%3][(j+2)%3]*r[(i+2)%3][(j+1)%3];
        double det=0;for(int j=0;j<3;++j)det+=r[0][j]*cof[0][j];
        if(!(det>0)||!std::isfinite(det))throw std::runtime_error("Invalid polar determinant");
        double change=0;
        for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
            const double v=.5*(r[i][j]+cof[i][j]/det);
            if(!std::isfinite(v))throw std::runtime_error("Nonfinite polar rotation");
            change=std::max(change,std::abs(v-r[i][j]));r[i][j]=v;
        }
        if(change<1e-13){converged=true;break;}
    }
    if(!converged)throw std::runtime_error("Polar iteration did not converge");
    for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
        double v=0;for(int k=0;k<3;++k)v+=r[k][i]*r[k][j];
        if(std::abs(v-(i==j?1.:0.))>1e-11)throw std::runtime_error("Invalid polar orthogonality");
    }
    for(auto& p:t) {
        const auto q=p;
        for(int i=0;i<3;++i){p[i]=0;for(int j=0;j<3;++j)p[i]+=r[i][j]*q[j];}
    }
    return t;
}
struct Target {
    Geometry points;
    Tet4Geometry geometry;
    Space3::Tensor<double> transform{{1,0,0,0,1,0,0,0,1}};
    bool metric=false;
};
Geometry metric_coordinates(const Target& t,const Geometry& x) {
    if(!t.metric)return x;
    Geometry y{};
    for(int a=1;a<4;++a) {
        Point d{};
        for(int i=0;i<3;++i)d[i]=x[a][i]-x[0][i];
        y[a]=transform(t.transform,d);
    }
    return y;
}
State displacement(const Target& t,const Geometry& x) {
    const auto y=metric_coordinates(t,x);
    State d{};
    for(int a=0;a<4;++a)for(int c=0;c<3;++c)
        d[Tet4Vector::dof(a,c)]=(y[a][c]-y[0][c])-t.points[a][c];
    return d;
}
SolidElement target_element(const Target& t,const Geometry& x,const Options& o,bool tangent) {
    SolidElement e;
    if(o.method==Method::winslow) e=regularized_winslow_element(t.geometry,x,tangent);
    else if(o.method==Method::mmpde) e=huang_element(t.geometry,metric_coordinates(t,x),tangent);
    else {
        SolidParameters p;p.young=1;p.poisson=o.poisson;
        p.law=o.method==Method::linear_elasticity?SolidLaw::linear:SolidLaw::nhk_m94;
        State zero{};
        e=solid_element(t.geometry,p,displacement(t,x),zero,zero,tangent);
    }
    if(t.metric) {
        // Chain rule: r_x=C^T r_y, H_x=C^T H_y C, componentwise
        // for each nodal block. C is frozen for this optimization.
        const auto r=e.residual;const auto h=e.tangent;
        e.residual={};e.tangent={};
        for(int a=0;a<4;++a)for(int i=0;i<3;++i) {
            const int row=Tet4Vector::dof(a,i);
            for(int k=0;k<3;++k)e.residual[row]+=t.transform[3*k+i]*r[Tet4Vector::dof(a,k)];
            if(tangent)for(int b=0;b<4;++b)for(int j=0;j<3;++j) {
                double v=0;
                for(int k=0;k<3;++k)for(int l=0;l<3;++l)
                    v+=t.transform[3*k+i]*h[Tet4Vector::matrix(Tet4Vector::dof(a,k),Tet4Vector::dof(b,l))]
                        *t.transform[3*l+j];
                e.tangent[Tet4Vector::matrix(row,Tet4Vector::dof(b,j))]=v;
            }
        }
    }
    return e;
}
State target_action(const Target& t,const Geometry& x,const State& direction,const Options& o) {
    SolidParameters p;p.young=1;p.poisson=o.poisson;p.law=SolidLaw::nhk_m94;
    State v=direction,zero{};
    if(t.metric)for(int a=0;a<4;++a) {
        const auto w=transform(t.transform,{v[3*a],v[3*a+1],v[3*a+2]});
        for(int c=0;c<3;++c)v[3*a+c]=w[c];
    }
    auto out=solid_element_action(t.geometry,p,displacement(t,x),v,zero);
    if(t.metric)for(int a=0;a<4;++a) {
        const auto w=transform(t.transform,{out[3*a],out[3*a+1],out[3*a+2]},true);
        for(int c=0;c<3;++c)out[3*a+c]=w[c];
    }
    return out;
}
std::vector<Point> unpack(const std::vector<double>& v) {
    std::vector<Point> x(v.size()/3);
    for(std::size_t a=0;a<x.size();++a) for(int c=0;c<3;++c)x[a][c]=v[3*a+c];
    return x;
}
std::vector<double> pack(const std::vector<Point>& x) {
    std::vector<double> v;v.reserve(3*x.size());
    for(const auto& p:x)for(auto c:p)v.push_back(c);
    return v;
}
}

namespace {
Quality quality_sum(const MeshPartition& mesh,const std::vector<Point>& x) {
    if(x.size()!=mesh.nodes.size())throw std::invalid_argument("Meshopt coordinate size mismatch");
    Quality q{1,0,std::numeric_limits<double>::infinity(),0};
    for(const auto& cell:mesh.cells) {
        const auto y=local(cell,x);const auto g=tet4_geometry(y);const auto r=ratio(y,g);
        q.minimum=std::min(q.minimum,r);q.mean+=r;
        q.min_volume=std::min(q.min_volume,g.volume);q.volume+=g.volume;
    }
    if(!std::isfinite(q.volume)||!std::isfinite(q.mean))throw std::runtime_error("Invalid total mesh quality");
    return q;
}
double sum(MPI_Comm comm,double v) {
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_SUM,comm));return v;
}
double maximum(MPI_Comm comm,double v) {
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&v,1,MPI_DOUBLE,MPI_MAX,comm));return v;
}
PetscOwner<Vec,VecDestroy> ghost_vector(MPI_Comm comm,const AlgebraLayout& l) {
    PetscOwner<Vec,VecDestroy> v;
    const auto n=static_cast<PetscInt>(l.local_to_global.size())-l.owned;
    EONSIM_PETSC(VecCreateGhost(comm,l.owned,l.global,n,n?l.local_to_global.data()+l.owned:nullptr,v.put()));
    return v;
}
std::vector<double> finish_vector(Vec v,const AlgebraLayout& l) {
    EONSIM_PETSC(VecAssemblyBegin(v));EONSIM_PETSC(VecAssemblyEnd(v));
    EONSIM_PETSC(VecGhostUpdateBegin(v,INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(v,INSERT_VALUES,SCATTER_FORWARD));
    std::vector<double> result(l.local_to_global.size());
    Vec local=nullptr;const PetscScalar* values=nullptr;
    EONSIM_PETSC(VecGhostGetLocalForm(v,&local));
    EONSIM_PETSC(VecGetArrayRead(local,&values));
    if(!result.empty())std::copy(values,values+result.size(),result.begin());
    EONSIM_PETSC(VecRestoreArrayRead(local,&values));
    EONSIM_PETSC(VecGhostRestoreLocalForm(v,&local));
    return result;
}
}
Quality quality(const MeshPartition& mesh,const std::vector<Point>& x) {
    if(mesh.cells.empty())throw std::invalid_argument("Meshopt requires Tet4 coordinates");
    auto q=quality_sum(mesh,x);q.mean/=mesh.cells.size();return q;
}
Quality quality(MPI_Comm comm,const MeshPartition& mesh,const std::vector<Point>& x) {
    Quality q{};
    collective::trial_stage<StepRejected>(comm,"Meshopt quality",[&]{q=quality_sum(mesh,x);});
    double low[]{q.minimum,q.min_volume},totals[]{q.mean,q.volume};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,low,2,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,totals,2,MPI_DOUBLE,MPI_SUM,comm));
    GlobalId count=static_cast<GlobalId>(mesh.cells.size());
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT64_T,MPI_SUM,comm));
    if(count<=0||count!=mesh.global_cells||!(low[1]>0)||!std::isfinite(totals[1])||!std::isfinite(totals[0]))
        throw std::runtime_error("Invalid collective Tet4 mesh quality");
    return {low[0],totals[0]/count,low[1],totals[1]};
}
std::vector<double> extend(MPI_Comm comm,const MeshPartition& mesh,
        const std::vector<PetscInt>& fixed,const std::vector<double>& values,
        const Options& o,const std::vector<double>& coefficients) {
    AlgebraLayout l;
    std::vector<Point> x;
    std::vector<Tet4Geometry> geometry;
    collective::local_stage(comm,"Mesh extension input",[&] {
        validate(o);
        if(mesh.topological_dimension!=3||mesh.general3d||mesh.reference_projection||
           (!coefficients.empty()&&coefficients.size()!=mesh.cells.size())||
           (!o.cell_metrics.empty()&&o.cell_metrics.size()!=mesh.cells.size()))
            throw std::invalid_argument("Mesh displacement extension requires Tet4");
        if(o.method!=Method::laplace&&o.method!=Method::weighted_laplace&&
           o.method!=Method::metric_graph&&o.method!=Method::linear_elasticity&&o.method!=Method::elliptic_tensor)
            throw std::invalid_argument("Unsupported linear displacement extension");
        if(fixed.size()!=values.size()||!std::is_sorted(fixed.begin(),fixed.end())||
           std::adjacent_find(fixed.begin(),fixed.end())!=fixed.end())
            throw std::invalid_argument("Mesh extension requires sorted unique owned constraints");
        l=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
        for(std::size_t i=0;i<fixed.size();++i)
            if(fixed[i]<l.begin||fixed[i]>=l.begin+l.owned||!std::isfinite(values[i]))
                throw std::invalid_argument("Invalid mesh extension boundary data");
        x=coordinates(mesh);
        geometry.reserve(mesh.cells.size());
        for(const auto& cell:mesh.cells)geometry.push_back(tet4_geometry(local(cell,x)));
    });
    double parameters[12]{double(static_cast<int>(o.method)),o.weight_power,o.poisson};
    for(int i=0;i<9;++i)parameters[3+i]=o.metric[i];
    double canonical[12];std::copy(parameters,parameters+12,canonical);
    collective::check(comm,MPI_Bcast(canonical,12,MPI_DOUBLE,0,comm));
    int supplied[]{!coefficients.empty(),!o.cell_metrics.empty(),!fixed.empty()};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,supplied,3,MPI_INT,MPI_MAX,comm));
    collective::local_stage(comm,"Mesh extension options",[&] {
        if(!std::equal(parameters,parameters+12,canonical)||!supplied[2]||
           (supplied[0]&&coefficients.size()!=mesh.cells.size())||
           (supplied[1]&&o.cell_metrics.size()!=mesh.cells.size()))
            throw std::invalid_argument("Mesh extension options differ across ranks or have no constraints");
    });
    double volume=0;for(const auto& g:geometry)volume+=g.volume;
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&volume,1,MPI_DOUBLE,MPI_SUM,comm));
    if(!(volume>0)||!std::isfinite(volume)||mesh.global_cells<=0)
        throw std::invalid_argument("Invalid global mesh extension volume");
    const double mean=volume/mesh.global_cells;
    LinearSystem system(comm,l);
    collective::local_stage(comm,"Mesh extension assembly",[&] {
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            const auto& cell=mesh.cells[e];const auto& g=geometry[e];const auto ids=indices(cell,l);
            double w=supplied[0]?coefficients[e]:
                (o.method==Method::weighted_laplace?std::pow(mean/g.volume,o.weight_power):1.);
            if(!(w>0)||!std::isfinite(w))throw std::invalid_argument("Invalid mesh diffusion coefficient");
            const auto& metric=supplied[1]?o.cell_metrics[e]:o.metric;
            Matrix k{};State zero{};
            if(o.method==Method::linear_elasticity) {
                const auto nu=o.poisson;
                k=elasticity(g,nu/((1+nu)*(1-2*nu)),.5/(1+nu),w*g.volume);
            } else if(o.method==Method::laplace&&w==1) k=vector_laplace(g);
            else k=tensor_diffusion(g,metric,w);
            for(double v:k)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite mesh stiffness");
            system.add(Tet4Vector::dofs,ids.data(),k.data(),zero.data());
        }
    });
    system.constrain(fixed,values);
    return system.solve(o.solver,false).values;
}

Result optimize(MPI_Comm comm,const MeshPartition& mesh,const Options& o) {
    int rank=0,size=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    AlgebraLayout l;std::vector<Point> original;
    std::vector<bool> locked;
    collective::local_stage(comm,"Meshopt input",[&] {
        validate(o);
        if(mesh.rank!=rank||mesh.ranks!=size||mesh.owned_nodes>mesh.nodes.size()||
           mesh.topological_dimension!=3||mesh.general3d||mesh.reference_projection||
           mesh.global_cells<=0||mesh.global_nodes<=0||
           mesh.node_boundary_tags.size()!=mesh.nodes.size()||mesh.node_cell_tags.size()!=mesh.nodes.size()||
           (!o.cell_metrics.empty()&&o.cell_metrics.size()!=mesh.cells.size()))
            throw std::invalid_argument("Static meshopt requires a valid Tet4 partition");
        original=coordinates(mesh);
        l=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
        locked.resize(original.size());
        // Partition node tags carry the full incident set including remote
        // cells/faces. This makes the lock decision identical on ghost rows.
        for(std::size_t a=0;a<original.size();++a)
            locked[a]=!mesh.node_boundary_tags[a].empty()||mesh.node_cell_tags[a].size()>1;
    });
    double params[]{double(static_cast<int>(o.method)),o.weight_power,o.poisson,o.min_ratio,o.min_relative_volume,
        double(o.iterations),double(o.backtracks),double(o.matrix_free),
        o.metric[0],o.metric[1],o.metric[2],o.metric[3],o.metric[4],o.metric[5],o.metric[6],o.metric[7],o.metric[8]};
    double canonical[17];std::copy(params,params+17,canonical);
    collective::check(comm,MPI_Bcast(canonical,17,MPI_DOUBLE,0,comm));
    int metrics=!o.cell_metrics.empty();
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&metrics,1,MPI_INT,MPI_MAX,comm));
    collective::local_stage(comm,"Meshopt options",[&] {
        if(!std::equal(params,params+17,canonical)||(metrics&&o.cell_metrics.size()!=mesh.cells.size()))
            throw std::invalid_argument("Static meshopt options differ across ranks");
    });
    auto x=original;
    Result result;result.before=quality(comm,mesh,x);result.after=result.before;
    Point low,high;low.fill(std::numeric_limits<double>::infinity());high.fill(-std::numeric_limits<double>::infinity());
    for(std::size_t a=0;a<mesh.owned_nodes;++a)for(int c=0;c<3;++c) {
        low[c]=std::min(low[c],x[a][c]);high[c]=std::max(high[c],x[a][c]);
    }
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,low.data(),3,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,high.data(),3,MPI_DOUBLE,MPI_MAX,comm));
    double scale=0;for(int c=0;c<3;++c)scale=std::max(scale,high[c]-low[c]);
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("Invalid mesh scale");
    for(auto& p:x)for(int c=0;c<3;++c)p[c]=(p[c]-low[c])/scale;
    const auto q0=quality(comm,mesh,x);
    std::vector<PetscInt> fixed;std::vector<double> prescribed;
    collective::local_stage(comm,"Meshopt boundary constraints",[&] {
        for(std::size_t a=0;a<mesh.owned_nodes;++a)if(locked[a])for(int c=0;c<3;++c) {
            fixed.push_back(l.local_to_global[3*a+c]);prescribed.push_back(x[a][c]);
        }
    });
    PetscInt locked_count=static_cast<PetscInt>(fixed.size());
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&locked_count,1,MPIU_INT,MPI_SUM,comm));
    if(!locked_count)throw std::invalid_argument("Meshopt requires fixed boundary nodes");
    std::vector<double> volumes;std::vector<Target> targets;
    const bool is_elliptic=o.method==Method::elliptic_tensor;
    const bool is_graph=o.method==Method::laplace||o.method==Method::weighted_laplace||o.method==Method::metric_graph||is_elliptic;
    std::vector<Matrix> elliptic_stiffness;
    const bool uses_metric=o.method==Method::mmpde||o.method==Method::tmop_tet4;
    std::vector<MetricFactor> factors;
    double inverse_density_sum=0;
    if(uses_metric) {
        collective::local_stage(comm,"Meshopt metric targets",[&] {
            factors.reserve(mesh.cells.size());
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                factors.push_back(factor(metrics?o.cell_metrics[e]:o.metric));
                inverse_density_sum+=factors.back().inverse_density;
            }
        });
        inverse_density_sum=sum(comm,inverse_density_sum);
        if(!(inverse_density_sum>0)||!std::isfinite(inverse_density_sum))
            throw std::invalid_argument("Invalid total mesh target density");
    }
    collective::local_stage(comm,"Meshopt target geometry",[&] {
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            const auto g=tet4_geometry(local(mesh.cells[e],x));volumes.push_back(g.volume);
            if(is_elliptic) elliptic_stiffness.push_back(tensor_diffusion(g,
                metrics?o.cell_metrics[e]:o.metric,std::pow((q0.volume/mesh.global_cells)/g.volume,o.weight_power)));
            if(!is_graph) {
                auto t=target(uses_metric?q0.volume*(factors[e].inverse_density/inverse_density_sum):g.volume);
                if(o.method==Method::linear_elasticity)t=polar_target(t,local(mesh.cells[e],x));
                Target target_data{t,tet4_geometry(t)};
                if(uses_metric){target_data.metric=true;target_data.transform=metric_transform(factors[e]);}
                targets.push_back(target_data);
            }
        }
    });
    auto current=q0;
    const auto valid_floor=[&](const std::vector<Point>& y) {
        collective::trial_stage<StepRejected>(comm,"Meshopt volume floor",[&] {
            for(std::size_t e=0;e<mesh.cells.size();++e)
                if(tet4_geometry(local(mesh.cells[e],y)).volume<o.min_relative_volume*volumes[e])
                    throw StepRejected("Meshopt relative volume floor");
        });
    };
    const auto objective=[&](const std::vector<Point>& y) {
        double energy=0;
        collective::trial_stage<StepRejected>(comm,"Meshopt target energy",[&] {
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                if(is_elliptic) {
                    const auto v=local(mesh.cells[e],y);const auto& k=elliptic_stiffness[e];
                    // Translation-invariant quadratic energy on the frozen domain.
                    State z{};for(int a=1;a<4;++a)for(int c=0;c<3;++c)z[3*a+c]=v[a][c]-v[0][c];
                    for(int i=0;i<12;++i)for(int j=0;j<12;++j)energy+=.5*z[i]*k[12*i+j]*z[j];
                }else energy+=target_element(targets[e],local(mesh.cells[e],y),o,false).strain_energy;
            }
            if(!std::isfinite(energy))throw StepRejected("Nonfinite target energy");
        });
        energy=sum(comm,energy);
        if(!std::isfinite(energy))throw StepRejected("Nonfinite global target energy");
        return energy;
    };
    double current_energy=0;
    if(!is_graph||is_elliptic)result.objective_before=result.objective_after=current_energy=objective(x);
    const auto accept=[&](const std::vector<Point>& trial,Quality& q,double& energy) {
        try {
            q=quality(comm,mesh,trial);valid_floor(trial);
            if(q.minimum+1e-13<current.minimum||q.mean+1e-13<current.mean||
               std::abs(q.volume-q0.volume)>1e-10*q0.volume)return false;
            if(!is_graph||is_elliptic) {
                energy=objective(trial);
                if(energy>current_energy+1e-13*std::max(1.,std::abs(current_energy)))return false;
            }
        } catch(const StepRejected&) {return false;}
        return true;
    };
    const auto publish=[&](std::vector<Point>& trial,const Quality& q,double energy) {
        x=std::move(trial);current=q;current_energy=energy;
        result.objective_after=energy;++result.accepted_steps;
    };
    result.status="iteration_limit";
    if(locked_count==l.global)result.status="all_nodes_fixed";
    else if(is_graph) {
        LinearSystem system(comm,l);
        for(int iter=0;iter<o.iterations;++iter) {
            const auto mean=q0.volume/mesh.global_cells;
            const bool reused=system.begin_assembly(is_elliptic?LinearSystem::Assembly::reuse:LinearSystem::Assembly::refresh,fixed);
            collective::local_stage(comm,"Meshopt graph assembly",[&] {
                for(std::size_t e=0;e<mesh.cells.size();++e) {
                    const auto& cell=mesh.cells[e];const auto ids=indices(cell,l);
                    const auto w=o.method==Method::laplace?1.:std::pow(mean/volumes[e],o.weight_power);
                    const auto k=is_elliptic?elliptic_stiffness[e]:graph(local(cell,x),w,o,metrics?o.cell_metrics[e]:o.metric);State zero{};
                    system.add(Tet4Vector::dofs,ids.data(),reused?nullptr:k.data(),zero.data());
                }
            });
            system.constrain(fixed,prescribed);
            const auto solved=system.solve(o.solver,false);result.linear_iterations+=solved.iterations;
            const auto candidate=unpack(solved.values);
            double max_move=0;
            for(std::size_t a=0;a<mesh.owned_nodes;++a)if(!locked[a])
                max_move=std::max(max_move,std::sqrt(squared_edge(candidate[a],x[a])));
            if(maximum(comm,max_move)<1e-12){result.status="stationary";break;}
            bool ok=false;
            for(int k=0;k<o.backtracks;++k) {
                auto trial=x;const double alpha=std::ldexp(1.,-k);
                for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)
                    trial[a][c]+=alpha*(candidate[a][c]-x[a][c]);
                Quality q;double energy=0;
                if(accept(trial,q,energy)){publish(trial,q,energy);ok=true;break;}
                ++result.rejected_steps;
            }
            if(!ok){result.status="quality_stalled";break;}
        }
    } else if(o.method==Method::mmpde) {
        // Huang physical-coordinate gradient flow with lumped target mass.
        // Assemble each cell once and reduce shared nodal forces to owners;
        // only ghost rows and scalar reductions communicate during iteration.
        auto vec=ghost_vector(comm,l);
        EONSIM_PETSC(VecSet(vec.get(),0));
        collective::local_stage(comm,"Meshopt lumped mass",[&] {
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                const auto ids=indices(mesh.cells[e],l);
                State mass{};mass.fill(targets[e].geometry.volume/4);
                EONSIM_PETSC(VecSetValues(vec.get(),Tet4Vector::dofs,ids.data(),mass.data(),ADD_VALUES));
            }
        });
        const auto mass=finish_vector(vec.get(),l);
        collective::local_stage(comm,"Meshopt mass validation",[&] {
            for(double v:mass)if(!(v>0)||!std::isfinite(v))throw std::runtime_error("Invalid meshopt nodal mass");
        });
        for(int iter=0;iter<o.iterations;++iter) {
            EONSIM_PETSC(VecSet(vec.get(),0));
            collective::trial_stage<StepRejected>(comm,"MMPDE gradient",[&] {
                for(std::size_t e=0;e<mesh.cells.size();++e) {
                    const auto& cell=mesh.cells[e];const auto ids=indices(cell,l);
                    const auto local_system=target_element(targets[e],local(cell,x),o,false);
                    EONSIM_PETSC(VecSetValues(vec.get(),Tet4Vector::dofs,ids.data(),local_system.residual.data(),ADD_VALUES));
                }
            });
            auto grad=finish_vector(vec.get(),l);double largest=0;
            for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c) {
                auto& v=grad[3*a+c];v/=mass[3*a+c];
                if(a<mesh.owned_nodes)largest=std::max(largest,std::abs(v));
            }
            largest=maximum(comm,largest);
            if(!std::isfinite(largest))throw StepRejected("Nonfinite MMPDE direction");
            if(largest<1e-12){result.status="stationary";break;}
            bool ok=false;
            for(int k=0;k<o.backtracks;++k) {
                auto trial=x;const auto dt=std::ldexp(.1/largest,-k);
                for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)trial[a][c]-=dt*grad[3*a+c];
                Quality q;double energy=0;
                if(accept(trial,q,energy)&&energy<current_energy){publish(trial,q,energy);ok=true;break;}
                ++result.rejected_steps;
            }
            if(!ok){result.status="quality_stalled";break;}
        }
    } else {
        NonlinearSystem system(comm,l);
        const auto assemble=[&](const std::vector<double>& state,Vec r,Mat j) {
            const auto y=unpack(state);
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                const auto& cell=mesh.cells[e];const auto ids=indices(cell,l);
                const auto g=tet4_geometry(local(cell,y));
                if(g.volume<o.min_relative_volume*volumes[e])throw StepRejected("Meshopt trial Jacobian floor");
                const auto local_system=target_element(targets[e],local(cell,y),o,j!=nullptr);
                EONSIM_PETSC(VecSetValues(r,Tet4Vector::dofs,ids.data(),local_system.residual.data(),ADD_VALUES));
                if(j)EONSIM_PETSC(MatSetValues(j,Tet4Vector::dofs,ids.data(),Tet4Vector::dofs,ids.data(),local_system.tangent.data(),ADD_VALUES));
            }
        };
        NonlinearAssemblyPhases phases;
        if(o.matrix_free) {
            phases.jacobian_action=[&](const std::vector<double>& state,const std::vector<double>& direction,Vec r) {
                const auto y=unpack(state);
                for(std::size_t e=0;e<mesh.cells.size();++e) {
                    const auto& cell=mesh.cells[e];const auto ids=indices(cell,l);State v{};
                    for(int a=0;a<4;++a)for(int c=0;c<3;++c)v[3*a+c]=direction[3*cell.nodes[a]+c];
                    const auto action=target_action(targets[e],local(cell,y),v,o);
                    EONSIM_PETSC(VecSetValues(r,Tet4Vector::dofs,ids.data(),action.data(),ADD_VALUES));
                }
            };
        }
        auto solver=o.solver;solver.maximum_iterations=std::min(solver.maximum_iterations,o.iterations);
        const auto solved=system.solve(solver,pack(x),fixed,prescribed,assemble,phases);
        result.nonlinear_iterations=solved.iterations;result.linear_iterations=solved.linear_iterations;
        const auto candidate=unpack(solved.values);
        bool ok=false;
        for(int k=0;k<o.backtracks;++k) {
            auto trial=x;const double alpha=std::ldexp(1.,-k);
            for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)
                trial[a][c]+=alpha*(candidate[a][c]-x[a][c]);
            Quality q;double energy=0;
            if(accept(trial,q,energy)) {
                publish(trial,q,energy);ok=true;
                result.status=k==0?"stationary_solution":"damped_solution";break;
            }
            ++result.rejected_steps;
        }
        if(!ok)result.status="quality_stalled";
    }
    result.coordinates=original;
    for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)
        result.coordinates[a][c]=low[c]+scale*x[a][c];
    result.after=quality(comm,mesh,result.coordinates);
    if(result.after.minimum+1e-13<result.before.minimum||result.after.mean+1e-13<result.before.mean||
       result.after.minimum<o.min_ratio||
       std::abs(result.after.volume-result.before.volume)>1e-10*result.before.volume)
        throw StepRejected("Physical mesh quality acceptance failed");
    collective::trial_stage<StepRejected>(comm,"Physical mesh relative volume floor",[&] {
        for(std::size_t e=0;e<mesh.cells.size();++e)
            if(tet4_geometry(local(mesh.cells[e],result.coordinates)).volume<
                o.min_relative_volume*tet4_geometry(local(mesh.cells[e],original)).volume)
                throw StepRejected("Physical mesh relative volume floor failed");
    });
    return result;
}
}
