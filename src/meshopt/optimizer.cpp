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
// L L^T=M, x=L^-T q, followed by a uniform scale preserving the
// requested physical volume. The regular target is isotropic in M.
Geometry metric_target(double volume,const MetricFactor& f) {
    auto t=target(volume);
    const double scale=std::cbrt(1/f.inverse_density);
    for(auto& p:t) {
        for(int i=2;i>=0;--i) {
            for(int j=i+1;j<3;++j)p[i]-=f.lower[j][i]*p[j];
            p[i]/=f.lower[i][i];
        }
        for(auto& v:p)v*=scale;
    }
    return t;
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
struct Target { Geometry points; Tet4Geometry geometry; };
SolidElement target_element(const Target& t,const Geometry& x,const Options& o,bool tangent) {
    if(o.method==Method::winslow) return regularized_winslow_element(t.geometry,x,tangent);
    SolidParameters p; p.young=1;p.poisson=o.poisson;
    p.law=o.method==Method::linear_elasticity?SolidLaw::linear:SolidLaw::nhk_m94;
    State d{},zero{};
    for(int a=0;a<4;++a) for(int c=0;c<3;++c)
        d[Tet4Vector::dof(a,c)]=(x[a][c]-x[0][c])-t.points[a][c];
    return solid_element(t.geometry,p,d,zero,zero,tangent);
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

Quality quality(const MeshPartition& mesh,const std::vector<Point>& x) {
    if(mesh.cells.empty()||x.size()!=mesh.nodes.size()) throw std::invalid_argument("Meshopt requires Tet4 coordinates");
    Quality q{1,0,std::numeric_limits<double>::infinity(),0};
    for(const auto& cell:mesh.cells) {
        const auto y=local(cell,x);const auto g=tet4_geometry(y);const auto r=ratio(y,g);
        q.minimum=std::min(q.minimum,r);q.mean+=r;
        q.min_volume=std::min(q.min_volume,g.volume);q.volume+=g.volume;
    }
    q.mean/=mesh.cells.size();
    if(!std::isfinite(q.volume))throw std::runtime_error("Invalid total mesh volume");
    return q;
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
           o.method!=Method::metric_graph&&o.method!=Method::linear_elasticity)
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
    validate(o);
    int size=0; if(MPI_Comm_size(comm,&size)!=MPI_SUCCESS||size!=1||mesh.ranks!=1||
        mesh.owned_nodes!=mesh.nodes.size()||mesh.topological_dimension!=3||
        mesh.general3d||mesh.reference_projection||mesh.cells.empty()||
        (!o.cell_metrics.empty()&&o.cell_metrics.size()!=mesh.cells.size()))
        throw std::invalid_argument("Static meshopt v1 requires a complete serial Tet4 mesh");
    auto original=coordinates(mesh),x=original;
    Result result;result.before=quality(mesh,x);result.after=result.before;
    Point low=x.front(),high=low;
    for(const auto& p:x)for(int c=0;c<3;++c){low[c]=std::min(low[c],p[c]);high[c]=std::max(high[c],p[c]);}
    double scale=0;for(int c=0;c<3;++c)scale=std::max(scale,high[c]-low[c]);
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("Invalid mesh scale");
    for(auto& p:x)for(int c=0;c<3;++c)p[c]=(p[c]-low[c])/scale;
    const auto q0=quality(mesh,x);
    std::vector<bool> locked(x.size(),false);
    for(const auto& face:mesh.boundary) for(auto a:face.nodes) locked.at(a)=true;
    // Also lock nodes touching more than one material region even when not tagged.
    std::vector<int> region(x.size(),0);
    for(const auto& cell:mesh.cells)for(auto a:cell.nodes) {
        if(region[a]!=0&&region[a]!=cell.physical_tag)locked[a]=true;
        region[a]=cell.physical_tag;
    }
    if(std::find(locked.begin(),locked.end(),true)==locked.end())
        throw std::invalid_argument("Meshopt requires fixed boundary nodes");
    const auto l=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
    std::vector<PetscInt> fixed;std::vector<double> prescribed;
    for(std::size_t a=0;a<x.size();++a)if(locked[a])for(int c=0;c<3;++c) {
        fixed.push_back(l.local_to_global[3*a+c]);prescribed.push_back(x[a][c]);
    }
    std::vector<double> volumes;std::vector<Target> targets;
    const bool is_graph=o.method==Method::laplace||o.method==Method::weighted_laplace||o.method==Method::metric_graph;
    std::vector<MetricFactor> factors;
    double inverse_density_sum=0;
    if(o.method==Method::mmpde||o.method==Method::tmop_tet4) {
        factors.reserve(mesh.cells.size());
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            factors.push_back(factor(o.cell_metrics.empty()?o.metric:o.cell_metrics[e]));
            inverse_density_sum+=factors.back().inverse_density;
        }
        if(!(inverse_density_sum>0)||!std::isfinite(inverse_density_sum))
            throw std::invalid_argument("Invalid total mesh target density");
    }
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const auto g=tet4_geometry(local(mesh.cells[e],x));volumes.push_back(g.volume);
        if(!is_graph) {
            // MMPDE variant targets uniform volume; the static hyperelastic
            // target preserves the initial local size distribution.
            auto t=factors.empty()?target(g.volume):
                metric_target(q0.volume*(factors[e].inverse_density/inverse_density_sum),factors[e]);
            if(o.method==Method::linear_elasticity)t=polar_target(t,local(mesh.cells[e],x));
            targets.push_back({t,tet4_geometry(t)});
        }
    }
    auto current=q0;
    const auto accept=[&](const std::vector<Point>& trial,Quality& q) {
        try {
            q=quality(mesh,trial);
            for(std::size_t e=0;e<mesh.cells.size();++e)
                if(tet4_geometry(local(mesh.cells[e],trial)).volume<o.min_relative_volume*volumes[e])return false;
        } catch(const StepRejected&) {return false;}
        // Do not sacrifice the worst cell or total mean for an apparent gain.
        return q.minimum+1e-13>=current.minimum&&q.mean+1e-13>=current.mean&&
               std::abs(q.volume-q0.volume)<=1e-10*q0.volume;
    };
    result.status="iteration_limit";
    if(fixed.size()==3*x.size())result.status="all_nodes_fixed";
    else if(is_graph) {
        LinearSystem system(comm,l);
        for(int iter=0;iter<o.iterations;++iter) {
            const auto mean=q0.volume/mesh.cells.size();
            system.begin_assembly(LinearSystem::Assembly::refresh,fixed);
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                const auto& cell=mesh.cells[e];const auto ids=indices(cell,l);
                const auto w=o.method==Method::laplace?1.:std::pow(mean/volumes[e],o.weight_power);
                const auto k=graph(local(cell,x),w,o,o.cell_metrics.empty()?o.metric:o.cell_metrics[e]);State zero{};
                system.add(Tet4Vector::dofs,ids.data(),k.data(),zero.data());
            }
            system.constrain(fixed,prescribed);
            const auto solved=system.solve(o.solver,false);result.linear_iterations+=solved.iterations;
            const auto candidate=unpack(solved.values);
            double max_move=0;
            for(std::size_t a=0;a<x.size();++a)if(!locked[a])
                max_move=std::max(max_move,std::sqrt(squared_edge(candidate[a],x[a])));
            if(max_move<1e-12){result.status="stationary";break;}
            bool ok=false;
            for(int k=0;k<o.backtracks;++k) {
                auto trial=x;const double alpha=std::ldexp(1.,-k);
                for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)
                    trial[a][c]+=alpha*(candidate[a][c]-x[a][c]);
                Quality q;
                if(accept(trial,q)) {
                    x=std::move(trial);current=q;++result.accepted_steps;ok=true;
                    break;
                }
                ++result.rejected_steps;
            }
            if(!ok){result.status="quality_stalled";break;}
        }
    } else if(o.method==Method::mmpde) {
        // Explicit preconditioned gradient flow of the target energy in
        // artificial time; lumped positive reference volume per vertex.
        std::vector<double> mass(x.size(),0);
        for(std::size_t e=0;e<mesh.cells.size();++e)for(auto a:mesh.cells[e].nodes)
            mass[a]+=targets[e].geometry.volume/4;
        const auto energy_gradient=[&](const std::vector<Point>& y,std::vector<Point>* grad) {
            double energy=0;if(grad)grad->assign(y.size(),Point{});
            for(std::size_t e=0;e<mesh.cells.size();++e) {
                const auto& cell=mesh.cells[e];const auto k=target_element(targets[e],local(cell,y),o,false);
                energy+=k.strain_energy;
                if(grad)for(int a=0;a<4;++a)for(int c=0;c<3;++c)
                    (*grad)[cell.nodes[a]][c]+=k.residual[Tet4Vector::dof(a,c)];
            }
            return energy;
        };
        for(int iter=0;iter<o.iterations;++iter) {
            std::vector<Point> grad;const auto energy=energy_gradient(x,&grad);
            double largest=0;
            for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c) {
                grad[a][c]/=mass[a];largest=std::max(largest,std::abs(grad[a][c]));
            }
            if(largest<1e-12){result.status="stationary";break;}
            bool ok=false;
            for(int k=0;k<o.backtracks;++k) {
                auto trial=x;const auto dt=std::ldexp(.1/largest,-k);
                for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)trial[a][c]-=dt*grad[a][c];
                Quality q;
                if(accept(trial,q)&&energy_gradient(trial,nullptr)<energy) {
                    x=std::move(trial);current=q;++result.accepted_steps;ok=true;break;
                }
                ++result.rejected_steps;
            }
            if(!ok){result.status="quality_stalled";break;}
        }
    } else {
        // Nonlinear stationarity of a frozen target-reference functional.
        // SNES trial-domain rejection protects orientation; final acceptance
        // additionally checks the original physical mesh quality.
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
        // Exact Jv for existing hyperelastic material; Winslow uses assembled AD.
        if(o.matrix_free) {
            phases.jacobian_action=[&](const std::vector<double>& state,const std::vector<double>& direction,Vec r) {
                const auto y=unpack(state);
                for(std::size_t e=0;e<mesh.cells.size();++e) {
                    const auto& cell=mesh.cells[e];const auto ids=indices(cell,l);
                    const auto p=local(cell,y);State d{},v{},zero{};
                    SolidParameters material;material.young=1;material.poisson=o.poisson;material.law=SolidLaw::nhk_m94;
                    for(int a=0;a<4;++a)for(int c=0;c<3;++c) {
                        d[Tet4Vector::dof(a,c)]=(p[a][c]-p[0][c])-targets[e].points[a][c];
                        v[Tet4Vector::dof(a,c)]=direction[3*cell.nodes[a]+c];
                    }
                    const auto action=solid_element_action(targets[e].geometry,material,d,v,zero);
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
            Quality q;
            if(accept(trial,q)) {
                x=std::move(trial);current=q;++result.accepted_steps;ok=true;
                result.status=k==0?"stationary_solution":"damped_solution";break;
            }
            ++result.rejected_steps;
        }
        if(!ok)result.status="quality_stalled";
    }
    result.coordinates=original;
    for(std::size_t a=0;a<x.size();++a)if(!locked[a])for(int c=0;c<3;++c)
        result.coordinates[a][c]=low[c]+scale*x[a][c];
    result.after=quality(mesh,result.coordinates);
    if(result.after.minimum+1e-13<result.before.minimum||result.after.mean+1e-13<result.before.mean||
       result.after.minimum<o.min_ratio||
       std::abs(result.after.volume-result.before.volume)>1e-10*result.before.volume)
        throw StepRejected("Physical mesh quality acceptance failed");
    for(std::size_t e=0;e<mesh.cells.size();++e)
        if(tet4_geometry(local(mesh.cells[e],result.coordinates)).volume<
            o.min_relative_volume*tet4_geometry(local(mesh.cells[e],original)).volume)
            throw StepRejected("Physical mesh relative volume floor failed");
    return result;
}
}
