#include "eonsim/meshopt.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/dual.hpp"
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
Matrix graph(const Geometry& x,double w,const Options& o) {
    Matrix k{};
    for(int a=0;a<4;++a) for(int b=a+1;b<4;++b) {
        double v=w;
        if(o.method==Method::metric_graph) {
            double d[3],q=0;for(int c=0;c<3;++c) d[c]=x[a][c]-x[b][c];
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) q+=d[i]*o.metric[3*i+j]*d[j];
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
Geometry target(double volume) {
    // Regular, positive oriented Tet4 of the requested target volume.
    const double h=std::cbrt(6*std::sqrt(2.)*volume);
    return {{{0,0,0},{h,0,0},{h/2,h*std::sqrt(3.)/2,0},
             {h/2,h*std::sqrt(3.)/6,h*std::sqrt(2./3.)}}};
}
template<class S> std::array<S,9> inverse_transpose(const std::array<S,9>& f,const S& j) {
    return {{(f[4]*f[8]-f[5]*f[7])/j,(f[5]*f[6]-f[3]*f[8])/j,(f[3]*f[7]-f[4]*f[6])/j,
             (f[2]*f[7]-f[1]*f[8])/j,(f[0]*f[8]-f[2]*f[6])/j,(f[1]*f[6]-f[0]*f[7])/j,
             (f[1]*f[5]-f[2]*f[4])/j,(f[2]*f[3]-f[0]*f[5])/j,(f[0]*f[4]-f[1]*f[3])/j}};
}
template<class S> S determinant(const std::array<S,9>& f) {
    return f[0]*(f[4]*f[8]-f[5]*f[7])-f[1]*(f[3]*f[8]-f[5]*f[6])+f[2]*(f[3]*f[7]-f[4]*f[6]);
}
struct Target { Geometry points; Tet4Geometry geometry; };
SolidElement winslow(const Target& t,const Geometry& x,bool tangent) {
    // Inverse harmonic-map energy: J ||F^-1||^2/2 plus a positive
    // volume barrier J-1-log(J). The barrier makes this a regularized
    // Winslow functional, not Thompson's structured Poisson generator.
    using D=Dual<9>;
    std::array<D,9> f{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        double v=0; for(int a=1;a<4;++a) v+=(x[a][i]-x[0][i])*t.geometry.gradients[a][j];
        f[3*i+j]=D(v); f[3*i+j].derivative[3*i+j]=1;
    }
    const auto j=determinant(f);
    if(!(j.value>0)||!std::isfinite(j.value)) throw StepRejected("Winslow nonpositive mapping");
    const auto b=inverse_transpose(f,j); // B=F^-T
    D norm{}; for(const auto& v:b) norm+=v*v;
    std::array<D,9> p{};
    for(int i=0;i<3;++i) for(int k=0;k<3;++k) {
        D triple{};
        for(int a=0;a<3;++a) for(int l=0;l<3;++l)
            triple+=b[3*i+a]*b[3*l+a]*b[3*l+k];
        p[3*i+k]=j*(.5*norm*b[3*i+k]-triple)+(j-1.)*b[3*i+k];
    }
    SolidElement e;
    e.strain_energy=t.geometry.volume*(.5*j.value*norm.value+j.value-1-std::log(j.value));
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        const auto row=Tet4Vector::dof(a,i);
        for(int k=0;k<3;++k) e.residual[row]+=t.geometry.volume*p[3*i+k].value*t.geometry.gradients[a][k];
        if(tangent) for(int bnode=0;bnode<4;++bnode) for(int l=0;l<3;++l) {
            double v=0;
            for(int k=0;k<3;++k) for(int m=0;m<3;++m)
                v+=p[3*i+k].derivative[3*l+m]*t.geometry.gradients[a][k]*t.geometry.gradients[bnode][m];
            e.tangent[Tet4Vector::matrix(row,Tet4Vector::dof(bnode,l))]=t.geometry.volume*v;
        }
    }
    return e;
}
SolidElement target_element(const Target& t,const Geometry& x,const Options& o,bool tangent) {
    if(o.method==Method::winslow) return winslow(t,x,tangent);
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
    validate(o);
    if(mesh.topological_dimension!=3||mesh.general3d||mesh.reference_projection||
       (!coefficients.empty()&&coefficients.size()!=mesh.cells.size()))
        throw std::invalid_argument("Mesh displacement extension requires Tet4");
    if(o.method!=Method::laplace&&o.method!=Method::weighted_laplace&&
       o.method!=Method::metric_graph&&o.method!=Method::linear_elasticity)
        throw std::invalid_argument("Unsupported linear displacement extension");
    const auto l=make_field_layout(mesh,3,{{"mesh",{0,1,2}}});
    const auto x=coordinates(mesh);
    LinearSystem system(comm,l);
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const auto& cell=mesh.cells[e];const auto g=tet4_geometry(local(cell,x));
        const auto ids=indices(cell,l);
        double w=coefficients.empty()?1:coefficients[e];
        if(!(w>0)||!std::isfinite(w))throw std::invalid_argument("Invalid mesh diffusion coefficient");
        Matrix k{};State zero{};
        if(o.method==Method::linear_elasticity) {
            const auto nu=o.poisson;
            k=elasticity(g,nu/((1+nu)*(1-2*nu)),.5/(1+nu),w*g.volume);
        } else if(o.method==Method::laplace&&w==1) k=vector_laplace(g);
        else k=tensor_diffusion(g,o.metric,w);
        system.add(Tet4Vector::dofs,ids.data(),k.data(),zero.data());
    }
    system.constrain(fixed,values);
    return system.solve(o.solver,false).values;
}
Result optimize(MPI_Comm comm,const MeshPartition& mesh,const Options& o) {
    validate(o);
    int size=0; if(MPI_Comm_size(comm,&size)!=MPI_SUCCESS||size!=1||mesh.ranks!=1||
        mesh.owned_nodes!=mesh.nodes.size()||mesh.topological_dimension!=3||
        mesh.general3d||mesh.reference_projection||mesh.cells.empty())
        throw std::invalid_argument("Static meshopt v1 requires a complete serial Tet4 mesh");
    auto original=coordinates(mesh),x=original;
    Result result;result.before=quality(mesh,x);result.after=result.before;
    Point low=x.front(),high=low;
    for(const auto& p:x)for(int c=0;c<3;++c){low[c]=std::min(low[c],p[c]);high[c]=std::max(high[c],p[c]);}
    double scale=0;for(int c=0;c<3;++c)scale=std::max(scale,high[c]-low[c]);
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("Invalid mesh scale");
    for(auto& p:x)for(int c=0;c<3;++c)p[c]=(p[c]-low[c])/scale;
    const auto initial=x;const auto q0=quality(mesh,x);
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
    for(const auto& cell:mesh.cells) {
        const auto g=tet4_geometry(local(cell,x));volumes.push_back(g.volume);
        if(!is_graph) {
            // MMPDE variant targets uniform volume; the static hyperelastic
            // target preserves the initial local size distribution.
            const auto t=target(o.method==Method::mmpde?q0.volume/mesh.cells.size():g.volume);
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
                const auto k=graph(local(cell,x),w,o);State zero{};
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
        if(o.method==Method::hyperelastic) {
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
        const auto solved=system.solve(o.solver,pack(x),fixed,prescribed,assemble,phases);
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
