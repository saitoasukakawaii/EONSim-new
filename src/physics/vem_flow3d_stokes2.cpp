#include "eonsim/vem_flow3d_stokes2.hpp"
#include "eonsim/vem_flow3d_transport2.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
void need(bool ok,const char* why) { if(!ok) throw std::runtime_error(why); }

template<class F> void local_phase(MPI_Comm comm,F work) {
    std::string reason;
    int failed=0;
    try { work(); }
    catch(const std::exception& e) { failed=1; reason=e.what(); }
    catch(...) { failed=1; }
    need(MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm)==MPI_SUCCESS,
         "Quadratic Stokes status exchange failed");
    if(failed) throw std::runtime_error(reason.empty()?"Quadratic Stokes failed on a peer":reason);
}

template<std::size_t N> void sum(MPI_Comm comm,double (&values)[N]) {
    need(MPI_Allreduce(MPI_IN_PLACE,values,N,MPI_DOUBLE,MPI_SUM,comm)==MPI_SUCCESS,
         "Quadratic Stokes reduction failed");
    for(double a:values) need(std::isfinite(a),"Nonfinite quadratic Stokes diagnostic");
}

Point field(const Field& f,Point x) {
    const auto y=f?f(x,0):Point{};
    for(double a:y) need(std::isfinite(a),"Nonfinite quadratic Stokes data");
    return y;
}

Point scaled(Point x,const QuadraticProjection& p) {
    need(p.h>0,"Invalid quadratic projection");
    for(int d=0;d<3;++d) x[d]=(x[d]-p.center[d])/p.h;
    return x;
}

double linear(const std::array<double,4>& a,Point x) {
    return std::inner_product(x.begin(),x.end(),a.begin()+1,a[0]);
}

double row(const Vector& matrix,std::size_t i,const Vector& u) {
    return std::inner_product(u.begin(),u.end(),matrix.begin()+i*u.size(),0.);
}

using Edge=std::pair<int,int>;
Face key(Face f) { std::sort(f.begin(),f.end()); return f; }
struct Side { Face loop; int id,owner; bool shared=false; };
struct Topology {
    std::map<Face,Side> sides;
    std::map<Edge,int> midpoints;
    std::vector<int> base;
    int pressures=0;
};

// Faces are keyed by their vertex set but must agree on the cyclic order.
// A face-center ID is also an endpoint for its radial P2 midpoint IDs.
Topology topology(const Mesh& mesh) {
    const auto limit=std::numeric_limits<int>::max()/5;
    need(!mesh.vertices.empty()&&!mesh.cells.empty()&&mesh.vertices.size()<std::size_t(limit)
         &&mesh.cells.size()<std::size_t(limit),"Invalid quadratic mesh size");
    Topology t;
    int nodes=int(mesh.vertices.size());
    std::vector<bool> used(nodes);
    std::vector<Face> graph(mesh.cells.size());
    for(int e=0;e<int(mesh.cells.size());++e) for(auto f:mesh.cells[e]) {
        need(f.size()>=3,"Short face");
        for(int a:f) {
            need(a>=0&&a<int(used.size()),"Invalid vertex ID");
            used[a]=true;
        }
        auto k=key(f);
        need(std::adjacent_find(k.begin(),k.end())==k.end(),"Repeated vertex");
        auto [it,added]=t.sides.try_emplace(k,Side{f,nodes,e});
        if(added) { need(++nodes<limit,"Too many faces"); continue; }
        auto& side=it->second;
        std::rotate(f.begin(),std::find(f.begin(),f.end(),side.loop[0]),f.end());
        if(f!=side.loop) std::reverse(f.begin()+1,f.end());
        need(f==side.loop&&side.owner!=e&&!side.shared,"Incompatible shared face");
        side.shared=true;
        graph[e].push_back(side.owner);
        graph[side.owner].push_back(e);
    }
    need(std::all_of(used.begin(),used.end(),[](bool b){return b;}),"Unused vertex");
    std::vector<bool> seen(graph.size());
    Face queue{0};
    seen[0]=true;
    for(std::size_t k=0;k<queue.size();++k) for(int e:graph[queue[k]])
        if(!seen[e]) { seen[e]=true; queue.push_back(e); }
    need(queue.size()==graph.size(),"Disconnected quadratic mesh");

    std::vector<bool> fixed(nodes);
    std::map<Edge,int> exterior;
    for(const auto& item:t.sides) {
        const auto& s=item.second;
        int prev=s.loop.back();
        for(int i:s.loop) {
            const Edge edge=std::minmax(prev,i),radius=std::minmax(i,s.id);
            if(!s.shared) {
                fixed[i]=fixed[s.id]=true;
                ++exterior[edge];
            }
            for(Edge k:{edge,radius}) {
                auto [it,added]=t.midpoints.emplace(k,nodes);
                if(added) { need(++nodes<limit,"Too many quadratic nodes"); fixed.push_back(false); }
                if(!s.shared) fixed[it->second]=true;
            }
            prev=i;
        }
    }
    need(!exterior.empty()&&std::all_of(exterior.begin(),exterior.end(),
         [](const auto& pair){return pair.second==2;}),"Nonmanifold quadratic boundary");
    t.base.resize(nodes,-1);
    for(int j=0;j<nodes;++j) if(!fixed[j]) { t.base[j]=t.pressures; t.pressures+=3; }
    return t;
}

struct Cell {
    int id=0,pressure=-1;
    Quadratic q;
    std::optional<Transport2> transport;
    Face ids,slot;
    Vector lifting,load;
    Point apex;
    std::vector<std::array<int,3>> triangles;
};
struct System {
    int n=0;
    std::vector<Cell> cells;
    Face requested,sign;
    std::vector<Term> rhs,scale;
};

System prepare(const Problem& p,int rank,int size) {
    need(p.steps==1&&p.dt==0&&!p.motion&&!p.initial&&!p.wall&&!p.wall_load&&
         !p.vessel&&!p.pressure_robust&&!p.rotational&&!p.energy_balanced_ale,
         "Quadratic VEM requires fixed steady flow without ALE or reconstruction");
    need(p.viscosity>0&&std::isfinite(p.viscosity)&&p.density>0&&std::isfinite(p.density)&&
         p.linear_tolerance>0&&p.linear_tolerance<p.tolerance&&std::isfinite(p.tolerance),
         "Invalid quadratic Stokes material or tolerance");
    const auto& mesh=p.mesh;
    const auto t=topology(mesh);
    System s;
    s.n=t.pressures+int(mesh.cells.size())-1;
    s.sign.resize(t.sides.size());
    auto request=[&](int id,double rhs,double scale) {
        need(s.requested.size()<std::size_t(std::numeric_limits<int>::max()),"Too many local slots");
        s.rhs.push_back({id,rhs});
        s.scale.push_back({id,scale});
        s.requested.push_back(id);
        return int(s.requested.size())-1;
    };
    for(int e=rank;e<int(mesh.cells.size());e+=size) {
        Cell c;
        c.id=e;
        std::map<int,int> index;
        std::vector<Face> faces;
        std::vector<Point> vertices;
        for(const auto& f:mesh.cells[e]) {
            Face ring;
            for(int j:f) {
                const auto [it,fresh]=index.emplace(j,int(index.size()));
                if(fresh) { c.ids.push_back(j); vertices.push_back(mesh.vertices[j]); }
                ring.push_back(it->second);
            }
            faces.push_back(std::move(ring));
        }
        auto a=element(vertices,faces);
        c.q=quadratic(a);
        const auto& q=c.q;
        std::size_t offset=0;
        for(const auto& f:mesh.cells[e]) {
            const auto& side=t.sides.at(key(f));
            c.ids.push_back(side.id);
            if(side.shared) for(std::size_t j=0;j<f.size();++j) {
                const auto tri=a.triangles[offset+j];
                int u=c.ids[tri[0]],v=c.ids[tri[1]];
                auto& sign=s.sign[side.id-mesh.vertices.size()];
                if(u==side.loop[0]&&v==side.loop[1]) ++sign;
                if(v==side.loop[0]&&u==side.loop[1]) --sign;
            }
            offset+=f.size();
        }
        if(p.convection) c.transport=transport2(a);
        c.apex=a.kernel_point;
        c.triangles=std::move(a.triangles);
        for(auto [i,j]:q.edges) c.ids.push_back(t.midpoints.at(std::minmax(c.ids[i],c.ids[j])));
        c.lifting.resize(q.nv);
        c.load.resize(q.nv);
        c.slot.resize(q.nv,-1);
        if(p.force && c.transport) {
            c.load=c.transport->load(q,[&](Point x){return field(p.force,x);});
        } else if(p.force) {
            const auto force=field(p.force,q.center);
            for(std::size_t i=0;i<q.nv;++i) for(int d=0;d<3;++d)
                c.load[i]+=q.volume*q.mean[d*q.nv+i]*force[d];
        }
        for(std::size_t k=0;k<c.ids.size();++k) if(t.base[c.ids[k]]<0) {
            const auto u=field(p.boundary,q.nodes[k]);
            for(int d=0;d<3;++d) c.lifting[3*k+d]=u[d];
        }
        const auto lift=q.apply(c.lifting);
        double schur=0;
        for(std::size_t k=0;k<c.ids.size();++k) {
            const int base=t.base[c.ids[k]];
            if(base<0) continue;
            for(int d=0;d<3;++d) {
                const std::size_t i=3*k+d;
                const double scale=p.viscosity*q.h;
                c.slot[i]=request(base+d,c.load[i]-p.viscosity*lift[i],scale);
                schur+=q.B[i]*q.B[i]/scale;
            }
        }
        // The three linear divergence equations set the interior velocity
        // moments to zero exactly. Their pressure multipliers are local.
        if(e>0) c.pressure=request(t.pressures+e-1,row(q.B,0,c.lifting),schur);
        s.cells.push_back(std::move(c));
    }
    return s;
}

Vector trace(const Cell& c,const Vector& x,bool boundary) {
    Vector u=boundary?c.lifting:Vector(c.q.nv);
    for(std::size_t i=0;i<u.size();++i) if(c.slot[i]>=0) u[i]=x[c.slot[i]];
    return u;
}

std::vector<Term> action(const System& s,const Problem& p,const Vector& x,
                         const Vector* linearization=nullptr) {
    std::vector<Term> y;
    y.reserve(x.size());
    for(const auto& c:s.cells) {
        const auto u=trace(c,x,false);
        auto k=c.q.apply(u);
        for(double& a:k) a*=p.viscosity;
        if(linearization) {
            const auto base=trace(c,*linearization,true);
            const auto a=c.transport->advect(c.q,base,u);
            const auto b=c.transport->advect(c.q,u,base);
            for(std::size_t i=0;i<k.size();++i) k[i]+=p.density*(a[i]+b[i]);
        }
        const double pressure=c.pressure<0?0:x[c.pressure];
        for(std::size_t i=0;i<u.size();++i) if(c.slot[i]>=0)
            y.push_back({s.requested[c.slot[i]],k[i]-c.q.B[i]*pressure});
        if(c.pressure>=0) y.push_back({s.requested[c.pressure],-row(c.q.B,0,u)});
    }
    return y;
}

} // namespace

Point QuadraticProjection::velocity_at(Point x) const {
    const auto [a,b,c]=scaled(x,*this);
    const double m[]={1,a,b,c,a*a,a*b,a*c,b*b,b*c,c*c};
    Point y{};
    for(int i=0;i<3;++i) y[i]=std::inner_product(m,m+10,velocity.begin()+10*i,0.);
    return y;
}
double QuadraticProjection::pressure_at(Point x) const { return linear(pressure,scaled(x,*this)); }
double QuadraticProjection::divergence_at(Point x) const { return linear(divergence,scaled(x,*this)); }

namespace {
// Exact kinetic energy of the projected vector polynomial. On a tetrahedron
// u=sum_ij Cij lambda_i lambda_j. Fourth barycentric moments are the product
// of the factorials of repeated indices times the tetrahedron volume / 840.
double projected_norm2(const Cell& c,const QuadraticProjection& p) {
    double total=0;
    for(const auto& tri:c.triangles) {
        Point x[4]={c.apex},r[3]{},values[4],coef[4][4];
        for(int i=0;i<3;++i) {
            x[i+1]=c.q.nodes[tri[i]];
            for(int j=0;j<3;++j) r[i][j]=x[i+1][j]-c.apex[j];
        }
        const auto& a=r[0]; const auto& b=r[1]; const auto& d=r[2];
        const double det=a[0]*(b[1]*d[2]-b[2]*d[1])+a[1]*(b[2]*d[0]-b[0]*d[2])
                         +a[2]*(b[0]*d[1]-b[1]*d[0]);
        for(int i=0;i<4;++i) {
            coef[i][i]=values[i]=p.velocity_at(x[i]);
            for(int j=0;j<i;++j) {
                Point mid;
                for(int k=0;k<3;++k) mid[k]=.5*(x[i][k]+x[j][k]);
                const auto v=p.velocity_at(mid);
                for(int k=0;k<3;++k)
                    coef[j][i][k]=coef[i][j][k]=2*v[k]-.5*(values[i][k]+values[j][k]);
            }
        }
        double integral=0;
        for(int i=0;i<4;++i) for(int j=0;j<4;++j)
            for(int k=0;k<4;++k) for(int l=0;l<4;++l) {
                const int w=(1+(j==i))*(1+(k==i)+(k==j))*(1+(l==i)+(l==j)+(l==k));
                integral+=w*std::inner_product(coef[i][j].begin(),coef[i][j].end(),coef[k][l].begin(),0.);
            }
        total+=det*integral/(6*840);
    }
    return total;
}

QuadraticResult recover(MPI_Comm comm,const Problem& problem,const System& system,
                        const Update& update,int actions) {
    QuadraticResult result;
    const auto& x=update.values;
    double sums[2]{}; // volume, integral of the pinned pressure
    for(const auto& c:system.cells) {
        sums[0]+=c.q.volume;
        if(c.pressure>=0) sums[1]+=x[c.pressure]*c.q.volume;
    }
    sum(comm,sums);
    const double shift=sums[1]/sums[0];
    std::vector<Term> free_rows;
    double data[8]{}; // local residual^2, div^2, kinetic, viscous, load, boundary, pressure, transport
    local_phase(comm,[&] {
        for(const auto& c:system.cells) {
            const auto& q=c.q;
            const auto u=trace(c,x,true),k=q.apply(u);
            Vector convection(q.nv);
            if(c.transport) {
                convection=c.transport->advect(q,u,u);
                for(double& value:convection) value*=problem.density;
            }
            QuadraticProjection p;
            p.center=q.center;
            p.h=q.h;
            p.pressure[0]=(c.pressure<0?0:x[c.pressure])-shift;
            for(int d=0;d<3;++d) {
                const auto j=q.nv-3+d;
                p.pressure[1+d]=(problem.viscosity*k[j]+convection[j]-c.load[j])*q.h/q.volume;
            }
            for(int i=0;i<30;++i) p.velocity[i]=row(q.projection,i,u);
            // All three nonconstant moments are identically zero by local
            // elimination. The constant mode is Gram-orthogonal to them.
            for(int i=0;i<4;++i) {
                const double b=row(q.B,i,u);
                need(!i||b==0,"Nonzero eliminated divergence moment");
                if(!i) p.divergence[0]=b/q.volume;
                data[0]+=b*b;
                data[6]-=b*p.pressure[i];
            }
            data[1]+=q.volume*p.divergence[0]*p.divergence[0];
            data[2]+=.5*problem.density*projected_norm2(c,p);
            // Re-evaluate every unconstrained momentum row, including the
            // three eliminated interior rows, with the recovered pressure.
            for(std::size_t i=0;i<q.nv;++i) {
                double r=problem.viscosity*k[i]+convection[i]-c.load[i];
                for(int j=0;j<4;++j) r-=p.pressure[j]*q.B[j*q.nv+i];
                if(c.slot[i]>=0) free_rows.push_back({system.requested[c.slot[i]],r});
                else if(i>=q.nv-3) data[0]+=r*r;
                else data[5]+=u[i]*r;
                data[3]+=problem.viscosity*k[i]*u[i];
                data[4]+=c.load[i]*u[i];
                data[7]+=convection[i]*u[i];
            }
            CellState a{};
            a.id=c.id;
            a.ids=c.ids;
            a.positions=q.nodes;
            a.volume=q.volume;
            a.center=q.center;
            a.static_pressure=a.pressure=p.pressure[0];
            a.divergence=p.divergence[0];
            for(std::size_t i=0;i<a.ids.size();++i) a.velocity.push_back({u[3*i],u[3*i+1],u[3*i+2]});
            for(int d=0;d<3;++d) {
                a.mean_velocity[d]=row(q.mean,d,u);
                for(int j=0;j<3;++j) a.velocity_slope[d][j]=p.velocity[d*10+j+1]/q.h;
            }
            result.local.push_back(std::move(a));
            result.projections.push_back(p);
        }
    });
    sum(comm,data);
    Step step;
    step.volume=sums[0];
    step.residual=std::hypot(assembled_norm(comm,system.n,free_rows),std::sqrt(data[0]));
    step.divergence_l2=std::sqrt(data[1]);
    need(step.residual<=problem.tolerance&&step.divergence_l2<=problem.tolerance,
         "Quadratic VEM full residual or continuity exceeded tolerance");
    step.iterations=update.iterations?1:0;
    step.krylov_iterations=update.iterations;
    step.jacobian_actions=actions;
    step.kinetic_energy=data[2];
    step.viscous_dissipation=data[3];
    step.body_power=data[4];
    step.prescribed_power=data[5];
    step.pressure_power=data[6];
    step.convective_power=data[7];
    step.energy_residual=data[3]+data[6]+data[7]-data[4]-data[5];
    result.history.push_back(step);
    return result;
}

System setup(MPI_Comm comm,const Problem& p,bool nonlinear) {
    int rank=0,size=1;
    need(MPI_Comm_rank(comm,&rank)==MPI_SUCCESS&&MPI_Comm_size(comm,&size)==MPI_SUCCESS,
         "Invalid Stokes communicator");
    System s;
    local_phase(comm,[&] {
        need(p.convection==nonlinear && (!nonlinear || p.max_iterations>0),
             "Incompatible quadratic solver and convection or iteration settings");
        s=prepare(p,rank,size);
    });
    need(MPI_Allreduce(MPI_IN_PLACE,s.sign.data(),int(s.sign.size()),MPI_INT,MPI_SUM,comm)==MPI_SUCCESS,
         "Quadratic face orientation exchange failed");
    need(std::all_of(s.sign.begin(),s.sign.end(),[](int i){return i==0;}),
         "Inconsistent orientation on a shared face");
    double net[1]{};
    for(const auto& c:s.cells) net[0]+=row(c.q.B,0,c.lifting);
    sum(comm,net);
    need(std::abs(net[0])<=p.tolerance,"Incompatible prescribed boundary flux");
    return s;
}

struct Defect {
    std::vector<Term> rhs;
    double residual=0,divergence=0;
    double norm() const {return std::hypot(residual,divergence);}
};

Defect defect(MPI_Comm comm,const System& s,const Problem& p,const Vector& x) {
    Defect d;
    double flux[2]{}; // dropped constraint, integrated squared divergence
    local_phase(comm,[&] {
        d.rhs=s.rhs;
        // s.rhs includes the known viscous and continuity lifting. The
        // full trace, including prescribed values, enters convection.
        for(const auto& a:action(s,p,x)) d.rhs.push_back({a.row,-a.value});
        for(const auto& c:s.cells) {
            const auto u=trace(c,x,true);
            const auto transport=c.transport->advect(c.q,u,u);
            for(std::size_t i=0;i<u.size();++i) if(c.slot[i]>=0)
                d.rhs.push_back({s.requested[c.slot[i]],-p.density*transport[i]});
            const auto b=row(c.q.B,0,u);
            if(c.pressure<0) flux[0]=b;
            flux[1]+=b*b/c.q.volume;
        }
    });
    sum(comm,flux);
    d.residual=std::hypot(assembled_norm(comm,s.n,d.rhs),flux[0]);
    d.divergence=std::sqrt(flux[1]);
    need(std::isfinite(d.norm()),"Nonfinite quadratic Navier-Stokes residual");
    return d;
}
} // namespace

QuadraticResult solve_quadratic_stokes(MPI_Comm comm,const Problem& p) {
    const auto s=setup(comm,p,false);
    int actions=0;
    const Action apply=[&](const Vector& x) { ++actions; return action(s,p,x); };
    const auto update=matrix_free_solve(comm,s.n,apply,s.rhs,s.requested,s.scale,p.linear_tolerance);
    return recover(comm,p,s,update,actions);
}

QuadraticResult solve_quadratic_navier_stokes(MPI_Comm comm,const Problem& p) {
    const auto s=setup(comm,p,true);
    Update update{};
    update.values.resize(s.requested.size());
    auto current=defect(comm,s,p,update.values);
    int actions=0,iterations=0;
    const Action apply=[&](const Vector& v) {
        ++actions;
        return action(s,p,v,&update.values);
    };
    while(current.residual>p.tolerance || current.divergence>p.tolerance) {
        need(iterations<p.max_iterations && s.n>0,"Quadratic Navier-Stokes Newton limit");
        const auto dx=matrix_free_solve(comm,s.n,apply,current.rhs,s.requested,s.scale,p.linear_tolerance);
        update.iterations+=dx.iterations;
        bool accepted=false;
        for(double alpha=1;alpha>=1./1024;alpha*=.5) {
            Vector trial=update.values;
            for(std::size_t j=0;j<trial.size();++j) trial[j]+=alpha*dx.values[j];
            auto next=defect(comm,s,p,trial);
            if(next.norm()>=current.norm()) continue;
            current=std::move(next);
            update.values.swap(trial);
            accepted=true;
            break;
        }
        need(accepted,"Quadratic Navier-Stokes line search failed");
        ++iterations;
    }
    auto result=recover(comm,p,s,update,actions);
    result.history.front().iterations=iterations;
    return result;
}
} // namespace eonsim::flow3d
