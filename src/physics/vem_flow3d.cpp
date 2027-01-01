#include "eonsim/vem_flow3d_detail.hpp"
#include "eonsim/vem_flow3d.hpp"
#include "eonsim/vem_flow3d_reconstruction.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
using Values=std::map<int,double>; // owned cell support, including halo slots
using Scatter=std::vector<std::vector<Term>>;
void need(bool ok,const char* why) { if(!ok) throw std::runtime_error(why); }

void reduce(MPI_Comm comm,double* x,int n,MPI_Op op) {
    need(MPI_Allreduce(MPI_IN_PLACE,x,n,MPI_DOUBLE,op,comm)==MPI_SUCCESS,"Flow reduction failed");
}
// Fail before any rank enters the next collective, including ranks with no cells.
template<class F> void local_phase(MPI_Comm comm,F work) {
    std::string error;
    try { work(); } catch(const std::exception& e) { error=e.what(); }
    double failed=!error.empty();
    reduce(comm,&failed,1,MPI_MAX);
    if(failed) throw std::runtime_error(error.empty()?"VEM failure on another rank":error);
}
Point field(const Field& f,Point x,double time) {
    const auto v=f?f(x,time):Point{};
    for(double a:v) need(std::isfinite(a),"Non-finite prescribed field");
    return v;
}
double dot(const Vector& x,const Vector& y) {
    return std::inner_product(x.begin(),x.end(),y.begin(),0.);
}
Point difference(Point x,Point y) {
    return {x[0]-y[0],x[1]-y[1],x[2]-y[2]};
}
Point cross(Point x,Point y) {
    return {x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]};
}

// A closed fan with linearly moving vertices has a cubic signed volume.
// Recover it from endpoint volumes and their exact surface flux derivatives.
// A positive endpoint pair and exact swept volume alone miss a half-turn
// collapse. This guard checks total cell volume, not local self-intersection.
void check_ale_path(const Element& old,const Element& now) {
    need(old.triangles==now.triangles,"Inverted ALE cell");
    const auto& x=old.nodes;
    const auto& y=now.nodes;
    const long double scale=std::max(old.volume,now.volume);
    const long double v0=old.volume/scale,v1=now.volume/scale;
    long double d0=0,d1=0;
    for(auto [a,b,c]:old.triangles) {
        const auto n0=cross(difference(x[b],x[a]),difference(x[c],x[a]));
        const auto n1=cross(difference(y[b],y[a]),difference(y[c],y[a]));
        // A rigid translation contributes zero flux on the closed surface.
        for(int i:{a,b,c}) for(int j=0;j<3;++j) {
            const long double w=((static_cast<long double>(y[i][j])-y[0][j])
                               -(static_cast<long double>(x[i][j])-x[0][j]))/(6*scale);
            d0+=w*n0[j];
            d1+=w*n1[j];
        }
    }
    const long double c2=3*(v1-v0)-2*d0-d1, c3=d0+d1-2*(v1-v0);
    const long double A=3*c3,B=2*c2,D=B*B-4*A*d0;
    need(std::isfinite(D)&&v0>0&&v1>0,"Invalid ALE volume polynomial");
    if(D<=0) return; // monotone, including constant and linear polynomials
    // The derivative root with positive slope is the only local minimum.
    // Rationalize its numerator to avoid cancellation when B>0.
    if(A==0 && B<=0) return;
    const long double t=B>0 ? -2*d0/(B+std::sqrt(D)) : (std::sqrt(D)-B)/(2*A);
    if(t>0 && t<1) {
        const auto minimum=v0+t*(d0+t*(c2+t*c3));
        need(minimum>256*std::numeric_limits<double>::epsilon()*
             (1+std::abs(d0)+std::abs(c2)+std::abs(c3)),"Collapsed ALE cell within time step");
    }
}

} // namespace

// Integrated flux for a linearly moving triangle. Its vector area is
// quadratic in time, so Simpson integration is exact even on a warped fan.
double detail::swept(const Element& old,const Element& now) {
    check_ale_path(old,now);
    double total=0;
    for(auto [a,b,c]:now.triangles) {
        const auto& x=old.nodes;
        const auto& y=now.nodes;
        const auto u=difference(x[b],x[a]),v=difference(x[c],x[a]);
        const auto s=difference(y[b],y[a]),t=difference(y[c],y[a]);
        const auto n0=cross(u,v),n1=cross(s,t),n2=cross(u,t),n3=cross(s,v);
        for(int j:{a,b,c}) for(int d=0;d<3;++d)
            total+=(y[j][d]-x[j][d])*(2*n0[d]+2*n1[d]+n2[d]+n3[d])/36;
    }
    return total;
}

namespace {
struct Cell {
    int id,pressure;
    std::vector<int> ids;
    std::vector<Point> ref;
    std::vector<Face> faces;
    std::vector<Vector> extension; // axes interleaved at reference vertices
    Scatter scatter; // virtual work map from local rows to global independent rows
    Element old;
    Vector old_velocity;
    std::optional<Reconstruction> lifting; // cached only for static geometries
    Vector fixed_load; // refreshed once per time, independent of Newton state
};
struct Space {
    int rank=0,n=0,nw=0,wall0=0;
    std::vector<Cell> cells;
    Values x;
    Vector displacement,velocity;
    std::vector<int> requested;
    std::vector<int> face_sign; // one-time orientation check across cell owners
};
Face key(Face f) {
    std::sort(f.begin(),f.end());
    return f;
}
bool same_cycle(const Face& a,Face b) {
    std::rotate(b.begin(),std::find(b.begin(),b.end(),a.front()),b.end());
    if(a==b) return true;
    std::reverse(b.begin()+1,b.end());
    return a==b;
}

Element geometry(const Problem& p,const Cell& c,const Vector& displacement,double time) {
    auto vertices=c.ref;
    for(std::size_t i=0;i<vertices.size();++i) {
        if(p.motion) vertices[i]=field(p.motion,vertices[i],time);
        if(!displacement.empty()) for(int d=0;d<3;++d)
            vertices[i][d]+=dot(c.extension[3*i+d],displacement);
    }
    auto a=element(vertices,c.faces);
    // Convert the full-gradient consistent block to 2 epsilon : epsilon
    // exactly once per geometry. Reuse it unmodified on a fixed mesh.
    const int n=int(a.B.size());
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
        double transpose=0;
        for(int k=0;k<3;++k) for(int d=0;d<3;++d)
            transpose+=a.gradient[(3*k+d)*n+i]*a.gradient[(3*d+k)*n+j];
        a.stiffness[i*n+j]+=a.volume*transpose;
    }
    return a;
}

Space prepare(MPI_Comm comm,const Problem& p) {
    Space s;
    int ranks=1;
    need(MPI_Comm_rank(comm,&s.rank)==MPI_SUCCESS && MPI_Comm_size(comm,&ranks)==MPI_SUCCESS,
         "Invalid flow communicator");
    const auto& m=p.mesh;
    const int limit=std::numeric_limits<int>::max()/12;
    need(!m.cells.empty() && !m.vertices.empty() && m.cells.size()<std::size_t(limit)
         && m.vertices.size()<std::size_t(limit),"Invalid mesh size");
    need(std::isfinite(p.density) && p.density>0 && std::isfinite(p.viscosity) && p.viscosity>0
         && p.dt>=0 && std::isfinite(p.dt*p.steps) && p.steps>0 && (p.dt>0 || p.steps==1)
         && p.max_iterations>0 && p.tolerance>0 && std::isfinite(p.tolerance)
         && p.linear_tolerance>0 && p.linear_tolerance<p.tolerance,"Invalid flow parameters");
    need(p.backflow==0&&!p.outlet&&!p.bdf2&&p.step_sizes.empty(),"Outlet and time schedules require quadratic transient flow");
    need(!p.rotational || (p.pressure_robust && p.convection),
         "Rotational form requires Navier-Stokes with pressure-robust loads");
    need(!p.energy_balanced_ale || (p.rotational && p.dt>0 && (p.motion || p.wall || p.vessel)),
         "Balanced ALE requires transient rotational flow and a moving-mesh model");
    need(!(p.wall && p.vessel),"Choose a single wall model");
    if(p.wall) {
        s.nw=p.wall->size;
        need(p.dt>0 && !p.motion && !p.boundary && !p.initial && s.nw>0 && s.nw<limit &&
             p.wall->mass.size()==std::size_t(s.nw)*s.nw &&
             p.wall->stiffness.size()==p.wall->mass.size(),"Invalid membrane or conflicting boundary data");
    } else if(p.vessel) {
        const auto& v=*p.vessel;
        need(p.dt>0 && !p.motion && !p.initial && v.size==48 && v.radius>0 && v.length>0,
             "Invalid vessel or conflicting ALE and initial data");
        s.nw=v.size;
    }
    if(s.nw) {
        s.displacement.assign(s.nw,0);
        s.velocity.assign(s.nw,0);
    } else need(!p.wall_load,"Missing structural wall");

    struct Side { Face loop; int first,second,id; };
    std::map<Face,Side> sides;
    const int nv=static_cast<int>(m.vertices.size()),nc=static_cast<int>(m.cells.size());
    std::vector<bool> used(nv);
    std::vector<std::vector<int>> graph(nc);
    for(int e=0;e<nc;++e) for(const auto& f:m.cells[e]) {
        need(f.size()>=3 && sides.size()<std::size_t(limit),"Invalid face");
        for(int j:f) { need(j>=0 && j<nv,"Invalid vertex"); used[j]=true; }
        auto k=key(f);
        need(std::adjacent_find(k.begin(),k.end())==k.end(),"Repeated face vertex");
        auto [it,fresh]=sides.try_emplace(k,Side{f,e,-1,nv+int(sides.size())});
        if(!fresh) {
            auto& side=it->second;
            need(side.first!=e && side.second<0 && same_cycle(side.loop,f),"Nonconforming shared face");
            side.second=e;
            graph[e].push_back(side.first);
            graph[side.first].push_back(e);
        }
    }
    need(std::find(used.begin(),used.end(),false)==used.end(),"Unused flow mesh vertex");
    std::set<int> component{0};
    std::vector<int> queue{0};
    for(std::size_t i=0;i<queue.size();++i) for(int j:graph[queue[i]])
        if(component.insert(j).second) queue.push_back(j);
    need(int(component.size())==nc,"Disconnected flow mesh");
    std::set<int> boundary,interface_nodes;
    std::map<std::pair<int,int>,int> boundary_edges;
    for(const auto& item:sides) {
        const auto& f=item.second;
        if(f.second>=0) continue;
        boundary.insert(f.loop.begin(),f.loop.end());
        boundary.insert(f.id);
        int previous=f.loop.back();
        for(int j:f.loop) {
            ++boundary_edges[std::minmax(previous,j)];
            previous=j;
        }
        if(p.vessel) {
            const auto& v=*p.vessel;
            const auto cap=[&](double z) {
                return std::all_of(f.loop.begin(),f.loop.end(),[&](int j){return m.vertices[j][2]==z;});
            };
            if(cap(0) || cap(v.length)) continue;
            for(int j:f.loop) {
                const auto a=m.vertices[j];
                need(std::abs(std::hypot(a[0],a[1])-v.radius)<=1e-11*v.radius,
                     "Vessel side vertices must be on the reference lumen");
                interface_nodes.insert(j);
            }
            interface_nodes.insert(f.id);
            continue;
        }
        if(!p.wall) continue;
        bool valid=false;
        for(int d=0;d<3;++d) for(int b:{0,1}) {
            if(!std::all_of(f.loop.begin(),f.loop.end(),[&](int j){return m.vertices[j][d]==b;})) continue;
            valid=true;
            if(d==2 && b==1) {
                interface_nodes.insert(f.loop.begin(),f.loop.end());
                interface_nodes.insert(f.id);
            }
        }
        need(valid,"Membrane requires a unit box with planar exterior faces");
    }
    need(!boundary_edges.empty() && std::all_of(boundary_edges.begin(),boundary_edges.end(),
         [](const auto& e){return e.second==2;}),"Open or nonmanifold mesh boundary");
    std::vector<int> base(nv+sides.size(),-1);
    for(int j=0;j<int(base.size());++j)
        if(!boundary.count(j)) { base[j]=s.n; s.n+=3; }
    const int p0=s.n;
    // A deformable wall does work against a pressure constant. Never remove
    // the mean or discard continuity in this case.
    s.n+=nc-(s.nw?0:1);
    s.wall0=s.n;
    bool movable=false;
    if(p.vessel) {
        for(int j=0;j<nv;++j) {
            const auto& a=m.vertices[j];
            need(a[2]>=0 && a[2]<=p.vessel->length &&
                 std::hypot(a[0],a[1])<=p.vessel->radius*(1+1e-11),"Vertex outside reference lumen");
            if(interface_nodes.count(j) && a[2]>0 && a[2]<p.vessel->length) movable=true;
        }
        need(movable,"Vessel needs an interior axial ring");
    }
    if(p.wall) {
        for(int j=0;j<nv;++j) {
            const auto& a=m.vertices[j];
            for(double y:a) need(y>=0 && y<=1,"Expected unit box");
            if(interface_nodes.count(j) && a[0]>0 && a[0]<1 && a[1]>0 && a[1]<1) movable=true;
        }
        need(movable,"No movable vertices on membrane trace");
    }
    for(int k=0;k<s.nw;++k) s.x[s.n++]=0;
    s.face_sign.resize(sides.size());
    for(int e=s.rank;e<nc;e+=ranks) {
        Cell c{};
        c.id=e;
        c.pressure=(s.nw || e>0) ? p0+e-(s.nw?0:1) : -1;
        if(c.pressure>=0) s.x[c.pressure]=0;
        std::map<int,int> index;
        for(const auto& f:m.cells[e]) {
            Face ring;
            for(int j:f) {
                auto [it,added]=index.emplace(j,int(index.size()));
                if(added) {
                    c.ids.push_back(j);
                    auto a=m.vertices[j];
                    c.ref.push_back(a);
                    if(s.nw) for(int d=0;d<3;++d) {
                        Vector r(s.nw);
                        if(p.wall && d==2) {
                            r=p.wall->basis(a[0],a[1]);
                            for(double& v:r) v*=a[2];
                        }
                        if(p.vessel) {
                            const double radius=std::hypot(a[0],a[1]);
                            if(radius>0) {
                                const double t=radius/p.vessel->radius;
                                r=p.vessel->trace({a[0]/t,a[1]/t,a[2]},d);
                                for(double& v:r) v*=t;
                            }
                        }
                        c.extension.push_back(std::move(r));
                    }
                }
                ring.push_back(it->second);
            }
            c.faces.push_back(std::move(ring));
        }
        for(const auto& f:m.cells[e]) c.ids.push_back(sides.at(key(f)).id);
        c.old=geometry(p,c,s.displacement,0);
        if(!p.motion && !p.wall && !p.vessel && (p.rotational || (p.pressure_robust && p.force)))
            c.lifting=reconstruct(c.old);
        // The two outward fans must traverse the same shared edge in
        // opposite directions, regardless of the winding in the input file.
        std::size_t offset=0;
        for(std::size_t i=0;i<c.faces.size();++i) {
            const int id=c.ids[c.ref.size()+i];
            const auto& ring=m.cells[e][i];
            if(!boundary.count(id)) {
                const auto j=std::min_element(ring.begin(),ring.end())-ring.begin();
                const int other=std::min(ring[(j+1)%ring.size()],ring[(j+ring.size()-1)%ring.size()]);
                for(std::size_t k=0;k<ring.size();++k) {
                    const auto t=c.old.triangles[offset+k];
                    const int a=c.ids[t[0]], b=c.ids[t[1]];
                    if(std::min(a,b)==ring[j] && std::max(a,b)==other)
                        s.face_sign[id-nv]+=(a<b?1:-1);
                }
            }
            offset+=ring.size();
        }
        c.scatter.resize(3*c.ids.size());
        for(std::size_t j=0;j<c.ids.size();++j) {
            const auto initial=field(p.initial,c.old.nodes[j],0);
            const int b=base[c.ids[j]];
            for(int d=0;d<3;++d) {
                c.old_velocity.push_back(initial[d]);
                if(b>=0) {
                    c.scatter[3*j+d].push_back({b+d,1});
                    s.x[b+d]=initial[d];
                }
            }
            if(!interface_nodes.count(c.ids[j])) continue;
            for(int d=0;d<3;++d) {
                Vector r(s.nw);
                if(j<c.ref.size()) r=c.extension[3*j+d];
                else {
                    // The VEM fan center follows the mean of its moving
                    // corners, including the full vector trace on the tube.
                    const auto& face=c.faces[j-c.ref.size()];
                    for(int k:face) for(int a=0;a<s.nw;++a)
                        r[a]+=c.extension[3*k+d][a]/face.size();
                }
                for(int a=0;a<s.nw;++a) if(r[a]!=0)
                    c.scatter[3*j+d].push_back({s.wall0+a,r[a]});
            }
        }
        s.cells.push_back(std::move(c));
    }
    for(auto item:s.x) s.requested.push_back(item.first);
    return s;
}

struct Frame {
    Element op;
    Vector u,relative,momentum,mesh_matrix;
    std::optional<Reconstruction> moving_lifting; // current trial only
    double pressure=0,flux=0,defect=0;
    double energy=0,power=0,viscous=0,jump=0;
    double rotation=0,mesh=0,boundary=0,mass_change=0;
    double swept_power=0,body_power=0;
};

// One trial configuration. The symmetric-gradient correction leaves the
// virtual kernel stabilization unchanged and gives the physical wall stress.
Frame frame(const Cell& c,const Problem& p,const Space& s,const Values& x,
            double time,const Vector& displacement) {
    Frame f;
    f.op=(p.motion || p.wall || p.vessel)?geometry(p,c,displacement,time):c.old;
    auto& a=f.op;
    const int n=int(a.B.size());
    f.u.resize(n);
    f.relative.resize(n);
    f.momentum.resize(n);
    f.pressure=c.pressure<0?0:x.at(c.pressure);
    if(p.motion || p.wall || p.vessel) {
        const double v=detail::swept(c.old,a);
        f.defect=std::abs(a.volume-c.old.volume-v)/std::max(a.volume,c.old.volume);
        need(f.defect<1e-10,"ALE swept volume mismatch");
    }
    for(int j=0;j<n;j+=3) {
        const auto given=c.scatter[j].empty()?field(p.boundary,a.nodes[j/3],time):Point{};
        for(int d=0;d<3;++d) {
            const int i=j+d;
            double u=c.scatter[i].empty()?given[d]:0;
            for(auto t:c.scatter[i]) u+=t.value*x.at(t.row);
            const double w=p.dt?(a.nodes[i/3][d]-c.old.nodes[i/3][d])/p.dt:0;
            f.u[i]=u;
            // Only physical convection changes to curl(u) x u + grad(|u|^2/2).
            // The ALE derivative at fixed reference coordinates still needs -w.grad(u).
            f.relative[i]=((p.convection && !p.rotational)?u:0)-w;
            if(s.nw && c.scatter[i].empty()) {
                need(std::abs(w)<1e-10,"Fixed wall moved");
                if(p.vessel) {
                    const auto& point=c.old.nodes[j/3];
                    if(std::abs(std::hypot(point[0],point[1])-p.vessel->radius)<=1e-11*p.vessel->radius)
                        need(std::abs(u)<1e-10,"Nonzero velocity on clamped vessel rim");
                }
            }
            if(s.nw && !c.scatter[i].empty() && c.scatter[i].front().row>=s.wall0)
                need(std::abs(w-u)<1e-9*(1+std::abs(u)),"Inconsistent moving wall trace");
        }
    }
    const auto force=p.pressure_robust?Point{}:field(p.force,a.center,time);
    // Geometry-dependent forcing must be included in the coupled tangent.
    Vector moving_load;
    if(!c.lifting && (p.rotational || (p.pressure_robust && p.force))) {
        f.moving_lifting=reconstruct(a);
        if(p.force)
            moving_load=f.moving_lifting->load([&](Point y){return field(p.force,y,time);});
        if(!p.rotational) f.moving_lifting.reset();
    }
    const auto& load=c.lifting?c.fixed_load:moving_load;
    const double rate=p.dt?p.density/p.dt:0;
    f.flux=dot(a.B,f.u);
    if(p.dt>0 && (p.motion || p.wall || p.vessel)) {
        const Vector F=swept_mass_flux(c.old,a,p.dt);
        for(int i=0;i<n;++i)
            f.swept_power+=.5*p.density*f.u[i]*std::inner_product(
                f.u.begin(),f.u.end(),F.data()+i*n,0.);
        if(p.energy_balanced_ale)
            f.mesh_matrix=balanced_mesh_transport(c.old,a,p.dt,F);
    }
    if(p.rotational) {
        const auto& lift=c.lifting?*c.lifting:*f.moving_lifting;
        lift.rotate(f.u,f.u,f.momentum);
        f.rotation=p.density*dot(f.u,f.momentum);
        // With p_B=p+rho|u|^2/2, integration by parts leaves this positive
        // surface term. Interior faces cancel, the membrane sees static traction.
        Vector surface(n);
        a.kinetic_flux(f.u,f.u,surface);
        f.boundary=p.density*dot(f.u,surface);
        for(int i=0;i<n;++i) f.momentum[i]+=surface[i];
        if(p.motion || p.wall || p.vessel) {
            Vector transport(n);
            if(p.energy_balanced_ale) {
                for(int i=0;i<n;++i)
                    transport[i]=std::inner_product(f.u.begin(),f.u.end(),f.mesh_matrix.data()+i*n,0.);
            } else a.advect(f.relative,f.u,transport);
            f.mesh=p.density*dot(f.u,transport);
            for(int i=0;i<n;++i) f.momentum[i]+=transport[i];
        }
    } else {
        a.advect(f.relative,f.u,f.momentum);
        if(p.motion || p.wall || p.vessel) {
            Vector minus_w=f.relative,transport(n);
            if(p.convection) for(int i=0;i<n;++i) minus_w[i]-=f.u[i];
            a.advect(minus_w,f.u,transport);
            f.mesh=p.density*dot(f.u,transport);
        }
    }
    f.power=p.density*dot(f.u,f.momentum);
    // For old-mass BE the metric difference acts on the new velocity.
    // Its work is then exactly paired with the symmetric part of B.
    const auto& inertia_mass=p.energy_balanced_ale?c.old.mass:a.mass;
    const auto& metric_velocity=p.energy_balanced_ale?f.u:c.old_velocity;
    for(int i=0;i<n;++i) {
        double v=p.density*f.momentum[i]-f.pressure*a.B[i];
        double body=0;
        if(!load.empty()) body=load[i];
        else for(int d=0;d<3;++d) body+=a.volume*force[d]*a.mean[d*n+i];
        f.body_power+=f.u[i]*body;
        v-=body;
        double Mu=0,viscous=0,inertia=0,change=0;
        for(int j=0;j<n;++j) {
            Mu+=a.mass[i*n+j]*f.u[j];
            if(p.motion || p.wall || p.vessel)
                change+=(a.mass[i*n+j]-c.old.mass[i*n+j])*metric_velocity[j];
            const double stress=p.viscosity*a.stiffness[i*n+j]*f.u[j];
            const double acceleration=rate*inertia_mass[i*n+j]*(f.u[j]-c.old_velocity[j]);
            viscous+=stress;
            inertia+=acceleration;
            v+=stress+acceleration;
        }
        f.energy+=.5*p.density*f.u[i]*Mu;
        f.mass_change+=.5*rate*metric_velocity[i]*change;
        f.viscous+=f.u[i]*viscous;
        f.jump+=.5*(f.u[i]-c.old_velocity[i])*inertia;
        need(std::isfinite(v),"Nonfinite ALE momentum");
        f.momentum[i]=v;
    }
    return f;
}

struct Evaluation {
    std::vector<Frame> frames;
    std::vector<Term> rhs;
    std::vector<Entry> matrix;
    Step diagnostics;
    double mean_pressure=0;
    double merit() const { return std::hypot(diagnostics.residual,diagnostics.divergence_l2); }
};

void column(const Cell& c,int col,const Vector& r,double pressure,std::vector<Entry>& matrix) {
    for(std::size_t i=0;i<c.scatter.size();++i) for(auto t:c.scatter[i])
        matrix.push_back({t.row,col,t.value*r[i]});
    if(c.pressure>=0) matrix.push_back({c.pressure,col,pressure});
}

void transport_action(const Cell& c,const Problem& p,const Frame& f,const Vector& du,
                      Vector& r,Vector& surface,int unit=-1) {
    const auto& a=f.op;
    const int n=int(du.size());
    if(p.rotational) {
        const auto& lift=c.lifting?*c.lifting:*f.moving_lifting;
        lift.tangent(f.u,du,r);
        if(p.energy_balanced_ale) {
            for(int i=0;i<n;++i)
                r[i]+=unit>=0 ? f.mesh_matrix[i*n+unit] :
                    std::inner_product(du.begin(),du.end(),f.mesh_matrix.data()+i*n,0.);
        } else if(p.motion || p.wall || p.vessel) a.advect(f.relative,du,r);
        // d(|u|^2/2) = u.du. The two arguments are symmetric.
        std::fill(surface.begin(),surface.end(),0.);
        a.kinetic_flux(f.u,du,surface);
        for(int i=0;i<n;++i) r[i]+=2*surface[i];
    } else {
        a.advect(f.relative,du,r);
        if(p.convection) a.advect(du,f.u,r);
    }
}

void linearize(const Cell& c,const Problem& p,const Space& s,const Values& x,
               const Frame& f,Evaluation& out) {
    auto& mat=out.matrix;
    const auto& a=f.op;
    const int n=int(f.u.size());
    const double rate=p.dt?p.density/p.dt:0;
    const auto& inertia_mass=p.energy_balanced_ale?c.old.mass:a.mass;
    Vector du(n),r(n),surface(n);
    for(int j=0;j<n;++j) {
        if(c.scatter[j].empty() || c.scatter[j].front().row>=s.wall0) continue;
        const auto J=c.scatter[j].front().row;
        std::fill(r.begin(),r.end(),0);
        du[j]=1;
        transport_action(c,p,f,du,r,surface,j);
        du[j]=0;
        for(int i=0;i<n;++i)
            r[i]=p.density*r[i]+p.viscosity*a.stiffness[i*n+j]+rate*inertia_mass[i*n+j];
        column(c,J,r,-a.B[j],mat);
    }
    if(c.pressure>=0) {
        for(int i=0;i<n;++i) r[i]=-a.B[i];
        column(c,c.pressure,r,0,mat);
    }
    // Difference the complete local ALE residual only in active wall
    // directions. This includes the moving VEM projections, relative
    // convection, boundary kinematics, loads and pressure constraint.
    for(int k=0;k<s.nw;++k) {
        if(std::none_of(c.extension.begin(),c.extension.end(),[k](const auto& b){return b[k]!=0;}))
            continue;
        const int J=s.wall0+k;
        const double delta=std::cbrt(std::numeric_limits<double>::epsilon())*(1+std::abs(x.at(J)));
        auto trial=[&](double increment) {
            auto d=out.diagnostics.wall_displacement;
            auto y=x;
            d[k]+=p.dt*increment;
            y[J]+=increment;
            return frame(c,p,s,y,out.diagnostics.time,d);
        };
        const auto plus=trial(delta),minus=trial(-delta);
        for(int i=0;i<n;++i) r[i]=(plus.momentum[i]-minus.momentum[i])/(2*delta);
        column(c,J,r,(minus.flux-plus.flux)/(2*delta),mat);
    }
}

// d_{n+1}=d_n+dt*v_{n+1}. This is the solid block with respect
// to velocity, including the deformation-dependent material tangent.
Vector solid_action(const Problem& p,const Step& state,const Vector& dw) {
    auto y=p.vessel->mass(dw);
    const auto z=p.vessel->tangent(state.wall_displacement,dw);
    for(std::size_t i=0;i<y.size();++i) y[i]=y[i]/p.dt+p.dt*z[i];
    return y;
}

// Scale free velocities by a lumped diagonal and pressure by the
// cell-wise diagonal Schur approximation. No pressure diagonal is assumed.
std::vector<Term> action_scales(const Problem& p,const Space& s,const Evaluation& state) {
    std::vector<Term> scale;
    for(std::size_t k=0;k<s.cells.size();++k) {
        const auto& c=s.cells[k];
        const auto& a=state.frames[k].op;
        const auto& m=p.energy_balanced_ale?c.old.mass:a.mass;
        const auto n=a.B.size();
        double schur=0;
        for(std::size_t i=0;i<n;++i) {
            const double d=p.viscosity*a.stiffness[i*n+i]+(p.dt?p.density*m[i*n+i]/p.dt:0);
            for(auto t:c.scatter[i]) scale.push_back({t.row,t.value*t.value*d});
            schur+=a.B[i]*a.B[i]/d;
        }
        if(c.pressure>=0) scale.push_back({c.pressure,schur});
    }
    if(s.rank==0 && p.wall) for(int i=0;i<s.nw;++i) {
        const int ii=i*s.nw+i;
        scale.push_back({s.wall0+i,p.wall->mass[ii]/p.dt+p.dt*p.wall->stiffness[ii]});
    }
    if(s.rank==0 && p.vessel) {
        const auto d=p.vessel->diagonal(state.diagnostics.wall_displacement,p.dt);
        for(int j=0;j<s.nw;++j) scale.push_back({s.wall0+j,std::abs(d[j])});
    }
    return scale;
}

// Apply the current Newton derivative on the cell owners. Wall directions
// include both the kinematic constraint and the geometry dependence in
// one centered difference, independent of the number of wall controls.
std::vector<Term> apply_jacobian(const Problem& p,const Space& s,const Evaluation& state,
                                 const Vector& direction) {
    Values v;
    for(std::size_t i=0;i<s.requested.size();++i) v.emplace(s.requested[i],direction[i]);
    Vector dw(s.nw);
    double length=0;
    for(int i=0;i<s.nw;++i) {
        dw[i]=v.at(s.wall0+i);
        length=std::max(length,std::abs(dw[i]));
    }
    std::vector<Term> y;
    const auto& info=state.diagnostics;
    for(std::size_t k=0;k<s.cells.size();++k) {
        const auto& c=s.cells[k];
        const auto& f=state.frames[k];
        const auto& a=f.op;
        const auto& m=p.energy_balanced_ale?c.old.mass:a.mass;
        const auto n=f.u.size();
        Vector du(n),r(n),surface(n);
        for(std::size_t i=0;i<n;++i) for(auto t:c.scatter[i])
            if(t.row<s.wall0) du[i]+=t.value*v.at(t.row);
        transport_action(c,p,f,du,r,surface);
        const double dp=c.pressure>=0?v.at(c.pressure):0;
        double continuity=-dot(a.B,du);
        for(std::size_t i=0;i<n;++i) {
            r[i]=p.density*r[i]-a.B[i]*dp;
            for(std::size_t j=0;j<n;++j)
                r[i]+=(p.viscosity*a.stiffness[i*n+j]+(p.dt?p.density*m[i*n+j]/p.dt:0))*du[j];
        }
        if(length>0) {
            const double step=std::cbrt(std::numeric_limits<double>::epsilon());
            auto trial=[&](double sign) {
                auto x=s.x;
                auto d=info.wall_displacement;
                for(int j=0;j<s.nw;++j) {
                    const double dv=sign*step*(dw[j]/length);
                    x.at(s.wall0+j)+=dv;
                    d[j]+=p.dt*dv;
                }
                return frame(c,p,s,x,info.time,d);
            };
            const auto plus=trial(1),minus=trial(-1);
            for(std::size_t i=0;i<n;++i)
                r[i]+=(plus.momentum[i]-minus.momentum[i])*(length/(2*step));
            continuity+=(minus.flux-plus.flux)*(length/(2*step));
        }
        for(std::size_t i=0;i<n;++i) for(auto t:c.scatter[i]) y.push_back({t.row,t.value*r[i]});
        if(c.pressure>=0) y.push_back({c.pressure,continuity});
    }
    if(s.rank==0 && p.wall) for(int i=0;i<s.nw;++i) {
        double value=0;
        for(int j=0;j<s.nw;++j) {
            const int ij=i*s.nw+j;
            value+=(p.wall->mass[ij]/p.dt+p.dt*p.wall->stiffness[ij])*dw[j];
        }
        y.push_back({s.wall0+i,value});
    }
    if(s.rank==0 && p.vessel) {
        const auto value=solid_action(p,info,dw);
        for(int i=0;i<s.nw;++i) y.push_back({s.wall0+i,value[i]});
    }
    return y;
}

Evaluation evaluate(MPI_Comm comm,const Space& s,const Problem& p,const Values& x,
                    double time) {
    Evaluation out;
    auto& info=out.diagnostics;
    info.time=time;
    info.wall_displacement=s.displacement;
    info.fluid_on_wall.resize(s.nw);
    // Gauge, div^2, volume, pressure, interface power, energy, transport and dissipations.
    // Plus swept, body, prescribed, pressure, wall energy, wall jump and external power.
    double sums[21]{}; // last entry is elastic energy
    local_phase(comm,[&] {
        for(int k=0;k<s.nw;++k) {
            const double v=x.at(s.wall0+k);
            info.wall_velocity.push_back(v);
            info.wall_displacement[k]+=p.dt*v;
        }
        for(const auto& c:s.cells) {
            auto f=frame(c,p,s,x,time,info.wall_displacement);
            if(c.pressure>=0) out.rhs.push_back({c.pressure,f.flux});
            else sums[0]+=f.flux;
            sums[1]+=f.flux*f.flux/f.op.volume;
            sums[2]+=f.op.volume;
            sums[3]+=f.pressure*f.op.volume;
            sums[5]+=f.energy;
            sums[6]+=f.power;
            sums[7]+=f.viscous;
            sums[8]+=f.jump;
            sums[9]+=f.rotation;
            sums[10]+=f.mesh;
            sums[11]+=f.boundary;
            sums[12]+=f.mass_change;
            sums[13]+=f.swept_power;
            sums[14]+=f.body_power;
            sums[16]-=f.pressure*f.flux;
            info.gcl=std::max(info.gcl,f.defect);
            for(std::size_t i=0;i<c.scatter.size();++i) {
                for(auto t:c.scatter[i]) {
                    const double rhs=-t.value*f.momentum[i];
                    out.rhs.push_back({t.row,rhs});
                    if(t.row>=s.wall0) info.fluid_on_wall[t.row-s.wall0]+=rhs;
                }
                if(c.scatter[i].empty()) sums[15]+=f.u[i]*f.momentum[i];
                else if(c.scatter[i].front().row>=s.wall0)
                    sums[4]+=f.u[i]*f.momentum[i];
            }
            out.frames.push_back(std::move(f));
        }
        if(s.rank==0 && p.wall) {
            const auto load=p.wall_load?p.wall_load(time):Vector(s.nw);
            need(int(load.size())==s.nw,"Invalid control load size");
            for(int i=0;i<s.nw;++i) {
                double rhs=load[i];
                const double v=info.wall_velocity[i],d=info.wall_displacement[i];
                sums[19]+=load[i]*v;
                for(int j=0;j<s.nw;++j) {
                    const double mass=p.wall->mass[i*s.nw+j]/p.dt;
                    const double k=p.wall->stiffness[i*s.nw+j];
                    const double vj=info.wall_velocity[j],dj=info.wall_displacement[j];
                    rhs-=mass*(vj-s.velocity[j])+k*dj;
                    sums[17]+=.5*(v*mass*p.dt*vj+d*k*dj);
                    sums[20]+=.5*d*k*dj;
                    sums[18]+=.5*((v-s.velocity[i])*mass*(vj-s.velocity[j])
                                  +(d-s.displacement[i])*k*(dj-s.displacement[j])/p.dt);
                }
                out.rhs.push_back({s.wall0+i,rhs});
            }
        }
        if(s.rank==0 && p.vessel) {
            const auto load=p.wall_load?p.wall_load(time):Vector(s.nw);
            need(int(load.size())==s.nw,"Invalid vessel load size");
            const auto& v=info.wall_velocity;
            const auto& d=info.wall_displacement;
            const auto& wall=*p.vessel;
            Vector dv=v;
            for(int i=0;i<s.nw;++i) dv[i]-=s.velocity[i];
            const auto impulse=wall.mass(dv),internal=wall.force(d);
            for(int i=0;i<s.nw;++i)
                out.rhs.push_back({s.wall0+i,load[i]-impulse[i]/p.dt-internal[i]});
            sums[20]=wall.energy(d);
            sums[17]=sums[20]+.5*dot(v,wall.mass(v));
            // Nonlinear elasticity: the signed endpoint work remainder
            // is not a quadratic jump norm for large deformations.
            sums[18]=.5*dot(dv,impulse)/p.dt+dot(v,internal)
                    -(sums[20]-wall.energy(s.displacement))/p.dt;
            sums[19]=dot(load,v);
        }
    });
    reduce(comm,sums,21,MPI_SUM);
    for(double v:sums) need(std::isfinite(v),"Nonfinite flow or wall power");
    reduce(comm,&info.gcl,1,MPI_MAX);
    if(s.nw) reduce(comm,info.fluid_on_wall.data(),s.nw,MPI_SUM);
    info.residual=std::hypot(assembled_norm(comm,s.n,out.rhs),sums[0]);
    info.divergence_l2=std::sqrt(sums[1]);
    info.volume=sums[2];
    info.kinetic_energy=sums[5];
    info.convective_power=sums[6];
    info.viscous_dissipation=sums[7];
    info.be_dissipation=sums[8];
    info.rotation_power=sums[9];
    info.mesh_power=sums[10];
    info.boundary_power=sums[11];
    info.mass_change_power=sums[12];
    info.mesh_boundary_power=sums[13];
    info.grid_power_defect=info.mesh_power+info.mesh_boundary_power-info.mass_change_power;
    info.body_power=sums[14];
    info.prescribed_power=sums[15];
    info.pressure_power=sums[16];
    info.wall_energy=sums[17];
    info.wall_be_dissipation=sums[18];
    info.wall_load_power=sums[19];
    info.wall_strain_energy=sums[20];
    out.mean_pressure=sums[3]/sums[2];
    info.power_defect=std::abs(sums[4]+dot(info.wall_velocity,info.fluid_on_wall));
    need(std::isfinite(out.merit()) && std::isfinite(out.mean_pressure) &&
         std::isfinite(info.grid_power_defect) &&
         std::isfinite(info.power_defect),"Nonfinite VEM flow diagnostics");
    return out;
}

CellState output(const Cell& c,const Frame& f,double shift,bool rotational,double mean_kinetic) {
    CellState a{};
    a.id=c.id;
    a.center=f.op.center;
    a.volume=f.op.volume;
    a.pressure=f.pressure-shift;
    a.static_pressure=a.pressure;
    if(rotational) a.static_pressure+=mean_kinetic-f.energy/a.volume;
    a.divergence=f.flux/a.volume;
    a.positions=f.op.nodes;
    a.ids=c.ids;
    a.velocity.resize(c.ids.size());
    for(std::size_t i=0;i<f.u.size();++i) {
        a.velocity[i/3][i%3]=f.u[i];
        for(int d=0;d<3;++d) {
            a.mean_velocity[d]+=f.op.mean[d*f.u.size()+i]*f.u[i];
            for(int r=0;r<3;++r)
                a.velocity_slope[d][r]+=f.op.slope[(3*d+r)*f.u.size()+i]*f.u[i];
        }
    }
    return a;
}
} // namespace

Mesh box(int nx,int ny,int nz) {
    need(nx>0 && ny>0 && nz>0 && (nx+1.)*(ny+1.)*(nz+1.)<std::numeric_limits<int>::max()/12.,
         "Invalid VEM box dimensions");
    Mesh m;
    for(int k=0;k<=nz;++k) for(int j=0;j<=ny;++j) for(int i=0;i<=nx;++i)
        m.vertices.push_back({double(i)/nx,double(j)/ny,double(k)/nz});
    for(int k=0;k<nz;++k) for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
        const int a=(k*(ny+1)+j)*(nx+1)+i,b=a+1,d=a+nx+1,c=d+1;
        const int z=(nx+1)*(ny+1);
        m.cells.push_back({{a,b,c,d},{a+z,b+z,c+z,d+z},{a,b,b+z,a+z},
                           {b,c,c+z,b+z},{c,d,d+z,c+z},{d,a,a+z,d+z}});
    }
    return m;
}

Mesh tube(int sectors,int axial,double radius,double length,bool split) {
    need(sectors>=3 && axial>=2 && radius>0 && length>0 && std::isfinite(radius+length)
         && (sectors+1.)*(axial+1.)<std::numeric_limits<int>::max()/12.,
         "Invalid tube dimensions");
    Mesh m;
    const int stride=sectors+int(split);
    const double angle=2*std::acos(-1.)/sectors;
    for(int k=0;k<=axial;++k) {
        const double z=length*(double(k)/axial);
        for(int i=0;i<sectors;++i)
            m.vertices.push_back({radius*std::cos(i*angle),radius*std::sin(i*angle),z});
        if(split) m.vertices.push_back({0,0,z});
    }
    for(int k=0;k<axial;++k) {
        const int start=k*stride;
        const auto extrude=[&](Face base) {
            Face end=base;
            for(auto& j:end) j+=stride;
            std::vector<Face> faces{base,end};
            int a=base.back();
            for(int b:base) {
                faces.push_back({a,b,b+stride,a+stride});
                a=b;
            }
            m.cells.push_back(std::move(faces));
        };
        if(split) for(int i=0;i<sectors;++i)
            extrude({start+sectors,start+i,start+(i+1)%sectors});
        else {
            Face base(sectors);
            std::iota(base.begin(),base.end(),start);
            extrude(std::move(base));
        }
    }
    return m;
}

static Result solve_impl(MPI_Comm comm,const Problem& p,const Solver& linear,bool matrix_free) {
    Space s;
    local_phase(comm,[&] {
        need(bool(linear),"Missing flow linear solver");
        s=prepare(comm,p);
    });
    need(MPI_Allreduce(MPI_IN_PLACE,s.face_sign.data(),int(s.face_sign.size()),MPI_INT,MPI_SUM,comm)
         ==MPI_SUCCESS,"Face orientation exchange failed");
    need(std::all_of(s.face_sign.begin(),s.face_sign.end(),[](int a){return a==0;}),
         "Shared faces have inconsistent outward normals");
    std::vector<int>().swap(s.face_sign);
    Result result;
    double previous_energy=0;
    if(p.dt>0) {
        for(const auto& c:s.cells) {
            const auto& u=c.old_velocity;
            for(std::size_t i=0;i<u.size();++i)
                previous_energy+=.5*p.density*u[i]*std::inner_product(
                    u.begin(),u.end(),c.old.mass.data()+i*u.size(),0.);
        }
        reduce(comm,&previous_energy,1,MPI_SUM);
    }
    for(int step=0;step<p.steps;++step) {
        const double time=(step+1)*p.dt;
        int iterations=0,krylov=0,actions=0;
        if(p.pressure_robust && p.force && !p.motion && !p.wall && !p.vessel) local_phase(comm,[&] {
            for(auto& c:s.cells)
                c.fixed_load=c.lifting->load([&](Point y){return field(p.force,y,time);});
        });
        auto current=evaluate(comm,s,p,s.x,time);
        while(current.diagnostics.residual>p.tolerance || current.diagnostics.divergence_l2>p.tolerance) {
            need(s.n>0,"Incompatible prescribed flux");
            need(iterations<p.max_iterations,"VEM flow Newton iteration limit");
            Update dx{};
            if(matrix_free) {
                std::vector<Term> scales;
                local_phase(comm,[&] { scales=action_scales(p,s,current); });
                const auto action=[&](const Vector& v) {
                    ++actions;
                    return apply_jacobian(p,s,current,v);
                };
                dx=matrix_free_solve(comm,s.n,action,current.rhs,s.requested,scales,p.linear_tolerance);
            } else {
                // Rebuild every block at the same Newton state, including the
                // structural mass and stiffness on every subsequent iteration.
                local_phase(comm,[&] {
                    for(std::size_t i=0;i<s.cells.size();++i)
                        linearize(s.cells[i],p,s,s.x,current.frames[i],current);
                    if(s.rank==0 && p.wall) for(int i=0;i<s.nw;++i) for(int j=0;j<s.nw;++j) {
                        const int a=i*s.nw+j;
                        current.matrix.push_back({s.wall0+i,s.wall0+j,
                            p.wall->mass[a]/p.dt+p.dt*p.wall->stiffness[a]});
                    }
                    if(s.rank==0 && p.vessel) {
                        Vector unit(s.nw);
                        for(int j=0;j<s.nw;++j) {
                            unit[j]=1;
                            const auto y=solid_action(p,current.diagnostics,unit);
                            unit[j]=0;
                            for(int i=0;i<s.nw;++i)
                                current.matrix.push_back({s.wall0+i,s.wall0+j,y[i]});
                        }
                    }
                });
                dx=linear(comm,s.n,current.matrix,current.rhs,s.requested,p.linear_tolerance);
            }
            local_phase(comm,[&] {
                need(dx.values.size()==s.requested.size() && std::isfinite(dx.residual)
                     && dx.residual<=p.linear_tolerance,"Invalid distributed flow update");
            });
            krylov+=dx.iterations;
            bool accepted=false;
            for(double alpha=1;alpha>=1./1024;alpha*=.5) {
                auto trial=s.x;
                for(std::size_t i=0;i<s.requested.size();++i) trial[s.requested[i]]+=alpha*dx.values[i];
                Evaluation next;
                try { next=evaluate(comm,s,p,trial,time); }
                catch(const std::runtime_error&) {
                    if(alpha<=1./1024) throw;
                    continue;
                }
                if(next.merit()>=current.merit()) continue;
                s.x.swap(trial);
                current=std::move(next);
                accepted=true;
                break;
            }
            need(accepted,"VEM flow line search failed or incompatible prescribed flux");
            ++iterations;
        }
        auto& info=current.diagnostics;
        const double energy=info.kinetic_energy+info.wall_energy;
        const double rate=p.dt?(energy-previous_energy)/p.dt:0.;
        info.energy_residual=rate+info.viscous_dissipation+info.be_dissipation
            +info.wall_be_dissipation+info.convective_power-info.mass_change_power
            +info.pressure_power-info.body_power-info.prescribed_power-info.wall_load_power;
        need(std::isfinite(info.energy_residual),"Nonfinite total energy residual");
        previous_energy=energy;
        info.iterations=iterations;
        info.krylov_iterations=krylov;
        info.jacobian_actions=actions;
        for(std::size_t i=0;i<s.cells.size();++i) {
            auto& c=s.cells[i];
            auto& f=current.frames[i];
            if(step+1==p.steps)
                result.local.push_back(output(c,f,s.nw?0:current.mean_pressure,p.rotational,
                                              s.nw?0:info.kinetic_energy/info.volume));
            c.old=std::move(f.op);
            c.old_velocity=std::move(f.u);
        }
        s.displacement=info.wall_displacement;
        s.velocity=info.wall_velocity;
        result.history.push_back(std::move(info));
    }
    return result;
}

Result solve(MPI_Comm comm,const Problem& p,const Solver& linear) {
    return solve_impl(comm,p,linear,false);
}

Result solve_matrix_free(MPI_Comm comm,const Problem& p) {
    return solve_impl(comm,p,distributed_solve,true);
}
} // namespace eonsim::flow3d
