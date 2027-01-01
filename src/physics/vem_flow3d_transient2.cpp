#include "eonsim/vem_flow3d_transient2.hpp"
#include "eonsim/vem_flow3d_detail.hpp"
#include "eonsim/vem_flow3d_port.hpp"
#include "eonsim/vem_flow3d_ale2.hpp"
#include "eonsim/vem_flow3d_time.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace eonsim::flow3d {
Vector detail::diameter_gradient(const std::vector<Point>& vertices) {
    // The largest pair can switch inside a finite-difference probe even
    // at a differentiable base state. Freeze the active set at that state.
    double h=0;
    std::vector<std::pair<std::size_t,std::size_t>> active;
    for(std::size_t i=0;i<vertices.size();++i) for(std::size_t j=0;j<i;++j) {
        const auto& a=vertices[i];
        const auto& b=vertices[j];
        const double length=std::hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
        if(!std::isfinite(length)) throw std::runtime_error("Invalid diameter pair");
        if(length>h) {
            active.clear();
            h=length;
        }
        if(length==h) active.emplace_back(i,j);
    }
    if(!(h>0)) throw std::runtime_error("Zero P2 diameter");
    Vector g(3*vertices.size());
    for(auto [i,j]:active) for(int d=0;d<3;++d) {
        const double a=(vertices[i][d]-vertices[j][d])/h/active.size();
        g[3*i+d]+=a;
        g[3*j+d]-=a;
    }
    return g;
}

namespace {
void need(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
void reduce(MPI_Comm comm,double* a,int n,MPI_Op op=MPI_SUM) {
    need(MPI_Allreduce(MPI_IN_PLACE,a,n,MPI_DOUBLE,op,comm)==MPI_SUCCESS,"P2 ALE reduction failed");
    for(int i=0;i<n;++i) need(std::isfinite(a[i]),"Nonfinite P2 ALE diagnostic");
}
template<class F> void local(MPI_Comm comm,F f) {
    std::string message;
    double failed=0;
    try { f(); }
    catch(const std::exception& e) { message=e.what(); failed=1; }
    catch(...) { failed=1; }
    reduce(comm,&failed,1,MPI_MAX);
    if(failed) throw std::runtime_error(message.empty()?"P2 ALE failure on peer":message);
}
Point sample(const Field& f,Point x,double time) {
    Point v=f?f(x,time):Point{};
    for(double d:v) need(std::isfinite(d),"Nonfinite field in P2 ALE");
    return v;
}
double dot(const Vector& a,const Vector& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}
double product(const Vector& a,const Vector& u,int row) {
    return std::inner_product(u.begin(),u.end(),a.begin()+row*u.size(),0.);
}
void add(Vector& a,double alpha,const Vector& b) {
    for(std::size_t i=0;i<a.size();++i) a[i]+=alpha*b[i];
}
using Row=std::vector<Term>; // indices in rank-local requested slots
double apply_row(const Row& row,const Vector& x) {
    double value=0;
    for(auto t:row) value+=t.value*x[t.row];
    return value;
}
void scatter(Vector& y,const Row& row,double value) {
    for(auto t:row) y[t.row]+=value*t.value;
}
struct Cell {
    int id=0,pressure=-1;
    Face ids;
    std::vector<Point> ref;
    std::vector<Face> faces;
    std::vector<Row> extension,trace;
    std::vector<bool> on_wall;
    Element old,older;
    Quadratic q0,qm;
    Vector u0,um;
    Vector flux_row; // integrated normal trace on the fixed cap, empty elsewhere
    int port=-1;
    std::optional<detail::Backflow> backflow;
};
struct Space {
    int rank=0,wall0=0,nw=0,primal=0,n=0;
    Face requested;
    std::vector<Cell> cells;
    Vector x,d0,v0,dm,vm;
    FlowTime scheme{};
    int port=-1; // requested slot for global pressure n-1
    std::optional<RCRStep> circuit;
    int request(int global,double initial=0) {
        need(requested.size()<std::size_t(std::numeric_limits<int>::max()),"Too many P2 ALE slots");
        requested.push_back(global);
        x.push_back(initial);
        return int(x.size())-1;
    }
};
Row average(const std::vector<Row>& map,const Face& ids,int component) {
    std::map<int,double> combined;
    for(int id:ids) for(auto t:map[3*id+component]) combined[t.row]+=t.value/ids.size();
    Row out;
    for(auto [i,x]:combined) if(x!=0) out.push_back({i,x});
    return out;
}

// Geometry and interface kinematics share one map. Only vertices are
// independently moved. Fan centers and P2 edge nodes follow their parents.
std::vector<bool> interface(const Mesh& m,const detail::Topology& t,const Vessel& w) {
    std::vector<bool> flags(t.base.size());
    bool movable=false;
    for(const auto& x:m.vertices)
        need(x[2]>=0 && x[2]<=w.length && std::hypot(x[0],x[1])<=w.radius*(1+1e-11),
             "P2 vessel vertex outside reference lumen");
    for(const auto& item:t.sides) {
        const auto& s=item.second;
        auto cap=[&](double z) {return std::all_of(s.loop.begin(),s.loop.end(),
            [&](int i){return m.vertices[i][2]==z;});};
        if(s.shared||cap(0)||cap(w.length)) continue;
        flags[s.id]=true;
        int prev=s.loop.back();
        for(int i:s.loop) {
            const auto x=m.vertices[i];
            need(std::abs(std::hypot(x[0],x[1])-w.radius)<1e-11*w.radius,
                 "P2 vessel side is not on the reference circle");
            movable=movable||(x[2]>0 && x[2]<w.length);
            flags[i]=flags[t.midpoints.at(std::minmax(i,prev))]=
                flags[t.midpoints.at(std::minmax(i,s.id))]=true;
            prev=i;
        }
    }
    need(movable,"P2 vessel requires at least one free interface ring");
    return flags;
}
std::vector<Point> positions(const Cell& c,const Problem& p,const Vector& d,double t) {
    auto vertices=c.ref;
    for(std::size_t i=0;i<vertices.size();++i) {
        if(p.motion) vertices[i]=sample(p.motion,vertices[i],t);
        if(p.vessel) for(int j=0;j<3;++j) vertices[i][j]+=apply_row(c.extension[3*i+j],d);
    }
    return vertices;
}
FlowTime interval(const Problem& p,int index) {
    auto size=[&](int i){return p.step_sizes.empty()?p.dt:p.step_sizes[i];};
    return flow_time(size(index),p.bdf2&&index?size(index-1):0.);
}

// Unscaled numerator of D_t u = (u-u0-b*(u0-um))/q.
Vector increment(const FlowTime& a,const Vector& u,const Vector& u0,const Vector& um) {
    Vector du=u;
    add(du,-1,u0);
    if(a.bdf2()) for(std::size_t i=0;i<du.size();++i) du[i]-=a.b*(u0[i]-um[i]);
    return du;
}

void prepare(MPI_Comm comm,const Problem& p,Space& s) {
    int ranks=1;
    need(MPI_Comm_rank(comm,&s.rank)==MPI_SUCCESS&&MPI_Comm_size(comm,&ranks)==MPI_SUCCESS,
         "Invalid P2 ALE communicator");
    Face signs;
    local(comm,[&] {
        need(p.steps>0&&p.max_iterations>0&&
             (p.step_sizes.empty()?(p.dt>0&&std::isfinite(p.dt*p.steps)):
                  p.step_sizes.size()==std::size_t(p.steps))&&
             p.density>0&&p.viscosity>0&&std::isfinite(p.density)&&std::isfinite(p.viscosity)&&
             p.linear_tolerance>0&&p.linear_tolerance<p.tolerance&&std::isfinite(p.tolerance),
             "Invalid quadratic transient parameters");
        need(p.backflow==0||(p.outlet&&p.backflow>0&&std::isfinite(p.backflow)&&p.convection),
             "Backflow traction requires RCR and advective flow");
        need(!p.wall&&!p.rotational&&!p.pressure_robust&&(!p.wall_load||p.vessel),
             "P2 transient flow uses direct advection and an optional solid vessel");
        if(p.vessel) need(!p.initial&&!p.motion&&p.vessel->size==48&&p.vessel->radius>0&&
             p.vessel->length>0,"Invalid vessel or conflicting initial/ALE data");
        if(!p.step_sizes.empty()) {
            double t=0;
            for(int i=0;i<p.steps;++i) {
                const auto a=interval(p,i);
                need(std::isfinite(t+a.dt)&&t+a.dt>t,"Unrepresentable time schedule");
                t+=a.dt;
            }
        }
        s.scheme=interval(p,0);
        const auto& m=p.mesh;
        auto t=detail::topology(m);
        double z=0;
        if(p.outlet) {
            need(!p.motion,"RCR requires a stationary outlet on a fixed mesh or clamped vessel");
            rcr_step(*p.outlet,s.scheme,p.outlet->initial);
            z=m.vertices.front()[2];
            for(const auto& x:m.vertices) z=std::max(z,x[2]);
            need(!p.vessel||z==p.vessel->length,"RCR requires the clamped end of the vessel");
            detail::open_outlet(m,t,z);
        }
        signs.resize(t.sides.size());
        const auto flags=p.vessel?interface(m,t,*p.vessel):std::vector<bool>(t.base.size());
        s.nw=p.vessel?p.vessel->size:0;
        s.wall0=t.pressures;
        const bool absolute=p.vessel||p.outlet;
        const int extra=p.outlet?1:0;
        need(s.wall0<=std::numeric_limits<int>::max()-s.nw-int(m.cells.size())-extra,
             "P2 transient problem exceeds index range");
        s.primal=s.wall0+s.nw;
        s.n=s.primal+int(m.cells.size())-int(!absolute)+extra;
        s.v0.resize(s.nw);
        s.d0.resize(s.nw);
        // The small solid state is replicated, its force is added once.
        for(int j=0;j<s.nw;++j) s.request(s.wall0+j);
        if(p.outlet) s.port=s.request(s.n-1,p.outlet->reference+p.outlet->initial);
        for(int e=s.rank;e<int(m.cells.size());e+=ranks) {
            Cell c;
            c.id=e;
            std::map<int,int> index;
            for(const auto& loop:m.cells[e]) {
                Face f;
                for(int i:loop) {
                    auto [it,fresh]=index.emplace(i,int(index.size()));
                    if(fresh) {
                        c.ids.push_back(i);
                        const auto a=m.vertices[i];
                        c.ref.push_back(a);
                        if(p.vessel) for(int j=0;j<3;++j) {
                            Row r;
                            const double b=std::hypot(a[0],a[1])/p.vessel->radius;
                            if(b>0) {
                                auto v=p.vessel->trace({a[0]/b,a[1]/b,a[2]},j);
                                for(int k=0;k<s.nw;++k) if(v[k]!=0) r.push_back({k,b*v[k]});
                            }
                            c.extension.push_back(std::move(r));
                        }
                    }
                    f.push_back(it->second);
                }
                c.faces.push_back(std::move(f));
            }
            c.old=element(positions(c,p,s.d0,0),c.faces);
            c.q0=quadratic(c.old);
            if(p.outlet) {
                // The cap and rim are stationary even in the moving vessel.
                // Its trace functional therefore has no shape derivative.
                auto b=detail::outlet_flux(c.q0,c.faces,c.ref,z);
                if(std::any_of(b.begin(),b.end(),[](double value){return value!=0;})) {
                    c.flux_row=std::move(b);
                    c.port=s.port;
                    if(p.backflow>0) c.backflow.emplace(c.q0,c.faces,c.ref,z);
                }
            }
            std::size_t offset=0;
            auto map=c.extension;
            for(std::size_t i=0;i<c.faces.size();++i) {
                const auto& side=t.sides.at(detail::key(m.cells[e][i]));
                c.ids.push_back(side.id);
                if(p.vessel) for(int j=0;j<3;++j) map.push_back(average(map,c.faces[i],j));
                if(side.shared) for(std::size_t j=0;j<c.faces[i].size();++j) {
                    const auto tri=c.old.triangles[offset+j];
                    const int a=c.ids[tri[0]],b=c.ids[tri[1]];
                    auto& sign=signs[side.id-m.vertices.size()];
                    if(a==side.loop[0]&&b==side.loop[1]) ++sign;
                    if(b==side.loop[0]&&a==side.loop[1]) --sign;
                }
                offset+=c.faces[i].size();
            }
            for(auto [i,j]:c.q0.edges) {
                c.ids.push_back(t.midpoints.at(std::minmax(c.ids[i],c.ids[j])));
                if(p.vessel) for(int d=0;d<3;++d) map.push_back(average(map,{i,j},d));
            }
            c.u0.resize(c.q0.nv);
            c.trace.resize(c.q0.nv);
            for(std::size_t i=0;i<c.ids.size();++i) {
                const auto u=sample(p.initial,c.q0.nodes[i],0);
                const int id=c.ids[i],base=t.base[id];
                c.on_wall.push_back(flags[id]);
                for(int j=0;j<3;++j) {
                    c.u0[3*i+j]=u[j];
                    if(base>=0) c.trace[3*i+j]={{s.request(base+j,u[j]),1}};
                    else if(flags[id]) c.trace[3*i+j]=map[3*i+j];
                }
            }
            if(e>0||absolute) c.pressure=s.request(s.primal+e-int(!absolute));
            s.cells.push_back(std::move(c));
        }
    });
    // Reject diverging time grids before entering a different number of
    // Newton steps or combining coefficients from different time levels.
    int controls[]={p.steps,int(p.bdf2),int(!p.step_sizes.empty()),int(bool(p.outlet))};
    int largest[4]{};
    need(MPI_Allreduce(controls,largest,4,MPI_INT,MPI_MAX,comm)==MPI_SUCCESS,
         "P2 step count reduction failed");
    local(comm,[&] {
        need(std::equal(controls,controls+4,largest),"Inconsistent P2 time controls");
    });
    if(p.outlet) {
        const auto& a=*p.outlet;
        Vector data{a.proximal,a.distal,a.compliance,a.reference,a.initial,p.backflow};
        const auto mine=data;
        reduce(comm,data.data(),int(data.size()),MPI_MAX);
        local(comm,[&]{need(data==mine,"Inconsistent RCR parameters");});
    }
    Vector sizes=p.step_sizes.empty()?Vector{p.dt}:p.step_sizes;
    const auto own=sizes;
    reduce(comm,sizes.data(),int(sizes.size()),MPI_MAX);
    local(comm,[&] {need(sizes==own,"Inconsistent P2 time intervals");});
    need(MPI_Allreduce(MPI_IN_PLACE,signs.data(),int(signs.size()),MPI_INT,MPI_SUM,comm)==MPI_SUCCESS&&
         std::all_of(signs.begin(),signs.end(),[](int i){return i==0;}),
         "Inconsistent quadratic ALE shared faces");
}

struct Frame {
    Element element1;
    Quadratic q;
    Transport2 adv;
    std::optional<MeshTransport2> mesh;
    Vector u,r;
    double p=0,flux=0,gcl=0;
};
struct Trial {
    Step info;
    std::vector<Frame> frames;
    std::vector<Term> rhs;
    double shift=0;
    double merit() const {return std::hypot(info.residual,info.divergence_l2);}
};
enum Budget { missing,div2,volume,integral,kinetic,viscous,jump,advection,mesh_work,swept_work,
              mass_change,body,prescribed,pressure,exchange,solid,strain,loss,external,net_flux,port_flux,reverse_power,count };

// Rebuild all geometry-dependent terms at the same trial coordinates.
// A shape probe holds the material trace and the pressure mean fixed.
Frame frame(const Cell& c,const Problem& p,const FlowTime& scheme,const Vector& x,double time,
            const std::vector<Point>& vertices,double* budget,double probe_scale=0) {
    Frame f;
    f.element1=element(vertices,c.faces);
    // Use the actual geometry for all moments. Only the probe's P2
    // normalization and stabilization follow the chosen diameter branch.
    if(probe_scale>0) f.element1.h=probe_scale;
    const auto& a=f.element1;
    const auto swept=detail::swept(c.old,a);
    f.gcl=std::abs((a.volume-c.old.volume)-swept)/std::max(a.volume,c.old.volume);
    need(f.gcl<1e-10,"P2 swept-volume conservation failure");
    f.q=quadratic(a);
    const auto& q=f.q;
    f.adv=transport2(a);
    if(p.vessel||p.motion) {
        if(scheme.bdf2()) {
            f.mesh=mesh_transport2_bdf(c.older,c.old,a,c.qm,c.q0,q,f.adv,scheme.previous_dt,scheme.dt);
            const double prev=detail::swept(c.older,c.old);
            const double weighted=scheme.alpha*swept-scheme.beta*(scheme.dt/scheme.previous_dt)*prev;
            const double change=scheme.dt*scheme.derivative(a.volume,c.old.volume,c.older.volume);
            const double scale=std::max({a.volume,c.old.volume,c.older.volume});
            f.gcl=std::max(f.gcl,std::abs(weighted-change)/scale);
            need(f.gcl<1e-10,"BDF2 swept-volume conservation failure");
        } else f.mesh=mesh_transport2(c.old,a,c.q0,q,f.adv,scheme.dt);
    }
    f.p=c.pressure<0?0:x[c.pressure];
    auto& u=f.u;
    u.resize(q.nv);
    for(std::size_t i=0;i<c.ids.size();++i) {
        if(!c.on_wall[i]&&c.trace[3*i].empty()) {
            const auto v=sample(p.boundary,q.nodes[i],time);
            for(int d=0;d<3;++d) u[3*i+d]=v[d];
        } else {
            if(c.on_wall[i]&&i<c.ref.size()&&c.trace[3*i].empty()) {
                const auto v=sample(p.boundary,q.nodes[i],time);
                need(std::hypot(v[0],v[1],v[2])<1e-10,"Nonzero velocity on clamped P2 rim");
            }
            for(int d=0;d<3;++d) u[3*i+d]=apply_row(c.trace[3*i+d],x);
        }
    }
    f.flux=product(q.B,u,0);
    const auto du=increment(scheme,u,c.u0,c.um);
    const auto impulse=(scheme.bdf2()?q:c.q0).mass(du);
    const auto stress=q.strain(u);
    f.r.resize(q.nv);
    for(std::size_t i=0;i<q.nv;++i)
        f.r[i]=p.density*impulse[i]/scheme.q+p.viscosity*stress[i]-q.B[i]*f.p;
    if(p.convection) {
        const auto y=f.adv.advect(q,u,u);
        add(f.r,p.density,y);
        if(budget) budget[advection]+=p.density*dot(y,u);
    }
    if(f.mesh) {
        const auto y=f.mesh->apply(c.q0,q,f.adv,u,scheme.bdf2()?&c.qm:nullptr);
        add(f.r,p.density,y);
        if(budget) {
            budget[mesh_work]+=p.density*dot(y,u);
            budget[swept_work]+=.5*p.density*f.mesh->boundary(u);
        }
    }
    if(p.force) {
        const auto y=f.adv.load(q,[&](Point z){return sample(p.force,z,time);});
        add(f.r,-1,y);
        if(budget) budget[body]+=dot(y,u);
    }
    if(c.port>=0) {
        add(f.r,x[c.port],c.flux_row);
        if(budget) budget[port_flux]+=dot(c.flux_row,u);
        if(c.backflow) {
            const auto y=c.backflow->apply(u);
            add(f.r,p.density*p.backflow,y);
            if(budget) budget[reverse_power]+=p.density*p.backflow*dot(y,u);
        }
    }
    if(budget) {
        // Linear pressure multipliers balance the three eliminated momentum
        // rows; the corresponding divergence moments are zero by construction.
        for(int j=1;j<4;++j) need(product(q.B,u,j)==0,"Nonzero internal divergence moment");
        if(c.pressure<0) budget[missing]+=f.flux;
        budget[net_flux]+=f.flux;
        budget[div2]+=f.flux*f.flux/q.volume;
        budget[volume]+=q.volume;
        budget[integral]+=f.p*q.volume;
        const double ke=.5*p.density*dot(u,q.mass(u));
        budget[kinetic]+=ke;
        const double old_metric=.5*p.density*dot(u,c.q0.mass(u));
        budget[mass_change]+=scheme.derivative(ke,old_metric,
            scheme.bdf2()?.5*p.density*dot(u,c.qm.mass(u)):0.);
        budget[viscous]+=p.viscosity*dot(u,stress);
        if(scheme.bdf2()) {
            // Polarize u^T M1 D_t u - D_t K + u^T (D_t M) u / 2
            // directly in the velocity differences. This signed remainder
            // is independent of the energy-rate calculation in the driver.
            auto remainder=[&](const Quadratic& prior,const Vector& v) {
                Vector delta=u;
                add(delta,-1,v);
                auto diff=q.mass(delta);
                const auto md=prior.mass(delta);
                add(diff,-1,md);
                return dot(u,diff)+.5*dot(delta,md);
            };
            budget[jump]+=p.density*((1+scheme.b)*remainder(c.q0,c.u0)
                                    -scheme.b*remainder(c.qm,c.um))/scheme.q;
        } else budget[jump]+=.5*p.density*dot(du,impulse)/scheme.dt;
        budget[pressure]-=f.p*f.flux;
        for(std::size_t i=0;i<c.ids.size();++i) for(int d=0;d<3;++d) {
            const auto j=3*i+d;
            if(c.on_wall[i]) budget[exchange]+=u[j]*f.r[j];
            else if(c.trace[j].empty()) budget[prescribed]+=u[j]*f.r[j];
        }
    }
    return f;
}

std::vector<Term> rows(const Space& s,const Vector& y) {
    std::vector<Term> terms;
    terms.reserve(y.size());
    for(std::size_t i=0;i<y.size();++i) terms.push_back({s.requested[i],y[i]});
    return terms;
}

Trial evaluate(MPI_Comm comm,const Space& s,const Problem& p,const Vector& x,double time) {
    Trial out;
    auto& h=out.info;
    const auto& scheme=s.scheme;
    h.time=time;
    h.bdf2=scheme.bdf2();
    h.step_size=scheme.dt;
    h.wall_velocity.assign(x.begin(),x.begin()+s.nw);
    h.wall_displacement=s.d0;
    if(h.bdf2) for(int j=0;j<s.nw;++j) h.wall_displacement[j]+=scheme.b*(s.d0[j]-s.dm[j]);
    add(h.wall_displacement,scheme.q,h.wall_velocity);
    h.fluid_on_wall.resize(s.nw);
    double b[count]{};
    local(comm,[&] {
        Vector rhs(x.size());
        for(const auto& c:s.cells) {
            out.frames.push_back(frame(c,p,scheme,x,time,positions(c,p,h.wall_displacement,time),b));
            const auto& f=out.frames.back();
            h.gcl=std::max(h.gcl,f.gcl);
            for(std::size_t j=0;j<f.r.size();++j) scatter(rhs,c.trace[j],-f.r[j]);
            if(c.pressure>=0) rhs[c.pressure]=f.flux;
        }
        if(s.circuit) {
            // Outlet row Q + (offset - p_out)/Z = 0. Distribute only
            // the flux sum, add the lumped term exactly once.
            rhs[s.port]=-b[port_flux];
            if(!s.rank) rhs[s.port]+=(x[s.port]-s.circuit->offset)/s.circuit->impedance;
        }
        std::copy_n(rhs.begin(),s.nw,h.fluid_on_wall.begin());
        if(s.rank==0&&p.vessel) {
            const auto& w=*p.vessel;
            const auto& d=h.wall_displacement;
            const auto& v=h.wall_velocity;
            const auto load=p.wall_load?p.wall_load(time):Vector(s.nw);
            need(int(load.size())==s.nw,"Wrong P2 vessel load size");
            const auto dv=increment(scheme,v,s.v0,s.vm);
            const auto mv=w.mass(dv),force=w.force(d);
            for(int j=0;j<s.nw;++j) rhs[j]+=load[j]-mv[j]/scheme.q-force[j];
            b[strain]=w.energy(d);
            b[solid]=b[strain]+.5*dot(v,w.mass(v));
            auto kinetic_jump=[&](const Vector& previous) {
                Vector delta=v;
                add(delta,-1,previous);
                return .5*dot(delta,w.mass(delta));
            };
            const double jump_work=h.bdf2?
                ((1+scheme.b)*kinetic_jump(s.v0)-scheme.b*kinetic_jump(s.vm))/scheme.q:
                .5*dot(dv,mv)/scheme.dt;
            b[loss]=jump_work+dot(v,force)-
                scheme.derivative(b[strain],w.energy(s.d0),h.bdf2?w.energy(s.dm):0.);
            b[external]=dot(load,v);
        }
        out.rhs=rows(s,rhs);
    });
    reduce(comm,b,count);
    reduce(comm,&h.gcl,1,MPI_MAX);
    if(s.nw) reduce(comm,h.fluid_on_wall.data(),s.nw);
    h.volume=b[volume];
    if(s.circuit) {
        h.outlet_flow=b[port_flux];
        const auto state=s.circuit->state(h.outlet_flow);
        h.outlet_pressure=x[s.port];
        h.outlet_residual=std::abs(h.outlet_pressure-state.pressure);
        h.capacitor_pressure=state.capacitor;
        h.outlet_power=h.outlet_pressure*h.outlet_flow;
        h.backflow_power=b[reverse_power];
        h.outlet_energy=state.energy;
        h.outlet_energy_rate=state.energy_rate;
        h.outlet_loss=state.loss;
        h.outlet_time_remainder=state.time_remainder;
        need(std::isfinite(h.outlet_power)&&std::isfinite(h.outlet_residual),"Invalid RCR solution");
    }
    if(!p.vessel&&!s.circuit)
        need(std::abs(b[net_flux])<=p.tolerance*std::sqrt(h.volume),"Incompatible P2 boundary flux");
    out.shift=(p.vessel||s.circuit)?0:b[integral]/h.volume;
    h.residual=std::hypot(assembled_norm(comm,s.n,out.rhs),b[missing]);
    h.divergence_l2=std::sqrt(b[div2]);
    h.kinetic_energy=b[kinetic];
    h.viscous_dissipation=b[viscous];
    h.fluid_time_remainder=b[jump];
    if(!h.bdf2) h.be_dissipation=b[jump];
    h.mesh_power=b[mesh_work];
    h.convective_power=b[advection]+h.mesh_power;
    h.mass_change_power=b[mass_change];
    h.mesh_boundary_power=b[swept_work];
    h.grid_power_defect=h.mesh_power+h.mesh_boundary_power-h.mass_change_power;
    h.body_power=b[body];
    h.prescribed_power=b[prescribed];
    h.pressure_power=b[pressure];
    h.wall_energy=b[solid];
    h.wall_strain_energy=b[strain];
    h.wall_time_remainder=b[loss];
    if(!h.bdf2) h.wall_be_dissipation=b[loss];
    h.wall_load_power=b[external];
    h.power_defect=std::abs(b[exchange]+dot(h.wall_velocity,h.fluid_on_wall));
    need(std::isfinite(out.merit())&&std::isfinite(h.power_defect),"Invalid P2 ALE residual");
    return out;
}

// Position derivatives are local to a moving vertex, shared by all
// directions of the rational controls. Cache once per Newton state.
struct ShapeColumn { int index; Vector momentum; double flux; };
struct Tangent {
    std::vector<std::vector<ShapeColumn>> shape;
    std::vector<Entry> pc;
    Row scale;
};
Vector primal(const Cell& c,const Frame& f,const Problem& p,const FlowTime& scheme,const Vector& v) {
    auto r=(scheme.bdf2()?f.q:c.q0).mass(v);
    for(double& a:r) a*=p.density/scheme.q;
    add(r,p.viscosity,f.q.strain(v));
    return r;
}

Vector solid_action(const Problem& p,const Step& h,double q,const Vector& v) {
    auto r=p.vessel->mass(v);
    for(auto& a:r) a/=q;
    add(r,q,p.vessel->tangent(h.wall_displacement,v));
    return r;
}

// Preconditioner omits advection and shape derivatives. Condense it with
// exactly the same trace map as the Jacobian. Never form a global Jacobian.
void block(const Cell& c,const Frame& f,const Space& s,const Problem& p,Tangent& t) {
    std::map<int,Row> cols;
    for(std::size_t j=0;j<c.trace.size();++j) for(auto a:c.trace[j])
        cols[s.requested[a.row]].push_back({int(j),a.value});
    Vector basis(f.q.nv);
    for(const auto& [col,w]:cols) {
        scatter(basis,w,1);
        const auto r=primal(c,f,p,s.scheme,basis);
        for(const auto& [row,z]:cols) t.pc.push_back({row,col,apply_row(z,r)});
        if(c.pressure>=0) {
            const int k=s.requested[c.pressure];
            const double b=-product(f.q.B,basis,0);
            t.pc.push_back({k,col,b});
            t.pc.push_back({col,k,b});
        }
        if(c.port>=0) {
            const double b=dot(c.flux_row,basis);
            if(b!=0) {
                t.pc.push_back({s.n-1,col,b});
                t.pc.push_back({col,s.n-1,b});
            }
        }
        scatter(basis,w,-1);
    }
}
Tangent linearize(const Space& s,const Trial& trial,const Problem& p,bool blocks) {
    Tangent t;
    const auto& h=trial.info;
    for(std::size_t k=0;k<s.cells.size();++k) {
        const auto& c=s.cells[k];
        const auto& f=trial.frames[k];
        t.shape.emplace_back();
        if(p.vessel) {
            auto a=positions(c,p,h.wall_displacement,h.time);
            const double delta=std::cbrt(std::numeric_limits<double>::epsilon())*f.q.h;
            const auto dh=detail::diameter_gradient(a);
            for(int j=0;j<int(c.extension.size());++j) if(!c.extension[j].empty()) {
                double& z=a[j/3][j%3];
                const double center=z;
                z=center+delta;
                auto plus=frame(c,p,s.scheme,s.x,h.time,a,nullptr,f.q.h+delta*dh[j]);
                z=center-delta;
                const auto minus=frame(c,p,s.scheme,s.x,h.time,a,nullptr,f.q.h-delta*dh[j]);
                z=center;
                const double factor=.5*s.scheme.q/delta;
                add(plus.r,-1,minus.r);
                for(auto& value:plus.r) value*=factor;
                t.shape.back().push_back({j,std::move(plus.r),factor*(plus.flux-minus.flux)});
            }
        }
        if(blocks) block(c,f,s,p,t);
        else {
            const double d=p.viscosity*f.q.h+p.density*(s.scheme.bdf2()?f.q.volume:c.q0.volume)/(s.scheme.q*c.q0.nodes.size());
            double schur=0,port_scale=0;
            for(std::size_t i=0;i<c.trace.size();++i) for(auto a:c.trace[i]) {
                t.scale.push_back({s.requested[a.row],d*a.value*a.value});
                schur+=std::pow(f.q.B[i]*a.value,2)/d;
                if(c.port>=0) port_scale+=std::pow(c.flux_row[i]*a.value,2)/d;
            }
            if(c.pressure>=0) t.scale.push_back({s.requested[c.pressure],schur});
            if(c.port>=0) t.scale.push_back({s.n-1,port_scale});
        }
    }
    if(!s.rank&&s.circuit) {
        const double inv=1/s.circuit->impedance;
        if(blocks) t.pc.push_back({s.n-1,s.n-1,-inv});
        else t.scale.push_back({s.n-1,inv});
    }
    if(s.rank==0&&p.vessel) {
        if(blocks) {
            Vector unit(s.nw);
            for(int j=0;j<s.nw;++j) {
                unit[j]=1;
                const auto y=solid_action(p,h,s.scheme.q,unit);
                unit[j]=0;
                for(int i=0;i<s.nw;++i) t.pc.push_back({s.wall0+i,s.wall0+j,y[i]});
            }
        } else {
            const auto diag=p.vessel->diagonal(h.wall_displacement,s.scheme.q);
            for(int i=0;i<s.nw;++i) t.scale.push_back({s.wall0+i,diag[i]});
        }
    }
    return t;
}
Row action(const Space& s,const Problem& p,const Trial& state,const Tangent& t,const Vector& v) {
    need(v.size()==s.requested.size(),"Wrong P2 ALE action layout");
    Vector out(v.size());
    for(std::size_t k=0;k<s.cells.size();++k) {
        const auto& c=s.cells[k];
        const auto& f=state.frames[k];
        Vector u(f.q.nv);
        for(std::size_t i=0;i<u.size();++i) u[i]=apply_row(c.trace[i],v);
        auto r=primal(c,f,p,s.scheme,u);
        if(p.convection) {
            add(r,p.density,f.adv.advect(f.q,u,f.u));
            add(r,p.density,f.adv.advect(f.q,f.u,u));
        }
        if(f.mesh) add(r,p.density,f.mesh->apply(c.q0,f.q,f.adv,u,s.scheme.bdf2()?&c.qm:nullptr));
        if(c.pressure>=0)
            for(std::size_t i=0;i<r.size();++i) r[i]-=f.q.B[i]*v[c.pressure];
        if(c.port>=0) {
            add(r,v[c.port],c.flux_row);
            out[c.port]+=dot(c.flux_row,u);
            if(c.backflow) add(r,p.density*p.backflow,c.backflow->apply(f.u,&u));
        }
        double flux=product(f.q.B,u,0);
        for(const auto& col:t.shape[k]) {
            const double a=apply_row(c.extension[col.index],v);
            add(r,a,col.momentum);
            flux+=a*col.flux;
        }
        for(std::size_t i=0;i<r.size();++i) scatter(out,c.trace[i],r[i]);
        if(c.pressure>=0) out[c.pressure]=-flux;
    }
    if(s.rank==0&&p.vessel) {
        const auto y=solid_action(p,state.info,s.scheme.q,Vector(v.begin(),v.begin()+s.nw));
        for(int i=0;i<s.nw;++i) out[i]+=y[i];
    }
    if(!s.rank&&s.circuit) out[s.port]-=v[s.port]/s.circuit->impedance;
    return rows(s,out);
}

void save(QuadraticResult& result,const Cell& c,const Frame& f,double shift) {
    const auto& q=f.q;
    QuadraticProjection a;
    a.center=q.center;
    a.h=q.h;
    for(int i=0;i<30;++i) a.velocity[i]=product(q.projection,f.u,i);
    a.pressure[0]=f.p-shift;
    a.divergence[0]=f.flux/q.volume;
    for(int d=0;d<3;++d) a.pressure[1+d]=f.r[q.nv-3+d]*q.h/q.volume;
    CellState y{};
    y.id=c.id;
    y.center=q.center;
    y.volume=q.volume;
    y.pressure=y.static_pressure=a.pressure[0];
    y.divergence=a.divergence[0];
    y.ids=c.ids;
    y.positions=q.nodes;
    for(int d=0;d<3;++d) {
        y.mean_velocity[d]=product(q.mean,f.u,d);
        for(int j=0;j<3;++j) y.velocity_slope[d][j]=a.velocity[10*d+1+j]/q.h;
    }
    for(std::size_t i=0;i<q.nodes.size();++i)
        y.velocity.push_back({f.u[3*i],f.u[3*i+1],f.u[3*i+2]});
    result.projections.push_back(a);
    result.local.push_back(std::move(y));
}
} // namespace

QuadraticResult solve_quadratic_transient(MPI_Comm comm,const Problem& p,const BlockSolver2& linear) {
    Space s;
    prepare(comm,p,s);
    double initial[2]{};
    local(comm,[&] {
        for(const auto& c:s.cells) {
            initial[0]+=.5*p.density*dot(c.u0,c.q0.mass(c.u0));
            const double flux=product(c.q0.B,c.u0,0);
            initial[1]+=flux*flux/c.q0.volume;
        }
    });
    reduce(comm,initial,2);
    need(std::sqrt(initial[1])<=p.tolerance,"Initial P2 trace is not discretely solenoidal");
    double energy=initial[0],older_energy=0,time=0,compensation=0;
    double capacitor=p.outlet?p.outlet->initial:0,older_capacitor=capacitor;
    QuadraticResult result;
    for(int step=0;step<p.steps;++step) {
        s.scheme=interval(p,step);
        if(p.outlet) s.circuit=rcr_step(*p.outlet,s.scheme,capacitor,older_capacitor);
        const double delta=s.scheme.dt-compensation;
        const double next_time=p.step_sizes.empty()?p.dt*(step+1):time+delta;
        need(next_time>time&&std::isfinite(next_time),"Invalid P2 time increment");
        compensation=(next_time-time)-delta;
        time=next_time;
        int iterations=0,krylov=0,actions=0;
        auto current=evaluate(comm,s,p,s.x,time);
        while(current.info.residual>p.tolerance||current.info.divergence_l2>p.tolerance) {
            need(s.n>0&&iterations<p.max_iterations,"P2 ALE Newton limit or incompatible flux");
            Tangent t;
            local(comm,[&]{t=linearize(s,current,p,bool(linear));});
            const Action op=[&](const Vector& v){++actions;return action(s,p,current,t,v);};
            const auto update=linear?
                linear(comm,s.n,s.primal,op,t.pc,current.rhs,s.requested,p.linear_tolerance):
                matrix_free_solve(comm,s.n,op,current.rhs,s.requested,t.scale,p.linear_tolerance);
            local(comm,[&] {
                need(update.values.size()==s.x.size()&&update.residual>=0&&
                     update.residual<=p.linear_tolerance,"Invalid P2 ALE Newton correction");
            });
            krylov+=update.iterations;
            bool accepted=false;
            for(double alpha=1;alpha>=1./1024;alpha*=.5) {
                Vector x=s.x;
                add(x,alpha,update.values);
                Trial trial;
                try {trial=evaluate(comm,s,p,x,time);}
                catch(const std::runtime_error&) {
                    if(alpha<=1./1024) throw;
                    continue;
                }
                if(trial.merit()>=current.merit()) continue;
                s.x.swap(x);
                current=std::move(trial);
                accepted=true;
                break;
            }
            need(accepted,"P2 ALE line search failed or incompatible flux");
            ++iterations;
        }
        auto& h=current.info;
        h.iterations=iterations;
        h.krylov_iterations=krylov;
        h.jacobian_actions=actions;
        const double next=h.kinetic_energy+h.wall_energy;
        h.energy_rate=s.scheme.derivative(next,energy,older_energy);
        h.energy_residual=h.energy_rate+h.fluid_time_remainder+h.wall_time_remainder+
            h.viscous_dissipation+h.convective_power-h.mass_change_power+h.pressure_power-
            h.prescribed_power-h.body_power-h.wall_load_power+h.outlet_power+h.backflow_power;
        need(std::isfinite(h.energy_residual),"Invalid P2 ALE work balance");
        if(p.outlet) {
            older_capacitor=capacitor;
            capacitor=h.capacitor_pressure;
        }
        older_energy=energy;
        energy=next;
        for(std::size_t i=0;i<s.cells.size();++i) {
            auto& c=s.cells[i];
            auto& f=current.frames[i];
            if(step+1==p.steps) save(result,c,f,current.shift);
            if(p.bdf2) {
                c.older=std::move(c.old);
                c.qm=std::move(c.q0);
                c.um=std::move(c.u0);
            }
            c.old=std::move(f.element1);
            c.q0=std::move(f.q);
            c.u0=std::move(f.u);
        }
        if(p.bdf2) {
            s.dm=std::move(s.d0);
            s.vm=std::move(s.v0);
        }
        s.d0=h.wall_displacement;
        s.v0=h.wall_velocity;
        result.history.push_back(std::move(h));
    }
    return result;
}
} // namespace eonsim::flow3d
