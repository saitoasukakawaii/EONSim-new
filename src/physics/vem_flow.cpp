#include "eonsim/vem_flow.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::vem_flow {
namespace {

constexpr auto fixed = std::numeric_limits<std::size_t>::max();

struct Cell {
    Element op;
    std::vector<std::size_t> id; // local velocity DoFs into the full state
    std::size_t p;               // first of three cell pressure coefficients
    Vector force;
};

struct Space {
    std::vector<VemPoint> points; // vertices, then unique midpoints
    std::map<VemEdge,std::size_t> edges;
    std::vector<Cell> cells;
    std::vector<std::size_t> reduced;
    std::size_t nfree=0;
    Vector prescribed;
};

VemPoint sample(const Field& f,VemPoint x) {
    const auto v=f(x);
    if(!std::isfinite(v[0])||!std::isfinite(v[1]))
        throw std::runtime_error("Non-finite VEM flow field");
    return v;
}

Space prepare(const Problem& problem) {
    const auto& mesh=problem.mesh;
    const auto g=prepare_vem_mesh(mesh);
    Space s;
    s.points=mesh.points;
    std::set<std::size_t> boundary;
    for(const auto& cell:mesh.cells) {
        for(std::size_t i=0;i<cell.size();++i) {
            const auto a=cell[i], b=cell[(i+1)%cell.size()];
            const VemEdge edge=std::minmax(a,b);
            const auto [it,inserted]=s.edges.emplace(edge,s.points.size());
            if(!inserted) continue;
            const auto& x=mesh.points[a];
            const auto& y=mesh.points[b];
            s.points.push_back({x[0]+(y[0]-x[0])/2,x[1]+(y[1]-x[1])/2});
            if(g.boundary.count(edge)) boundary.insert({a,b,it->second});
        }
    }

    const auto moments=2*s.points.size();
    const auto pressure=moments+2*mesh.cells.size();
    const auto ndof=pressure+3*mesh.cells.size();
    s.reduced.assign(ndof,fixed);
    s.prescribed.assign(ndof,0);
    for(auto i:boundary) {
        const auto value=sample(problem.boundary,s.points[i]);
        for(int d=0;d<2;++d) s.prescribed[2*i+d]=value[d];
    }
    // Remove one constant-pressure increment. Keep its continuity equation
    // in the residual check, even though it is absent from the linear solve.
    for(std::size_t i=0;i<ndof;++i)
        if(i!=pressure&&(i>=moments||!boundary.count(i/2))) s.reduced[i]=s.nfree++;

    long double flux=0,scale=0;
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const auto& cell=mesh.cells[e];
        std::vector<VemPoint> polygon;
        Cell c;
        for(auto a:cell) {
            polygon.push_back(mesh.points[a]);
            c.id.insert(c.id.end(),{2*a,2*a+1});
        }
        for(std::size_t i=0;i<cell.size();++i) {
            const auto a=cell[i], b=cell[(i+1)%cell.size()];
            const VemEdge edge=std::minmax(a,b);
            const auto m=s.edges.at(edge);
            c.id.insert(c.id.end(),{2*m,2*m+1});
            if(!g.boundary.count(edge)) continue;
            // Simpson integration of the quadratic boundary trace, including holes.
            const long double sign=g.projections[e].counterclockwise?1:-1;
            const VemPoint n={mesh.points[b][1]-mesh.points[a][1],mesh.points[a][0]-mesh.points[b][0]};
            for(auto j:{a,m,b}) {
                const long double w=j==m?4:1;
                const auto x=s.prescribed[2*j],y=s.prescribed[2*j+1];
                flux+=sign*w*(n[0]*x+n[1]*y);
                scale+=w*std::hypot(n[0],n[1])*std::hypot(x,y);
            }
        }
        c.id.insert(c.id.end(),{moments+2*e,moments+2*e+1});
        c.p=pressure+3*e;
        c.op=element(polygon);
        c.force=problem.force?c.op.load(problem.force):Vector(c.op.nv,0);
        s.cells.push_back(std::move(c));
    }
    if(!std::isfinite(flux)||std::abs(flux)>512*std::numeric_limits<double>::epsilon()*scale)
        throw std::runtime_error("Incompatible VEM flow Dirichlet data: nonzero net flux");
    return s;
}

Vector gather(const Cell& c,const Vector& x) {
    Vector u(c.op.nv);
    for(std::size_t i=0;i<u.size();++i) u[i]=x[c.id[i]];
    return u;
}

// div u_h is P1. For its three moments b and Gram matrix G=LL^T,
// ||div u_h||_E = ||L^{-1} b||. No sampling of the velocity projection.
double divergence_norm(const Vector& G,const double* b) {
    double L[3][3]{},z[3]{};
    for(int i=0;i<3;++i) {
        z[i]=b[i];
        for(int j=0;j<=i;++j) {
            double a=G[3*i+j];
            for(int k=0;k<j;++k) a-=L[i][k]*L[j][k];
            if(j<i) {
                L[i][j]=a/L[j][j];
                z[i]-=L[i][j]*z[j];
            } else {
                if(!(a>0)) throw std::runtime_error("Degenerate VEM pressure Gram matrix");
                L[i][i]=std::sqrt(a);
                z[i]/=L[i][i];
            }
        }
    }
    return std::hypot(z[0],z[1],z[2]);
}

struct Residual {
    Vector rhs, divergence;
    double norm=0, div_norm=0;
};

Residual evaluate(const Space& s,const Problem& p,double rate,const Vector& x,const Vector& old) {
    Residual r;
    r.rhs.resize(s.nfree);
    Vector full(x.size());
    for(const auto& c:s.cells) {
        const auto& op=c.op;
        const auto n=op.nv;
        const auto u=gather(c,x);
        Vector adv(n);
        if(p.convection) op.advect(u,u,adv);
        for(std::size_t i=0;i<n;++i) {
            double a=p.density*adv[i]-c.force[i];
            for(std::size_t j=0;j<n;++j) {
                a+=p.viscosity*op.stiffness[i*n+j]*u[j];
                if(rate) a+=rate*op.mass[i*n+j]*(u[j]-old[c.id[j]]);
            }
            for(int k=0;k<3;++k) {
                const auto b=op.B[k*n+i];
                a-=b*x[c.p+k];
                full[c.p+k]-=b*u[i];
            }
            full[c.id[i]]+=a;
        }
        const double d=divergence_norm(op.pressure_mass,&full[c.p]);
        r.divergence.push_back(d);
        r.div_norm=std::hypot(r.div_norm,d);
    }
    for(std::size_t i=0;i<full.size();++i) {
        if(!std::isfinite(full[i])) throw std::runtime_error("Non-finite VEM flow residual");
        const auto j=s.reduced[i];
        if(j!=fixed) r.rhs[j]=-full[i];
        if(j!=fixed||i==s.cells.front().p) r.norm=std::hypot(r.norm,full[i]);
    }
    if(!std::isfinite(r.norm)||!std::isfinite(r.div_norm))
        throw std::runtime_error("Non-finite VEM flow norm");
    return r;
}

std::vector<Triplet> jacobian(const Space& s,const Problem& p,double rate,const Vector& x) {
    std::vector<Triplet> entries;
    for(const auto& c:s.cells) {
        const auto& op=c.op;
        const auto n=op.nv;
        const auto u=gather(c,x);
        Vector du(n),col(n);
        for(std::size_t j=0;j<n;++j) {
            const auto J=s.reduced[c.id[j]];
            if(J==fixed) continue;
            if(p.convection) {
                std::fill(col.begin(),col.end(),0);
                du[j]=1;
                op.tangent(u,du,col);
                du[j]=0;
            }
            for(std::size_t i=0;i<n;++i) {
                const auto I=s.reduced[c.id[i]];
                if(I==fixed) continue;
                const double a=p.viscosity*op.stiffness[i*n+j]+rate*op.mass[i*n+j]+p.density*col[i];
                entries.push_back({I,J,a});
            }
            for(int k=0;k<3;++k) {
                const auto K=s.reduced[c.p+k];
                if(K==fixed) continue;
                const auto b=-op.B[k*n+j];
                entries.push_back({K,J,b});
                entries.push_back({J,K,b});
            }
        }
        for(int k=0;k<3;++k) {
            const auto K=s.reduced[c.p+k];
            if(K!=fixed) entries.push_back({K,K,0}); // structural diagonal for sparse factorization
        }
    }
    for(auto t:entries)
        if(!std::isfinite(t.value)) throw std::runtime_error("Non-finite VEM flow Jacobian");
    return entries;
}

void normalize(const Space& s,Vector& x) {
    // X and Y are centered at the area centroid. Only constant coefficients
    // contribute to the integral. Shift before the final residual evaluation.
    long double sum=0,area=0;
    for(const auto& c:s.cells) {
        sum+=static_cast<long double>(x[c.p])*c.op.area;
        area+=c.op.area;
    }
    for(const auto& c:s.cells) x[c.p]-=static_cast<double>(sum/area);
}

} // namespace

Result solve(const Problem& p,const LinearSolve& linear) {
    if(!p.boundary||!linear||!(p.density>0)||!std::isfinite(p.density)
       ||!(p.viscosity>0)||!std::isfinite(p.viscosity)||!std::isfinite(p.dt)||p.dt<0
       ||!p.steps||(p.dt==0&&p.steps!=1)||!p.max_iterations
       ||!(p.tolerance>0)||!std::isfinite(p.tolerance))
        throw std::runtime_error("Invalid VEM flow parameters");
    const double rate=p.dt>0?p.density/p.dt:0;
    if(!std::isfinite(rate)||(p.dt>0&&rate==0)) throw std::runtime_error("Invalid VEM time scale");
    const auto s=prepare(p);
    Result result;
    result.dofs=s.reduced.size();
    Vector x(result.dofs);
    if(p.initial) for(std::size_t i=0;i<s.points.size();++i) {
        const auto value=sample(p.initial,s.points[i]);
        for(int d=0;d<2;++d) x[2*i+d]=value[d];
    }
    for(std::size_t step=0;step<p.steps;++step) {
        const Vector old=x;
        for(std::size_t i=0;i<2*s.points.size();++i)
            if(s.reduced[i]==fixed) x[i]=s.prescribed[i];
        auto r=evaluate(s,p,rate,x,old);
        std::size_t updates=0;
        while(r.norm>p.tolerance||r.div_norm>p.tolerance) {
            if(updates==p.max_iterations) throw std::runtime_error("VEM flow Newton did not converge");
            const auto dx=linear(s.nfree,jacobian(s,p,rate,x),r.rhs);
            if(dx.size()!=s.nfree||!std::all_of(dx.begin(),dx.end(),[](double a){return std::isfinite(a);}))
                throw std::runtime_error("Invalid VEM flow linear update");
            for(double alpha=1;;alpha*=0.5) {
                Vector trial=x;
                for(std::size_t i=0;i<x.size();++i)
                    if(s.reduced[i]!=fixed) trial[i]+=alpha*dx[s.reduced[i]];
                normalize(s,trial);
                auto next=evaluate(s,p,rate,trial,old);
                if(std::hypot(next.norm,next.div_norm)<std::hypot(r.norm,r.div_norm)
                   ||(next.norm<=p.tolerance&&next.div_norm<=p.tolerance)) {
                    x.swap(trial);
                    r=std::move(next);
                    break;
                }
                if(alpha<=1./1024) throw std::runtime_error("VEM flow Newton line search failed");
            }
            ++updates;
            ++result.iterations;
        }
        result.residual=r.norm;
        result.divergence_l2=r.div_norm;
        result.divergence=std::move(r.divergence);
    }
    for(std::size_t i=0;i<p.mesh.points.size();++i) result.velocity.push_back({x[2*i],x[2*i+1]});
    for(const auto& [edge,i]:s.edges) result.midpoints[edge]={x[2*i],x[2*i+1]};
    for(const auto& c:s.cells) {
        result.moments.push_back({x[c.id[c.op.nv-2]],x[c.id[c.op.nv-1]]});
        result.pressure.push_back({x[c.p],x[c.p+1],x[c.p+2]});
    }
    return result;
}
} // namespace eonsim::vem_flow
