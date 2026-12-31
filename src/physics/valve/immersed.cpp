#include "eonsim/valve/immersed.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace eonsim::valve {
namespace {

constexpr double tol = 128 * std::numeric_limits<double>::epsilon();

Vec operator+(const Vec& a, const Vec& b) {
    return {a[0]+b[0], a[1]+b[1], a[2]+b[2]};
}
Vec operator-(const Vec& a, const Vec& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
Vec operator*(double s, const Vec& a) {
    return {s*a[0], s*a[1], s*a[2]};
}
double dot(const Vec& a, const Vec& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
Vec cross(const Vec& a, const Vec& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double max_abs(const Vec& a) {
    return std::max({std::abs(a[0]),std::abs(a[1]),std::abs(a[2])});
}

void validate(const Points& p, const Points& v, const Points& r) {
    if (p.size()!=v.size() || p.size()!=r.size() || &p==&r || &v==&r)
        throw std::invalid_argument("immersed: incompatible or aliased fields");
    for (std::size_t i=0; i<p.size(); ++i)
        for (int k=0; k<3; ++k)
            if (!std::isfinite(p[i][k]) || !std::isfinite(v[i][k]))
                throw std::invalid_argument("immersed: nonfinite coordinate or velocity");
}

template<class Element>
void check_nodes(const Element& e, std::size_t count) {
    for (int i : e)
        if (i<0 || static_cast<std::size_t>(i)>=count)
            throw std::out_of_range("immersed: node index out of range");
}

struct Box {
    Vec lo, hi;
    void include(const Vec& p) {
        for (int k=0; k<3; ++k) {
            lo[k] = std::min(lo[k],p[k]);
            hi[k] = std::max(hi[k],p[k]);
        }
    }
    bool contains(const Vec& p) const {
        for (int k=0; k<3; ++k)
            if (p[k]<lo[k] || p[k]>hi[k]) return false;
        return true;
    }
};

struct Cell {
    std::size_t index;
    Box box;
    std::array<Vec,4> grad;
    double eps;
};

struct Host {
    const Cell* cell = nullptr;
    std::array<double,4> H{};
};

// Build one bounding-volume hierarchy per assembly, including on ALE updates.
// This keeps the point location independent of the previous nonlinear iterate.
class Locator {
    struct Node {
        Box box;
        std::size_t begin, end, left=0, right=0;
    };
    const Points& grid;
    const Tets& tets;
    std::vector<Cell> cells;
    std::vector<Node> tree;

    std::size_t build(std::size_t begin, std::size_t end) {
        Box bounds = cells[begin].box;
        for (std::size_t i=begin+1; i<end; ++i) {
            bounds.include(cells[i].box.lo);
            bounds.include(cells[i].box.hi);
        }
        const auto id = tree.size();
        tree.push_back({bounds,begin,end});
        if (end-begin>8) {
            const Vec span = bounds.hi-bounds.lo;
            const auto k = std::max_element(span.begin(),span.end())-span.begin();
            const auto mid = begin+(end-begin)/2;
            std::nth_element(cells.begin()+begin,cells.begin()+mid,cells.begin()+end,
                [k](const Cell& a, const Cell& b) {
                    return a.box.lo[k]+a.box.hi[k]<b.box.lo[k]+b.box.hi[k];
                });
            const auto left = build(begin,mid);
            const auto right = build(mid,end);
            tree[id].left = left;
            tree[id].right = right;
        }
        return id;
    }

    void query(std::size_t id, const Vec& p, Host& out) const {
        const auto& node = tree[id];
        if (!node.box.contains(p)) return;
        if (node.left) {
            query(node.left,p,out);
            query(node.right,p,out);
            return;
        }
        for (auto i=node.begin; i<node.end; ++i) {
            const auto& c = cells[i];
            if ((out.cell && c.index>=out.cell->index) || !c.box.contains(p)) continue;
            const Vec d = p-grid[tets[c.index][0]];
            std::array<double,4> h{};
            for (int j=1; j<4; ++j) h[j] = dot(c.grad[j],d);
            h[0] = 1-h[1]-h[2]-h[3];
            if (*std::min_element(h.begin(),h.end())>=-c.eps) out = {&c,h};
        }
    }

public:
    Locator(const Points& g, const Tets& t) : grid(g), tets(t) {
        cells.reserve(tets.size());
        for (std::size_t i=0; i<tets.size(); ++i) {
            const auto& e = tets[i];
            check_nodes(e,grid.size());
            const auto& p = grid[e[0]];
            const Vec a = grid[e[1]]-p, b = grid[e[2]]-p, c = grid[e[3]]-p;
            const double det = dot(a,cross(b,c));
            const double h = std::max({max_abs(a),max_abs(b),max_abs(c)});
            if (!std::isfinite(det) || std::abs(det)<=tol*h*h*h)
                throw std::domain_error("immersed: degenerate Tet4 "+std::to_string(i));
            Cell cell{};
            cell.index = i;
            cell.box = {p,p};
            for (int j=1; j<4; ++j) cell.box.include(grid[e[j]]);
            cell.grad[1] = (1/det)*cross(b,c);
            cell.grad[2] = (1/det)*cross(c,a);
            cell.grad[3] = (1/det)*cross(a,b);
            cell.grad[0] = -1.0*(cell.grad[1]+cell.grad[2]+cell.grad[3]);
            const double pad = tol*std::max({h,max_abs(cell.box.lo),max_abs(cell.box.hi)});
            for (int k=0; k<3; ++k) {
                cell.box.lo[k] -= pad;
                cell.box.hi[k] += pad;
            }
            cell.eps = tol;
            for (const auto& grad : cell.grad)
                cell.eps = std::max(cell.eps,pad*max_abs(grad));
            cells.push_back(cell);
        }
        if (!cells.empty()) build(0,cells.size());
    }

    const std::vector<Cell>& candidates() const { return cells; }

    Host find(const Vec& p, std::size_t face, bool required=true) const {
        Host host;
        if (!tree.empty()) query(0,p,host);
        if (required && !host.cell)
            throw std::domain_error("immersed: missing Tet4 host on face "+std::to_string(face));
        return host;
    }
};

// Sample the reference triangle at three symmetric points per lattice cell
// triangle. No derivative of a cut intersection is needed for this fixed rule.
template<class Apply>
void quadrature(int n, const Apply& apply) {
    constexpr double a = 1.0/6.0, b = 2.0/3.0;
    constexpr Vec bary[] = {{b,a,a},{a,b,a},{a,a,b}};
    for (int i=0; i<n; ++i)
        for (int j=0; j<n-i; ++j)
            for (const auto& q : bary) {
                const double s = (i+q[1])/n, t = (j+q[2])/n;
                apply(Vec{1-s-t,s,t});
                if (j<n-i-1) {
                    const double r = (i+1-q[1])/n, w = (j+1-q[2])/n;
                    apply(Vec{1-r-w,r,w});
                }
            }
}

// A P1 field restricted to one intersection triangle is affine. Its
// absolute mean must include the exact zero crossing, even for a tiny
// corner of opposite sign. Areas scale by the product of the edge ratios.
double absolute_mean(Vec q) {
    std::sort(q.begin(),q.end());
    if(q[0]>=0 || q[2]<=0) return std::abs(q[0]+q[1]+q[2])/3;
    const double a=q[1]>=0?-q[0]:q[2],b=std::abs(q[1]),c=q[1]>=0?q[2]:-q[0];
    return (b+c-a+2*a*(a/(a+b))*(a/(a+c)))/3;
}

// Clip in reference Tri3 coordinates. On a shared coplanar facet the cell
// on the positive normal side owns the integral, independently of rank.
// A missing half-space at a physical boundary is caught by the area check.
template<class Integrate>
double intersect(const Locator& locator,const Points& grid,const Tets& tets,
                 const Vec& p,const Vec& a,const Vec& b,const Vec& n,
                 double jac,double& absolute,const Integrate& integrate) {
    Box bounds{p,p};
    bounds.include(p+a); bounds.include(p+b);
    double fraction=0.;
    for(const auto& c:locator.candidates()) {
        bool overlap=true;
        for(int j=0;j<3;++j)
            if(c.box.hi[j]<bounds.lo[j] || c.box.lo[j]>bounds.hi[j]) overlap=false;
        if(!overlap) continue;
        const auto& e=tets[c.index];
        // H_i(B) is affine in the barycentric coordinates B of the shell.
        std::array<Vec,4> H{};
        // Clip both sides of a shared facet with the *same* signed
        // distances, up to a sign. Independent barycentric ratios can
        // lose several digits on an almost coplanar annular cap. The
        // compact volume numbering preserves global node order on ranks.
        std::array<Vec,4> side{};
        for(int i=0;i<4;++i) {
            Tri nodes{e[(i+1)%4],e[(i+2)%4],e[(i+3)%4]};
            std::sort(nodes.begin(),nodes.end());
            const auto& origin=grid[nodes[0]];
            const Vec s=grid[nodes[1]]-origin,t=grid[nodes[2]]-origin;
            const Vec plane=cross(s,t);
            const double den=dot(plane,grid[e[i]]-origin);
            const double eps=tol*max_abs(plane)*std::max({max_abs(s),max_abs(t),max_abs(origin)});
            side[i]={dot(plane,p-origin),dot(plane,(p+a)-origin),dot(plane,(p+b)-origin)};
            for(int j=0;j<3;++j) {
                double& distance=side[i][j];
                if(std::abs(distance)<eps) distance=0.;
                H[i][j]=distance/den;
                if(den<0.) distance=-distance;
            }
        }
        std::array<Vec,10> polygon{},buffer{};
        polygon[0][0]=polygon[1][1]=polygon[2][2]=1.;
        int count=3;
        for(int k=0;k<4 && count>=3;++k) {
            if(side[k]==Vec{}) {
                if(dot(n,c.grad[k])<0.) count=0;
                continue;
            }
            int m=0;
            for(int j=0;j<count;++j) {
                const auto& q=polygon[j];
                const auto& r=polygon[(j+1)%count];
                const double left=dot(q,side[k]),right=dot(r,side[k]);
                if(left>=0.) buffer[m++]=q;
                if((left>0 && right<0) || (left<0 && right>0))
                    buffer[m++]=q+(left/(left-right))*(r-q);
            }
            count=m;
            polygon.swap(buffer);
        }
        auto host=[&](const Vec& B) {
            Host h{&c,{}};
            for(int j=0;j<4;++j) h.H[j]=dot(H[j],B);
            return h;
        };
        for(int j=1;j+1<count;++j) {
            const auto& v=polygon[0];
            const Vec u=polygon[j]-v,w=polygon[j+1]-v;
            const double ratio=std::abs(u[1]*w[2]-u[2]*w[1]);
            if(ratio<tol) continue;
            fraction+=ratio;
            const double area=.5*jac*ratio;
            // Weight zero evaluates the trace without any force or tangent.
            Vec vn{};
            for(int l=0;l<3;++l) {
                const auto& B=polygon[l==0?0:j+l-1];
                vn[l]=integrate(B,host(B),0.);
            }
            absolute+=area*absolute_mean(vn);
            quadrature(1,[&](const Vec& q) {
                const auto B=v+q[1]*u+q[2]*w;
                integrate(B,host(B),area/3);
            });
        }
    }
    return fraction;
}

} // namespace

std::vector<int> candidate_hosts(const Points& grid,const Tets& cells,
                                 const std::vector<int>& global_cells,const Points& x,
                                 const Faces& faces,int subdivisions) {
    if(cells.size()!=global_cells.size() || subdivisions<1 ||
       !std::is_sorted(global_cells.begin(),global_cells.end()))
        throw std::invalid_argument("immersed: invalid global cell order");
    const Locator locator(grid,cells);
    std::vector<int> ids;
    for (const auto& f:faces) {
        check_nodes(f,x.size());
        const Vec a=x[f[1]]-x[f[0]], b=x[f[2]]-x[f[0]];
        quadrature(subdivisions,[&](const Vec& B){
            const auto host=locator.find(x[f[0]]+B[1]*a+B[2]*b,0,false);
            ids.push_back(host.cell?global_cells[host.cell->index]:std::numeric_limits<int>::max());
        });
    }
    return ids;
}

double IBResult::max_face_flux() const {
    double peak=0.;
    for(std::size_t i=0;i+2<normal_moments.size();i+=3)
        peak=std::max(peak,std::abs(normal_moments[i]+normal_moments[i+1]+normal_moments[i+2]));
    return peak;
}

double IBResult::max_linear_moment() const {
    double peak=0.;
    for(double m:normal_moments) peak=std::max(peak,std::abs(m));
    return peak;
}

IBResult immersed(const Points& grid, const Tets& tets, const Points& u,
                  const Points& x, const Faces& faces, const Points& v,
                  double beta_n, double beta_t, Points& fluid_R, Points& shell_R,
                  const Add& velocity, const Add& geometry, int subdivisions,
                  const IBMultiplier* multiplier,
                  const std::vector<unsigned char>* owned_points) {
    validate(grid,u,fluid_R);
    validate(x,v,shell_R);
    if (&fluid_R==&shell_R || &fluid_R==&x || &fluid_R==&v || &shell_R==&grid || &shell_R==&u)
        throw std::invalid_argument("immersed: aliased fields");
    if (grid.size()+x.size()>std::size_t(std::numeric_limits<int>::max()/3))
        throw std::overflow_error("immersed: too many nodes for Cartesian indices");
    if (subdivisions<0 || beta_n<0 || beta_t<0 || !std::isfinite(beta_n) || !std::isfinite(beta_t))
        throw std::invalid_argument("immersed: invalid penalty or subdivision count");

    const int offset = static_cast<int>(grid.size());
    const int first_lambda = 3*static_cast<int>(grid.size()+x.size());
    const int modes=multiplier && multiplier->linear ? 3 : 1;
    if (multiplier) {
        const auto& m=*multiplier;
        if(!(m.compliance>=0 && std::isfinite(m.compliance)) ||
           (!m.linear && m.compliance!=0) || (m.linear && !m.groups.empty()))
            throw std::invalid_argument("immersed: invalid moment space or compliance");
        const auto count=m.lambda.size();
        if (&m.lambda==&m.residual || m.residual.size()!=count ||
            (m.groups.empty()?count!=faces.size()*modes:m.groups.size()!=faces.size()) ||
            count>std::size_t(std::numeric_limits<int>::max()-first_lambda))
            throw std::invalid_argument("immersed: invalid multiplier fields");
        for (int group:m.groups)
            if (group<0 || std::size_t(group)>=count)
                throw std::invalid_argument("immersed: invalid multiplier group");
        for (double value:m.lambda)
            if (!std::isfinite(value))
                throw std::invalid_argument("immersed: nonfinite multiplier");
    }
    const Locator locator(grid,tets);
    IBResult result;
    result.normal_moments.resize(3*faces.size());
    std::size_t sample=0;
    if(owned_points && owned_points->size()!=faces.size()*3*subdivisions*subdivisions)
        throw std::invalid_argument("immersed: invalid integration point mask");
    for (std::size_t face=0; face<faces.size(); ++face) {
        const auto& f = faces[face];
        const int group = !multiplier ? -1 : multiplier->groups.empty()
            ? static_cast<int>(face)*modes : multiplier->groups[face];
        check_nodes(f,x.size());
        const Vec a = x[f[1]]-x[f[0]], b = x[f[2]]-x[f[0]];
        const Vec normal = cross(a,b);
        const double jac = std::sqrt(dot(normal,normal));
        const double h = std::max(max_abs(a),max_abs(b));
        if (!std::isfinite(jac) || jac<=tol*h*h)
            throw std::domain_error("immersed: degenerate Tri3 "+std::to_string(face));
        const Vec n = (1/jac)*normal;

        const auto penalty = [&](const Vec& d) {
            return beta_t*d + ((beta_n-beta_t)*dot(d,n))*n;
        };

        // For continuous P1 velocity, a moving cut contributes opposite
        // boundary terms in the two adjacent tetrahedra. Their sum vanishes.
        // Differentiate the material integrand at fixed B inside each piece.
        auto integrate=[&](const Vec& B,const Host& host,double weight) -> double {
            const auto& e = tets[host.cell->index];
            const auto& H = host.H;
            const auto& grad = host.cell->grad;
            const int node[] = {e[0],e[1],e[2],e[3],offset+f[0],offset+f[1],offset+f[2]};
            // The same C=[H,-B] interpolates velocities and spreads reactions.
            const double C[] = {H[0],H[1],H[2],H[3],-B[0],-B[1],-B[2]};
            Vec d = u[e[0]]-v[f[0]];
            for (int i=1; i<4; ++i) d = d+H[i]*(u[e[i]]-u[e[0]]);
            for (int i=1; i<3; ++i) d = d-B[i]*(v[f[i]]-v[f[0]]);
            const double dn = dot(d,n);
            if(weight==0) return dn;
            result.area+=weight;
            // The modal functions are fixed in material coordinates. Their
            // surface mass matrix is area*I. Restrict compliance to the
            // zero-mean subspace so net fluid cannot cross an entire face.
            const Vec phi{1.,std::sqrt(6.)*(B[0]-B[1]),std::sqrt(2.)*(B[0]+B[1]-2*B[2])};
            double lambda=0.,relax=0.;
            if (multiplier) {
                double higher=0.;
                for(int l=1;l<modes;++l) higher+=phi[l]*multiplier->lambda[group+l];
                lambda=multiplier->lambda[group]+higher;
                relax=multiplier->compliance*higher;
                multiplier->residual[group]+=weight*dn;
                for(int l=1;l<modes;++l) {
                    multiplier->residual[group+l]+=weight*phi[l]*(dn-relax);
                    if(velocity && multiplier->compliance>0.)
                        for(int m=1;m<modes;++m)
                            velocity(first_lambda+group+l,first_lambda+group+m,
                                     -weight*multiplier->compliance*phi[l]*phi[m]);
                }
                result.constraint_power+=weight*dn*lambda;
                result.moment_power+=weight*relax*higher;
            }
            const Vec traction = penalty(d)+lambda*n;
            result.slip += weight*dn*dn;
            result.flux += weight*dn;
            for(int k=0;k<3;++k) result.normal_moments[3*face+k]+=weight*B[k]*dn;
            if(subdivisions) result.abs_flux += weight*std::abs(dn);
            const Vec tangent = d-dn*n;
            result.power += weight*(beta_n*dn*dn+beta_t*dot(tangent,tangent));
            for (int i=0; i<7; ++i) {
                Vec& r = i<4 ? fluid_R[e[i]] : shell_R[f[i-4]];
                r = r+(weight*C[i])*traction;
            }
            if (!velocity && !geometry) return dn;

            for (int k=0; k<3; ++k) {
                Vec axis{};
                axis[k] = 1;
                const Vec pk = penalty(axis);
                Vec du{};
                if (geometry)
                    for (int l=1; l<4; ++l) du = du+grad[l][k]*(u[e[l]]-u[e[0]]);
                for (int j=0; j<7; ++j) {
                    const int col = 3*node[j]+k;
                    if (multiplier && velocity) {
                        const double entry=weight*C[j]*n[k];
                        if (entry!=0) for(int l=0;l<modes;++l) {
                            velocity(first_lambda+group+l,col,entry*phi[l]);
                            velocity(col,first_lambda+group+l,entry*phi[l]);
                        }
                    }
                    Vec dt{};
                    if (geometry) {
                        // dH_i = grad H_i . (B dx - H dgrid) = -C_j grad H_i[k].
                        dt = -C[j]*penalty(du);
                        double dflux = -C[j]*dot(du,n),drelax=0.;
                        if (j>=4) {
                            const int l = j-4;
                            const Vec edge = x[f[(l+1)%3]]-x[f[(l+2)%3]];
                            const Vec dj = (1/jac)*cross(axis,edge);
                            const double dlogA = dot(dj,n);
                            const Vec dn_vec = dj-dlogA*n;
                            dt = dt+dlogA*traction+(beta_n-beta_t)*(dn*dn_vec+dot(d,dn_vec)*n);
                            dt = dt+lambda*dn_vec;
                            // dj includes the normal variation and area stretch.
                            dflux += dot(d,dj);
                            drelax = relax*dlogA;
                        }
                        if (multiplier && (dflux!=0 || drelax!=0)) {
                            geometry(first_lambda+group,col,weight*dflux);
                            for(int l=1;l<modes;++l)
                                geometry(first_lambda+group+l,col,weight*phi[l]*(dflux-drelax));
                        }
                    }
                    for (int i=0; i<7; ++i) {
                        const double dC = (geometry && i<4) ? -C[j]*grad[i][k] : 0.0;
                        for (int m=0; m<3; ++m) {
                            const int row = 3*node[i]+m;
                            if (velocity) {
                                const double val = weight*C[i]*C[j]*pk[m];
                                if (val!=0) velocity(row,col,val);
                            }
                            if (geometry) {
                                const double val = weight*(C[i]*dt[m]+dC*traction[m]);
                                if (val!=0) geometry(row,col,val);
                            }
                        }
                    }
                }
            }
            return dn;
        };
        if(subdivisions>0) {
            quadrature(subdivisions,[&](const Vec& B) {
                if(owned_points && !(*owned_points)[sample++]) return;
                const Vec p=x[f[0]]+B[1]*a+B[2]*b;
                integrate(B,locator.find(p,face),jac/(6.0*subdivisions*subdivisions));
            });
        } else {
            const double covered=intersect(locator,grid,tets,x[f[0]],a,b,n,jac,result.abs_flux,integrate);
            result.coverage.push_back(covered);
            if(!owned_points && !(std::abs(covered-1)<1.e-9))
                throw std::domain_error("immersed: incomplete or overlapping face coverage");
        }
    }
    if (result.area>0) result.slip = std::sqrt(result.slip/result.area);
    return result;
}

} // namespace eonsim::valve
