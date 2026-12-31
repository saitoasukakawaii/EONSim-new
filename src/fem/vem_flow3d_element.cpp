#include "eonsim/vem_flow3d_element.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
using Triangle=std::array<int,3>;
using Tensor=std::array<Point,3>;
constexpr double tol=256*std::numeric_limits<double>::epsilon();

void require(bool valid) {
    if(!valid) throw std::runtime_error("Invalid or unresolved VEM flow polyhedron");
}
void finite(const Vector& a) {
    for(double v:a) require(std::isfinite(v));
}
Point operator+(Point a,Point b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
Point operator-(Point a,Point b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
Point operator*(double s,Point a) { return {s*a[0],s*a[1],s*a[2]}; }
double dot(Point a,Point b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Point cross(Point a,Point b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double norm(Point a) { return std::hypot(a[0],a[1],a[2]); }

// Orient by shared edges, not by the vertex mean, which may be outside
// the visibility kernel. A closed star-shaped surface is a single sphere.
void surface(Element& e,std::vector<Point>& x,const std::vector<Face>& faces) {
    const int nv=static_cast<int>(x.size()),nf=static_cast<int>(faces.size());
    struct Edge { int face, direction; bool paired=false; };
    std::map<std::pair<int,int>,Edge> seen;
    std::vector<bool> used(nv);
    std::vector<std::vector<std::pair<int,int>>> graph(nf);
    for(int i=0;i<nf;++i) {
        const auto& f=faces[i];
        require(f.size()>=3&&f.size()<=std::size_t(nv));
        std::set<int> visited;
        Point a{};
        int prev=f.back();
        for(int j:f) {
            require(j>=0&&j<nv&&visited.insert(j).second);
            used[j]=true;
            a=a+x[j];
            const int direction=prev<j?1:-1;
            auto [it,first]=seen.emplace(std::minmax(prev,j),Edge{i,direction});
            if(!first) {
                auto& other=it->second;
                require(!other.paired&&other.face!=i);
                other.paired=true;
                const int relation=-direction*other.direction;
                graph[i].push_back({other.face,relation});
                graph[other.face].push_back({i,relation});
            }
            prev=j;
        }
        x.push_back((1./f.size())*a);
    }
    require(seen.size()+2==x.size()&&std::find(used.begin(),used.end(),false)==used.end());
    for(const auto& item:seen) require(item.second.paired);
    std::vector<int> sign(nf),queue{0};
    sign[0]=1;
    for(std::size_t j=0;j<queue.size();++j) {
        const int a=queue[j];
        for(auto [b,t]:graph[a]) {
            if(!sign[b]) { sign[b]=sign[a]*t; queue.push_back(b); }
            require(sign[b]==sign[a]*t);
        }
    }
    require(queue.size()==faces.size());
    double volume6=0;
    for(int i=0;i<nf;++i) {
        const auto& f=faces[i];
        const int center=nv+i;
        Point normal{};
        int a=f.back();
        for(int b:f) {
            normal=normal+cross(x[a]-x[center],x[b]-x[center]);
            a=b;
        }
        require(norm(normal)>tol);
        normal=(1/norm(normal))*normal;
        for(int b:f) {
            const auto area=cross(x[a]-x[center],x[b]-x[center]);
            require(dot(area,normal)>tol);
            e.triangles.push_back(sign[i]>0?Triangle{a,b,center}:Triangle{b,a,center});
            volume6+=sign[i]*dot(x[center],area);
            a=b;
        }
    }
    require(std::abs(volume6)>tol);
    if(volume6<0) for(auto& t:e.triangles) std::swap(t[0],t[1]);
}

// On violation, a feasible point must exist on the new supporting plane.
// Clip a square in that plane by all earlier triangle half-spaces.
bool feasible(const std::vector<Point>& x,const std::vector<Triangle>& triangles,double margin,Point& p) {
    struct Plane { Point normal; double distance; };
    std::vector<Plane> planes;
    p={};
    for(const auto& a:x) p=p+a;
    p=(1./x.size())*p;
    for(auto [i,j,k]:triangles) {
        auto n=cross(x[j]-x[i],x[k]-x[i]);
        n=(1/norm(n))*n;
        const double d=dot(n,x[i])-margin;
        // Coplanar fan triangles can disagree by roundoff after motion.
        // Avoid re-clipping a point against its own supporting plane.
        // The final clearance check still enforces half the full margin.
        if(dot(n,p)>d+tol) {
            auto u=cross(n,std::abs(n[0])<.75?Point{1,0,0}:Point{0,1,0});
            u=(3/norm(u))*u;
            const auto v=cross(n,u),o=d*n;
            std::vector<Point> face{o+u+v,o-u+v,o-u-v,o+u-v},next;
            for(const auto& plane:planes) {
                next.clear();
                auto a=face.back();
                double va=dot(plane.normal,a)-plane.distance-tol;
                for(auto b:face) {
                    const double vb=dot(plane.normal,b)-plane.distance-tol;
                    if((va>0)!=(vb>0)) next.push_back(a+(va/(va-vb))*(b-a));
                    if(vb<=0) next.push_back(b);
                    a=b;
                    va=vb;
                }
                if(next.empty()) return false;
                face.swap(next);
            }
            p={};
            for(auto a:face) p=p+a;
            p=(1./face.size())*p;
        }
        planes.push_back({n,d});
    }
    for(auto s:planes) if(dot(s.normal,p)>=s.distance+.5*margin) return false;
    return true;
}

Point kernel(const std::vector<Point>& x,const std::vector<Triangle>& triangles) {
    // An epsilon-clearance kernel point can make solid angles near a
    // reentrant edge inaccurate. Prefer a resolvable interior clearance.
    Point p{};
    for(double margin:{1e-3,1e-6,1e-9,8*tol})
        if(feasible(x,triangles,margin,p)) return p;
    throw std::runtime_error("No resolved visibility kernel in VEM flow polyhedron");
}

// Tetrahedra are used for geometric moments only, never for basis functions.
Tensor moments(Element& e,std::vector<Point>& x,double& volume) {
    const auto p=kernel(x,e.triangles);
    Point c{};
    double omega=0;
    Vector weights;
    for(auto [i,j,k]:e.triangles) {
        const auto a=x[i]-p,b=x[j]-p,d=x[k]-p;
        const double det=dot(a,cross(b,d));
        require(det>0);
        // Exclude multiply wrapped surfaces with locally consistent normals.
        omega+=2*std::atan2(det,norm(a)*norm(b)*norm(d)+dot(a,b)*norm(d)
                           +dot(b,d)*norm(a)+dot(d,a)*norm(b));
        volume+=det/6;
        c=c+(det/24)*(a+b+d);
        weights.push_back(det/6);
    }
    require(volume>tol&&std::abs(omega-4*std::acos(-1.))<1e-7);
    c=p+(1/volume)*c;
    const Point base=e.nodes.front();
    e.center=base+e.h*c;
    e.kernel_point=base+e.h*p;
    for(std::size_t j=e.nodes.size();j<x.size();++j) e.nodes.push_back(base+e.h*x[j]);
    for(auto& a:x) a=a-c;
    Tensor M{};
    std::size_t q=0;
    for(auto [i,j,k]:e.triangles) {
        const double w=weights[q++]/20;
        const auto sum=p-c+x[i]+x[j]+x[k];
        for(auto a:{p-c,x[i],x[j],x[k],sum})
            for(int r=0;r<3;++r) for(int s=0;s<3;++s) M[r][s]+=w*a[r]*a[s];
    }
    return M;
}

// Coefficients of the P1 velocity projection. Symmetric first moments
// follow from integration by parts with X_i X_j and the constant divergence.
// The three complementary rotational moments match the energy projection.
void projections(Element& e,const std::vector<Point>& x,double volume,const Tensor& M) {
    const auto n=3*x.size();
    e.B.assign(n,0);
    e.mean.assign(3*n,0);
    e.gradient.assign(9*n,0);
    e.first_moment.assign(9*n,0);
    e.slope.assign(9*n,0);
    for(const auto& t:e.triangles) {
        const auto a=x[t[0]],b=x[t[1]],c=x[t[2]],sum=a+b+c;
        const auto N=.5*cross(b-a,c-a);
        for(int i:t) for(int d=0;d<3;++d) {
            const auto j=3*i+d;
            e.B[j]+=N[d]/3;
            const auto s=sum+x[i];
            for(int r=0;r<3;++r) {
                e.mean[r*n+j]+=N[d]*s[r]/(12*volume);
                e.gradient[(3*d+r)*n+j]+=N[r]/(3*volume);
                for(int k=0;k<3;++k)
                    e.first_moment[(3*r+k)*n+j]+=N[d]*(s[r]*s[k]+x[i][r]*x[i][k]
                                             +a[r]*a[k]+b[r]*b[k]+c[r]*c[k])/60;
            }
        }
    }
    const Tensor cof{cross(M[1],M[2]),cross(M[2],M[0]),cross(M[0],M[1])};
    const double det=dot(M[0],cof[0]);
    require(det>tol*M[0][0]*M[1][1]*M[2][2]);
    for(std::size_t j=0;j<n;++j) for(int c=0;c<3;++c) {
        Point row{};
        for(int d=0;d<3;++d) {
            double& f=e.first_moment[(3*c+d)*n+j];
            f-=e.B[j]*M[c][d]/volume;
            for(int r=0;r<3;++r)
                f+=e.gradient[(3*c+r)*n+j]*M[r][d]-e.gradient[(3*d+r)*n+j]*M[r][c];
            f*=.5;
            row[d]=f;
        }
        for(int d=0;d<3;++d) e.slope[(3*c+d)*n+j]=dot(cof[d],row)/det;
    }
}

// P^T G P + alpha (I-DP)^T(I-DP), with the 4x4 sample Gramian D^T D
// assembled once for all three velocity components.
Vector form(const std::vector<Point>& x,const Vector& mean,const Vector& gradient,
            const Tensor& M,double volume,double scale,bool mass) {
    const auto n=3*x.size();
    const double alpha=mass?volume:1;
    double H[4][4]{};
    H[0][0]=mass?volume:0;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        H[i+1][j+1]=mass?M[i][j]:(i==j?volume:0);
    for(auto v:x) {
        const double a[]={1,v[0],v[1],v[2]};
        for(int i=0;i<4;++i) for(int j=0;j<4;++j) H[i][j]+=alpha*a[i]*a[j];
    }
    auto P=[&](int c,int i,std::size_t j) {
        return i==0?mean[c*n+j]:gradient[(3*c+i-1)*n+j];
    };
    auto sample=[&](std::size_t i,std::size_t j) {
        const int c=i%3;
        double v=mean[c*n+j];
        for(int d=0;d<3;++d) v+=x[i/3][d]*gradient[(3*c+d)*n+j];
        return v;
    };
    Vector a(n*n);
    for(std::size_t j=0;j<n;++j) {
        double w[3][4]{};
        for(int c=0;c<3;++c) for(int k=0;k<4;++k) for(int l=0;l<4;++l)
            w[c][k]+=H[k][l]*P(c,l,j);
        for(std::size_t i=0;i<=j;++i) {
            double s=alpha*((i==j)-sample(i,j)-sample(j,i));
            for(int c=0;c<3;++c) for(int k=0;k<4;++k) s+=P(c,k,i)*w[c][k];
            a[i*n+j]=a[j*n+i]=s*scale;
        }
    }
    finite(a);
    return a;
}
} // namespace

Element element(const std::vector<Point>& vertices,const std::vector<Face>& faces) {
    require(vertices.size()>=4&&faces.size()>=4);
    const auto limit=std::size_t(std::numeric_limits<int>::max()/3);
    require(vertices.size()<limit&&faces.size()<limit-vertices.size());
    const auto n=3*(vertices.size()+faces.size());
    require(n<=Vector().max_size()/n);
    Element e;
    e.nodes=vertices;
    for(auto a:vertices) for(double v:a) require(std::isfinite(v));
    for(auto a:vertices) for(auto b:vertices) e.h=std::max(e.h,norm(a-b));
    require(std::isnormal(e.h));
    std::vector<Point> x;
    for(auto a:vertices) {
        a=(1/e.h)*(a-vertices.front());
        for(auto b:x) require(norm(a-b)>tol);
        x.push_back(a);
    }
    surface(e,x,faces);
    double V=0;
    const auto M=moments(e,x,V);
    const double h2=e.h*e.h,h3=h2*e.h;
    e.volume=V*h3;
    require(std::isnormal(e.volume));
    projections(e,x,V,M);
    e.mass=form(x,e.mean,e.slope,M,V,h3,true);
    e.stiffness=form(x,e.mean,e.gradient,M,V,e.h,false);
    for(auto& v:e.B) v*=h2;
    for(auto& v:e.gradient) v/=e.h;
    for(auto& v:e.slope) v/=e.h;
    for(auto& v:e.first_moment) v*=h3*e.h;
    finite(e.B);
    finite(e.mean);
    finite(e.gradient);
    finite(e.slope);
    finite(e.first_moment);
    return e;
}

void Element::advect(const Vector& relative,const Vector& u,Vector& out) const {
    const auto n=B.size();
    require(n>0&&relative.size()==n&&u.size()==n&&out.size()==n);
    finite(relative);
    finite(u);
    Tensor g{},s{};
    Point m{};
    for(int c=0;c<3;++c) for(std::size_t i=0;i<n;++i) {
        m[c]+=mean[c*n+i]*relative[i];
        for(int d=0;d<3;++d) {
            g[c][d]+=gradient[(3*c+d)*n+i]*u[i];
            s[c][d]+=slope[(3*c+d)*n+i]*relative[i];
        }
    }
    for(int c=0;c<3;++c) for(int d=0;d<3;++d) {
        const auto a=g[c][d];
        for(std::size_t j=0;j<n;++j) {
            double v=volume*m[d]*mean[c*n+j];
            for(int r=0;r<3;++r) v+=s[d][r]*first_moment[(3*c+r)*n+j];
            out[j]+=a*v;
        }
    }
    finite(out);
}

void Element::kinetic_flux(const Vector& u,const Vector& v,Vector& out) const {
    const auto n=3*nodes.size();
    require(n>0&&u.size()==n&&v.size()==n&&out.size()==n);
    require(&out!=&u && &out!=&v);
    finite(u);
    finite(v);
    for(const auto& t:triangles) {
        const auto normal=cross(nodes[t[1]]-nodes[t[0]],nodes[t[2]]-nodes[t[0]]);
        Point su{},sv{};
        double diagonal=0;
        for(int i:t) for(int d=0;d<3;++d) {
            su[d]+=u[3*i+d];
            sv[d]+=v[3*i+d];
            diagonal+=u[3*i+d]*v[3*i+d];
        }
        // Integral of lambda_i lambda_j lambda_k is twice the area / 120
        // times 1 (distinct), 2 (pair) or 6 (triple). Include the kinetic 1/2.
        const double base=dot(su,sv)+diagonal;
        for(int i:t) {
            double q=base;
            for(int d=0;d<3;++d) {
                const auto a=u[3*i+d],b=v[3*i+d];
                q+=a*sv[d]+b*su[d]+2*a*b;
            }
            for(int d=0;d<3;++d) out[3*i+d]+=normal[d]*(q/240);
        }
    }
    finite(out);
}

Vector swept_mass_flux(const Element& old,const Element& now,double dt) {
    const auto& x=old.nodes;
    const auto& y=now.nodes;
    require(dt>0&&std::isfinite(dt)&&!x.empty()&&x.size()==y.size());
    require(!old.triangles.empty()&&old.triangles==now.triangles);
    const auto n=3*y.size();
    require(n<=Vector().max_size()/n&&old.mass.size()==n*n&&now.mass.size()==n*n);
    Vector flux(n*n);
    for(const auto& f:now.triangles) {
        for(int i:f) require(i>=0&&std::size_t(i)<y.size());
        const auto [a,b,c]=f;
        const auto u=x[b]-x[a],v=x[c]-x[a],s=y[b]-y[a],t=y[c]-y[a];
        // Exact time average of the quadratic oriented triangle area.
        const auto area=(1./12)*(2.*(cross(u,v)+cross(s,t))+cross(u,t)+cross(s,v));
        Point q{};
        for(int i=0;i<3;++i) q[i]=dot(area,y[f[i]]-x[f[i]])/dt;
        const double sum=q[0]+q[1]+q[2];
        for(int i=0;i<3;++i) for(int j=i;j<3;++j) {
            // Barycentric third moments with multiplicities 1, 2, 6.
            const double value=(sum+q[i]+q[j])/(i==j?30.:60.);
            for(int d=0;d<3;++d) {
                const auto row=3*std::size_t(f[i])+d,col=3*std::size_t(f[j])+d;
                flux[row*n+col]+=value;
                if(i!=j) flux[col*n+row]+=value;
            }
        }
    }
    finite(flux);
    return flux;
}

Vector balanced_mesh_transport(const Element& old,const Element& now,double dt,const Vector& F) {
    const auto m=now.nodes.size(),n=3*m;
    require(dt>0&&std::isfinite(dt)&&m>0&&old.nodes.size()==m);
    require(!old.triangles.empty()&&old.triangles==now.triangles);
    require(n<=Vector().max_size()/n&&F.size()==n*n&&old.mass.size()==n*n&&now.mass.size()==n*n);
    require(now.B.size()==n&&now.mean.size()==3*n&&now.gradient.size()==9*n&&
            now.slope.size()==9*n&&now.first_moment.size()==9*n);
    Vector transport(n*n),relative(n),basis(n),column(n);
    for(std::size_t i=0;i<n;++i)
        relative[i]=(old.nodes[i/3][i%3]-now.nodes[i/3][i%3])/dt;
    for(std::size_t j=0;j<n;++j) {
        basis[j]=1;
        std::fill(column.begin(),column.end(),0.);
        now.advect(relative,basis,column);
        basis[j]=0;
        for(std::size_t i=0;i<n;++i) transport[i*n+j]=column[i];
    }
    // Preserve the projected skew part and impose the swept mass balance.
    for(std::size_t i=0;i<n;++i) for(std::size_t j=i;j<n;++j) {
        const auto ij=i*n+j,ji=j*n+i;
        require(F[ij]==F[ji]);
        const double h=(now.mass[ij]-old.mass[ij])/dt-F[ij];
        const double skew=transport[ij]-transport[ji];
        transport[ij]=.5*(h+skew);
        transport[ji]=.5*(h-skew);
    }
    // P projects onto sampled constant vector fields. Store A P by its
    // three distinct columns. Since P A P vanishes by geometric conservation,
    // A - A P + (A P)^T kills constants without changing its symmetric part.
    std::vector<Point> constant(n);
    for(std::size_t i=0;i<n;++i) {
        for(std::size_t j=0;j<n;++j) constant[i][j%3]+=transport[i*n+j];
        for(auto& a:constant[i]) a/=m;
    }
    for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<n;++j)
        transport[i*n+j]+=constant[j][i%3]-constant[i][j%3];

    // Skew splitting alone distorts even steady shear on a translating
    // mesh. Match direct advection from affine trials to non-affine tests
    // and adjust the transpose block with the opposite sign. This leaves
    // both the symmetric sum and the constant nullspace intact.
    // Orthonormalize scalar [1,x,y,z] in the Euclidean trace DoF metric.
    require(now.h>0);
    std::array<Vector,4> q;
    q[0].assign(m,1/std::sqrt(double(m)));
    for(int d=1;d<=3;++d) {
        auto& v=q[d];
        for(const auto& x:now.nodes) v.push_back((x[d-1]-now.center[d-1])/now.h);
        for(int pass=0;pass<2;++pass) for(int k=0;k<d;++k) {
            const double a=std::inner_product(v.begin(),v.end(),q[k].begin(),0.);
            for(std::size_t j=0;j<m;++j) v[j]-=a*q[k][j];
        }
        const double length=std::sqrt(std::inner_product(v.begin(),v.end(),v.begin(),0.));
        require(length>tol);
        for(auto& x:v) x/=length;
    }
    for(int d=1;d<=3;++d) for(int c=0;c<3;++c) {
        // column = (I-P_affine) (C_direct - transport) q_d e_c.
        std::fill(basis.begin(),basis.end(),0.);
        std::fill(column.begin(),column.end(),0.);
        for(std::size_t j=0;j<m;++j) basis[3*j+c]=q[d][j];
        now.advect(relative,basis,column);
        for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<m;++j)
            column[i]-=transport[i*n+3*j+c]*q[d][j];
        for(const auto& v:q) for(int k=0;k<3;++k) {
            double a=0;
            for(std::size_t j=0;j<m;++j) a+=column[3*j+k]*v[j];
            for(std::size_t j=0;j<m;++j) column[3*j+k]-=a*v[j];
        }
        for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<m;++j) {
            const double a=column[i]*q[d][j];
            transport[i*n+3*j+c]+=a;
            transport[(3*j+c)*n+i]-=a;
        }
    }
    finite(transport);
    return transport;
}

} // namespace eonsim::flow3d
