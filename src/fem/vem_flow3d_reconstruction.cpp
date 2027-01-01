#include "eonsim/vem_flow3d_reconstruction.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
void require(bool ok) {
    if(!ok) throw std::runtime_error("Invalid polyhedral H(div) reconstruction");
}
Point operator+(Point a,Point b) {return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
Point operator-(Point a,Point b) {return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
Point operator*(double a,Point b) {return {a*b[0],a*b[1],a*b[2]};}
double dot(Point a,Point b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Point cross(Point a,Point b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
void finite(const Vector& a) {
    for(double v:a) require(std::isfinite(v));
}

// Pin the last graph potential and factor the positive definite minor.
// Each column of rhs corresponds to one virtual basis function.
void equilibrate(Vector& L,Vector& rhs,std::size_t m,std::size_t n) {
    for(std::size_t i=0;i+1<m;++i) {
        for(std::size_t j=0;j<=i;++j) {
            double a=L[i*m+j];
            for(std::size_t k=0;k<j;++k) a-=L[i*m+k]*L[j*m+k];
            if(j==i) {
                require(a>0);
                L[i*m+j]=std::sqrt(a);
            } else L[i*m+j]=a/L[j*m+j];
        }
        for(std::size_t j=0;j<i;++j) for(std::size_t d=0;d<n;++d)
            rhs[i*n+d]-=L[i*m+j]*rhs[j*n+d];
        for(std::size_t d=0;d<n;++d) rhs[i*n+d]/=L[i*m+i];
    }
    std::fill(rhs.end()-n,rhs.end(),0.);
    for(std::size_t j=m-1;j>0;--j) {
        const auto i=j-1;
        for(std::size_t k=i+1;k+1<m;++k) for(std::size_t d=0;d<n;++d)
            rhs[i*n+d]-=L[k*m+i]*rhs[k*n+d];
        for(std::size_t d=0;d<n;++d) rhs[i*n+d]/=L[i*m+i];
    }
}
} // namespace

Reconstruction reconstruct(const Element& e) {
    Reconstruction r;
    const auto n=e.B.size(),m=e.triangles.size();
    require(n>=12 && n==3*e.nodes.size() && m>=4 && m<=Vector().max_size()/m
            && m<=Vector().max_size()/12/n && e.mean.size()==3*n && e.gradient.size()==9*n);
    r.n=n;
    r.apex=e.kernel_point;
    r.triangles=e.triangles;
    r.points.resize(m);
    r.volumes.resize(m);
    r.basis.resize(12*m*n);
    r.curl.resize(3*n);
    for(int i=0;i<3;++i) {
        const int j=(i+1)%3,k=(i+2)%3;
        for(std::size_t d=0;d<n;++d)
            r.curl[i*n+d]=e.gradient[(3*k+j)*n+d]-e.gradient[(3*j+k)*n+d];
    }

    // Start with the affine energy projector P. Its divergence is already
    // B/|K|. Only the exterior normal trace needs a solenoidal correction.
    Vector potential(m*n),L(m*m);
    struct Side {std::size_t t;int opposite;};
    struct Link {Side left,right;double area;};
    std::vector<Link> links;
    std::map<std::pair<int,int>,Side> open;
    for(std::size_t t=0;t<m;++t) {
        const auto& tri=r.triangles[t];
        auto& x=r.points[t];
        x[0]=r.apex;
        for(int j=0;j<3;++j) x[j+1]=e.nodes.at(tri[j]);
        const auto normal=.5*cross(x[2]-x[1],x[3]-x[1]);
        const double volume=dot(x[1]-x[0],normal)/3;
        require(volume>0 && std::isfinite(volume));
        r.volumes[t]=volume;
        for(int j=0;j<3;++j) {
            const int a=tri[(j+1)%3],b=tri[(j+2)%3];
            auto [it,fresh]=open.emplace(std::minmax(a,b),Side{t,j+1});
            if(fresh) continue;
            const auto s=it->second;
            open.erase(it);
            const auto v=.5*cross(e.nodes[a]-r.apex,e.nodes[b]-r.apex);
            const double area=std::hypot(v[0],v[1],v[2]);
            require(area>0 && s.t!=t);
            links.push_back({s,{t,j+1},area});
            L[s.t*m+s.t]+=area;
            L[t*m+t]+=area;
            L[t*m+s.t]-=area;
            L[s.t*m+t]-=area;
        }
        for(int k=0;k<4;++k) {
            const auto offset=x[k]-e.center;
            for(std::size_t d=0;d<n;++d) {
                Point value{};
                for(int i=0;i<3;++i) {
                    value[i]=e.mean[i*n+d];
                    for(int j=0;j<3;++j) value[i]+=offset[j]*e.gradient[(3*i+j)*n+d];
                }
                if(k) {
                    const double flux=(d/3==std::size_t(tri[k-1])?normal[d%3]:0.)-dot(normal,value);
                    potential[t*n+d]+=flux/3;
                    // For outward area N_j of the face opposite x_j,
                    // N_j = -3|T| grad(lambda_j). The dual vector at x_k
                    // is (x_k-x_j)/(3|T|), j != k. Exterior here has j=0.
                    value=value+(flux/(3*volume))*(x[k]-x[0]);
                }
                for(int i=0;i<3;++i) r.basis[(12*t+3*k+i)*n+d]=value[i];
            }
        }
    }
    require(open.empty());
    // Solve L lambda = exterior error. Outward flux from t to s is
    // area*(lambda_s-lambda_t), minimizing the area-weighted correction
    // of the interior normal values under all tetrahedral balances.
    equilibrate(L,potential,m,n);
    for(const auto& link:links) {
        auto lift=[&](Side a,Side b) {
            const auto t=a.t;
            const auto& x=r.points[t];
            for(int k=0;k<4;++k) if(k!=a.opposite) {
                const auto dual=(link.area/(3*r.volumes[t]))*(x[k]-x[a.opposite]);
                for(int i=0;i<3;++i) for(std::size_t d=0;d<n;++d)
                    r.basis[(12*t+3*k+i)*n+d]+=dual[i]*(potential[b.t*n+d]-potential[t*n+d]);
            }
        };
        lift(link.left,link.right);
        lift(link.right,link.left);
    }
    finite(r.basis);
    return r;
}

std::vector<Reconstruction::Tet> Reconstruction::apply(const Vector& u) const {
    require(n && u.size()==n);
    finite(u);
    std::vector<Tet> values(points.size());
    for(std::size_t t=0;t<points.size();++t) for(int j=0;j<4;++j) for(int i=0;i<3;++i)
        values[t][j][i]=std::inner_product(u.begin(),u.end(),basis.data()+(12*t+3*j+i)*n,0.);
    return values;
}

void Reconstruction::add_transpose(std::size_t t,const Tet& w,Vector& out) const {
    for(int j=0;j<4;++j) for(int i=0;i<3;++i) {
        const auto p=basis.data()+(12*t+3*j+i)*n;
        for(std::size_t d=0;d<n;++d) out[d]+=p[d]*w[j][i];
    }
}

Vector Reconstruction::load(const std::function<Point(Point)>& force) const {
    require(n && bool(force));
    Vector out(n);
    for(std::size_t t=0;t<points.size();++t) {
        const auto& x=points[t];
        const Point center=.25*(x[0]+x[1]+x[2]+x[3]);
        // Cubic-exact five-point rule, at the centroid and permutations
        // of (1/2,1/6,1/6,1/6). Integrate f times each barycentric hat.
        Tet w;
        w.fill((-.2*volumes[t])*force(center));
        for(int k=0;k<4;++k) {
            const Point f=(.45*volumes[t])*force(center+(1./3)*(x[k]-center));
            for(int j=0;j<4;++j) w[j]=w[j]+(k==j?.5:1./6)*f;
        }
        add_transpose(t,w,out);
    }
    finite(out);
    return out;
}

void Reconstruction::rotate(const Vector& u,const Vector& v,Vector& out) const {
    require(n && u.size()==n && out.size()==n);
    finite(u);
    Point omega{};
    for(int i=0;i<3;++i)
        omega[i]=std::inner_product(u.begin(),u.end(),curl.data()+i*n,0.);
    const auto values=apply(v);
    for(std::size_t t=0;t<points.size();++t) {
        const auto& a=values[t];
        const Point sum=a[0]+a[1]+a[2]+a[3];
        Tet w;
        for(int j=0;j<4;++j) w[j]=(volumes[t]/20)*cross(omega,sum+a[j]);
        add_transpose(t,w,out);
    }
    finite(out);
}
void Reconstruction::tangent(const Vector& u,const Vector& du,Vector& out) const {
    rotate(u,du,out);
    rotate(du,u,out);
}
} // namespace eonsim::flow3d
