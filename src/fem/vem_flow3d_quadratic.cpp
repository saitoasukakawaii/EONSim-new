#include "eonsim/vem_flow3d_quadratic.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
using Scalar=std::array<double,10>;
using Coefficients=std::array<double,30>;
using Linear=std::array<double,4>;
constexpr std::array<std::array<int,2>,6> products{{{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}}};

void require(bool good) {
    if(!good) throw std::runtime_error("Invalid quadratic VEM geometry, field or projection");
}
template<class T> void finite(const T& data) {
    for(double a:data) require(std::isfinite(a));
}
Point operator-(Point a,Point b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
Point cross(Point a,Point b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double dot(Point a,Point b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Point local(const Quadratic& q,Point a) {
    a=a-q.center;
    for(auto& v:a) v/=q.h;
    return a;
}
Scalar monomials(Point x) {
    const auto [a,b,c]=x;
    return {1,a,b,c,a*a,a*b,a*c,b*b,b*c,c*c};
}

// Each product m_i m_j is homogeneous about the centroid. Its volume
// integral equals the outward flux of (x-center) m_i m_j / (3+deg_i+deg_j).
// The signed face height works even for cells with an exterior centroid.
void mass_face(std::array<double,100>& gram,const Point (&x)[3],double height) {
    constexpr double points[]={.11270166537925831,.5,.88729833462074169};
    constexpr double weights[]={5./18,4./9,5./18};
    constexpr int degree[]={0,1,1,1,2,2,2,2,2,2};
    for(int a=0;a<3;++a) for(int b=0;b<3;++b) {
        // Duffy's triangle Jacobian raises the first degree from four to five.
        const double s=points[a],t=points[b];
        Point y{};
        for(int d=0;d<3;++d)
            y[d]=s*x[0][d]+(1-s)*(t*x[1][d]+(1-t)*x[2][d]);
        const auto p=monomials(y);
        const double w=2*height*(1-s)*weights[a]*weights[b];
        for(int i=0;i<10;++i) for(int j=0;j<=i;++j)
            gram[10*i+j]+=w*p[i]*p[j]/(3+degree[i]+degree[j]);
    }
}

// Derivatives with respect to X,Y,Z. Physical gradients require 1/h.
struct Derivatives {
    Linear grad[10][3]{};
    double laplace[10]{};
    Derivatives() {
        for(int d=0;d<3;++d) grad[1+d][d][0]=1;
        for(int k=0;k<6;++k) {
            const auto [a,b]=products[k];
            ++grad[4+k][a][1+b];
            ++grad[4+k][b][1+a];
            if(a==b) laplace[4+k]=2;
        }
    }
};

// P2^3 modulo translations and rotations. Retain one triangular half of
// the affine gradient and all quadratics. Each index is 10*component+mode.
constexpr int modes[]={1,2,3,4,5,6,7,8,9,12,13,14,15,16,17,18,19,23,24,25,26,27,28,29};
constexpr int mode_count=sizeof(modes)/sizeof(*modes);

// H_ij = (2 epsilon(p_i),epsilon(v_j)) uses integration by parts. The
// face traction is already accumulated. Subtract div(stress) against
// the virtual means, then store L^{-1} H for G = L L^T on the quotient.
void factor_stress(Vector& h,const Quadratic& q,const Derivatives& basis,
                   const std::array<double,100>& gram) {
    double l[mode_count][mode_count]{};
    for(int i=0;i<mode_count;++i) {
        const int c=modes[i]/10,m=modes[i]%10;
        auto r=h.begin()+i*q.nv;
        for(int d=0;d<3;++d) {
            const double div=((c==d?basis.laplace[m]:0.)+basis.grad[m][d][1+c])
                *q.volume/(q.h*q.h);
            if(div!=0) for(std::size_t k=0;k<q.nv;++k) r[k]-=div*q.mean[d*q.nv+k];
        }
        for(int j=0;j<=i;++j) {
            const int d=modes[j]/10,n=modes[j]%10;
            double mixed=0;
            for(int a=0;a<4;++a) for(int b=0;b<4;++b)
                mixed+=basis.grad[m][d][a]*basis.grad[n][c][b]*q.pressure_mass[4*a+b];
            const double g=(c==d?gram[10*m+n]:0.)+mixed/(q.h*q.h);
            double v=g;
            for(int k=0;k<j;++k) v-=l[i][k]*l[j][k];
            if(i==j) {
                require(v>256*std::numeric_limits<double>::epsilon()*g);
                l[i][i]=std::sqrt(v);
                for(std::size_t k=0;k<q.nv;++k) r[k]/=l[i][i];
            } else {
                l[i][j]=v/l[j][j];
                if(v!=0) for(std::size_t k=0;k<q.nv;++k) r[k]-=l[i][j]*h[j*q.nv+k];
            }
        }
    }
    finite(h);
}

// The nonconstant modes span P2 modulo constants. Reuse one Cholesky
// factorization for all three components and every virtual basis function.
void project(Quadratic& q,const Derivatives& basis,const std::array<double,100>& gram) {
    double L[10][10]{};
    for(int i=1;i<10;++i) for(int j=1;j<=i;++j) {
        double v=gram[10*i+j];
        for(int r=1;r<j;++r) v-=L[i][r]*L[j][r];
        if(i==j) {
            require(v>256*std::numeric_limits<double>::epsilon()*gram[10*i+i]);
            L[i][j]=std::sqrt(v);
        } else L[i][j]=v/L[j][j];
    }
    for(int c=0;c<3;++c) for(std::size_t k=0;k<q.nv;++k) {
        const double mean=q.mean[c*q.nv+k];
        auto at=[&](int i)->double& { return q.projection[(10*c+i)*q.nv+k]; };
        for(int i=1;i<10;++i) {
            // Surface term has already been assembled from P2 traces.
            double v=at(i)-basis.laplace[i]*q.volume/(q.h*q.h)*mean;
            for(int j=1;j<i;++j) v-=L[i][j]*at(j);
            at(i)=v/L[i][i];
        }
        for(int i=9;i>=1;--i) {
            double v=at(i);
            for(int j=i+1;j<=9;++j) v-=L[j][i]*at(j);
            at(i)=v/L[i][i];
        }
        // Fix the constant by the volume mean. First moments vanish at center.
        at(0)=mean;
        for(int i=0;i<6;++i) {
            const auto [a,b]=products[i];
            at(0)-=at(4+i)*q.pressure_mass[4*(1+a)+1+b]/q.volume;
        }
    }
    finite(q.projection);
}

Coefficients coefficients(const Quadratic& q,const Vector& u) {
    require(u.size()==q.nv&&q.nv>0&&q.projection.size()==30*q.nv);
    finite(u);
    Coefficients p{};
    for(int i=0;i<30;++i)
        p[i]=std::inner_product(u.begin(),u.end(),q.projection.begin()+i*q.nv,0.);
    return p;
}
} // namespace

Quadratic quadratic(const Element& e) {
    require(e.nodes.size()>=4&&!e.triangles.empty()&&e.volume>0&&e.h>0&&
            std::isfinite(e.volume)&&std::isfinite(e.h));
    Quadratic q;
    q.h=e.h;
    q.volume=e.volume;
    q.center=e.center;
    q.nodes=e.nodes;
    std::map<std::pair<int,int>,std::size_t> midpoint;
    std::vector<std::array<std::size_t,6>> traces;
    for(const auto& t:e.triangles) {
        for(int i:t) require(i>=0&&std::size_t(i)<e.nodes.size());
        std::array<std::size_t,6> ids{};
        for(int i=0;i<3;++i) {
            const auto [a,b]=std::minmax(t[i],t[(i+1)%3]);
            require(a!=b);
            const auto [it,fresh]=midpoint.emplace(std::make_pair(a,b),q.nodes.size());
            if(fresh) {
                Point x{};
                for(int d=0;d<3;++d) x[d]=.5*e.nodes[a][d]+.5*e.nodes[b][d];
                q.nodes.push_back(x);
                q.edges.push_back({a,b});
            }
            ids[i]=t[i];
            ids[i+3]=it->second;
        }
        traces.push_back(ids);
    }
    require(q.nodes.size()<Vector().max_size()/90-1);
    const auto n=q.nv=3*q.nodes.size()+3;
    q.B.assign(4*n,0);
    q.mean.assign(3*n,0);
    q.pressure_mass.assign(16,0);
    q.pressure_mass[0]=q.volume;
    q.projection.assign(30*n,0);
    q.stress.assign(mode_count*n,0);
    const Derivatives basis;
    const Point apex=local(q,e.kernel_point);
    double volume=0;
    for(const auto& ids:traces) {
        const auto& a=q.nodes[ids[0]];
        const auto& b=q.nodes[ids[1]];
        const auto& c=q.nodes[ids[2]];
        auto normal=cross(b-a,c-a);
        for(auto& v:normal) v*=.5;
        const Point x[]={local(q,a),local(q,b),local(q,c)};
        mass_face(q.mass_gram,x,dot(normal,a-e.center));
        const Point sum{x[0][0]+x[1][0]+x[2][0],x[0][1]+x[1][1]+x[2][1],x[0][2]+x[1][2]+x[2][2]};
        // Exact second moments over the apex tetrahedra. Only geometric
        // moments use this subdivision; all velocity traces remain on faces.
        const double v=dot(normal,a-e.kernel_point)/3;
        require(v>0);
        volume+=v;
        for(int d=0;d<3;++d) for(int r=0;r<3;++r) {
            double m=(sum[d]+apex[d])*(sum[r]+apex[r])+apex[d]*apex[r];
            for(auto y:x) m+=y[d]*y[r];
            q.pressure_mass[4*(d+1)+r+1]+=v*m/20;
        }
        for(int j=0;j<6;++j) {
            // Triangle averages of (1,X,Y,Z) times the six P2 Lagrange
            // functions. Cubic barycentric integration is exact here.
            Linear w{j<3?0.:1./3,0,0,0};
            for(int d=0;d<3;++d)
                w[d+1]=j<3?(3*x[j][d]-sum[d])/60:
                    (sum[d]+x[j-3][d]+x[(j-2)%3][d])/15;
            for(int d=0;d<3;++d) {
                const auto k=3*ids[j]+d;
                q.B[k]+=normal[d]*w[0];
                for(int r=0;r<3;++r) q.mean[r*n+k]+=q.h/q.volume*normal[d]*w[r+1];
            }
            Point grad[10]{};
            for(int i=1;i<10;++i) {
                for(int d=0;d<3;++d)
                    grad[i][d]=std::inner_product(w.begin(),w.end(),basis.grad[i][d].begin(),0.);
                const double flux=dot(grad[i],normal)/q.h;
                for(int d=0;d<3;++d) q.projection[(10*d+i)*n+3*ids[j]+d]+=flux;
            }
            for(int i=0;i<mode_count;++i) {
                const int component=modes[i]/10,m=modes[i]%10;
                for(int d=0;d<3;++d)
                    q.stress[i*n+3*ids[j]+d]+=normal[component]*grad[m][d]/q.h;
            }
        }
    }
    require(std::abs(volume-q.volume)<1e-9*q.volume);
    // Integral of v_d = integral_boundary (x_d-c_d) v.n
    //                   - integral_cell (x_d-c_d) div v.
    for(int d=0;d<3;++d) {
        q.B[(1+d)*n+n-3+d]=q.volume/q.h;
        q.mean[d*n+n-3+d]=-1;
    }
    for(int i=1;i<10;++i) for(int j=1;j<=i;++j) {
        double v=0;
        for(int d=0;d<3;++d) for(int a=0;a<4;++a) for(int b=0;b<4;++b)
            v+=basis.grad[i][d][a]*basis.grad[j][d][b]*q.pressure_mass[4*a+b];
        q.gram[10*i+j]=q.gram[10*j+i]=v/(q.h*q.h);
    }
    finite(q.B);
    finite(q.mean);
    finite(q.pressure_mass);
    finite(q.gram);
    for(int i=0;i<10;++i) for(int j=0;j<i;++j) q.mass_gram[10*j+i]=q.mass_gram[10*i+j];
    finite(q.mass_gram);
    // Symmetric traction has the full-gradient part plus its transpose.
    for(int i=0;i<mode_count;++i) for(std::size_t j=0;j<n;++j)
        q.stress[i*n+j]+=q.projection[modes[i]*n+j];
    factor_stress(q.stress,q,basis,q.gram);
    project(q,basis,q.gram);

    // D samples a vector polynomial in the same order as the input DoFs.
    // The boundary part is block diagonal with identical scalar blocks.
    const auto start=10*q.nodes.size();
    q.samples.resize(start+90);
    for(std::size_t i=0;i<q.nodes.size();++i) {
        const auto m=monomials(local(q,q.nodes[i]));
        std::copy(m.begin(),m.end(),q.samples.begin()+10*i);
    }
    for(int r=0;r<3;++r) for(int d=0;d<3;++d) for(int i=0;i<10;++i)
        for(int k=0;k<4;++k)
            q.samples[start+30*r+10*d+i]+=basis.grad[i][d][k]*q.pressure_mass[4*(r+1)+k]/q.volume;
    finite(q.samples);
    return q;
}

Vector Quadratic::apply(const Vector& u) const { return action(u,Form::Gradient); }
Vector Quadratic::mass(const Vector& u) const { return action(u,Form::Mass); }
Vector Quadratic::strain(const Vector& u) const { return action(u,Form::Strain); }

Vector Quadratic::action(const Vector& u,Form form) const {
    const auto p=coefficients(*this,u);
    const auto start=10*nodes.size();
    require(nv==3*nodes.size()+3&&samples.size()==start+90);
    Vector out(nv);
    Coefficients y{};
    if(form!=Form::Strain) {
        const auto& g=form==Form::Mass?mass_gram:gram;
        for(int d=0;d<3;++d) for(int i=0;i<10;++i)
            for(int j=0;j<10;++j) y[10*d+i]+=g[10*i+j]*p[10*d+j];
    }
    // All forms add scale * (I-DP)^T (I-DP). This vanishes on P2 even
    // when the consistent part uses the separate stress projection.
    const double scale=form==Form::Mass?volume/nodes.size():h;
    for(std::size_t k=0;k<nv;++k) {
        const bool interior=k>=nv-3;
        const auto entry=samples.begin()+(interior?start+30*(k-(nv-3)):10*(k/3));
        const int offset=interior?0:10*int(k%3),count=interior?30:10;
        out[k]=scale*(u[k]-std::inner_product(entry,entry+count,p.begin()+offset,0.));
        for(int i=0;i<count;++i) y[offset+i]-=out[k]*entry[i];
    }
    for(int i=0;i<30;++i) for(std::size_t k=0;k<nv;++k) out[k]+=projection[i*nv+k]*y[i];
    if(form==Form::Strain) {
        require(stress.size()==mode_count*nv);
        for(int i=0;i<mode_count;++i) {
            const auto r=stress.begin()+i*nv;
            const double v=std::inner_product(u.begin(),u.end(),r,0.);
            for(std::size_t k=0;k<nv;++k) out[k]+=r[k]*v;
        }
    }
    finite(out);
    return out;
}

Point Quadratic::value(const Vector& u,Point x) const {
    const auto p=coefficients(*this,u);
    const auto m=monomials(local(*this,x));
    Point v{};
    for(int d=0;d<3;++d) v[d]=std::inner_product(m.begin(),m.end(),p.begin()+10*d,0.);
    finite(v);
    return v;
}
} // namespace eonsim::flow3d
