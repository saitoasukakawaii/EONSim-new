#include "eonsim/vem_flow_element.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::vem_flow {
namespace {
using Point = VemPoint;
using Poly = std::array<double,6>;
constexpr int degree[6]={0,1,1,2,2,2};

Poly monomials(Point p) {
    return {1,p[0],p[1],p[0]*p[0],p[0]*p[1],p[1]*p[1]};
}
Point shift(Point a,Point b,double h) {
    return {(a[0]-b[0])/h,(a[1]-b[1])/h};
}
double cross(Point a,Point b) { return a[0]*b[1]-a[1]*b[0]; }

// d/dX_j of the six monomials, as linear polynomials.
double derivative(int i,int j,int k) {
    if(k==0) return i==1+j;
    if(i==4) return k==2-j;
    return (i==3+2*j && k==1+j) ? 2 : 0;
}

void check(const Vector& x,std::size_t n) {
    if(x.size()!=n || !std::all_of(x.begin(),x.end(),[](double s){return std::isfinite(s);}))
        throw std::runtime_error("Invalid VEM flow vector or ill-conditioned polygon");
}

// Solve a small positive definite Gram system for all columns at once.
// Diagonal equilibration keeps the pivot criterion independent of units.
Vector project(Vector gram,Vector rhs,std::size_t n) {
    const auto width=rhs.size()/n;
    Vector scale(n);
    for(std::size_t i=0;i<n;++i) scale[i]=std::sqrt(gram[i*n+i]);
    for(std::size_t i=0;i<n;++i) {
        for(std::size_t j=0;j<=i;++j) {
            double a=gram[i*n+j]/(scale[i]*scale[j]);
            for(std::size_t r=0;r<j;++r) a-=gram[i*n+r]*gram[j*n+r];
            if(i==j && !(a>256*std::numeric_limits<double>::epsilon()))
                throw std::runtime_error("Singular VEM flow polynomial Gram matrix");
            gram[i*n+j]=i==j ? std::sqrt(a) : a/gram[j*n+j];
        }
    }
    for(std::size_t k=0;k<width;++k) {
        for(std::size_t i=0;i<n;++i) {
            double s=rhs[i*width+k]/scale[i];
            for(std::size_t j=0;j<i;++j) s-=gram[i*n+j]*rhs[j*width+k];
            rhs[i*width+k]=s/gram[i*n+i];
        }
        for(std::size_t i=n;i-->0;) {
            double s=rhs[i*width+k];
            for(std::size_t j=i+1;j<n;++j) s-=gram[j*n+i]*rhs[j*width+k];
            rhs[i*width+k]=s/gram[i*n+i];
        }
        for(std::size_t i=0;i<n;++i) rhs[i*width+k]/=scale[i];
    }
    check(rhs,rhs.size());
    return rhs;
}

// Fan about a strict visibility point. Seven-point degree-five triangle rule integrates
// the P1 * P2 * P2 convection exactly, including on non-convex polygons.
void integrate(Element& e,const std::vector<Point>& x,double sign,Point origin,Point base,Point centroid) {
    for(std::size_t i=0;i<x.size();++i) {
        const Point a=shift(x[i],origin,1), b=shift(x[(i+1)%x.size()],origin,1);
        const double area=0.5*sign*cross(a,b)*e.h*e.h;
        if(!(area>0)) throw std::runtime_error("Invalid VEM flow quadrature fan");
        auto add=[&](double s,double t,double weight) {
            const Point p={origin[0]+s*a[0]+t*b[0],origin[1]+s*a[1]+t*b[1]};
            e.local.push_back(p);
            e.quadrature.push_back({base[0]+e.h*(p[0]+centroid[0]),
                                    base[1]+e.h*(p[1]+centroid[1])});
            e.weights.push_back(weight*area);
        };
        auto orbit=[&](double r,double w) {
            add(r,r,w);
            add(1-2*r,r,w);
            add(r,1-2*r,w);
        };
        add(1./3,1./3,0.225);
        orbit(0.47014206410511509,0.13239415278850618);
        orbit(0.10128650732345634,0.12593918054482715);
    }
}

// For each DoF, integrate trace * n_j * m and trace.n * X_c * m.
// The three-point edge rule is exact through degree five.
struct Trace {
    Vector normal, flux;
    Trace(const std::vector<Point>& x,double sign,std::size_t n)
        : normal(6*n),flux(12*n) {
        const auto m=x.size();
        constexpr double g=0.38729833462074169;
        constexpr double nodes[]={0.5-g,0.5,0.5+g}, weights[]={5./18,4./9,5./18};
        for(std::size_t i=0;i<m;++i) {
            const auto j=(i+1)%m;
            const Point N={sign*(x[j][1]-x[i][1]),sign*(x[i][0]-x[j][0])};
            const std::size_t ids[]={i,m+i,j};
            for(int q=0;q<3;++q) {
                const double t=nodes[q];
                const Point p={(1-t)*x[i][0]+t*x[j][0],(1-t)*x[i][1]+t*x[j][1]};
                const auto f=monomials(p);
                const double phi[]={(1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)};
                for(int r=0;r<3;++r) for(int c=0;c<2;++c) for(int k=0;k<6;++k) {
                    const auto col=2*ids[r];
                    const double v=weights[q]*phi[r]*f[k];
                    // normal has 2*3 scalar tests on n/2-1 trace nodes.
                    if(k<3) normal[(3*c+k)*n+col]+=N[c]*v;
                    for(int d=0;d<2;++d) flux[(6*c+k)*n+col+d]+=p[c]*N[d]*v;
                }
            }
        }
    }
};

// P^T G P + alpha (I-DP)^T (I-DP). D samples a vector polynomial in
// velocity DoFs. Form the small D^T D first to avoid an O(n^3) product.
Vector form(const Vector& P,const Vector& G,const Vector& D,double alpha,std::size_t n) {
    Vector H(12*12),W(12*n),A(n*n);
    for(int i=0;i<12;++i) for(int j=0;j<12;++j) {
        double v=i/6==j/6 ? G[(i%6)*6+j%6] : 0;
        for(std::size_t r=0;r<n;++r) v+=alpha*D[r*12+i]*D[r*12+j];
        H[i*12+j]=v;
    }
    for(int k=0;k<12;++k) for(std::size_t j=0;j<n;++j)
        for(int l=0;l<12;++l) W[k*n+j]+=H[k*12+l]*P[l*n+j];
    for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<=i;++j) {
        double s=i==j ? alpha : 0;
        for(int k=0;k<12;++k) {
            s+=P[k*n+i]*W[k*n+j]-alpha*(D[i*12+k]*P[k*n+j]+D[j*12+k]*P[k*n+i]);
        }
        A[i*n+j]=A[j*n+i]=s;
    }
    check(A,A.size());
    return A;
}
} // namespace

Element element(const std::vector<Point>& polygon) {
    const auto geometry=vem_projection(polygon);
    const double sign=geometry.counterclockwise ? 1 : -1;
    Element e;
    const auto m=polygon.size();
    const auto n=e.nv=4*m+2;
    if(n>Vector().max_size()/n) throw std::runtime_error("VEM flow cell too large");
    e.area=geometry.area;
    for(const auto& a:polygon) for(const auto& b:polygon)
        e.h=std::max(e.h,std::hypot(a[0]-b[0],a[1]-b[1]));
    const double A=e.area/e.h/e.h;
    std::vector<Point> x;
    for(auto a:polygon) x.push_back(shift(a,polygon[0],e.h));
    Point centroid{};
    for(std::size_t i=0;i<m;++i) {
        const auto a=x[i],b=x[(i+1)%m];
        for(int j=0;j<2;++j) centroid[j]+=sign*(a[j]+b[j])*cross(a,b)/(6*A);
    }
    for(int j=0;j<2;++j) e.center[j]=polygon[0][j]+e.h*centroid[j];
    for(auto& a:x) a=shift(a,centroid,1);
    const auto origin=shift(shift(geometry.kernel_offset,{},e.h),centroid,1);
    integrate(e,x,sign,origin,polygon.front(),centroid);

    // All polynomial operations below use dimensionless centroid coordinates.
    // T(r,i,j)=integral m_r m_i m_j dX, for r linear and i,j quadratic.
    Vector T(108),M(36),K(36),L(9);
    for(std::size_t q=0;q<e.weights.size();++q) {
        const auto f=monomials(e.local[q]);
        const double w=e.weights[q]/e.h/e.h;
        for(int r=0;r<3;++r) for(int i=0;i<6;++i) for(int j=0;j<6;++j)
            T[36*r+6*i+j]+=w*f[r]*f[i]*f[j];
    }
    std::copy_n(T.begin(),36,M.begin());
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) L[3*i+j]=M[6*i+j];
    for(int i=0;i<6;++i) for(int j=0;j<6;++j) for(int d=0;d<2;++d)
        for(int a=0;a<3;++a) for(int b=0;b<3;++b)
            K[6*i+j]+=derivative(i,d,a)*L[3*a+b]*derivative(j,d,b);

    // Exact P1 divergence. The constant moment follows from the flux,
    // the last two moments are the internal velocity degrees of freedom.
    const Trace t(x,sign,n);
    e.B.assign(3*n,0);
    for(std::size_t i=0;i<2*m;++i) for(int c=0;c<2;++c)
        e.B[2*i+c]=t.normal[3*c*n+2*i];
    e.B[n+n-2]=e.B[2*n+n-1]=A;
    const auto div=project(L,e.B,3);
    Vector D(n*12);
    for(std::size_t i=0;i<2*m;++i) {
        auto p=x[i%m];
        if(i>=m) for(int d=0;d<2;++d) p[d]=0.5*(p[d]+x[(i+1)%m][d]);
        const auto f=monomials(p);
        for(int c=0;c<2;++c) for(int j=0;j<6;++j) D[(2*i+c)*12+6*c+j]=f[j];
    }
    for(int d=0;d<2;++d) for(int c=0;c<2;++c) for(int i=0;i<6;++i)
        for(int j=0;j<3;++j) D[(n-2+d)*12+6*c+i]+=derivative(i,c,j)*L[(1+d)*3+j]/A;

    Vector energy(12*n);
    e.velocity.assign(12*n,0);
    e.gradient.assign(12*n,0);
    for(int c=0;c<2;++c) {
        Vector mean(n),rhs(6*n);
        // int u_c = int_boundary X_c u.n - int X_c div u.
        for(std::size_t i=0;i<n;++i) mean[i]=t.flux[6*c*n+i]-e.B[(1+c)*n+i];
        for(int d=0;d<2;++d) {
            Vector g(3*n);
            for(int j=0;j<3;++j) for(std::size_t i=0;i<n;++i) {
                const double boundary=(i<4*m && i%2==std::size_t(c)) ?
                    t.normal[(3*d+j)*n+i-c] : 0;
                g[j*n+i]=boundary-(j==1+d ? mean[i] : 0);
                for(int a=1;a<6;++a) rhs[a*n+i]+=derivative(a,d,j)*g[j*n+i];
            }
            auto grad=project(L,g,3);
            for(std::size_t j=0;j<3*n;++j) e.gradient[(2*c+d)*3*n+j]=grad[j]/e.h;
        }
        auto gram=K;
        gram[0]=1;
        auto H=project(gram,rhs,6);
        for(std::size_t i=0;i<n;++i) {
            H[i]=mean[i];
            for(int j=1;j<6;++j) H[i]-=M[j]*H[j*n+i];
            H[i]/=A;
        }
        std::copy(H.begin(),H.end(),energy.begin()+6*c*n);
    }

    // For q=e_c*m of homogeneous degree r, q - grad(X_c*m)/(r+1)
    // lies in X^perp P1. Its moment agrees with the energy projection
    // by the enhancement constraint. Integrate the gradient part by parts.
    for(int c=0;c<2;++c) {
        Vector moments(6*n);
        for(int a=0;a<6;++a) for(std::size_t i=0;i<n;++i) {
            double v=t.flux[(6*c+a)*n+i];
            for(int j=0;j<3;++j) v-=T[36*j+6*(1+c)+a]*div[j*n+i];
            for(int d=0;d<2;++d) for(int b=0;b<6;++b) {
                double z=(d==c ? degree[a]*M[6*a+b] : 0);
                for(int j=0;j<3;++j) z-=derivative(a,d,j)*T[36*j+6*(1+c)+b];
                v+=z*energy[(6*d+b)*n+i];
            }
            moments[a*n+i]=v/(degree[a]+1);
        }
        const auto P=project(M,moments,6);
        std::copy(P.begin(),P.end(),e.velocity.begin()+6*c*n);
    }
    e.pressure_mass=L;
    for(auto& v:e.pressure_mass) v*=e.h*e.h;
    for(auto& v:e.B) v*=e.h;
    for(auto& v:M) v*=e.h*e.h;
    e.mass=form(e.velocity,M,D,e.area,n);
    e.stiffness=form(energy,K,D,1,n);
    check(e.gradient,12*n);
    return e;
}

namespace {
template<std::size_t N>
std::array<double,N> apply(const Vector& P,const Vector& x) {
    std::array<double,N> a{};
    for(std::size_t j=0;j<N;++j) for(std::size_t k=0;k<x.size();++k)
        a[j]+=P[j*x.size()+k]*x[k];
    return a;
}

Point at(const std::array<double,12>& a,const Poly& m) {
    Point y{};
    for(int c=0;c<2;++c) for(int i=0;i<6;++i) y[c]+=a[c*6+i]*m[i];
    return y;
}
} // namespace

Point Element::value(const Vector& u,Point x) const {
    check(u,nv);
    return at(apply<12>(velocity,u),monomials(shift(x,center,h)));
}

Vector Element::load(const Field& force) const {
    Vector out(nv);
    if(!force) return out;
    for(std::size_t q=0;q<weights.size();++q) {
        const auto f=force(quadrature[q]);
        const auto m=monomials(local[q]);
        for(int c=0;c<2;++c) for(int i=0;i<6;++i) for(std::size_t j=0;j<nv;++j)
            out[j]+=weights[q]*f[c]*m[i]*velocity[(c*6+i)*nv+j];
    }
    check(out,nv);
    return out;
}

void Element::advect(const Vector& w,const Vector& u,Vector& out) const {
    check(w,nv);
    check(u,nv);
    check(out,nv);
    const auto a=apply<12>(velocity,w), b=apply<12>(velocity,u), g=apply<12>(gradient,u);
    std::array<double,12> vtest{},gtest{};
    // Contract in polynomial coordinates, then lift with the transpose
    // projections. The gradient is projected independently of the velocity.
    for(std::size_t q=0;q<weights.size();++q) {
        const auto m=monomials(local[q]);
        const auto W=at(a,m),U=at(b,m);
        for(int c=0;c<2;++c) for(int d=0;d<2;++d) {
            const double s=0.5*weights[q]*W[d];
            const int row=3*(2*c+d);
            double du=0;
            for(int j=0;j<3;++j) {
                du+=g[row+j]*m[j];
                gtest[row+j]-=s*U[c]*m[j];
            }
            for(int i=0;i<6;++i) vtest[c*6+i]+=s*du*m[i];
        }
    }
    for(int r=0;r<12;++r) for(std::size_t i=0;i<nv;++i)
        out[i]+=velocity[r*nv+i]*vtest[r]+gradient[r*nv+i]*gtest[r];
    check(out,nv);
}

void Element::tangent(const Vector& u,const Vector& du,Vector& out) const {
    if(&u==&out || &du==&out) throw std::runtime_error("Aliased flow tangent output");
    advect(du,u,out);
    advect(u,du,out);
}
} // namespace eonsim::vem_flow
