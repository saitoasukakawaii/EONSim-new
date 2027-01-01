#include "eonsim/nurbs_port.hpp"
#include "eonsim/nurbs_orientation.hpp"
#include "eonsim/quadrature.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eonsim::iga {
namespace {
using Index=std::size_t;
using Real=long double;
using Point=std::array<Real,3>;
using Net=std::array<Point,16>; // Two tangential degrees <= 3.

struct Shape {
    Real b[4]{1.},d[4]{};
    // Local coordinate x in [0,1] on this knot span. Differentiate with
    // respect to x, so the span length is already in the surface metric.
    Shape(const Patch& patch,int axis,Index span,Real x) {
        const auto& t=patch.knots[axis];
        const Real l=t[span],h=Real(t[span+1])-l;
        for(int r=1;r<=patch.degree[axis];++r) {
            Real carry=0.,grad=0.;
            for(int j=0;j<r;++j) {
                const Real lo=t[span+1+j-r],hi=t[span+1+j];
                const Real q=b[j]/(hi-lo);
                b[j]=carry+((hi-t[span+1])+h*(1.-x))*q;
                d[j]=grad-r*h*q;
                carry=((l-lo)+h*x)*q;
                grad=r*h*q;
            }
            b[r]=carry;
            d[r]=grad;
        }
    }
};

// One knot rectangle of the clamped face. Compute the vector area directly
// from the two rational tangents. Translation and common weight factors
// cancel before the quotient rule.
struct Face {
    int nx,ny;
    Net control{};
    std::array<Real,16> weight{};
    std::array<Index,16> id{};

    void accumulate(const Shape& x,const Shape& y,Real measure,Net& result) const {
        Real basis[16],den=0.,dx=0.,dy=0.;
        Point value{},tx{},ty{};
        for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
            const int a=j*nx+i;
            const Real b=weight[a]*x.b[i]*y.b[j];
            const Real bx=weight[a]*x.d[i]*y.b[j],by=weight[a]*x.b[i]*y.d[j];
            basis[a]=b;
            den+=b; dx+=bx; dy+=by;
            for(int k=0;k<3;++k) {
                value[k]+=b*control[a][k];
                tx[k]+=bx*control[a][k];
                ty[k]+=by*control[a][k];
            }
        }
        if(!(den>0.)||!std::isfinite(den)) throw std::invalid_argument("Invalid port denominator");
        for(int k=0;k<3;++k) {
            tx[k]=(tx[k]-dx*(value[k]/den))/den;
            ty[k]=(ty[k]-dy*(value[k]/den))/den;
        }
        for(int k=0;k<3;++k) {
            const int i=(k+1)%3,j=(k+2)%3;
            const Real flux=measure*(tx[i]*ty[j]-tx[j]*ty[i])/den;
            for(int a=0;a<nx*ny;++a) result[a][k]+=flux*basis[a];
        }
    }

    Net integrate(const Patch& patch,int x,int y,Index sx,Index sy) const {
        // Rational functions do not have a polynomial exactness degree.
        // Compare all coefficients, since the net area can hide cancellation.
        using Rule=GaussLegendre<4>;
        Net previous{};
        for(int n=1;n<=64;n*=2) {
            Net next{};
            for(int j=0;j<4*n;++j) {
                const Shape v(patch,y,sy,(j/4+Real(Rule::points[j%4]))/n);
                for(int i=0;i<4*n;++i) {
                    const Shape u(patch,x,sx,(i/4+Real(Rule::points[i%4]))/n);
                    accumulate(u,v,Rule::weights[i%4]*Rule::weights[j%4]/(n*n),next);
                }
            }
            Real diff=0.,scale=0.;
            for(int a=0;a<nx*ny;++a) for(int k=0;k<3;++k) {
                diff+=std::abs(next[a][k]-previous[a][k]);
                scale+=std::abs(next[a][k]);
            }
            if(scale>0. && std::isfinite(scale) && diff<=5.e-13L*scale) return next;
            previous=next;
        }
        throw std::invalid_argument("Unresolved NURBS port quadrature");
    }
};
} // namespace

std::vector<std::pair<std::size_t,double>> fixed_flux_weights(const Patch& p,int axis,bool upper) {
    if(axis<0 || axis>2) throw std::invalid_argument("Invalid NURBS port axis");
    (void)Orientation(p); // A positive volume orientation fixes the outward sign.
    const auto n=p.shape();
    const std::array<Index,3> stride{1,n[0],n[0]*n[1]};
    const int x=(axis+1)%3,y=(axis+2)%3;
    const auto offset=upper?(n[axis]-1)*stride[axis]:0;
    const auto row=[&](Index i,Index j){ return offset+i*stride[x]+j*stride[y]; };
    std::vector<Point> values(n[x]*n[y]);
    const int px=p.degree[x],py=p.degree[y];
    for(Index sy=py;sy<n[y];++sy) for(Index sx=px;sx<n[x];++sx) {
        if(p.knots[x][sx]==p.knots[x][sx+1]||p.knots[y][sy]==p.knots[y][sy+1]) continue;
        Face face{px+1,py+1};
        const auto& anchor=p.control[row(sx-px,sy-py)];
        Real largest=0.;
        for(int j=0;j<=py;++j) for(int i=0;i<=px;++i) {
            const auto u=sx-px+i,v=sy-py+j,b=row(u,v);
            const int a=j*face.nx+i;
            face.id[a]=v*n[x]+u;
            face.weight[a]=p.weights[b];
            largest=std::max(largest,face.weight[a]);
            for(int k=0;k<3;++k) face.control[a][k]=Real(p.control[b][k])-anchor[k];
        }
        for(auto& w:face.weight) w/=largest;
        const auto integral=face.integrate(p,x,y,sx,sy);
        for(int a=0;a<face.nx*face.ny;++a)
            for(int k=0;k<3;++k) values[face.id[a]][k]+=integral[a][k];
    }
    std::vector<std::pair<Index,double>> result;
    for(Index j=0;j<n[y];++j) for(Index i=0;i<n[x];++i) for(int k=0;k<3;++k) {
        const double entry=static_cast<double>((upper?1:-1)*values[j*n[x]+i][k]);
        if(!std::isfinite(entry)) throw std::invalid_argument("Nonfinite NURBS port coefficient");
        if(entry!=0.) result.emplace_back(4*row(i,j)+k,entry);
    }
    if(result.empty()) throw std::invalid_argument("Empty NURBS port");
    std::sort(result.begin(),result.end());
    return result;
}
} // namespace eonsim::iga
