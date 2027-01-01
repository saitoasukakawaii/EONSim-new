#include "eonsim/nurbs_orientation.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::iga {
namespace {
// Outward rounding is needed both in the extraction tables and in the trial
// checks. A small positive determinant by itself is not a sign certificate.
struct Bound {
    double lo,hi;
    bool finite() const { return std::isfinite(lo)&&std::isfinite(hi); }
    bool exactly(double x) const { return lo==x&&hi==x; }
    void include(Bound x) { lo=std::min(lo,x.lo); hi=std::max(hi,x.hi); }
};
constexpr double inf=std::numeric_limits<double>::infinity();
constexpr Bound unknown{-inf,inf};
Bound enclose(double lo,double hi) {
    if(!std::isfinite(lo)||!std::isfinite(hi)) return unknown;
    return {std::nextafter(lo,-inf),std::nextafter(hi,inf)};
}
Bound operator+(Bound a,Bound b) {
    if(a.exactly(0)) return b;
    if(b.exactly(0)) return a;
    return enclose(a.lo+b.lo,a.hi+b.hi);
}
Bound operator-(Bound a,Bound b) {
    if(a.lo==a.hi&&b.exactly(a.lo)) return {};
    return enclose(a.lo-b.hi,a.hi-b.lo);
}
Bound operator*(Bound a,Bound b) {
    if(!a.finite()||!b.finite()) return unknown;
    if(a.exactly(0)||b.exactly(0)) return {};
    if(a.exactly(1)) return b;
    if(b.exactly(1)) return a;
    const auto range=std::minmax({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi});
    return enclose(range.first,range.second);
}
Bound reciprocal(Bound positive) {
    if(!(positive.lo>0)||!positive.finite()) return unknown;
    return enclose(1./positive.hi,1./positive.lo);
}
Bound difference(double x,double y) { return Bound{x,x}-Bound{y,y}; }

using Point4=std::array<Bound,4>;
using Net=std::array<Point4,64>;
using Triple=std::array<int,3>;

// Blossom at p-i copies of the left endpoint and i of the right. Repeated
// knots at either endpoint are handled by exact de Boor selections.
std::array<Bound,4> extraction_row(const std::vector<double>& knots,
                                   std::size_t first,int p,int i) {
    std::array<std::array<Bound,4>,4> a{};
    for(int j=0;j<=p;++j) a[j][j]={1,1};
    for(int r=1;r<=p;++r) {
        const double t=knots[first+p+(r>p-i)];
        for(int j=p;j>=r;--j) {
            const double l=knots[first+j],h=knots[first+j+p-r+1];
            if(t==l) { a[j]=a[j-1]; continue; }
            if(t==h) continue;
            const auto inverse=reciprocal(difference(h,l));
            const auto left=difference(h,t)*inverse,right=difference(t,l)*inverse;
            for(int k=0;k<=p;++k) a[j][k]=left*a[j-1][k]+right*a[j][k];
        }
    }
    return a[p];
}

struct Box {
    Triple width,stride;
    int count;

    // X=H_xyz/W. Bound the numerator of each column of
    // dX = (dH_xyz - X dW)/W using the hulls of the rational control points
    // and the homogeneous forward differences. Positive factors p_i/W and
    // the positive knot-span and subdivision scalings do not affect sign.
    Bound determinant(const Net& net) const {
        std::array<Bound,3> position;
        std::array<Point4,3> delta;
        for(int a=0;a<count;++a) {
            const auto inv=reciprocal(net[a][3]);
            if(!inv.finite()) return unknown;
            for(int i=0;i<3;++i) {
                const auto x=net[a][i]*inv;
                if(!a) position[i]=x;
                else position[i].include(x);
            }
            for(int j=0;j<3;++j) if(a/stride[j]%width[j]+1<width[j])
                for(int k=0;k<4;++k) {
                    const auto d=net[a+stride[j]][k]-net[a][k];
                    if(!a) delta[j][k]=d;
                    else delta[j][k].include(d);
                }
        }
        for(auto& d:delta) for(int i=0;i<3;++i) d[i]=d[i]-position[i]*d[3];
        const auto& a=delta[0];
        const auto& b=delta[1];
        const auto& c=delta[2];
        return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])
              +a[2]*(b[0]*c[1]-b[1]*c[0]);
    }

    bool certify(const Net& net,int depth,int& remaining) const {
        if(--remaining<0) return false;
        const auto det=determinant(net);
        if(!det.finite()||det.hi<=0) return false;
        if(det.lo>0) return true;
        if(depth==18) return false;
        // Bisect in homogeneous coordinates. Both children must certify;
        // bounding this work also makes singular trial states fail quickly.
        const int axis=depth%3,n=width[axis],s=stride[axis];
        Net left{},right{};
        for(int a=0;a<count;++a) if(a/s%n==0) {
            std::array<Point4,4> line{};
            for(int i=0;i<n;++i) line[i]=net[a+i*s];
            for(int r=0;r<n;++r) {
                left[a+r*s]=line[0];
                right[a+(n-r-1)*s]=line[n-r-1];
                for(int i=0;i<n-r-1;++i) for(int k=0;k<4;++k)
                    line[i][k]=Bound{.5,.5}*(line[i][k]+line[i+1][k]);
            }
        }
        return certify(left,depth+1,remaining)&&certify(right,depth+1,remaining);
    }
};
} // namespace

Orientation::Orientation(const Patch& patch)
    : degree_(patch.degree),shape_(patch.shape()),control_(patch.control),weights_(patch.weights) {
    std::size_t count=1;
    for(auto n:shape_) {
        if(n>std::numeric_limits<std::size_t>::max()/count)
            throw std::invalid_argument("NURBS control grid size overflow");
        count*=n;
    }
    if(count!=control_.size()||count!=weights_.size())
        throw std::invalid_argument("NURBS control grid size mismatch");
    for(auto w:weights_) if(!(std::isfinite(w)&&w>0))
        throw std::invalid_argument("NURBS weights must be positive and finite");
    for(const auto& x:control_) for(auto v:x) if(!std::isfinite(v))
        throw std::invalid_argument("Nonfinite NURBS control");
    for(int d=0;d<3;++d) {
        const auto& knots=patch.knots[d];
        const int p=degree_[d];
        for(std::size_t k=p;k<shape_[d];++k) if(knots[k]<knots[k+1]) {
            Extraction e{k-p};
            for(int i=0;i<=p;++i) {
                const auto row=extraction_row(knots,e.first,p,i);
                for(int j=0;j<=p;++j) {
                    e.identity=e.identity&&row[j].exactly(i==j?1.:0.);
                    e.lower[i][j]=row[j].lo;
                    e.upper[i][j]=row[j].hi;
                }
            }
            spans_[d].push_back(e);
        }
    }
    if(!positive(std::vector<std::array<double,3>>(count)))
        throw std::invalid_argument("NURBS reference orientation is not certified positive");
}

bool Orientation::positive(const std::vector<std::array<double,3>>& displacement) const {
    if(displacement.size()!=control_.size()) return false;
    for(const auto& x:displacement) for(auto v:x) if(!std::isfinite(v)) return false;
    const int nu=degree_[0]+1,nv=degree_[1]+1,nw=degree_[2]+1;
    const Box box{{nu,nv,nw},{1,nu,nu*nv},nu*nv*nw};
    for(const auto& w:spans_[2]) for(const auto& v:spans_[1]) for(const auto& u:spans_[0]) {
        const std::size_t first=u.first+shape_[0]*(v.first+shape_[1]*w.first);
        const auto control=[&](int a) {
            return first+a%nu+shape_[0]*(a/nu%nv+shape_[1]*(a/(nu*nv)));
        };
        // Remove the arbitrary homogeneous scale exactly, including when
        // all weights are subnormal. Fail closed for extreme relative scales.
        double largest=0;
        for(int a=0;a<box.count;++a) largest=std::max(largest,weights_[control(a)]);
        const int exponent=std::ilogb(largest);
        Net net{};
        for(int a=0;a<box.count;++a) {
            const auto index=control(a);
            const double weight=std::scalbn(weights_[index],-exponent);
            if(!std::isnormal(weight)) return false;
            net[a][3]={weight,weight};
            // Translate positions and displacements independently before
            // weighting, so large rigid translations do not widen the bounds.
            for(int k=0;k<3;++k)
                net[a][k]=net[a][3]*(difference(control_[index][k],control_[first][k])
                           +difference(displacement[index][k],displacement[first][k]));
        }
        const Extraction* axes[]={&u,&v,&w};
        for(int d=0;d<3;++d) {
            const auto& e=*axes[d];
            if(e.identity) continue;
            const int n=box.width[d],s=box.stride[d];
            for(int a=0;a<box.count;++a) if(a/s%n==0) {
                std::array<Point4,4> line{};
                for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
                    const Bound scale{e.lower[i][j],e.upper[i][j]};
                    if(scale.exactly(0)) continue;
                    for(int k=0;k<4;++k) line[i][k]=line[i][k]+scale*net[a+j*s][k];
                }
                for(int i=0;i<n;++i) net[a+i*s]=line[i];
            }
        }
        int remaining=1023;
        if(!box.certify(net,0,remaining)) return false;
    }
    return true;
}

} // namespace eonsim::iga
