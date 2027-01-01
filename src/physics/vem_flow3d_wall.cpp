#include "eonsim/vem_flow3d_wall.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace eonsim::flow3d {
namespace {

// An interior knot may be repeated twice (C0), but a third copy would
// disconnect the displacement field and invalidate the H1 membrane form.
int controls(const Vector& u) {
    if(u.size()<6||u.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("Invalid quadratic membrane knot count");
    const int n=static_cast<int>(u.size())-3;
    for(int i=0;i<n+3;++i) {
        if(!std::isfinite(u[i])||(i && u[i]<u[i-1])||
           (i<3 && u[i]!=0)||(i>=n && u[i]!=1)||
           (i>=3 && i<n && (u[i]<=0||u[i]>=1||u[i]==u[i-2])))
            throw std::runtime_error("Expected open quadratic membrane knots on [0,1]");
    }
    return n;
}

struct Axis {
    int start;
    double b[3],d[3];
};

// Only three functions are active on a span. At interior knots use the
// right-hand span; at x=1 use the last nonempty span.
Axis quadratic(const Vector& u,double x) {
    if(!(x>=0 && x<=1)) throw std::runtime_error("Membrane coordinate outside [0,1]");
    const int k=x==1 ? static_cast<int>(u.size())-4 :
        static_cast<int>(std::upper_bound(u.begin(),u.end(),x)-u.begin())-1;
    const double left=u[k+1]-x,right=x-u[k],h=u[k+1]-u[k];
    const double a=(left/h)/(u[k+1]-u[k-1]),b=(right/h)/(u[k+2]-u[k]);
    return {k-2,{left*a,(x-u[k-1])*a+(u[k+2]-x)*b,right*b},
                {-2*a,2*(a-b),2*b}};
}

struct Function {
    int id;
    double value,dx,dy;
};
struct Support {
    std::array<Function,9> terms{};
    int count=0;
};

Support evaluate(const Vector& u,const Vector& v,const Vector& weights,double x,double y) {
    const auto a=quadratic(u,x), b=quadratic(v,y);
    const int nx=static_cast<int>(u.size())-3,ny=static_cast<int>(v.size())-3;
    // Include fixed controls in the denominator. Removing them before
    // rationalization would incorrectly renormalize the free displacement.
    long double sum=0,sx=0,sy=0;
    for(int j=0;j<3;++j) for(int i=0;i<3;++i) {
        const long double w=weights[(b.start+j)*nx+a.start+i];
        sum+=w*a.b[i]*b.b[j];
        sx+=w*a.d[i]*b.b[j];
        sy+=w*a.b[i]*b.d[j];
    }
    if(!(sum>0)||!std::isfinite(sum)) throw std::runtime_error("Invalid membrane denominator");
    Support s;
    for(int j=0;j<3;++j) for(int i=0;i<3;++i) {
        const int col=a.start+i,row=b.start+j;
        if(col==0||row==0||col==nx-1||row==ny-1) continue;
        const long double w=weights[row*nx+col]/sum;
        const long double f=w*a.b[i]*b.b[j];
        const double dx=static_cast<double>(w*a.d[i]*b.b[j]-f*sx/sum);
        const double dy=static_cast<double>(w*a.b[i]*b.d[j]-f*sy/sum);
        if(!std::isfinite(f)||!std::isfinite(dx)||!std::isfinite(dy))
            throw std::runtime_error("Non-finite rational membrane basis");
        s.terms[s.count++]={(row-1)*(nx-2)+col-1,static_cast<double>(f),dx,dy};
    }
    return s;
}

// Symmetric twelve-point Gauss rule on each nonempty knot interval.
// Rational integrands require numerical quadrature even on a flat plane.
template<class Visit>
void integrate(const Vector& u,const Visit& visit) {
    constexpr double abscissa[]={.125233408511468915,.367831498998180194,.587317954286617447,
                                 .769902674194304687,.904117256370474857,.981560634246719251};
    constexpr double weight[]={.249147045813402785,.233492536538354809,.203167426723065922,
                               .160078328543346226,.106939325995318431,.047175336386511827};
    for(std::size_t k=2;k+3<u.size();++k) {
        const double half=(u[k+1]-u[k])/2;
        if(u[k+1]==u[k]) continue;
        for(int q=0;q<6;++q) for(int sign:{-1,1}) {
            const double x=u[k]+half*(1+sign*abscissa[q]);
            if(!(x>u[k] && x<u[k+1])) throw std::runtime_error("Unresolved membrane knot span");
            visit(x,half*weight[q]);
        }
    }
}
} // namespace

Vector Wall::basis(double x,double y) const {
    if(size<=0||weights.empty()||x_knots.empty()||y_knots.empty())
        throw std::runtime_error("Uninitialized membrane");
    const auto s=evaluate(x_knots,y_knots,weights,x,y);
    Vector result(size);
    for(int i=0;i<s.count;++i) result.at(s.terms[i].id)=s.terms[i].value;
    return result;
}

Wall membrane(double areal_density,double tension,Vector weights,Vector x_knots,Vector y_knots) {
    if(!(areal_density>0 && tension>0)||!std::isfinite(areal_density)||!std::isfinite(tension))
        throw std::runtime_error("Expected positive membrane density and tension");
    const int nx=controls(x_knots),ny=controls(y_knots);
    if(nx>std::numeric_limits<int>::max()/ny)
        throw std::runtime_error("Too many membrane controls");
    const auto full=static_cast<std::size_t>(nx*ny);
    if(weights.empty()) {
        weights.assign(full,1);
        for(int j=1;j<ny-1;++j) for(int i=1;i<nx-1;++i) weights[j*nx+i]=1.125;
    }
    if(weights.size()!=full||!std::all_of(weights.begin(),weights.end(),
       [](double w){return w>0 && std::isfinite(w);}))
        throw std::runtime_error("Expected one finite positive weight per membrane control");

    Wall wall;
    wall.size=(nx-2)*(ny-2);
    const auto n=static_cast<std::size_t>(wall.size);
    if(n>Vector().max_size()/n) throw std::runtime_error("Membrane matrices too large");
    wall.x_knots=std::move(x_knots);
    wall.y_knots=std::move(y_knots);
    wall.weights=std::move(weights);
    wall.mass.assign(n*n,0);
    wall.stiffness.assign(n*n,0);
    integrate(wall.x_knots,[&](double x,double wx) {
        integrate(wall.y_knots,[&](double y,double wy) {
            const auto s=evaluate(wall.x_knots,wall.y_knots,wall.weights,x,y);
            const double da=wx*wy;
            for(int i=0;i<s.count;++i) for(int j=0;j<=i;++j) {
                const auto& a=s.terms[i];
                const auto& b=s.terms[j];
                const auto ij=a.id*n+b.id;
                wall.mass[ij]+=da*areal_density*a.value*b.value;
                wall.stiffness[ij]+=da*tension*(a.dx*b.dx+a.dy*b.dy);
            }
        });
    });
    for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<=i;++j) {
        const auto m=wall.mass[i*n+j],k=wall.stiffness[i*n+j];
        if(!std::isfinite(m)||!std::isfinite(k)||(i==j && !(m>0 && k>0)))
            throw std::runtime_error("Invalid membrane matrices");
        wall.mass[j*n+i]=m;
        wall.stiffness[j*n+i]=k;
    }
    return wall;
}
} // namespace eonsim::flow3d
