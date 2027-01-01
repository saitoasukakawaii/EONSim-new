#include "eonsim/vem.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim {
namespace {

constexpr double tolerance=64*std::numeric_limits<double>::epsilon();

VemPoint difference(const VemPoint& a,const VemPoint& b) {
    return {a[0]-b[0],a[1]-b[1]};
}

double dot(const VemPoint& a,const VemPoint& b) {
    return a[0]*b[0]+a[1]*b[1];
}

VemPoint average(const std::vector<VemPoint>& points) {
    VemPoint mean{};
    for(const auto& p:points) {
        mean[0]+=p[0];
        mean[1]+=p[1];
    }
    return {mean[0]/points.size(),mean[1]/points.size()};
}

// The vertex mean can lie outside a concave cell. Intersect the inward
// half-planes with the scaled bounding box to find a strict visibility point.
VemPoint kernel_point(const std::vector<VemPoint>& x,const std::vector<VemPoint>& inward) {
    std::vector<VemPoint> kernel{{-1,-1},{1,-1},{1,1},{-1,1}},next;
    for(std::size_t i=0;i<x.size();++i) {
        const auto distance=[&](VemPoint p) {
            return dot(inward[i],difference(p,x[i]))-2*tolerance;
        };
        next.clear();
        auto a=kernel.back();
        double da=distance(a);
        for(const auto& b:kernel) {
            const double db=distance(b);
            if((da>=0)!=(db>=0)) {
                const double t=da/(da-db);
                next.push_back({a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])});
            }
            if(db>=0)next.push_back(b);
            a=b;
            da=db;
        }
        if(next.empty())throw std::runtime_error("VEM polygon has no resolved star-shaped kernel");
        kernel.swap(next);
    }
    return average(kernel);
}

VemPoint validate_polygon(const std::vector<VemPoint>& x,VemPoint center,double orientation) {
    const auto n=x.size();
    std::vector<VemPoint> inward(n);
    bool visible=true;
    for(std::size_t i=0;i<n;++i) {
        const auto edge=difference(x[(i+1)%n],x[i]);
        const double h=std::hypot(edge[0],edge[1]);
        if(h<=tolerance)throw std::runtime_error("VEM polygon has a degenerate edge");
        inward[i]={-orientation*edge[1]/h,orientation*edge[0]/h};
        if(dot(inward[i],difference(center,x[i]))<=tolerance)visible=false;
    }
    if(!visible)center=kernel_point(x,inward);

    // About a strict interior point every edge sweeps a nonzero angle of
    // the same sign, smaller than pi. Exactly one turn makes the sectors
    // disjoint. A pentagram can have a kernel but winds more than once.
    std::size_t turns=0;
    for(std::size_t i=0;i<n;++i) {
        if(dot(inward[i],difference(center,x[i]))<=tolerance)
            throw std::runtime_error("VEM polygon has no strict visibility point");
        if(x[i][1]<=center[1]&&x[(i+1)%n][1]>center[1])++turns;
    }
    if(turns!=1)throw std::runtime_error("Self-intersecting VEM polygon");
    return center;
}

std::size_t matrix_size(const VemProjection& g,std::size_t components) {
    const auto n=g.gradient.size();
    if(n<3||g.offset.size()!=n||!std::isnormal(g.area)||g.area<=0)
        throw std::runtime_error("Invalid VEM geometry");
    if(n>std::vector<double>().max_size()/n/components/components)
        throw std::runtime_error("VEM matrix size out of range");
    return n*components;
}

// Visit the upper triangle of R^T R, R=I-P. Applying P^T to one column
// only needs three moments, so computing R-P^T R costs O(n^2) overall.
template<class AddBlock>
void for_each_pair(const VemProjection& g,AddBlock add) {
    const auto n=g.gradient.size();
    std::vector<double> column(n);
    const double scale=std::sqrt(g.area);
    for(std::size_t j=0;j<n;++j) {
        double sum=0;
        VemPoint moment{};
        for(std::size_t k=0;k<n;++k) {
            column[k]=(k==j?1.0:0.0)-g.projector(k,j);
            sum+=column[k];
            moment[0]+=g.offset[k][0]*column[k];
            moment[1]+=g.offset[k][1]*column[k];
        }
        for(std::size_t i=0;i<=j;++i) {
            const double s=n==3?0:column[i]-sum/n-dot(g.gradient[i],moment);
            const VemPoint a{scale*g.gradient[i][0],scale*g.gradient[i][1]};
            const VemPoint b{scale*g.gradient[j][0],scale*g.gradient[j][1]};
            add(i,j,s,a,b);
        }
    }
}

void set_pair(std::vector<double>& matrix,std::size_t size,std::size_t i,std::size_t j,double value) {
    if(!std::isfinite(value))throw std::runtime_error("Non-finite VEM stiffness");
    matrix[i*size+j]=matrix[j*size+i]=value;
}

struct ElasticModuli { double shear,lambda; };

ElasticModuli elastic_moduli(double young,double poisson,bool plane_stress) {
    if(!std::isfinite(young)||young<=0||!(poisson>-1&&poisson<0.5))
        throw std::runtime_error("VEM elasticity needs E>0 and -1<nu<0.5");
    const double shear=0.5*young/(1+poisson);
    const double lambda=2*shear*poisson/(plane_stress?1-poisson:1-2*poisson);
    if(!(shear>0)||!std::isfinite(shear)||!std::isfinite(lambda))
        throw std::runtime_error("Unrepresentable VEM elastic moduli");
    return {shear,lambda};
}

} // namespace

double VemProjection::projector(std::size_t i,std::size_t j) const {
    return 1.0/gradient.size()+dot(offset.at(i),gradient.at(j));
}

VemProjection vem_projection(const std::vector<VemPoint>& vertices) {
    const auto n=vertices.size();
    if(n<3)throw std::runtime_error("VEM polygon needs at least three vertices");
    std::vector<VemPoint> x(n);
    double scale=0;
    for(std::size_t i=0;i<n;++i) {
        x[i]=difference(vertices[i],vertices.front());
        for(double d:x[i]) {
            if(!std::isfinite(d))throw std::runtime_error("Non-finite VEM coordinate or extent");
            scale=std::max(scale,std::abs(d));
        }
    }
    if(scale==0)throw std::runtime_error("VEM polygon has no extent");
    for(auto& p:x)for(double& d:p)d/=scale;
    double twice_area=0;
    for(std::size_t i=0;i<n;++i) {
        const auto& a=x[i];
        const auto& b=x[(i+1)%n];
        twice_area+=a[0]*b[1]-a[1]*b[0];
    }
    VemProjection result;
    result.area=0.5*std::abs(twice_area)*scale*scale;
    if(std::abs(twice_area)<=tolerance||!std::isnormal(result.area))
        throw std::runtime_error("Degenerate or unrepresentable VEM polygon area");
    const auto center=average(x);
    result.counterclockwise=twice_area>0;
    const auto interior=validate_polygon(x,center,result.counterclockwise?1.0:-1.0);
    result.kernel_offset={interior[0]*scale,interior[1]*scale};

    result.gradient.resize(n);
    result.offset.resize(n);
    for(std::size_t i=0;i<n;++i) {
        // Integrating the linear trace gives half of each adjacent edge's
        // outward normal times length. Signed area handles both windings.
        const auto span=difference(x[(i+1)%n],x[(i+n-1)%n]);
        result.gradient[i]={span[1]/twice_area/scale,-span[0]/twice_area/scale};
        result.offset[i]={(x[i][0]-center[0])*scale,(x[i][1]-center[1])*scale};
    }
    return result;
}

std::vector<double> vem_poisson(const VemProjection& g,double conductivity) {
    if(!std::isfinite(conductivity)||conductivity<=0)
        throw std::runtime_error("VEM conductivity must be finite and positive");
    const auto n=matrix_size(g,1);
    std::vector<double> matrix(n*n);
    for_each_pair(g,[&](std::size_t i,std::size_t j,double s,VemPoint a,VemPoint b) {
        set_pair(matrix,n,i,j,conductivity*(dot(a,b)+s));
    });
    return matrix;
}

std::vector<double> vem_elasticity(const VemProjection& g,double young,double poisson,bool plane_stress) {
    const auto moduli=elastic_moduli(young,poisson,plane_stress);
    const auto m=matrix_size(g,2);
    std::vector<double> matrix(m*m);
    for_each_pair(g,[&](std::size_t i,std::size_t j,double s,VemPoint a,VemPoint b) {
        // Contract the symmetric gradients without forming a dense B matrix.
        for(std::size_t r=0;r<2;++r)for(std::size_t c=0;c<2;++c) {
            const double value=moduli.lambda*a[r]*b[c]+moduli.shear*a[c]*b[r]
                               +(r==c?moduli.shear*(dot(a,b)+2*s):0.0);
            set_pair(matrix,m,2*i+r,2*j+c,value);
        }
    });
    return matrix;
}

std::array<double,3> vem_stress(const std::array<VemPoint,2>& gradient,double young,
                                double poisson,bool plane_stress) {
    const auto [shear,lambda]=elastic_moduli(young,poisson,plane_stress);
    for(const auto& row:gradient)for(double entry:row)
        if(!std::isfinite(entry))throw std::runtime_error("Non-finite VEM displacement gradient");
    const double volumetric=lambda*(gradient[0][0]+gradient[1][1]);
    const std::array<double,3> stress{
        volumetric+2*shear*gradient[0][0],
        volumetric+2*shear*gradient[1][1],
        shear*(gradient[0][1]+gradient[1][0])
    };
    for(double value:stress)
        if(!std::isfinite(value))throw std::runtime_error("Non-finite VEM stress");
    return stress;
}

} // namespace eonsim
