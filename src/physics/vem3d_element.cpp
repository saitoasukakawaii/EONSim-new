#include "eonsim/vem3d_element.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace eonsim::vem3d {
namespace {
using Tensor=std::array<double,9>;
constexpr double tol=128*std::numeric_limits<double>::epsilon();

Vec3 difference(Vec3 x,const Vec3& y) {
    for(int a=0;a<3;++a)x[a]-=y[a];
    return x;
}
void add(Vec3& x,double c,const Vec3& y) {
    for(int a=0;a<3;++a)x[a]+=c*y[a];
}
double dot(const Vec3& x,const Vec3& y) {
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];
}
Vec3 cross(const Vec3& x,const Vec3& y) {
    return {x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]};
}
double length(const Vec3& x) {
    return std::hypot(x[0],x[1],x[2]);
}

struct Facet {
    Vec3 normal{};
    double area=0,height=0;
    bool reverse=false;
    std::vector<double> weights;
};

// Normalize a face using only its own vertices. Canonical traversal gives
// adjacent cells the same quadrature even with unrelated local numbering.
Facet facet(const std::vector<Vec3>& x,const Face& face,const std::vector<Vec3>& offset,double h) {
    const auto m=face.size();
    if(m<3||m>x.size())throw std::runtime_error("Invalid VEM face length");
    std::vector<bool> on_face(x.size());
    for(int id:face) {
        if(id<0||static_cast<std::size_t>(id)>=x.size()||on_face[id])
            throw std::runtime_error("Invalid or repeated vertex in VEM face");
        on_face[id]=true;
    }
    const auto start=static_cast<std::size_t>(std::min_element(face.begin(),face.end(),
        [&](int a,int b){return x[a]<x[b];})-face.begin());
    const bool backwards=x[face[(start+m-1)%m]]<x[face[(start+1)%m]];
    const auto slot=[&](std::size_t i){return (start+(backwards?m-i:i))%m;};
    const int base=face[start];
    std::vector<Vec3> y(m);
    double scale=0;
    for(std::size_t i=0;i<m;++i) {
        y[i]=difference(x[face[slot(i)]],x[base]);
        scale=std::max(scale,length(y[i]));
    }
    Vec3 center{},area_vector{};
    for(auto& p:y) {
        for(double& v:p)v/=scale;
        add(center,1.0/m,p);
    }
    for(std::size_t i=0;i<m;++i)add(area_vector,0.5,cross(y[i],y[(i+1)%m]));
    const double area=length(area_vector);
    if(!(area>tol))throw std::runtime_error("Degenerate VEM face");
    Facet result;
    result.area=area*scale*scale;
    if(!std::isnormal(result.area))throw std::runtime_error("Unrepresentable VEM area");
    auto& normal=result.normal;
    add(normal,1/area,area_vector);

    // A face is convex and simple if each directed edge supports every
    // vertex on its inner side. Collinear subdivisions are admissible.
    std::vector<Vec3> inward(m);
    result.weights.assign(m,result.area/(3*m));
    for(std::size_t i=0;i<m;++i) {
        const auto j=(i+1)%m;
        if(std::abs(dot(normal,y[i]))>tol)throw std::runtime_error("Nonplanar VEM face");
        const Vec3 edge=difference(y[j],y[i]);
        const double len=length(edge);
        if(!(len>tol))throw std::runtime_error("Short VEM face edge");
        add(inward[i],1/len,cross(normal,edge));
        for(const auto& p:y)if(dot(inward[i],difference(p,y[i])) < -tol)
            throw std::runtime_error("Nonconvex or crossed VEM face");
        // The facet-mean condition of the enhanced trace space uses these
        // affine-exact nodal weights. A fan gives the moments only, without
        // introducing a central DoF or integrating a tetrahedral stiffness.
        const double portion=len*dot(inward[i],difference(center,y[i]))*scale*scale/6;
        result.weights[slot(i)]+=portion;
        result.weights[slot(j)]+=portion;
    }
    const double signed_height=dot(offset[base],normal);
    result.height=std::abs(signed_height);
    if(!(result.height>tol*h))throw std::runtime_error("Degenerate VEM polyhedron height");
    result.reverse=backwards!=(signed_height<0);
    if(signed_height<0)for(double& v:normal)v=-v;
    for(std::size_t k=0;k<x.size();++k)if(!on_face[k]) {
        auto p=difference(x[k],x[base]);
        const double distance=dot(normal,p);
        if(distance>tol*h)throw std::runtime_error("Nonconvex VEM polyhedron");
        if(distance>=-tol*h) {
            // A planar hull facet may itself be subdivided. A vertex on a
            // subface or edge must then occur explicitly in that face ring.
            for(double& v:p)v/=scale;
            bool inside=true;
            for(std::size_t i=0;i<m;++i)
                if(dot(inward[i],difference(p,y[i])) < -tol)inside=false;
            if(inside)throw std::runtime_error("Unlisted vertex on VEM face");
        }
    }
    return result;
}

HyperelasticResponse material(const Tensor& h,double young,double nu,SolidLaw law,bool tangent,
                              const SolidCoefficients& coefficients) {
    Tensor f=h;
    for(int i=0;i<3;++i)f[4*i]+=1;
    const double j=f[0]*(f[4]*f[8]-f[5]*f[7])-f[1]*(f[3]*f[8]-f[5]*f[6])
                  +f[2]*(f[3]*f[7]-f[4]*f[6]);
    if(!(j>0)||!std::isfinite(j))throw std::domain_error("Invalid projected VEM Jacobian");
    try {
        if(law==SolidLaw::neo_hookean)return neo_hookean(f,young,nu,tangent);
        if(is_split_nhk(law))return split_nhk_from_displacement_gradient(h,young,nu,law,tangent);
        if(is_passive_solid(law))return passive_solid_from_gradient(h,young,nu,law,coefficients,tangent);
    } catch(const StepRejected& error) {
        throw std::domain_error(error.what());
    }
    if(law!=SolidLaw::linear)throw std::invalid_argument("Unsupported VEM solid material");
    HyperelasticResponse r;
    r.jacobian=j;
    const double mu=young/(2*(1+nu)),lambda=2*mu*nu/(1-2*nu);
    const double volumetric=lambda*(h[0]+h[4]+h[8]);
    for(int i=0;i<3;++i)for(int a=0;a<3;++a) {
        const int row=3*i+a;
        r.first_piola[row]=mu*(h[row]+h[3*a+i])+(i==a?volumetric:0);
        r.energy+=0.5*r.first_piola[row]*h[row];
        if(tangent) {
            r.tangent[9*row+row]+=mu;
            r.tangent[9*row+3*a+i]+=mu;
            if(i==a)for(int b=0;b<3;++b)r.tangent[9*row+4*b]+=lambda;
        }
    }
    r.cauchy=r.first_piola;
    return r;
}

} // namespace

Projection project(const std::vector<Vec3>& vertices,const std::vector<Face>& faces) {
    const auto n=vertices.size();
    if(n<4||faces.size()<4||n>std::vector<double>().max_size()/9/n)
        throw std::runtime_error("Invalid VEM polyhedron size");
    // Shift before forming any moments. The vertex mean lies strictly
    // inside a full-dimensional convex polyhedron.
    std::vector<Vec3> offset(n);
    Vec3 mean{};
    double h=0;
    for(std::size_t i=0;i<n;++i) {
        offset[i]=difference(vertices[i],vertices.front());
        const double r=length(offset[i]);
        if(!std::isfinite(r))throw std::runtime_error("Invalid VEM vertex");
        h=std::max(h,r);
        add(mean,1.0/n,offset[i]);
    }
    for(std::size_t i=0;i<n;++i) {
        offset[i]=difference(offset[i],mean);
        for(std::size_t j=0;j<i;++j)
            if(length(difference(vertices[i],vertices[j]))<=tol*h)
                throw std::runtime_error("Coincident VEM vertices");
    }
    Projection g;
    g.gradient.resize(n);
    g.weights.resize(n);
    std::map<std::pair<int,int>,int> edges;
    std::vector<bool> used(n);
    for(const auto& face:faces) {
        auto f=facet(vertices,face,offset,h);
        g.volume+=f.area*f.height/3;
        for(std::size_t i=0;i<face.size();++i) {
            const int a=face[i],b=face[(i+1)%face.size()];
            used[a]=true;
            const int direction=((a<b)!=f.reverse)?1:-1;
            auto [it,inserted]=edges.emplace(std::minmax(a,b),direction);
            if(!inserted) {
                if(it->second!=-direction)throw std::runtime_error("Non-manifold VEM edge");
                it->second=0;
            }
            // Gauss theorem for the mean basis gradient. For each pyramid
            // the volume centroid is 3/4 face centroid plus 1/4 apex.
            add(g.gradient[a],f.weights[i],f.normal);
            g.weights[a]+=f.height*f.weights[i]/4;
        }
        g.face_weights.push_back(std::move(f.weights));
        g.normals.push_back(f.normal);
        g.reverse.push_back(f.reverse);
    }
    if(!std::isnormal(g.volume))throw std::runtime_error("Invalid VEM volume");
    if(n+faces.size()!=edges.size()+2||std::find(used.begin(),used.end(),false)!=used.end())
        throw std::runtime_error("Invalid VEM polyhedron topology");
    for(const auto& edge:edges)if(edge.second)
        throw std::runtime_error("Open VEM polyhedron");
    for(std::size_t i=0;i<n;++i) {
        g.weights[i]+=g.volume/(4*n);
        for(double& value:g.gradient[i])value/=g.volume;
    }
    // The constant term of P preserves the vertex mean. Check that the
    // surface integral reproduces all three Cartesian derivatives.
    Vec3 sum{};
    Tensor moments{};
    g.complement.resize(n*n);
    for(std::size_t i=0;i<n;++i) {
        add(sum,1,g.gradient[i]);
        for(int a=0;a<3;++a)for(int b=0;b<3;++b)
            moments[3*a+b]+=offset[i][a]*g.gradient[i][b];
        for(std::size_t j=0;j<n;++j)
            g.complement[i*n+j]=(i==j?1.0:0.0)-1.0/n-dot(offset[i],g.gradient[j]);
    }
    if(!(length(sum)*h<1e-10))throw std::runtime_error("Inconsistent VEM constant projection");
    for(int k=0;k<9;++k)if(!(std::abs(moments[k]-(k%4==0?1:0))<1e-10))
        throw std::runtime_error("Inconsistent VEM affine projection");
    return g;
}

Response evaluate(const Projection& g,const std::vector<Vec3>& displacement,double young,
                  double poisson,SolidLaw law,bool tangent,const SolidCoefficients& coefficients) {
    const auto n=g.gradient.size(),m=3*n;
    if(n<4||n>std::vector<double>().max_size()/9/n||displacement.size()!=n||
       g.complement.size()!=n*n||!(g.volume>0)||!std::isfinite(g.volume))
        throw std::invalid_argument("Invalid VEM projection or displacement size");
    if(!(young>0&&std::isfinite(young)&&poisson>-1&&poisson<0.5))
        throw std::invalid_argument("Invalid VEM elastic constants");
    Tensor h{};
    std::vector<Vec3> residual(n);
    for(std::size_t a=0;a<n;++a) {
        const auto u=difference(displacement[a],displacement.front());
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)h[3*i+j]+=u[i]*g.gradient[a][j];
        for(std::size_t b=0;b<n;++b)add(residual[b],g.complement[b*n+a],u);
    }
    const auto r=material(h,young,poisson,law,tangent,coefficients);
    Response result;
    result.energy=g.volume*r.energy;
    result.jacobian=r.jacobian;
    result.cauchy=r.cauchy;
    result.force.resize(m);
    if(tangent)result.tangent.resize(m*m);
    // R=I-P annihilates all affine displacements, including QX-X+c.
    // Under a superposed rotation Ru rotates as a vector. Its squared norm
    // is objective. E/(1+nu) sets the stabilization scale even when the
    // physical shear response is specified by independent tissue parameters.
    const double alpha=young/(1+poisson)*std::cbrt(g.volume);
    for(std::size_t a=0;a<n;++a) {
        result.energy+=0.5*alpha*dot(residual[a],residual[a]);
        for(int i=0;i<3;++i) {
            double value=0;
            for(int j=0;j<3;++j)value+=g.volume*r.first_piola[3*i+j]*g.gradient[a][j];
            for(std::size_t b=0;b<n;++b)value+=alpha*g.complement[b*n+a]*residual[b][i];
            result.force[3*a+i]=value;
        }
        if(!tangent)continue;
        for(std::size_t b=0;b<n;++b) {
            double s=0;
            for(std::size_t c=0;c<n;++c)s+=g.complement[c*n+a]*g.complement[c*n+b];
            for(int i=0;i<3;++i)for(int k=0;k<3;++k) {
                double value=0;
                for(int j=0;j<3;++j)for(int l=0;l<3;++l)
                    value+=g.gradient[a][j]*r.tangent[9*(3*i+j)+3*k+l]*g.gradient[b][l];
                result.tangent[(3*a+i)*m+3*b+k]=g.volume*value+(i==k?alpha*s:0);
            }
        }
    }
    const auto finite=[](double value){return std::isfinite(value);};
    if(!finite(result.energy)||!std::all_of(result.cauchy.begin(),result.cauchy.end(),finite)||
       !std::all_of(result.force.begin(),result.force.end(),finite)||
       !std::all_of(result.tangent.begin(),result.tangent.end(),finite))
        throw std::domain_error("Non-finite VEM trial response");
    return result;
}
} // namespace eonsim::vem3d
