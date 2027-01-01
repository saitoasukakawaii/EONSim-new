#include "eonsim/vem3d_element.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace eonsim::vem3d {

// Outward cycles and reference coordinates for geometric volume constraints.
struct VolumeBoundary {
    std::vector<Vec3> x;
    std::vector<Face> faces;
    Vec3 mean{}; // relative to x.front()
    double min_fan_jacobian=-1.;
};

// Only the selected gradient modes and the integration geometry survive setup.
// No per-quadrature-point material tensors are cached.
struct QuadraticProjection {
    int order=0;
    std::array<Vec3,3> axes{};
    struct Cone {
        Vec3 center,a,b; // face center and two edge endpoints in scaled coordinates
        double fraction; // volume fraction of the tetrahedron with apex at the origin
    };
    std::vector<std::vector<double>> lower;
    std::vector<std::vector<Vec3>> mode;
    std::vector<Cone> cones;
};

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
    double area=0,height=0,solid_angle=0;
    bool reverse=false;
    std::vector<double> weights;
};

// Normalize a face using only its own vertices. Canonical traversal gives
// adjacent cells the same quadrature even with unrelated local numbering.
Facet facet(const std::vector<Vec3>& x,const Face& face,const std::vector<Vec3>& offset,double h,
            bool allow_star) {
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

    // The adaptive trace only requires each sector to have positive
    // area and the fan to wind exactly once around the vertex mean.
    // Non-adaptive formulations retain the strict convexity checks.
    double sweep=0;
    std::vector<Vec3> inward(m);
    result.weights.assign(m,result.area/(3*m));
    for(std::size_t i=0;i<m;++i) {
        const auto j=(i+1)%m;
        if(std::abs(dot(normal,y[i]))>tol)throw std::runtime_error("Nonplanar VEM face");
        const Vec3 edge=difference(y[j],y[i]);
        const double len=length(edge);
        if(!(len>tol))throw std::runtime_error("Short VEM face edge");
        add(inward[i],1/len,cross(normal,edge));
        if(allow_star) {
            const auto a=difference(y[i],center),b=difference(y[j],center);
            const double sine=dot(normal,cross(a,b));
            if(!(sine>tol*len)) throw std::runtime_error("Face mean outside strict VEM star kernel");
            sweep+=std::atan2(sine,dot(a,b));
        } else for(const auto& p:y) if(dot(inward[i],difference(p,y[i])) < -tol)
            throw std::runtime_error("Nonconvex or crossed VEM face");
        // The facet-mean condition of the enhanced trace space uses these
        // affine-exact nodal weights. A fan gives the moments only, without
        // introducing a central DoF or integrating a tetrahedral stiffness.
        const double portion=len*dot(inward[i],difference(center,y[i]))*scale*scale/6;
        result.weights[slot(i)]+=portion;
        result.weights[slot(j)]+=portion;
    }
    if(allow_star&&!(std::abs(sweep-2*std::acos(-1.))<1.e-9))
        throw std::runtime_error("Overlapping VEM face fan");
    const double signed_height=dot(offset[base],normal);
    result.height=std::abs(signed_height);
    if(!(result.height>tol*h))throw std::runtime_error("Degenerate VEM polyhedron height");
    result.reverse=backwards!=(signed_height<0);
    if(signed_height<0)for(double& v:normal)v=-v;
    if(allow_star) {
        // Radial projection of the closed, consistently oriented mesh
        // must cover the unit sphere once. Each fan triangle contributes
        // its unsigned solid angle at the cell's vertex mean.
        const auto unit=[](Vec3 a) {
            const auto r=length(a);
            if(!(r>0)) throw std::runtime_error("Degenerate VEM ray");
            for(double& d:a) d/=r;
            return a;
        };
        Vec3 mid=offset[base];
        add(mid,scale,center);
        const auto c=unit(mid);
        for(std::size_t i=0;i<m;++i) {
            const auto a=unit(offset[face[i]]),b=unit(offset[face[(i+1)%m]]);
            result.solid_angle+=2*std::atan2(std::abs(dot(c,cross(a,b))),1+dot(c,a)+dot(a,b)+dot(b,c));
        }
    }
    for(std::size_t k=0;k<x.size();++k)if(!on_face[k]) {
        auto p=difference(x[k],x[base]);
        const double distance=dot(normal,p);
        if(!allow_star&&distance>tol*h)throw std::runtime_error("Nonconvex VEM polyhedron");
        if(std::abs(distance)<=tol*h) {
            // A planar hull facet may itself be subdivided. A vertex on a
            // subface or edge must then occur explicitly in that face ring.
            for(double& v:p)v/=scale;
            bool inside=!allow_star;
            for(std::size_t i=0;i<m;++i) {
                const bool inward_of_edge=dot(inward[i],difference(p,y[i]))>=-tol;
                if(!allow_star) inside=inside&&inward_of_edge;
                else if(inward_of_edge) {
                    const auto a=difference(y[i],center),b=difference(y[(i+1)%m],center);
                    const auto v=difference(p,center);
                    const double sign=signed_height<0?-1.:1.;
                    if(sign*dot(normal,cross(a,v))>=-tol&&sign*dot(normal,cross(v,b))>=-tol)
                        inside=true;
                }
            }
            if(inside)throw std::runtime_error("Unlisted vertex on VEM face");
        }
    }
    return result;
}

constexpr int highest_order=6;

std::size_t polynomial_size(int p) {
    return (p+1)*(p+2)*(p+3)/6;
}

struct GaussPoint { double x,w; };

// Unit-interval Gauss-Legendre rules. Only p+1 and p+2 are needed for
// Duffy integration at orders p >= 3. Build once, not once per cone.
const std::vector<GaussPoint>& gauss(int count) {
    static const auto rules=[] {
        std::array<std::vector<GaussPoint>,highest_order+3> result;
        for(int n=4;n<=highest_order+2;++n) {
            result[n].resize(n);
            for(int i=0;i<(n+1)/2;++i) {
                double x=std::cos(std::acos(-1.)*(i+.75)/(n+.5));
                for(int it=0;;++it) {
                    double prev=1,value=x;
                    for(int k=2;k<=n;++k) {
                        const double next=((2*k-1)*x*value-(k-1)*prev)/k;
                        prev=value;
                        value=next;
                    }
                    const double d=n*(prev-x*value)/(1-x*x);
                    const double dx=value/d;
                    if(std::abs(dx)<4*std::numeric_limits<double>::epsilon()) {
                        const double w=1/((1-x*x)*d*d);
                        result[n][i]={.5*(1-x),w};
                        result[n][n-1-i]={.5*(1+x),w};
                        break;
                    }
                    if(it==20) throw std::runtime_error("SFVEM quadrature construction failed");
                    x-=dx;
                }
            }
        }
        return result;
    }();
    return rules[count];
}

// Normalized area weights on a triangle with vertex values at the
// face center and consecutive boundary nodes. Degree 2p is exact.
template<class Visit>
void triangle(int order,Visit visit) {
    const auto& rule=gauss(order+1);
    for(const auto& s:rule) for(const auto& t:rule)
        visit(1-s.x,s.x*(1-t.x),s.x*t.x,2*s.x*s.w*t.w);
}

template<class Visit>
void integrate(const QuadraticProjection::Cone& cone,int order,Visit visit) {
    if(order>2) {
        // Radial Jacobian r^2. This product rule exactly integrates
        // degree 2p, requires no table of high-order tetrahedron rules,
        // and is invariant under swapping the two edge endpoints.
        const auto& radial=gauss(order+2);
        triangle(order,[&](double u,double v,double w,double weight) {
            Vec3 p{};
            add(p,u,cone.center); add(p,v,cone.a); add(p,w,cone.b);
            for(const auto& r:radial) {
                Vec3 x{};
                add(x,r.x,p);
                visit(x,3*cone.fraction*weight*r.x*r.x*r.w);
            }
        });
        return;
    }
    // Keep the original positive, symmetric degree-five rule for P1/P2.
    const auto orbit=[&](std::array<double,4> l,double w) {
        do {
            Vec3 x{};
            add(x,l[1],cone.center);
            add(x,l[2],cone.a);
            add(x,l[3],cone.b);
            visit(x,cone.fraction*w);
        } while(std::next_permutation(l.begin(),l.end()));
    };
    constexpr double a=.31088591926330061,b=.092735250310891226,c=.04550370412564965;
    orbit({1-3*a,a,a,a},.11268792571801585);
    orbit({b,b,b,1-3*b},.07349304311636195);
    orbit({c,c,.5-c,.5-c},.04254602077708147);
}

// Whiten high-order monomials in the vertex covariance metric. This
// changes coordinates in Pp only, never the physical normal or gradient.
void prepare_axes(QuadraticProjection& data,const std::vector<Vec3>& x) {
    auto& axes=data.axes;
    for(int i=0;i<3;++i) {
        axes[i][i]=1;
        for(int pass=0;pass<2;++pass) for(int j=0;j<i;++j) {
            double c=0;
            for(const auto& a:x) c+=dot(axes[i],a)*dot(axes[j],a);
            add(axes[i],-c/x.size(),axes[j]);
        }
        double norm=0;
        for(const auto& a:x) {
            const double v=dot(axes[i],a);
            norm+=v*v;
        }
        norm=std::sqrt(norm/x.size());
        if(!(norm>tol&&std::isfinite(norm))) throw std::runtime_error("Degenerate SFVEM axes");
        for(auto& d:axes[i]) d/=norm;
    }
}

void monomials(const QuadraticProjection& data,Vec3 x,std::vector<double>& q) {
    if(data.order>2) x={dot(data.axes[0],x),dot(data.axes[1],x),dot(data.axes[2],x)};
    q.resize(data.mode.size());
    q[0]=1;
    for(int i=0;i<3;++i) q[1+i]=x[i];
    if(data.order==1) return;
    for(int i=0;i<3;++i) {
        q[4+i]=x[i]*x[i];
        q[7+i]=x[i]*x[(i+1)%3];
    }
    if(data.order==2) return;
    double power[3][highest_order+1];
    for(int i=0;i<3;++i) {
        power[i][0]=1;
        for(int j=1;j<=data.order;++j) power[i][j]=x[i]*power[i][j-1];
    }
    std::size_t k=10;
    for(int d=3;d<=data.order;++d) for(int i=0;i<=d;++i) for(int j=0;j<=d-i;++j)
        q[k++]=power[0][i]*power[1][j]*power[2][d-i-j];
}

void orthonormal(const QuadraticProjection& data,const Vec3& point,std::vector<double>& phi) {
    monomials(data,point,phi);
    for(std::size_t k=0;k<phi.size();++k) {
        for(std::size_t j=0;j<k;++j) phi[k]-=data.lower[k][j]*phi[j];
        phi[k]/=data.lower[k][k];
    }
}

// Check the material-independent symmetrized gradient before any solve.
// Six strains in each orthonormal mode, one column per nodal DoF.
// Pivot and reorthogonalize the columns directly to avoid squaring the
// condition number in a stiffness-based test.
bool full_strain_rank(const QuadraticProjection& q,bool mixed_pressure) {
    using Column=std::vector<double>;
    const auto n=q.mode.front().size();
    std::vector<Column> columns(3*n,Column(6*q.mode.size()));
    for(std::size_t a=0;a<n;++a) for(int i=0;i<3;++i) {
        auto& col=columns[3*a+i];
        for(std::size_t k=0;k<q.mode.size();++k) {
            const auto& g=q.mode[k][a];
            col[6*k+i]=g[i];
            // A condensed P0 pressure sees only the constant divergence.
            if(mixed_pressure&&k>0) for(int j=0;j<3;++j) col[6*k+j]-=g[i]/3;
            for(int j=0;j<3;++j) if(j!=i)
                col[6*k+3+(3-i-j)]=g[j]/std::sqrt(2.);
        }
    }
    const auto inner=[](const Column& a,const Column& b) {
        return std::inner_product(a.begin(),a.end(),b.begin(),0.);
    };
    double largest=0;
    for(std::size_t k=0;k<columns.size();++k) {
        std::size_t pivot=k;
        double best=0;
        for(std::size_t j=k;j<columns.size();++j) {
            const double norm=inner(columns[j],columns[j]);
            if(norm>best) { best=norm; pivot=j; }
        }
        if(k==0) largest=best;
        if(!(best>1.e-20*largest)) {
            if(k>3*n-6) throw std::runtime_error("SFVEM strain projection lost rigid modes");
            return k==3*n-6;
        }
        std::swap(columns[k],columns[pivot]);
        auto& unit=columns[k];
        for(auto& value:unit) value/=std::sqrt(best);
        for(std::size_t j=k+1;j<columns.size();++j) for(int pass=0;pass<2;++pass) {
            const double factor=inner(unit,columns[j]);
            for(std::size_t r=0;r<unit.size();++r) columns[j][r]-=factor*unit[r];
        }
    }
    throw std::runtime_error("SFVEM strain projection lost rigid modes");
}

// L2 gradient projection following Xu & Wriggers (2024), Sec. 4.2, with
// a conforming piecewise-linear face trace. The center value is the
// arithmetic mean of the face DoFs. This retains mixed moments on quads.
// At order p the enhanced space imposes (u-Pi u,v)_E=0 for v in P_(p-1).
// Since grad q lies in that space for q in Pp, integration by parts gives
// (grad u-grad Pi u,q)_E = integral_boundary (u-Pi u) q n.
std::shared_ptr<const QuadraticProjection> gradient_projection(
        const Projection& g,const std::vector<Vec3>& x,const std::vector<Face>& faces,double h,int order) {
    const auto n=x.size();
    auto data=std::make_shared<QuadraticProjection>();
    auto& mode=data->mode;
    auto& L=data->lower;
    data->order=order;
    if(order>2) prepare_axes(*data,x);
    const auto m=polynomial_size(order);
    mode.resize(m,std::vector<Vec3>(n));
    L.resize(m);
    for(std::size_t k=0;k<m;++k) L[k].resize(k+1);
    std::vector<double> q(m);
    const double scaled_volume=g.volume/h/h/h;
    std::vector<Vec3> trace(m);
    for(std::size_t f=0;f<faces.size();++f) {
        const auto& face=faces[f];
        const auto& normal=g.normals[f];
        Vec3 center{};
        std::vector<double> center_residual(n);
        for(int i:face) {
            add(center,1./face.size(),x[i]);
            if(order<=2) for(std::size_t j=0;j<n;++j) center_residual[j]+=g.complement[i*n+j]/face.size();
        }
        for(std::size_t i=0;i<face.size();++i) {
            const int a=face[i],b=face[(i+1)%face.size()];
            const double area=.5*length(cross(difference(x[a],center),difference(x[b],center)));
            const double fraction=area*std::abs(dot(center,normal))/(3*scaled_volume);
            if(!(fraction>0&&std::isfinite(fraction))) throw std::runtime_error("Invalid SFVEM cone");
            data->cones.push_back({center,x[a],x[b],fraction});
            const auto volume_moment=[&](double weight) {
                for(std::size_t k=0;k<m;++k) for(std::size_t l=0;l<=k;++l)
                    L[k][l]+=weight*q[k]*q[l];
            };
            std::fill(trace.begin(),trace.end(),Vec3{});
            const auto face_point=[&](double u,double v,double w,double weight) {
                Vec3 point{};
                add(point,u,center); add(point,v,x[a]); add(point,w,x[b]);
                monomials(*data,point,q);
                if(order>2) {
                    // A homogeneous monomial of degree d integrates radially
                    // with factor 3/(3+d). Accumulate the angular part once.
                    volume_moment(fraction*weight);
                    for(std::size_t k=1;k<m;++k) add(trace[k],weight*q[k],{u,v,w});
                    return;
                }
                for(std::size_t j=0;j<n;++j) {
                    const double r=u*center_residual[j]+v*g.complement[a*n+j]+w*g.complement[b*n+j];
                    const double factor=(area/scaled_volume)*weight*r;
                    for(std::size_t k=1;k<m;++k) add(mode[k][j],factor*q[k],normal);
                }
            };
            if(order>2) {
                triangle(order,face_point);
                for(std::size_t k=1;k<m;++k) {
                    const auto& t=trace[k];
                    for(int j:face) add(mode[k][j],(area/scaled_volume)*t[0]/face.size(),normal);
                    add(mode[k][a],(area/scaled_volume)*t[1],normal);
                    add(mode[k][b],(area/scaled_volume)*t[2],normal);
                }
            }
            else {
                integrate(data->cones.back(),order,[&](const Vec3& point,double weight) {
                    monomials(*data,point,q);
                    volume_moment(weight);
                });
                // Original cubic triangle rule, exact for P2 times P1.
                face_point(1./3,1./3,1./3,-27./48);
                face_point(.6,.2,.2,25./48);
                face_point(.2,.6,.2,25./48);
                face_point(.2,.2,.6,25./48);
            }
        }
    }
    if(order>2) {
        std::vector<int> degree(m);
        for(int d=1;d<=order;++d)
            std::fill(degree.begin()+polynomial_size(d-1),degree.begin()+polynomial_size(d),d);
        for(std::size_t k=0;k<m;++k) for(std::size_t l=0;l<=k;++l)
            L[k][l]*=3./(3+degree[k]+degree[l]);
    }
    if(!(std::abs(L[0][0]-1)<1.e-11)) throw std::runtime_error("Invalid SFVEM volume quadrature");
    L[0][0]=1;
    // G = <q q^T> = L L^T, phi=L^{-1}q. The residual is orthogonal
    // to constants. Restore the known mean gradient after the solve.
    for(std::size_t k=1;k<L.size();++k) {
        const double scale=L[k][k];
        for(std::size_t j=0;j<=k;++j) {
            double d=L[k][j];
            for(std::size_t l=0;l<j;++l) d-=L[k][l]*L[j][l];
            if(k==j) {
                if(!(d>tol*scale)) throw std::runtime_error("Ill-conditioned SFVEM moment matrix");
                L[k][k]=std::sqrt(d);
            } else L[k][j]=d/L[j][j];
        }
        for(std::size_t a=0;a<n;++a) {
            auto& v=mode[k][a];
            for(std::size_t j=1;j<k;++j) add(v,-L[k][j],mode[j][a]);
            for(double& d:v) d/=L[k][k];
        }
    }
    for(std::size_t k=1;k<m;++k) {
        // R=I-Pi is idempotent. Delay multiplication by R^T until
        // after the high-order moment solve, then repeat once to remove
        // affine roundoff amplified in thin cells. Keep the original
        // low-order assembly above for bitwise reproducibility.
        if(order>2) for(int pass=0;pass<2;++pass) {
            std::vector<Vec3> residual(n);
            for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<n;++j)
                add(residual[j],g.complement[i*n+j],mode[k][i]);
            mode[k]=std::move(residual);
        }
        Vec3 sum{};
        Tensor moment{};
        for(std::size_t a=0;a<n;++a) {
            const auto& v=mode[k][a];
            add(sum,1.,v);
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) moment[3*i+j]+=x[a][i]*v[j];
        }
        if(!(length(sum)<1.e-10)||!std::all_of(moment.begin(),moment.end(),
                [](double d){return std::abs(d)<1.e-10;}))
            throw std::runtime_error("Inconsistent SFVEM affine projection");
    }
    mode[0]=g.gradient;
    for(auto& d:mode[0]) for(double& t:d) t*=h;
    if(!full_strain_rank(*data,g.mixed_pressure)) return {};
    for(auto& row:mode) for(auto& d:row) for(double& t:d) t/=h;
    return data;
}

double checked_jacobian(const Tensor& f) {
    const double j=f[0]*(f[4]*f[8]-f[5]*f[7])-f[1]*(f[3]*f[8]-f[5]*f[6])
                  +f[2]*(f[3]*f[7]-f[4]*f[6]);
    if(!(j>0)||!std::isfinite(j))throw std::domain_error("Invalid projected VEM Jacobian");
    return j;
}

HyperelasticResponse linear_material(const Tensor& h,double young,double nu,bool tangent,
                                     bool deviatoric=false) {
    HyperelasticResponse r;
    const double mu=young/(2*(1+nu)),lambda=deviatoric?-2*mu/3:2*mu*nu/(1-2*nu);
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

HyperelasticResponse material(const Tensor& h,double young,double nu,SolidLaw law,bool tangent,
                              const SolidCoefficients& coefficients) {
    Tensor f=h;
    for(int i=0;i<3;++i)f[4*i]+=1;
    const double j=checked_jacobian(f);
    try {
        if(law==SolidLaw::neo_hookean)return neo_hookean(f,young,nu,tangent);
        if(is_split_nhk(law))return split_nhk_from_displacement_gradient(h,young,nu,law,tangent);
        if(is_passive_solid(law))return passive_solid_from_gradient(h,young,nu,law,coefficients,tangent);
    } catch(const StepRejected& error) {
        throw std::domain_error(error.what());
    }
    if(law!=SolidLaw::linear)throw std::invalid_argument("Unsupported VEM solid material");
    auto r=linear_material(h,young,nu,tangent);
    r.jacobian=j;
    return r;
}

enum class TangentStorage { none, full, diagonal };

void accumulate(Response& out,const HyperelasticResponse& r,const std::vector<Vec3>& grad,
                double weight,TangentStorage storage) {
    const auto n=grad.size(),m=out.force.size();
    out.energy+=weight*r.energy;
    for(std::size_t a=0;a<n;++a) for(int i=0;i<3;++i) {
        for(int j=0;j<3;++j) out.force[3*a+i]+=weight*r.first_piola[3*i+j]*grad[a][j];
        if(storage==TangentStorage::none) continue;
        // The shared dP/dF already includes the geometric contribution.
        if(storage==TangentStorage::diagonal) {
            // Only row/column (a,i) is needed: grad_a^T (dP_i/dF_i) grad_a.
            Vec3 row{};
            for(int j=0;j<3;++j) for(int l=0;l<3;++l)
                row[l]+=grad[a][j]*r.tangent[9*(3*i+j)+3*i+l];
            out.tangent[3*a+i]+=weight*dot(row,grad[a]);
            continue;
        }
        Tensor row{};
        for(int j=0;j<3;++j) for(int l=0;l<9;++l)
            row[l]+=grad[a][j]*r.tangent[9*(3*i+j)+l];
        for(std::size_t b=0;b<n;++b) for(int k=0;k<3;++k) {
            double value=0;
            for(int l=0;l<3;++l) value+=row[3*k+l]*grad[b][l];
            out.tangent[(3*a+i)*m+3*b+k]+=weight*value;
        }
    }
}

// Report the current length of each reference unit vector. The physical
// stretch is not the isochoric invariant used by some material laws.
// Average lengths at the material points, not the deformation gradient.
void add_stretches(Response& out,const Tensor& h,SolidLaw law,const SolidCoefficients& c,double w) {
    if(!uses_solid_coefficients(law)||law==SolidLaw::mooney_rivlin) return;
    const auto stretch=[&](const Vec3& a) {
        Vec3 current=a;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) current[i]+=h[3*i+j]*a[j];
        return length(current);
    };
    out.fiber_stretch+=w*stretch(c.fiber);
    out.sheet_stretch+=w*stretch(c.sheet);
}

void check_response(const Response& r) {
    const auto finite=[](double x){return std::isfinite(x);};
    if(!finite(r.energy)||!finite(r.pressure)||!finite(r.jacobian)||!finite(r.min_jacobian)||
       !finite(r.fiber_stretch)||!finite(r.sheet_stretch)||
       !std::all_of(r.cauchy.begin(),r.cauchy.end(),finite)||
       !std::all_of(r.force.begin(),r.force.end(),finite)||
       !std::all_of(r.tangent.begin(),r.tangent.end(),finite))
        throw std::domain_error("Non-finite VEM trial response");
}

using Modes=std::vector<Tensor>;

Modes gradient_modes(const QuadraticProjection& q,const std::vector<Vec3>& u) {
    Modes H(q.mode.size());
    for(std::size_t a=1;a<u.size();++a) {
        const auto du=difference(u[a],u.front());
        for(std::size_t k=0;k<H.size();++k)
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) H[k][3*i+j]+=du[i]*q.mode[k][a][j];
    }
    return H;
}

Tensor reconstruct(const Modes& H,const std::vector<double>& phi) {
    Tensor h{};
    for(std::size_t k=0;k<H.size();++k)
        for(int i=0;i<9;++i) h[i]+=phi[k]*H[k][i];
    return h;
}

template<class Visit>
void samples(const QuadraticProjection& q,const Modes& H,Visit visit) {
    std::vector<double> phi(q.mode.size());
    for(const auto& cone:q.cones) integrate(cone,q.order,[&](const Vec3& point,double w) {
        orthonormal(q,point,phi);
        visit(reconstruct(H,phi),phi,w);
    });
}

// d(det F)/dF, applied to the shape gradients without an inverse.
Tensor cofactor(Tensor f,double pressure=0,HyperelasticResponse* tangent=nullptr) {
    for(int i=0;i<3;++i) f[4*i]+=1;
    Tensor cof{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const int a=(i+1)%3,b=(i+2)%3,c=(j+1)%3,d=(j+2)%3;
        cof[3*i+j]=f[3*a+c]*f[3*b+d]-f[3*a+d]*f[3*b+c];
        // Fixed multiplier contribution to the uu block: -p d(cof F)/dF.
        if(tangent) {
            auto* row=tangent->tangent.data()+9*(3*i+j);
            row[3*a+c]-=pressure*f[3*b+d];
            row[3*b+d]-=pressure*f[3*a+c];
            row[3*a+d]+=pressure*f[3*b+c];
            row[3*b+c]+=pressure*f[3*a+d];
        }
    }
    return cof;
}

void scatter(std::vector<double>& force,const Tensor& flux,const std::vector<Vec3>& grad,double w) {
    for(std::size_t a=0;a<grad.size();++a) for(int i=0;i<3;++i)
        for(int j=0;j<3;++j) force[3*a+i]+=w*flux[3*i+j]*grad[a][j];
}

// Eliminate one pressure and one dilation per cell. The finite-strain
// potential per reference volume is <W_material> + U(t) - p*(<J> - t).
// Stationarity gives t=<J>, p=-U'(t). Fiber terms stay pointwise,
// including full-invariant HGO-MA and HO-MA. For small strains only
// the zero mode keeps its bulk stiffness.
Response projected_response(const Projection& g,const std::vector<Vec3>& u,double young,
                            double nu,SolidLaw law,TangentStorage storage,const SolidCoefficients& coeff,
                            const std::vector<Vec3>* direction=nullptr) {
    const auto& q=*g.quadratic;
    const auto n=u.size(),m=3*n;
    if(q.mode.empty()||q.mode.front().size()!=n) throw std::invalid_argument("Inconsistent SFVEM projection");
    const bool linear=law==SolidLaw::linear,mixed=g.mixed_pressure;
    const bool tangent=storage!=TangentStorage::none,diagonal=storage==TangentStorage::diagonal;
    if(mixed&&!linear&&!has_split_volume(law))
        throw std::invalid_argument("mixed_pressure requires linear or a split volumetric energy");
    const double bulk=young/(3*(1-2*nu));
    double curvature=bulk;
    if(mixed&&!(bulk>0&&std::isfinite(bulk))) throw std::invalid_argument("Invalid SFVEM bulk modulus");
    Response out;
    out.force.resize(m);
    if(tangent) out.tangent.resize(diagonal?m:m*m);
    // The linear operator is state independent. An action only needs
    // its modal strains; the residual already checked the frozen J.
    const auto H=gradient_modes(q,linear&&direction?*direction:u);
    if(linear) {
        for(std::size_t k=0;k<H.size();++k) {
            const auto r=linear_material(H[k],young,nu,tangent,mixed&&k!=0);
            if(direction) scatter(out.force,r.first_piola,q.mode[k],g.volume);
            else accumulate(out,r,q.mode[k],g.volume,storage);
            if(k==0) out.cauchy=r.cauchy;
        }
        if(direction) {
            check_response(out);
            return out;
        }
        if(mixed) out.pressure=-bulk*(H[0][0]+H[0][4]+H[0][8]);
    } else if(mixed) {
        long double change=0;
        samples(q,H,[&](const Tensor& h,const auto&,double w) {
            change+=w*deformation_volume_change(h);
        });
        try {
            const double mean=static_cast<double>(change);
            const auto volume=condensed_volume(mean,bulk,law,coeff);
            curvature=volume.curvature;
            out.pressure=volume.pressure;
            // The pointwise fixed-pressure energy already includes -p*(J-1).
            out.energy=g.volume*(volume.energy+out.pressure*mean);
        } catch(const StepRejected& error) {
            throw std::domain_error(error.what());
        }
    }
    out.jacobian=0;
    out.min_jacobian=std::numeric_limits<double>::infinity();
    const auto dH=direction?gradient_modes(q,*direction):Modes{};
    Modes stress_action(dH.size());
    std::vector<Vec3> grad(linear||(!mixed&&direction)?0:n);
    std::vector<double> coupling;
    if(mixed&&!linear&&(tangent||direction)) coupling.resize(m);
    samples(q,H,[&](const Tensor& h,const std::vector<double>& phi,double w) {
        double j=0;
        if(linear) {
            auto f=h;
            for(int i=0;i<3;++i) f[4*i]+=1;
            j=checked_jacobian(f);
        } else {
            HyperelasticResponse r;
            const bool single_lane=direction&&is_passive_solid(law);
            if(single_lane) {
                auto f=h;
                for(int i=0;i<3;++i) f[4*i]+=1;
                j=checked_jacobian(f);
            } else if(mixed) {
                try {
                    r=is_split_nhk(law)
                        ? mixed_nhk_from_displacement_gradient(h,young,nu,out.pressure,tangent||direction)
                        : mixed_passive_solid_from_gradient(h,young,nu,law,coeff,out.pressure,tangent);
                } catch(const StepRejected& error) {
                    throw std::domain_error(error.what());
                }
                j=r.jacobian;
            } else {
                r=material(h,young,nu,law,tangent||direction,coeff);
                j=r.jacobian;
            }
            if(!grad.empty()) {
                for(std::size_t a=0;a<n;++a) {
                    grad[a]={};
                    for(std::size_t k=0;k<phi.size();++k) add(grad[a],phi[k],q.mode[k][a]);
                }
            }
            if(!coupling.empty()) scatter(coupling,cofactor(h),grad,w);
            if(direction) {
                // Contract the material tangent with one direction at
                // the physical point. Scatter its modal moments only once.
                const Tensor dh=reconstruct(dH,phi);
                Tensor dp{};
                if(single_lane) {
                    try {
                        dp=mixed?mixed_passive_solid_action(h,dh,young,nu,law,coeff,out.pressure)
                                :passive_solid_action(h,dh,young,nu,law,coeff);
                    } catch(const StepRejected& error) {
                        throw std::domain_error(error.what());
                    }
                } else {
                    for(int i=0;i<9;++i) for(int l=0;l<9;++l) dp[i]+=r.tangent[9*i+l]*dh[l];
                }
                for(std::size_t k=0;k<phi.size();++k) for(int i=0;i<9;++i)
                    stress_action[k][i]+=w*phi[k]*dp[i];
            } else {
                accumulate(out,r,grad,g.volume*w,storage);
                if(!diagonal) {
                    add_stretches(out,h,law,coeff,w);
                    for(int i=0;i<9;++i) out.cauchy[i]+=w*r.cauchy[i];
                }
            }
        }
        out.jacobian+=w*j;
        out.min_jacobian=std::min(out.min_jacobian,j);
    });
    for(std::size_t k=0;k<stress_action.size();++k)
        scatter(out.force,stress_action[k],q.mode[k],g.volume);
    // Exact Schur correction: V U''(mean J) b b^T, b = d<J-1>/du. An action
    // requires a single element dot product and no dense element matrix.
    if(!coupling.empty()) {
        if(direction) {
            double dv=0;
            for(std::size_t i=0;i<m;++i) dv+=coupling[i]*(*direction)[i/3][i%3];
            for(std::size_t i=0;i<m;++i) out.force[i]+=g.volume*curvature*coupling[i]*dv;
        } else if(diagonal) {
            for(std::size_t i=0;i<m;++i)
                out.tangent[i]+=g.volume*curvature*coupling[i]*coupling[i];
        } else {
            for(std::size_t i=0;i<m;++i) for(std::size_t j=0;j<m;++j)
                out.tangent[i*m+j]+=g.volume*curvature*coupling[i]*coupling[j];
        }
    }
    check_response(out);
    return out;
}

void validate_state(const Projection& g,const std::vector<Vec3>& displacement,double young,double poisson) {
    const auto n=g.gradient.size();
    if(n<4||n>std::vector<double>().max_size()/9/n||displacement.size()!=n||
       g.complement.size()!=n*n||!(g.volume>0)||!std::isfinite(g.volume))
        throw std::invalid_argument("Invalid VEM projection or displacement size");
    if(!(young>0&&std::isfinite(young)&&poisson>-1&&poisson<0.5))
        throw std::invalid_argument("Invalid VEM elastic constants");
}

const QuadraticProjection& incompressible_projection(const Projection& g,const std::vector<Vec3>& u,
                                                    double pressure,double twice_mu,SolidLaw law) {
    validate_state(g,u,twice_mu,0.);
    if(!g.quadratic||!g.mixed_pressure||(law!=SolidLaw::linear&&!has_split_volume(law)))
        throw std::invalid_argument("Incompressibility requires a mixed SFVEM projection and linear or split material");
    if(!std::isfinite(pressure)) throw std::domain_error("Nonfinite SFVEM pressure");
    const auto& q=*g.quadratic;
    const auto size=3*u.size()+1;
    if(q.mode.empty()||q.mode.front().size()!=u.size()||size>std::vector<double>().max_size()/size)
        throw std::invalid_argument("Inconsistent incompressible SFVEM projection");
    return q;
}

struct BoundaryFlux {
    double residual;
    double min_fan_jacobian;
};

// Variation of the signed volume enclosed by the deformed boundary.
// A sector (face mean, i, j) contributes its area vector times the mean
// velocity of those three points. The face mean has no independent DOF.
// Use the same rule for B=-DV, assembled -p D²V and its directional action.
BoundaryFlux boundary_flux(const Projection& g,const std::vector<Vec3>& u,std::vector<double>& B,
                     double pressure=0.,std::vector<double>* tangent=nullptr,
                     const std::vector<Vec3>* direction=nullptr,std::vector<double>* action=nullptr) {
    const auto& boundary=*g.boundary;
    const auto n=u.size(),size=3*n+1;
    B.assign(3*n,0.);
    long double change=0.;
    double minimum=std::numeric_limits<double>::infinity();
    Vec3 mean_motion{};
    for(const auto& v:u) add(mean_motion,1./n,difference(v,u.front()));
    std::vector<Vec3> x,w,y,d;
    for(std::size_t f=0;f<boundary.faces.size();++f) {
        const auto& face=boundary.faces[f];
        const auto m=face.size();
        const double inv=1./m;
        x.resize(m); w.resize(m); y.resize(m);
        if(direction) d.resize(m);
        Vec3 xc{},wc{},dc{};
        // Subtract before averaging. A common translation has no effect
        // on a closed surface, even for a cell far from the origin.
        for(std::size_t i=0;i<m;++i) {
            const auto a=face[i];
            x[i]=difference(boundary.x[a],boundary.x[face.front()]);
            w[i]=difference(u[a],u[face.front()]);
            add(xc,inv,x[i]);
            add(wc,inv,w[i]);
            if(direction) {
                d[i]=difference((*direction)[a],(*direction)[face.front()]);
                add(dc,inv,d[i]);
            }
        }
        auto motion=difference(u[face.front()],u.front());
        add(motion,1.,wc);
        // Rays from the cell vertex mean to this face mean. Use the
        // lifted physical state, never the Krylov direction.
        auto ray=difference(boundary.x[face.front()],boundary.x.front());
        add(ray,1.,xc);
        add(ray,-1.,boundary.mean);
        auto current=ray;
        add(current,1.,difference(motion,mean_motion));
        for(std::size_t i=0;i<m;++i) {
            add(x[i],-1.,xc);
            add(w[i],-1.,wc);
            y[i]=x[i];
            add(y[i],1.,w[i]);
            if(direction) add(d[i],-1.,dc);
        }
        Vec3 total{},variation{};
        for(std::size_t i=0;i<m;++i) {
            const auto j=(i+1)%m;
            // Integrate the swept volume from X to X+u. The area vector
            // is quadratic in the path parameter, so Simpson is exact.
            auto a=x[i],b=x[j],speed=motion;
            add(a,.5,w[i]); add(b,.5,w[j]);
            add(speed,1./3,w[i]); add(speed,1./3,w[j]);
            const auto area=cross(y[i],y[j]);
            auto swept=cross(x[i],x[j]);
            // Six times the oriented tetrahedral volumes. A positive
            // total can hide a folded sector even when every sampled
            // projected gradient has positive determinant.
            const double ref=dot(ray,swept),now=dot(current,area);
            const double ratio=now/ref;
            if(!(ref>0.)||!std::isfinite(ratio)||
               (boundary.min_fan_jacobian>=0.&&
                (ratio<=boundary.min_fan_jacobian||
                 now<=tol*std::max(ref,length(current)*length(y[i])*length(y[j])))))
                throw std::domain_error("Invalid boundary fan Jacobian at local face "+std::to_string(f)+
                                        " sector "+std::to_string(i)+" ratio="+std::to_string(ratio));
            minimum=std::min(minimum,ratio);
            add(swept,4.,cross(a,b)); add(swept,1.,area);
            change+=dot(speed,swept)/12.;
            add(total,1.,area);
            Vec3 delta{};
            if(direction) {
                delta=cross(d[i],y[j]);
                add(delta,1.,cross(y[i],d[j]));
                add(variation,1.,delta);
            }
            for(int id:{face[i],face[j]}) for(int c=0;c<3;++c) {
                B[3*id+c]-=area[c]/6.;
                if(direction) (*action)[3*id+c]-=pressure*delta[c]/6.;
            }
        }
        for(int id:face) for(int c=0;c<3;++c) {
            B[3*id+c]-=inv*total[c]/6.;
            if(direction) (*action)[3*id+c]-=pressure*inv*variation[c]/6.;
        }
        if(!tangent||!pressure) continue;
        // d(y_i x y_j) = v_i x y_j - v_j x y_i + mean(v) x (y_i-y_j).
        // Each row receives the two adjacent sectors and the mean of all
        // sectors. Contract their chords in O(m²) only for assembly.
        for(std::size_t i=0;i<m;++i) {
            const auto prev=(i+m-1)%m,next=(i+1)%m;
            for(std::size_t k=0;k<m;++k) {
                Vec3 chord{};
                if(k==prev) add(chord,1.,y[i]);
                if(k==i) add(chord,1.,difference(y[next],y[prev]));
                if(k==next) add(chord,-1.,y[i]);
                add(chord,inv,difference(y[prev],y[next]));
                add(chord,inv,difference(y[(k+1)%m],y[(k+m-1)%m]));
                for(int c=0;c<3;++c) {
                    const int a=(c+1)%3,b=(c+2)%3;
                    const auto row=(3*face[i]+c)*size+3*face[k];
                    (*tangent)[row+a]-=pressure*chord[b]/6.;
                    (*tangent)[row+b]+=pressure*chord[a]/6.;
                }
            }
        }
    }
    if(!(g.volume+change>0.)||!std::isfinite(change))
        throw std::domain_error("Nonpositive or nonfinite deformed boundary volume");
    return {-static_cast<double>(change),minimum};
}

void boundary_action(const Projection& g,const std::vector<Vec3>& u,double pressure,
                     const std::vector<Vec3>& v,double dp,std::vector<double>& action) {
    std::vector<double> B;
    boundary_flux(g,u,B,pressure,nullptr,&v,&action);
    action.back()=0.;
    for(std::size_t i=0;i<B.size();++i) {
        action[i]+=dp*B[i];
        action.back()+=B[i]*v[i/3][i%3];
    }
}

void build_geometry(CellGeometry& g,const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                    bool adaptive,std::vector<Vec3>& offset,double& h) {
    const auto n=vertices.size();
    if(n<4||faces.size()<4||n>std::vector<double>().max_size()/9/n)
        throw std::runtime_error("Invalid VEM polyhedron size");
    // Shift before forming any moments. The vertex mean is the
    // integration apex and must see the entire boundary.
    offset.resize(n);
    Vec3 mean{};
    h=0;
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
    double solid_angle=0;
    g.gradient.resize(n);
    g.weights.resize(n);
    std::map<std::pair<int,int>,int> edges;
    std::vector<bool> used(n);
    for(const auto& face:faces) {
        auto f=facet(vertices,face,offset,h,adaptive);
        solid_angle+=f.solid_angle;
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
    if(adaptive&&!(std::abs(solid_angle-4*std::acos(-1.))<1.e-8))
        throw std::runtime_error("Invalid VEM star decomposition");
    for(std::size_t i=0;i<n;++i) {
        g.weights[i]+=g.volume/(4*n);
        for(double& value:g.gradient[i])value/=g.volume;
    }
    // The constant term of P preserves the vertex mean. Check that the
    // surface integral reproduces all three Cartesian derivatives.
    Vec3 sum{};
    Tensor moments{};
    for(std::size_t i=0;i<n;++i) {
        add(sum,1,g.gradient[i]);
        for(int a=0;a<3;++a)for(int b=0;b<3;++b)
            moments[3*a+b]+=offset[i][a]*g.gradient[i][b];
    }
    if(!(length(sum)*h<1e-10))throw std::runtime_error("Inconsistent VEM constant projection");
    for(int k=0;k<9;++k)if(!(std::abs(moments[k]-(k%4==0?1:0))<1e-10))
        throw std::runtime_error("Inconsistent VEM affine projection");
}

} // namespace

NormalKinematics::NormalKinematics(const std::vector<Vec3>& x,const std::vector<Vec3>& u,double q)
    :offset_(q) {
    const auto m=x.size();
    if(m<3||m!=u.size()) throw std::invalid_argument("Expected a complete normal face ring");
    // Difference X and u independently so that large origins and rigid
    // translations do not contaminate small edge vectors.
    std::vector<Vec3> y(m);
    double scale=0.;
    for(std::size_t i=0;i<m;++i) {
        y[i]=difference(x[i],x.front());
        scale=std::max(scale,length(y[i]));
        const auto du=difference(u[i],u.front());
        add(y[i],1.,du);
        add(displacement,1./m,du);
        scale=std::max(scale,length(y[i]));
    }
    add(displacement,1.,u.front());
    if(!(scale>0.&&std::isfinite(scale))) throw std::domain_error("Invalid normal face scale");
    for(auto& a:y) for(auto& v:a) v/=scale;
    Vec3 area{};
    for(std::size_t i=1;i+1<m;++i) add(area,.5,cross(y[i],y[i+1]));
    const auto size=length(area);
    if(!(size>tol&&std::isfinite(size))) throw std::domain_error("Degenerate current normal face");
    add(normal,1./size,area);
    add(displacement,q,normal);
    offset_over_twice_area_=.5*(q/scale)/size/scale;
    if(!std::isfinite(length(displacement))||!std::isfinite(offset_over_twice_area_))
        throw std::domain_error("Nonfinite normal face displacement");

    // For the unscaled area vector A, DA[v]/|A| = sum_i v_i x r_i
    // with r_i = (y_next - y_prev)/(2|A|) in physical units.
    chords_.resize(m);
    jacobian.resize(m);
    for(std::size_t i=0;i<m;++i) {
        auto& r=chords_[i];
        add(r,.5/size/scale,difference(y[(i+1)%m],y[(i+m-1)%m]));
        for(int j=0;j<3;++j) {
            Vec3 unit{};
            unit[j]=1.;
            auto dn=cross(unit,r);
            add(dn,-dot(normal,dn),normal);
            for(int a=0;a<3;++a) jacobian[i][3*a+j]=q*dn[a]+(a==j?1./m:0.);
        }
    }
}

Vec3 NormalKinematics::push(const std::vector<Vec3>& du,double dq) const {
    if(du.empty()||du.size()!=jacobian.size()) throw std::invalid_argument("Invalid normal face increment");
    Vec3 result{};
    add(result,dq,normal);
    for(std::size_t i=0;i<du.size();++i) for(int a=0;a<3;++a) for(int j=0;j<3;++j)
        result[a]+=jacobian[i][3*a+j]*du[i][j];
    return result;
}

double NormalKinematics::pull(const Vec3& force,std::vector<Vec3>& out) const {
    if(out.empty()||out.size()!=jacobian.size()) throw std::invalid_argument("Invalid normal face load");
    for(std::size_t i=0;i<out.size();++i) for(int a=0;a<3;++a) for(int j=0;j<3;++j)
        out[i][j]+=jacobian[i][3*a+j]*force[a];
    return dot(normal,force);
}

double NormalKinematics::geometric(const Vec3& force,const std::vector<Vec3>& du,double dq,
                                    std::vector<Vec3>& out) const {
    const auto m=chords_.size();
    if(!m||du.size()!=m||out.size()!=m||&du==&out)
        throw std::invalid_argument("Invalid normal face Hessian buffers");
    // Differentiate q r_i x (I - n n^T) force. Both mixed q-corner
    // derivatives survive at q=0, even though the center is then the mean.
    Vec3 dn{};
    for(std::size_t i=1;i<m;++i) add(dn,1.,cross(difference(du[i],du.front()),chords_[i]));
    const double dilation=dot(normal,dn);
    add(dn,-dilation,normal);
    const auto fn=dot(normal,force),dfn=dot(dn,force);
    auto tangential=force;
    add(tangential,-fn,normal);
    Vec3 term{};
    add(term,dq-offset_*dilation,tangential);
    add(term,-offset_*dfn,normal);
    add(term,-offset_*fn,dn);
    for(std::size_t i=0;i<m;++i) {
        const auto delta=difference(du[(i+1)%m],du[(i+m-1)%m]);
        add(out[i],1.,cross(chords_[i],term));
        add(out[i],offset_over_twice_area_,cross(delta,tangential));
    }
    return dfn;
}

CellGeometry cell_geometry(const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                           Formulation formulation) {
    CellGeometry g;
    std::vector<Vec3> offset;
    double h=0;
    build_geometry(g,vertices,faces,formulation==Formulation::sfvem_adaptive,offset,h);
    return g;
}

std::vector<Vec3> affine_body_load(const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                                   const Vec3& value,const std::array<Vec3,3>& gradient,const Vec3& origin) {
    const auto n=vertices.size();
    if(n<4||faces.size()<4) throw std::invalid_argument("Invalid VEM body load geometry");
    // The cell and face means are auxiliary points only. Shift before
    // averaging so translations of the reference mesh do not spoil volumes.
    std::vector<Vec3> x(n),b(n),force(n);
    Vec3 center{},mean{},cell_force{};
    for(std::size_t i=0;i<n;++i) {
        x[i]=difference(vertices[i],vertices.front());
        const auto r=difference(vertices[i],origin);
        for(int c=0;c<3;++c) {
            b[i][c]=value[c]+dot(gradient[c],r);
            if(!std::isfinite(b[i][c])) throw std::invalid_argument("Nonfinite VEM body field");
        }
        add(center,1./n,x[i]);
        add(mean,1./n,b[i]);
    }
    for(const auto& face:faces) {
        const auto m=face.size();
        if(m<3) throw std::invalid_argument("Invalid VEM body load face");
        Vec3 mid{},face_mean{},face_force{};
        for(int id:face) {
            add(mid,1./m,x.at(id));
            add(face_mean,1./m,b[id]);
        }
        const auto ray=difference(mid,center);
        for(std::size_t k=0;k<m;++k) {
            const int i=face[k],j=face[(k+1)%m];
            const auto area=cross(difference(x[i],mid),difference(x[j],mid));
            // On T=(center,mid,i,j), integral lambda_a b equals
            // |T| (sum_b b_b + b_a)/20. No local mass matrix is stored.
            const double w=std::abs(dot(ray,area))/120.;
            auto sum=mean;
            add(sum,1.,face_mean);
            add(sum,1.,b[i]);
            add(sum,1.,b[j]);
            const auto scatter=[&](Vec3& f,const Vec3& a) {
                add(f,w,sum);
                add(f,w,a);
            };
            scatter(cell_force,mean);
            scatter(face_force,face_mean);
            scatter(force[i],b[i]);
            scatter(force[j],b[j]);
        }
        for(int id:face) add(force[id],1./m,face_force);
    }
    for(auto& f:force) {
        add(f,1./n,cell_force);
        for(double v:f) if(!std::isfinite(v)) throw std::invalid_argument("Nonfinite VEM body load");
    }
    return force;
}

Projection project(const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                   Formulation formulation,int max_order,bool mixed_pressure,bool boundary_volume,
                   double min_fan_jacobian) {
    const auto n=vertices.size();
    if(n<4||faces.size()<4||n>std::vector<double>().max_size()/9/n)
        throw std::runtime_error("Invalid VEM polyhedron size");
    const bool adaptive=formulation==Formulation::sfvem_adaptive;
    if(formulation!=Formulation::standard&&formulation!=Formulation::sfvem&&!adaptive)
        throw std::invalid_argument("Unknown VEM formulation");
    if(min_fan_jacobian!=-1.&&!(boundary_volume&&min_fan_jacobian>=0.&&min_fan_jacobian<1.))
        throw std::invalid_argument("min_fan_jacobian requires boundary_volume and a value in [0,1)");
    if(boundary_volume&&(!mixed_pressure||!adaptive))
        throw std::invalid_argument("Boundary volume requires mixed adaptive SFVEM");
    if(mixed_pressure&&formulation==Formulation::standard)
        throw std::invalid_argument("Mixed pressure requires SFVEM");
    if(adaptive&&(max_order<1||max_order>highest_order))
        throw std::invalid_argument("Adaptive SFVEM max_order must be in [1,6]");
    const int limit=adaptive?max_order:2;
    const auto capacity=[&](int order) {
        const auto m=polynomial_size(order);
        return mixed_pressure?5*m+1:6*m;
    };
    if(formulation==Formulation::sfvem&&3*n-6>capacity(2))
        throw std::runtime_error("SFVEM P2 strain projection has insufficient rank for this vertex count");
    if(adaptive&&3*n-6>capacity(limit))
        throw std::runtime_error("SFVEM strain projection rank insufficient at requested order");
    Projection g;
    std::vector<Vec3> offset;
    double h=0;
    build_geometry(g,vertices,faces,adaptive,offset,h);
    g.complement.resize(n*n);
    for(std::size_t i=0;i<n;++i)
        for(std::size_t j=0;j<n;++j)
            g.complement[i*n+j]=(i==j?1.0:0.0)-1.0/n-dot(offset[i],g.gradient[j]);
    g.mixed_pressure=mixed_pressure;
    if(boundary_volume) {
        auto boundary=std::make_shared<VolumeBoundary>();
        boundary->x=vertices;
        boundary->min_fan_jacobian=min_fan_jacobian;
        for(const auto& v:vertices) add(boundary->mean,1./n,difference(v,vertices.front()));
        boundary->faces=faces;
        for(std::size_t i=0;i<faces.size();++i) if(g.reverse[i])
            std::reverse(boundary->faces[i].begin(),boundary->faces[i].end());
        g.boundary=std::move(boundary);
    }
    if(formulation!=Formulation::standard) {
        for(auto& a:offset) for(auto& value:a) value/=h;
        for(int p=adaptive?1:2;p<=limit;++p) {
            if(3*n-6>capacity(p)) continue;
            g.quadratic=gradient_projection(g,offset,faces,h,p);
            if(g.quadratic) {
                g.order=p;
                break;
            }
        }
        if(!g.quadratic) throw std::runtime_error(adaptive?"SFVEM strain projection has insufficient rank":
                                                 "SFVEM P2 strain projection has incorrect rank");
    }
    return g;
}

Response evaluate(const Projection& g,const std::vector<Vec3>& displacement,double young,
                  double poisson,SolidLaw law,bool tangent,const SolidCoefficients& coefficients) {
    const auto n=g.gradient.size(),m=3*n;
    validate_state(g,displacement,young,poisson);
    if(g.quadratic) return projected_response(g,displacement,young,poisson,law,
                                tangent?TangentStorage::full:TangentStorage::none,coefficients);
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
    result.jacobian=result.min_jacobian=r.jacobian;
    result.cauchy=r.cauchy;
    add_stretches(result,h,law,coefficients,1.);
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
    check_response(result);
    return result;
}

Response evaluate_incompressible(const Projection& g,const std::vector<Vec3>& u,double pressure,
                                 double young,SolidLaw law,bool tangent,const SolidCoefficients& coeff) {
    // The split kernels at zero pressure use only mu=E/(2(1+nu)).
    // Supply (2mu,0) with mu=E/3 exactly, without evaluating K at nu=1/2.
    const double twice_mu=2*(young/3);
    const auto& q=incompressible_projection(g,u,pressure,twice_mu,law);
    const bool linear=law==SolidLaw::linear;
    const auto n=u.size(),m=3*n,size=m+1;
    Response out;
    out.force.resize(size);
    if(tangent) out.tangent.resize(size*size);
    out.pressure=pressure;
    out.jacobian=0.;
    out.min_jacobian=std::numeric_limits<double>::infinity();
    const auto storage=tangent?TangentStorage::full:TangentStorage::none;
    const auto H=gradient_modes(q,u);
    std::vector<double> coupling(m);
    long double change=0;
    if(linear) {
        // All modes are deviatoric. Only the mean mode couples to P0.
        for(std::size_t k=0;k<H.size();++k) {
            const auto r=linear_material(H[k],twice_mu,0.,tangent,true);
            accumulate(out,r,q.mode[k],g.volume,storage);
            if(k==0) out.cauchy=r.cauchy;
        }
        change=H[0][0]+H[0][4]+H[0][8];
        for(std::size_t a=0;a<n;++a) for(int i=0;i<3;++i)
            coupling[3*a+i]=-g.volume*q.mode[0][a][i];
    }
    // Integrate the constant part analytically, including for very
    // small shared faces. Retain all nonconstant cofactor moments.
    const bool projected=!linear&&!g.boundary;
    const auto uniform=projected?cofactor(H[0]):Tensor{};
    if(projected) scatter(coupling,uniform,q.mode[0],-g.volume);
    std::vector<Vec3> grad(linear?0:n);
    samples(q,H,[&](const Tensor& h,const auto& phi,double w) {
        double j;
        if(linear) {
            auto f=h;
            for(int i=0;i<3;++i) f[4*i]+=1.;
            j=checked_jacobian(f);
        } else {
            HyperelasticResponse r;
            try {
                r=is_split_nhk(law)?mixed_nhk_from_displacement_gradient(h,twice_mu,0.,0.,tangent)
                    :mixed_passive_solid_from_gradient(h,twice_mu,0.,law,coeff,0.,tangent);
            } catch(const StepRejected& error) {
                throw std::domain_error(error.what());
            }
            j=r.jacobian;
            if(projected) change+=w*deformation_volume_change(h);
            for(std::size_t a=0;a<n;++a) {
                grad[a]={};
                for(std::size_t k=0;k<phi.size();++k) add(grad[a],phi[k],q.mode[k][a]);
            }
            if(projected) {
                auto cof=cofactor(h,pressure,tangent?&r:nullptr);
                for(int j=0;j<9;++j) cof[j]-=uniform[j];
                scatter(coupling,cof,grad,-g.volume*w);
            }
            accumulate(out,r,grad,g.volume*w,storage);
            add_stretches(out,h,law,coeff,w);
            for(int i=0;i<9;++i) out.cauchy[i]+=w*r.cauchy[i];
        }
        out.jacobian+=w*j;
        out.min_jacobian=std::min(out.min_jacobian,j);
    });
    // B = -d(int theta)/du. Add B^T p after integrating the material
    // response so even a large pressure does not pollute the strain energy.
    for(int i=0;i<3;++i) out.cauchy[4*i]-=pressure;
    if(g.boundary&&!linear) {
        const auto flux=boundary_flux(g,u,coupling,pressure,tangent?&out.tangent:nullptr);
        out.force[m]=flux.residual;
        out.min_fan_jacobian=flux.min_fan_jacobian;
    } else out.force[m]=-g.volume*static_cast<double>(change);
    for(std::size_t i=0;i<m;++i) {
        out.force[i]+=pressure*coupling[i];
        if(tangent) out.tangent[i*size+m]=out.tangent[m*size+i]=coupling[i];
    }
    check_response(out);
    return out;
}

std::vector<double> apply_incompressible_tangent(const Projection& g,const std::vector<Vec3>& u,double pressure,
                                                const std::vector<Vec3>& direction,double pressure_direction,
                                                double young,SolidLaw law,const SolidCoefficients& coeff) {
    const double twice_mu=2*(young/3);
    const double material_pressure=g.boundary?0.:pressure;
    const auto& q=incompressible_projection(g,u,pressure,twice_mu,law);
    if(direction.size()!=u.size()) throw std::invalid_argument("Expected a full nodal direction");
    if(!std::isfinite(pressure_direction)) throw std::domain_error("Nonfinite SFVEM pressure direction");
    const auto dH=gradient_modes(q,direction);
    std::vector<double> action(3*u.size()+1);
    if(law==SolidLaw::linear) {
        // The state-independent derivative needs just the direction modes.
        for(std::size_t k=0;k<dH.size();++k) {
            auto dp=linear_material(dH[k],twice_mu,0.,false,true).first_piola;
            if(!k) for(int i=0;i<3;++i) dp[4*i]-=pressure_direction;
            scatter(action,dp,q.mode[k],g.volume);
        }
        action.back()=-g.volume*(dH[0][0]+dH[0][4]+dH[0][8]);
    } else {
        const auto H=gradient_modes(q,u);
        Modes moments(H.size());
        const auto uniform=g.boundary?Tensor{}:cofactor(H[0]);
        long double change=0;
        for(int i=0;i<9;++i) {
            moments[0][i]=-pressure_direction*uniform[i];
            change+=uniform[i]*dH[0][i];
        }
        samples(q,H,[&](const Tensor& h,const auto& phi,double w) {
            const auto dh=reconstruct(dH,phi);
            // The fixed-p constitutive action already includes -p D(cof F)[dh].
            Tensor dp{};
            try {
                if(is_split_nhk(law)) {
                    const auto r=mixed_nhk_from_displacement_gradient(h,twice_mu,0.,material_pressure,true);
                    for(int i=0;i<9;++i) for(int j=0;j<9;++j) dp[i]+=r.tangent[9*i+j]*dh[j];
                } else dp=mixed_passive_solid_action(h,dh,twice_mu,0.,law,coeff,material_pressure);
            } catch(const StepRejected& error) {
                throw std::domain_error(error.what());
            }
            // Use the same cofactor for both off-diagonal blocks. No pp term.
            if(!g.boundary) {
                const auto cof=cofactor(h);
                for(int i=0;i<9;++i) {
                    const double variation=cof[i]-uniform[i];
                    dp[i]-=pressure_direction*variation;
                    change+=w*variation*dh[i];
                }
            }
            for(std::size_t k=0;k<phi.size();++k) for(int i=0;i<9;++i)
                moments[k][i]+=w*phi[k]*dp[i];
        });
        for(std::size_t k=0;k<moments.size();++k) scatter(action,moments[k],q.mode[k],g.volume);
        if(g.boundary) boundary_action(g,u,pressure,direction,pressure_direction,action);
        else action.back()=-g.volume*static_cast<double>(change);
    }
    for(double x:action) if(!std::isfinite(x)) throw std::domain_error("Nonfinite SFVEM saddle action");
    return action;
}

std::vector<double> apply_affine_incompressible_tangent(const Projection& g,const Tensor& h,
        double pressure,const std::vector<Vec3>& direction,double pressure_direction,
        double young,SolidLaw law,const SolidCoefficients& coeff) {
    if(law==SolidLaw::linear)
        return apply_incompressible_tangent(g,direction,pressure,direction,pressure_direction,young,law,coeff);
    const double twice_mu=2*(young/3);
    const double material_pressure=g.boundary?0.:pressure;
    const auto& q=incompressible_projection(g,direction,pressure,twice_mu,law);
    if(!std::isfinite(pressure_direction)) throw std::domain_error("Nonfinite SFVEM pressure direction");
    // <phi_i phi_j> = delta_ij. At constant F the fixed-pressure material
    // tangent is shared by all modes. Only phi_0 = 1 couples to P0 pressure.
    HyperelasticResponse r;
    try {
        r=is_split_nhk(law)?mixed_nhk_from_displacement_gradient(h,twice_mu,0.,material_pressure,true)
            :mixed_passive_solid_from_gradient(h,twice_mu,0.,law,coeff,material_pressure,true);
    } catch(const StepRejected& error) {
        throw std::domain_error(error.what());
    }
    const auto dH=gradient_modes(q,direction);
    const auto cof=g.boundary?Tensor{}:cofactor(h);
    std::vector<double> action(3*direction.size()+1);
    for(std::size_t k=0;k<dH.size();++k) {
        Tensor dp{};
        for(int i=0;i<9;++i) {
            for(int j=0;j<9;++j) dp[i]+=r.tangent[9*i+j]*dH[k][j];
            if(!k) dp[i]-=pressure_direction*cof[i];
        }
        scatter(action,dp,q.mode[k],g.volume);
    }
    if(g.boundary) {
        std::vector<Vec3> u(direction.size());
        for(std::size_t a=0;a<u.size();++a) {
            const auto x=difference(g.boundary->x[a],g.boundary->x.front());
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) u[a][i]+=h[3*i+j]*x[j];
        }
        boundary_action(g,u,pressure,direction,pressure_direction,action);
    } else action.back()=-g.volume*std::inner_product(cof.begin(),cof.end(),dH[0].begin(),0.);
    for(double x:action) if(!std::isfinite(x)) throw std::domain_error("Nonfinite SFVEM affine saddle action");
    return action;
}

std::vector<double> apply_tangent(const Projection& g,const std::vector<Vec3>& u,
                                  const std::vector<Vec3>& direction,double young,double poisson,
                                  SolidLaw law,const SolidCoefficients& coefficients) {
    validate_state(g,u,young,poisson);
    if(!g.quadratic||direction.size()!=u.size())
        throw std::invalid_argument("Expected an SFVEM projection and a full nodal direction");
    return projected_response(g,u,young,poisson,law,TangentStorage::none,coefficients,&direction).force;
}

std::vector<double> tangent_diagonal(const Projection& g,const std::vector<Vec3>& u,
                                     double young,double poisson,SolidLaw law,
                                     const SolidCoefficients& coefficients,std::vector<double>* force) {
    validate_state(g,u,young,poisson);
    if(!g.quadratic) throw std::invalid_argument("Expected an SFVEM projection");
    auto r=projected_response(g,u,young,poisson,law,TangentStorage::diagonal,coefficients);
    if(force) *force=std::move(r.force);
    return std::move(r.tangent);
}

namespace {
// Use exactly the projected F and quadrature of the element pressure
// equation. Only the derivative of volume is needed, even for fiber laws.
std::vector<double> volume_row(const Projection& g,const std::vector<Vec3>& u,SolidLaw law,
                               std::vector<double>& affine_flux) {
    const auto& q=incompressible_projection(g,u,0.,2.,law);
    const auto H=gradient_modes(q,u);
    if(g.boundary) {
        samples(q,H,[](Tensor f,const auto&,double) {
            for(int c=0;c<3;++c) f[4*c]+=1.;
            checked_jacobian(f);
        });
        std::vector<double> row;
        boundary_flux(g,u,row);
        return row;
    }
    Modes moments(H.size());
    // Only phi_0 has nonzero mean. Integrate a constant cofactor exactly
    // so quadrature roundoff on large neighbors cannot swamp tiny faces.
    const auto mean=cofactor(H[0]);
    moments.front()=mean;
    // For an affine state the exact face flux involves the constant
    // gradient only. Roundoff in the higher modes can exceed the flux
    // tolerance on a very small face next to two large cells. Use this
    // identity only for the gauge test, comparing L2 norms in the
    // orthonormal basis. The actual Schur matrix keeps every mode.
    double uniform=0.,variation=0.;
    for(double v:H.front()) uniform=std::hypot(uniform,v);
    for(std::size_t k=1;k<H.size();++k)
        for(double v:H[k]) variation=std::hypot(variation,v);
    if(variation<=tol*uniform) {
        affine_flux.assign(3*u.size(),0.);
        scatter(affine_flux,mean,q.mode.front(),-g.volume);
    }
    samples(q,H,[&](const Tensor& h,const auto& phi,double w) {
        auto f=h;
        for(int c=0;c<3;++c) f[4*c]+=1.;
        checked_jacobian(f);
        const auto cof=cofactor(h);
        for(std::size_t k=0;k<phi.size();++k) for(int i=0;i<9;++i)
            moments[k][i]+=w*phi[k]*(cof[i]-mean[i]);
    });
    std::vector<double> row(3*u.size());
    for(std::size_t k=0;k<H.size();++k) scatter(row,moments[k],q.mode[k],-g.volume);
    return row;
}
} // namespace

PressureSpectrum pressure_spectrum(const std::vector<Vec3>& x,const std::vector<std::vector<Face>>& cells,
                                   const std::vector<std::array<int,3>>& fixed,Formulation formulation,int max_order,
                                   const std::vector<Vec3>& displacement,const std::vector<SolidLaw>& laws,
                                   const std::vector<NormalFace>& normal_faces,bool boundary_volume,
                                   double min_fan_jacobian) {
    if(cells.empty()||x.empty()||x.size()!=fixed.size()||formulation==Formulation::standard)
        throw std::invalid_argument("Pressure spectrum requires a complete SFVEM mesh and constraint masks");
    if(cells.size()>128||x.size()>8192)
        throw std::invalid_argument("Dense pressure spectrum limited to 128 cells and 8192 vertices");
    if((!displacement.empty()||!laws.empty())&&(displacement.size()!=x.size()||laws.size()!=cells.size()))
        throw std::invalid_argument("Pressure spectrum requires full displacements and one law per cell");
    PressureSpectrum result;
    std::vector<int> parent(x.size());
    std::vector<int> uses(x.size());
    std::iota(parent.begin(),parent.end(),0);
    const auto root=[&](int i) {
        while(parent[i]!=i) {
            parent[i]=parent[parent[i]];
            i=parent[i];
        }
        return i;
    };

    // T(u) maps free increments to physical xyz components. Restrict both
    // the reference metric A0 and the current coupling B(u) to this tangent
    // space. The curvature of the constraint belongs only in Newton's J.
    using Row=std::vector<std::pair<int,double>>;
    std::vector<std::array<Row,3>> transform(x.size());
    std::vector<int> source;
    std::vector<const NormalFace*> center(x.size());
    for(const auto& face:normal_faces) {
        const int i=face.center;
        if(i<0||std::size_t(i)>=x.size()||center[i]||fixed[i]!=std::array<int,3>{}||
           face.corners.size()<3||!(std::abs(length(face.normal)-1.)<1.e-11))
            throw std::invalid_argument("Invalid normal face for pressure spectrum");
        center[i]=&face;
    }
    for(std::size_t i=0;i<x.size();++i) if(!center[i]) {
        for(int k=0;k<3;++k) if(!fixed[i][k]) {
            transform[i][k].emplace_back(source.size(),1.);
            source.push_back(static_cast<int>(i));
        }
    }
    for(const auto& face:normal_faces) {
        auto& rows=transform[face.center];
        auto corners=face.corners;
        std::sort(corners.begin(),corners.end());
        if(std::adjacent_find(corners.begin(),corners.end())!=corners.end())
            throw std::invalid_argument("Repeated normal face corner");
        for(int i:corners)
            if(i<0||std::size_t(i)>=x.size()||center[i])
                throw std::invalid_argument("Invalid normal face corner");
        Vec3 normal=face.normal;
        std::vector<Tensor> blocks;
        if(!displacement.empty()) {
            // Sorting was only for duplicate detection. The moving normal
            // needs the original cyclic order, including on concave faces.
            std::vector<Vec3> X,U;
            Vec3 delta=displacement[face.center];
            double radius=0.,amplitude=length(delta);
            for(int i:face.corners) {
                X.push_back(x[i]);
                U.push_back(displacement[i]);
                add(delta,-1./corners.size(),displacement[i]);
                radius=std::max(radius,length(difference(x[i],x[face.center])));
                amplitude=std::max(amplitude,length(displacement[i]));
            }
            if(face.follower) normal=NormalKinematics(X,U,0.).normal;
            const double q=dot(normal,delta);
            add(delta,-q,normal);
            if(!(length(delta)<=1.e-11*std::max(radius,std::abs(q))+tol*amplitude*corners.size()))
                throw std::invalid_argument("Face center displacement violates the normal trace");
            if(face.follower) blocks=NormalKinematics(X,U,q).jacobian;
        }
        for(std::size_t a=0;a<face.corners.size();++a) {
            const int i=face.corners[a];
            for(int j=0;j<3;++j) if(!fixed[i][j]) {
                const int column=transform[i][j].front().first;
                if(blocks.empty()) rows[j].emplace_back(column,1./corners.size());
                else for(int k=0;k<3;++k) {
                    const double w=blocks[a][3*k+j];
                    if(w!=0.) rows[k].emplace_back(column,w);
                }
            }
        }
        for(int k=0;k<3;++k) rows[k].emplace_back(source.size(),normal[k]);
        source.push_back(face.center);
    }
    const int nd=result.free_dofs=static_cast<int>(source.size());
    if(nd>1200) throw std::invalid_argument("Dense pressure spectrum limited to 1200 free displacement components");
    using Dense=std::vector<std::vector<double>>;
    const int np=static_cast<int>(cells.size());
    Dense a(nd,std::vector<double>(nd)),b(np,std::vector<double>(nd));
    std::vector<double> flux(nd),magnitude(x.size());
    for(int e=0;e<np;++e) {
        auto faces=cells[e];
        std::vector<int> ids;
        std::vector<const Row*> rows;
        std::vector<Vec3> local,u;
        for(auto& face:faces) for(auto& i:face) {
            const int j=static_cast<int>(std::find(ids.begin(),ids.end(),i)-ids.begin());
            if(j==static_cast<int>(ids.size())) {
                if(i<0||std::size_t(i)>=x.size()) throw std::invalid_argument("Invalid spectrum vertex");
                if(!ids.empty()) parent[root(i)]=root(ids.front());
                ++uses[i];
                ids.push_back(i);
                local.push_back(x[i]);
                if(!displacement.empty()) u.push_back(displacement[i]);
                for(const auto& row:transform[i]) rows.push_back(&row);
            }
            i=j;
        }
        for(int i:ids) if(center[i]) for(int corner:center[i]->corners)
            if(std::find(ids.begin(),ids.end(),corner)==ids.end())
                throw std::invalid_argument("Normal face corner missing from adjacent cell");
        // At mu=1 use A0 = Kdev(0) + B(0)^T M^-1 B(0). The state-dependent
        // B(u) enters the Schur numerator only. No pressure penalty is added.
        const auto g=project(local,faces,formulation,max_order,true,boundary_volume,min_fan_jacobian);
        const auto r=evaluate_incompressible(g,std::vector<Vec3>(local.size()),0.,3.,SolidLaw::linear,true);
        const int m=static_cast<int>(rows.size());
        const auto* p=r.tangent.data()+m*(m+1);
        std::vector<double> current,affine_flux;
        if(!laws.empty()&&laws[e]!=SolidLaw::linear) current=volume_row(g,u,laws[e],affine_flux);
        const auto* coupling=current.empty()?p:current.data();
        const auto* gauge=affine_flux.empty()?coupling:affine_flux.data();
        for(int i=0;i<m;++i) for(const auto& [d,w]:*rows[i]) {
            const double t=w*coupling[i];
            flux[d]+=w*gauge[i];
            // Scale before projecting onto n. Even if a quarter turn
            // annihilates the normal coupling, its roundoff is measured
            // against the magnitude of the full pressure traction.
            const auto* f=gauge+3*(i/3);
            magnitude[source[d]]+=std::abs(w)*(std::abs(f[0])+std::abs(f[1])+std::abs(f[2]));
            b[e][d]+=t/std::sqrt(g.volume);
            for(int j=0;j<m;++j) for(const auto& [other,v]:*rows[j])
                a[d][other]+=w*v*(r.tangent[i*(m+1)+j]+p[i]*p[j]/g.volume);
        }
    }
    if(std::find(uses.begin(),uses.end(),0)!=uses.end()) throw std::invalid_argument("Unused spectrum vertex");
    for(const auto& face:normal_faces) if(uses[face.center]!=2)
        throw std::invalid_argument("Expected a shared normal face");
    // Each connected body can have a separate hydrostatic gauge. A free
    // boundary or a changed configuration can determine its pressure.
    // Test B(u)^T 1 before quotienting, independent of the pressure pin.
    std::vector<bool> constant(x.size(),true);
    for(int d=0;d<nd;++d) {
        const int i=source[d];
        if(std::abs(flux[d])>1.e-11*magnitude[i]) constant[root(i)]=false;
    }
    for(std::size_t i=0;i<x.size();++i)
        if(parent[i]==static_cast<int>(i)&&constant[i]) ++result.constant_modes;

    // A=LL^T. The Gram matrix of M^(-1/2) B L^(-T) has eigenvalues beta^2.
    for(int i=0;i<nd;++i) {
        for(int j=0;j<=i;++j) {
            double d=a[i][j];
            for(int k=0;k<j;++k) d-=a[i][k]*a[j][k];
            if(i==j&&!(d>1.e-12*a[i][i]&&d>0.)) throw std::runtime_error("Singular SFVEM strain norm");
            a[i][j]=i==j?std::sqrt(d):d/a[j][j];
        }
        for(auto& v:b) {
            for(int k=0;k<i;++k) v[i]-=a[i][k]*v[k];
            v[i]/=a[i][i];
        }
    }
    Dense s(np,std::vector<double>(np));
    for(int i=0;i<np;++i) for(int j=0;j<=i;++j) {
        for(int k=0;k<nd;++k) s[i][j]+=b[i][k]*b[j][k];
        s[j][i]=s[i][j];
    }
    double scale=1.;
    for(int i=0;i<np;++i) scale=std::max(scale,s[i][i]);
    // Cyclic symmetric Jacobi rotations for the small pressure space.
    for(int sweep=0;sweep<50;++sweep) {
        bool converged=true;
        for(int i=0;i<np;++i) for(int j=0;j<i;++j) {
            if(std::abs(s[i][j])<=1.e-14*scale) continue;
            converged=false;
            const double z=.5*(s[j][j]-s[i][i])/s[i][j];
            const double t=std::copysign(1./(std::abs(z)+std::hypot(1.,z)),z);
            const double c=1./std::hypot(1.,t);
            s[i][i]-=t*s[i][j];
            s[j][j]+=t*s[i][j];
            s[i][j]=s[j][i]=0.;
            for(int k=0;k<np;++k) if(k!=i&&k!=j) {
                const double u=s[k][i],v=s[k][j];
                s[k][i]=s[i][k]=c*(u-t*v);
                s[k][j]=s[j][k]=c*(v+t*u);
            }
        }
        if(converged) {
            auto& values=result.eigenvalues;
            for(int i=0;i<np;++i) {
                const double d=s[i][i];
                if(!std::isfinite(d)||d< -1.e-11*scale||(laws.empty()&&d>1.+1.e-11))
                    throw std::runtime_error("Invalid pressure spectrum");
                values.push_back(d);
            }
            std::sort(values.begin(),values.end());
            const int nullity=static_cast<int>(std::upper_bound(values.begin(),values.end(),1.e-10)-values.begin());
            if(nullity<result.constant_modes) throw std::runtime_error("Inconsistent pressure gauge count");
            result.extra_null=nullity-result.constant_modes;
            if(!result.extra_null&&nullity<np) result.beta=std::sqrt(values[nullity]);
            return result;
        }
    }
    throw std::runtime_error("Pressure spectrum did not converge");
}

} // namespace eonsim::vem3d
