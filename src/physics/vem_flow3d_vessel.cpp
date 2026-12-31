#include "eonsim/vem_flow3d_vessel.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::flow3d {
namespace {
constexpr double root2=1.4142135623730950488;
constexpr int ndof=48;
using Matrix=std::array<Point,3>;

void require(bool ok,const char* reason) {
    if(!ok) throw std::runtime_error(reason);
}
Point cross(Point a,Point b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double dot(Point a,Point b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double det(const Matrix& m) {return dot(m[0],cross(m[1],m[2]));}
Point rotate(int quadrant,double x,double y) {
    switch(quadrant) {
        case 0: return {x,y,0};
        case 1: return {-y,x,0};
        case 2: return {-x,-y,0};
        default: return {y,-x,0};
    }
}
int id(int q,int i,int k) {return 3*(8*k+(2*q+i)%8);}

// Four rational quadratic Bezier spans, knots of multiplicity two and a
// shared endpoint at the seam. The axes not involving theta have unit weights.
struct Arc {
    Point basis,dtheta,radial;
    double angular_speed;
};
Arc arc(int q,double t) {
    Point b{(1-t)*(1-t),root2*t*(1-t),t*t};
    Point d{2*(t-1),root2*(1-2*t),2*t};
    const double w=b[0]+b[1]+b[2],dw=d[0]+d[1]+d[2];
    for(int i=0;i<3;++i) {
        b[i]/=w;
        d[i]=(d[i]-b[i]*dw)/root2;
    }
    return {b,d,rotate(q,b[0]+b[1],b[1]+b[2]),root2/w};
}

// Certify positive local orientation on each entire span, including its end
// sections. Positive quadrature Jacobians alone can miss a boundary fold.
// Subdivide a mixed-sign Bernstein hull and reject unresolved near-collapse.
using Hull=std::array<double,7*6*3>;
bool positive(const Hull& c,double tol,int depth=0) {
    if(*std::min_element(c.begin(),c.end())>tol) return true;
    for(int i:{0,6}) for(int j:{0,35}) for(int k:{0,84})
        if(c[i+j+k]<=tol) return false;
    if(depth>=18) return false;
    constexpr int degrees[]={6,5,2},strides[]={1,7,42};
    const int n=degrees[depth%3],h=strides[depth%3];
    Hull left{},right{};
    for(int start=0;start<int(c.size());++start) if((start/h)%(n+1)==0) {
        double p[7];
        for(int i=0;i<=n;++i) p[i]=c[start+h*i];
        for(int j=0;j<=n;++j) {
            left[start+h*j]=p[0];
            right[start+h*(n-j)]=p[n-j];
            for(int i=0;i<n-j;++i) p[i]=.5*p[i]+.5*p[i+1];
        }
    }
    return positive(left,tol,depth+1)&&positive(right,tol,depth+1);
}

void certify(const Vector& u,double radius,double thickness,double length) {
    // Let x=Q/W, with W depending only on the arc parameter. Multiplication
    // by W^4 gives det(W Q_t-Q W_t, Q_z, Q_r), of degrees (6,5,2).
    // Store derivative controls times their Bernstein binomial factors, so
    // multiplication of the three polynomials is a short convolution.
    constexpr double weights[]={1,root2/2,1},choose[]={1,2,1};
    constexpr double c6[]={1,6,15,20,15,6,1},c5[]={1,5,10,10,5,1};
    struct Coefficient {int index; Point v;};
    for(int q=0;q<4;++q) {
        Point p[3][3][2];
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<2;++k) {
            const double r=radius+k*thickness;
            auto x=rotate(q,i==2?0:r,i==0?0:r);
            x[2]=.5*j*length;
            if(j==1) for(int a=0;a<3;++a) x[a]+=u[id(q,i,k)+a];
            p[i][j][k]=x;
        }
        auto diff=[](Point x,Point y,double scale) {
            for(int a=0;a<3;++a) x[a]=(x[a]-y[a])*scale;
            return x;
        };
        Coefficient dt[18],dz[12],dr[9];
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<2;++k) {
            const int index=i+7*j+42*k;
            const int lo=i==2?1:0,hi=i==0?1:2;
            dt[i+3*j+9*k]={index,diff(p[hi][j][k],p[lo][j][k],
                2*weights[hi]*weights[lo]*choose[j]/radius)};
            if(j<2) dz[i+3*j+6*k]={index,diff(p[i][j+1][k],p[i][j][k],
                2*weights[i]*choose[i]/length)};
            if(k==0) dr[i+3*j]={index,diff(p[i][j][1],p[i][j][0],
                weights[i]*choose[i]*choose[j]/thickness)};
        }
        Hull c{};
        for(const auto& z:dz) for(const auto& r:dr) {
            const auto normal=cross(z.v,r.v);
            for(const auto& t:dt) c[z.index+r.index+t.index]+=dot(t.v,normal);
        }
        double scale=1;
        for(int i=0;i<int(c.size());++i) {
            c[i]/=c6[i%7]*c5[(i/7)%6]*choose[i/42];
            require(std::isfinite(c[i]),"Invalid vessel orientation polynomial");
            scale=std::max(scale,std::abs(c[i]));
        }
        require(positive(c,1024*std::numeric_limits<double>::epsilon()*scale),
                "Inverted or unresolved NURBS vessel span");
    }
}

// Symmetric Gauss-Legendre rules, mapped to [0,1].
template<std::size_t N,class Visit>
void gauss(const double (&x)[N],const double (&w)[N],Visit visit) {
    for(std::size_t i=0;i<N;++i) for(int sign:{-1,1})
        visit(.5*(1+sign*x[i]),.5*w[i]);
}

// Shared kinematics for the stress, tangent action and tangent diagonal.
double deformation(const Matrix& g,Matrix& invT,double& distortion) {
    Matrix f=g;
    for(int i=0;i<3;++i) f[i][i]+=1;
    const double j=det(f);
    require(j>0&&std::isfinite(j),"Invalid vessel deformation Jacobian");
    for(int i=0;i<3;++i) {
        invT[i]=cross(f[(i+1)%3],f[(i+2)%3]);
        for(double& a:invT[i]) a/=j;
    }
    const double norm2=dot(g[0],g[0])+dot(g[1],g[1])+dot(g[2],g[2]);
    double logj;
    if(norm2<.0625) {
        // Expand det(I+g) to avoid cancellation in small displacements.
        double higher=det(g);
        for(int i=0;i<3;++i) {
            const int k=(i+1)%3;
            higher+=g[i][i]*g[k][k]-g[i][k]*g[k][i];
        }
        const double delta=g[0][0]+g[1][1]+g[2][2]+higher;
        logj=std::log1p(delta);
        const double remainder=std::abs(delta)<1e-3?
            delta*delta*(.5+delta*(-1./3+delta*(.25+delta*(-.2+delta/6)))):delta-logj;
        distortion=.5*norm2-higher+remainder;
    } else {
        logj=std::log(j);
        distortion=.5*(dot(f[0],f[0])+dot(f[1],f[1])+dot(f[2],f[2])-3)-logj;
    }
    return logj;
}

// W = mu/2 (F:F-3) - mu log J + lambda/2 (log J)^2.
// Evaluate the stress or its directional derivative without a 9x9 tensor.
double material(const Matrix& g,const Matrix& h,double mu,double lambda,bool tangent,Matrix& p) {
    Matrix invT;
    double distortion;
    const double logj=deformation(g,invT,distortion);
    double dlogj=0;
    if(tangent) for(int i=0;i<3;++i) dlogj+=dot(invT[i],h[i]);
    for(int i=0;i<3;++i) for(int k=0;k<3;++k) {
        if(tangent) {
            double product=0;
            for(int a=0;a<3;++a) product+=dot(invT[i],h[a])*invT[a][k];
            p[i][k]=mu*h[i][k]+lambda*dlogj*invT[i][k]+(mu-lambda*logj)*product;
        } else {
            // F-F^{-T} = g + g^T F^{-T}.
            double diff=g[i][k];
            for(int a=0;a<3;++a) diff+=g[a][i]*invT[a][k];
            p[i][k]=mu*diff+lambda*logj*invT[i][k];
        }
    }
    return mu*distortion+.5*lambda*logj*logj;
}
} // namespace

Vessel vessel(double radius,double thickness,double length,double density,double mu,double lambda) {
    for(double a:{radius,thickness,length,density,mu})
        require(a>0&&std::isfinite(a),"Expected positive finite vessel parameters");
    require(lambda>=0&&std::isfinite(lambda),"Invalid vessel Lame parameter");
    require(radius+thickness>radius&&std::isfinite(radius+thickness),"Unresolved vessel thickness");
    Vessel v;
    v.size=ndof;
    v.radius=radius;
    v.length=length;
    v.thickness=thickness;
    v.density=density;
    v.mu=mu;
    v.lambda=lambda;
    constexpr double x12[]={.125233408511468915,.367831498998180194,.587317954286617447,
                            .769902674194304687,.904117256370474857,.981560634246719251};
    constexpr double w12[]={.249147045813402785,.233492536538354809,.203167426723065922,
                            .160078328543346226,.106939325995318431,.047175336386511827};
    constexpr double x6[]={.238619186083196909,.661209386466264514,.932469514203152028};
    constexpr double w6[]={.467913934572691047,.360761573048138608,.171324492379170345};
    constexpr double x4[]={.339981043584856265,.861136311594052575};
    constexpr double w4[]={.652145154862546143,.347854845137453857};
    v.samples.reserve(4*12*6*4);
    for(int q=0;q<4;++q) gauss(x12,w12,[&](double t,double wt) {
        const auto a=arc(q,t);
        const auto e=a.radial;
        gauss(x6,w6,[&](double z,double wz) {
            const double b=2*z*(1-z),db=(2-4*z)/length;
            gauss(x4,w4,[&](double h,double wh) {
                const double r=radius+h*thickness;
                auto& s=v.samples.emplace_back();
                s.volume=wt*wz*wh*r*a.angular_speed*thickness*length;
                require(s.volume>0&&std::isfinite(s.volume*density),"Invalid vessel reference measure");
                for(int k=0;k<2;++k) for(int i=0;i<3;++i) {
                    const int j=3*k+i;
                    const double radial=k?h:1-h;
                    const double dr=(k?1:-1)*b*a.basis[i]/thickness;
                    const double ds=b*radial*a.dtheta[i]/r;
                    s.ids[j]=id(q,i,k);
                    s.shape[j]=radial*b*a.basis[i];
                    s.gradient[j]={dr*e[0]-ds*e[1],dr*e[1]+ds*e[0],db*radial*a.basis[i]};
                    for(double g:s.gradient[j]) require(std::isfinite(g),"Invalid vessel gradient");
                }
            });
        });
    });
    return v;
}

Vector Vessel::trace(Point x,int d) const {
    require(size==ndof&&!samples.empty()&&d>=0&&d<3,"Invalid vessel trace component");
    const double r=std::hypot(x[0],x[1]),z=x[2]/length;
    constexpr double tol=256*std::numeric_limits<double>::epsilon();
    require(std::abs(r-radius)<=tol*radius&&z>=-tol&&z<=1+tol,"Expected reference lumen point");
    const int q=x[1]>=0?(x[0]>=0?0:1):(x[0]<0?2:3);
    const auto a=rotate((4-q)%4,x[0]/r,x[1]/r);
    // tan(theta/2)=t/(sqrt(2)*(1-t)+t) in a local quarter arc.
    const auto c=arc(q,root2*a[1]/(1+a[0]+(root2-1)*a[1]));
    const double h=std::clamp(z,0.,1.);
    Vector out(size);
    for(int i=0;i<3;++i) out[id(q,i,0)+d]=2*h*(1-h)*c.basis[i];
    return out;
}

void Vessel::validate(const Vector& v) const {
    require(size==ndof&&!samples.empty()&&v.size()==ndof,"Invalid vessel field size");
    for(double a:v) require(std::isfinite(a),"Nonfinite vessel field");
}

Vector Vessel::mass(const Vector& v) const {
    validate(v);
    Vector result(size);
    for(const auto& q:samples) {
        Point value{};
        for(int j=0;j<6;++j) for(int d=0;d<3;++d)
            value[d]+=q.shape[j]*v[q.ids[j]+d];
        for(int j=0;j<6;++j) for(int d=0;d<3;++d)
            result[q.ids[j]+d]+=q.volume*density*q.shape[j]*value[d];
    }
    validate(result);
    return result;
}

Matrix Vessel::Sample::displacementGradient(const Vector& u) const {
    Matrix g{};
    for(int j=0;j<6;++j) for(int i=0;i<3;++i) for(int k=0;k<3;++k)
        g[i][k]+=u[ids[j]+i]*gradient[j][k];
    return g;
}

Vector Vessel::diagonal(const Vector& u,double dt) const {
    require(dt>0&&std::isfinite(dt),"Invalid vessel time step");
    validate(u);
    certify(u,radius,thickness,length);
    Vector result(size);
    for(const auto& q:samples) {
        Matrix invT;
        double distortion;
        const double logj=deformation(q.displacementGradient(u),invT,distortion);
        const double coeff=mu+lambda-lambda*logj;
        for(int j=0;j<6;++j) {
            const auto& grad=q.gradient[j];
            const double mass=density*q.shape[j]*q.shape[j];
            const double shear=mu*dot(grad,grad);
            for(int i=0;i<3;++i) {
                const double a=dot(invT[i],grad);
                result[q.ids[j]+i]+=q.volume*(mass/dt+dt*(shear+coeff*a*a));
            }
        }
    }
    validate(result);
    return result;
}

double Vessel::elasticity(const Vector& u,const Vector* direction,Vector* result) const {
    validate(u);
    if(direction) validate(*direction);
    certify(u,radius,thickness,length);
    double value=0;
    for(const auto& q:samples) {
        const auto g=q.displacementGradient(u);
        const auto h=direction?q.displacementGradient(*direction):Matrix{};
        Matrix stress;
        value+=q.volume*material(g,h,mu,lambda,direction!=nullptr,stress);
        if(result) for(int j=0;j<6;++j) for(int i=0;i<3;++i)
            (*result)[q.ids[j]+i]+=q.volume*dot(stress[i],q.gradient[j]);
    }
    require(std::isfinite(value),"Nonfinite vessel strain energy");
    if(result) validate(*result);
    return value;
}

Vector Vessel::force(const Vector& u) const {
    Vector result(ndof);
    elasticity(u,nullptr,&result);
    return result;
}
double Vessel::energy(const Vector& u) const {return elasticity(u,nullptr,nullptr);}
Vector Vessel::tangent(const Vector& u,const Vector& du) const {
    Vector result(ndof);
    elasticity(u,&du,&result);
    return result;
}
} // namespace eonsim::flow3d
