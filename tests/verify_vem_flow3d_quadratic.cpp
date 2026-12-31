#include "eonsim/vem_flow3d_quadratic.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
using Points=std::vector<Point>;
using Faces=std::vector<Face>;

void check(bool ok,const char* why) {
    if(!ok) throw std::runtime_error(why);
}
void near(double actual,double expected,const char* why) {
    if(!std::isfinite(actual)||std::abs(actual-expected)>4e-10*(1+std::abs(expected))) {
        std::cerr<<why<<" got "<<actual<<" expected "<<expected<<'\n';
        throw std::runtime_error("P2 VEM patch check failed");
    }
}
double row(const Vector& a,int i,const Vector& u) {
    return std::inner_product(u.begin(),u.end(),a.begin()+i*u.size(),0.);
}
Point local(const Quadratic& q,Point x) {
    for(int d=0;d<3;++d) x[d]=(x[d]-q.center[d])/q.h;
    return x;
}
double polynomial(int i,Point p) {
    const auto [x,y,z]=p;
    const double m[]={1,x,y,z,x*x,x*y,x*z,y*y,y*z,z*z};
    return m[i];
}

// Independent cubic rule on the oriented triangular surface. Reconstruct
// the scalar Gram matrix by the divergence theorem and the natural boundary
// term for any P2 polynomial against each individual P2 trace basis.
struct Reference {
    double mass[4][4]{},mass2[10][10]{};
    Vector flux,trace,transpose_flux;
};
// Independent volume calculation. Express P2 monomials as products of two
// affine functions, then integrate all fourth-order barycentric moments.
void add_mass(Reference& r,double volume,const Point (&vertices)[4]) {
    const int pairs[][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{1,2},{1,3},{2,2},{2,3},{3,3}};
    double basis[4][4][10]{};
    for(int i=0;i<4;++i) for(int j=0;j<4;++j) for(int m=0;m<10;++m)
        basis[i][j][m]=polynomial(pairs[m][0],vertices[i])*polynomial(pairs[m][1],vertices[j]);
    for(int i=0;i<4;++i) for(int j=0;j<4;++j)
        for(int k=0;k<4;++k) for(int l=0;l<4;++l) {
            const int factorials=(1+(j==i))*(1+(k==i)+(k==j))*(1+(l==i)+(l==j)+(l==k));
            for(int m=0;m<10;++m) for(int n=0;n<10;++n)
                r.mass2[m][n]+=volume*factorials/840*basis[i][j][m]*basis[k][l][n];
        }
}
Reference integrate(const Element& e,const Quadratic& q) {
    Reference r;
    r.flux.resize(10*q.nodes.size());
    r.transpose_flux.resize(30*q.nv);
    r.trace.resize(q.nv);
    std::map<std::pair<int,int>,std::size_t> midpoint;
    for(std::size_t i=0;i<q.edges.size();++i) {
        const auto [a,b]=q.edges[i];
        const auto m=e.nodes.size()+i;
        check(midpoint.emplace(std::minmax(a,b),m).second,"duplicate midpoint");
        for(int d=0;d<3;++d)
            near(q.nodes.at(m)[d],.5*(e.nodes.at(a)[d]+e.nodes.at(b)[d]),"midpoint position");
    }
    for(const auto& t:e.triangles) {
        const auto a=e.nodes[t[0]],b=e.nodes[t[1]],c=e.nodes[t[2]];
        Point normal{};
        double height=0;
        for(int d=0;d<3;++d) {
            int i=(d+1)%3,j=(d+2)%3;
            normal[d]=.5*((b[i]-a[i])*(c[j]-a[j])-(b[j]-a[j])*(c[i]-a[i]));
            height+=normal[d]*(a[d]-q.center[d]);
        }
        const Point tetra[]={local(q,e.kernel_point),local(q,a),local(q,b),local(q,c)};
        double volume=0;
        for(int d=0;d<3;++d) volume+=normal[d]*(a[d]-e.kernel_point[d])/3;
        add_mass(r,volume,tetra);
        for(int k=0;k<4;++k) {
            const double weight=(k==3?-27.:25.)/48;
            double l[3];
            Point x{};
            for(int i=0;i<3;++i) {
                l[i]=k==3?1./3:(k==i?.6:.2);
                for(int d=0;d<3;++d) x[d]+=l[i]*e.nodes[t[i]][d];
            }
            x=local(q,x);
            for(int i=0;i<4;++i) for(int j=0;j<4;++j)
                r.mass[i][j]+=weight*height*polynomial(i,x)*polynomial(j,x)/(3+(i>0)+(j>0));
            for(int i=0;i<6;++i) {
                const int j=i%3,h=(j+1)%3;
                const auto id=i<3?std::size_t(t[j]):midpoint.at(std::minmax(t[j],t[h]));
                const double val=weight*(i<3?l[j]*(2*l[j]-1):4*l[j]*l[h]);
                for(int d=0;d<3;++d) r.trace[3*id+d]+=val*normal[d];
                for(int m=1;m<10;++m) {
                    // Centered first differences are exact for quadratics.
                    auto u=x,v=x;
                    for(int d=0;d<3;++d) { u[d]+=normal[d]; v[d]-=normal[d]; }
                    r.flux[m*q.nodes.size()+id]+=val*(polynomial(m,u)-polynomial(m,v))/(2*q.h);
                    for(int d=0;d<3;++d) {
                        u=v=x;
                        u[d]+=1;
                        v[d]-=1;
                        const auto dx=(polynomial(m,u)-polynomial(m,v))/(2*q.h);
                        for(int comp=0;comp<3;++comp)
                            r.transpose_flux[(10*comp+m)*q.nv+3*id+d]+=val*normal[comp]*dx;
                    }
                }
            }
        }
    }
    return r;
}

void patch(const Points& points,const Faces& faces) {
    const auto e=element(points,faces);
    const auto q=quadratic(e);
    const auto n=q.nv;
    check(q.nodes.size()==e.nodes.size()+3*e.triangles.size()/2&&
          q.edges.size()+e.nodes.size()==q.nodes.size()&&n==3*q.nodes.size()+3&&
          q.mean.size()==3*n&&q.B.size()==4*n&&q.pressure_mass.size()==16&&
          q.projection.size()==30*n,"quadratic element dimensions");
    const auto r=integrate(e,q);
    for(std::size_t i=0;i<n;++i) near(q.B[i],r.trace[i],"total flux");
    for(int i=0;i<4;++i) for(int j=0;j<4;++j)
        near(q.pressure_mass[4*i+j],r.mass[i][j],"pressure Gram matrix");

    std::vector<Vector> modes(30,Vector(n));
    for(int c=0;c<3;++c) for(int m=0;m<10;++m) {
        const int id=10*c+m;
        auto& u=modes[id];
        for(std::size_t j=0;j<q.nodes.size();++j) u[3*j+c]=polynomial(m,local(q,q.nodes[j]));
        // Recover the linear divergence coefficients from exact polynomial
        // differences. Compute the three additional DoFs independently.
        const auto div=[&](Point x) {
            auto y=x;
            x[c]+=1;
            y[c]-=1;
            return (polynomial(m,x)-polynomial(m,y))/(2*q.h);
        };
        double moments[4]{};
        for(int i=0;i<4;++i) {
            moments[i]=r.mass[i][0]*div({});
            for(int d=0;d<3;++d) {
                Point unit{};
                unit[d]=1;
                moments[i]+=r.mass[i][d+1]*(div(unit)-div({}));
            }
            if(i) u[n-4+i]=q.h*moments[i]/q.volume;
        }
        for(int i=0;i<4;++i) near(row(q.B,i,u),moments[i],"P1 divergence moments");
        for(int i=0;i<30;++i) near(row(q.projection,i,u),i==id,"P2 H1 projection");
        const Point physical=e.kernel_point;
        const auto value=q.value(u,physical);
        for(int d=0;d<3;++d)
            near(value[d],d==c?polynomial(m,local(q,physical)):0.,"projected velocity");

        // Compare the action on all virtual tests, including internal ones.
        const auto ku=q.apply(u);
        const auto su=q.strain(u);
        const double laplace=(m==4||m==7||m==9)?2/(q.h*q.h):0.;
        check(ku.size()==n,"quadratic action size");
        for(std::size_t i=0;i<n;++i) {
            const double boundary=i<n-3&&i%3==std::size_t(c)?r.flux[m*q.nodes.size()+i/3]:0.;
            near(ku[i],boundary-laplace*q.volume*q.mean[c*n+i],"P2 energy consistency");
            double expected=ku[i]+r.transpose_flux[id*n+i];
            for(int d=0;d<3;++d) {
                Point plus{},minus{};
                plus[d]=1;
                minus[d]=-1;
                expected-=(div(plus)-div(minus))/(2*q.h)*q.volume*q.mean[d*n+i];
            }
            near(su[i],expected,"P2 symmetric stress against virtual tests");
        }
    }
    for(int i=0;i<30;++i) {
        const auto mu=q.mass(modes[i]);
        for(int j=0;j<30;++j)
            near(row(modes[j],0,mu),i/10==j/10?r.mass2[i%10][j%10]:0.,"P2 mixed mass");
    }
    for(int c=0;c<3;++c) {
        const int d=(c+1)%3;
        auto rotation=modes[10*c+1+d];
        for(std::size_t i=0;i<n;++i) rotation[i]-=modes[10*d+1+c][i];
        for(double v:q.strain(rotation)) near(v,0.,"rigid rotation stress");
        for(double v:q.strain(modes[10*c])) near(v,0.,"rigid translation stress");
        check(row(rotation,0,q.mass(rotation))>0,"missing rigid inertia");
    }
    Vector a(n),b(n);
    for(std::size_t j=0;j<n;++j) {
        a[j]=std::sin(.27*j+.3);
        b[j]=std::cos(.74*j+.8);
    }
    near(row(a,0,q.apply(b)),row(b,0,q.apply(a)),"symmetric stiffness");
    near(row(a,0,q.strain(b)),row(b,0,q.strain(a)),"symmetric stress action");
    near(row(a,0,q.mass(b)),row(b,0,q.mass(a)),"symmetric mass");
    // An independent virtual mode has exactly the scaled stabilization energy.
    auto residual=a;
    for(int i=0;i<30;++i) {
        const double coeff=row(q.projection,i,a);
        for(std::size_t j=0;j<n;++j) residual[j]-=coeff*modes[i][j];
    }
    for(int i=0;i<30;++i) near(row(q.projection,i,residual),0.,"projection kernel");
    const double energy=row(residual,0,q.apply(residual));
    check(energy>0,"missing stabilization");
    near(energy,q.h*row(residual,0,residual),"kernel stabilization");
    near(row(residual,0,q.mass(residual)),q.volume/q.nodes.size()*row(residual,0,residual),
         "mass kernel stabilization");
    check(row(residual,0,q.strain(residual))>=energy*(1-1e-10),"strain kernel stabilization");
}

template<class F> void rejects(F test) {
    try { test(); } catch(const std::runtime_error&) { return; }
    throw std::runtime_error("invalid quadratic data accepted");
}
} // namespace

int main() {
    try {
        const Points tet{{0,0,0},{1,0,0},{0,2,0},{0,0,3}};
        const Faces outer{{0,1,2},{0,1,3},{1,2,3},{2,0,3}};
        patch(tet,outer);
        patch({{0,0,0},{2,0,0},{2,1,0},{0,1,0},{0,0,1},{2,0,1},{2,1,1.2},{0,1,1}},
              {{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}});
        // A reentrant prism with separately subdivided caps and exterior centroid.
        Points l;
        for(double z:{0.,1.}) for(auto p:Points{{0,0,z},{2,0,z},{2,.5,z},{.5,.5,z},
                                                {.5,2,z},{0,2,z},{0,.5,z}})
            l.push_back(p);
        Faces faces{{0,1,2,3,6},{7,8,9,10,13},{3,4,5,6},{10,11,12,13}};
        for(int i=0;i<7;++i) faces.push_back({i,(i+1)%7,(i+1)%7+7,i+7});
        patch(l,faces);
        for(auto& p:l) p={2.+.2*p[0]-.1*p[1],-1.+.1*p[0]+.2*p[1],.45*p[2]+.07*p[1]};
        patch(l,faces);
        const auto q=quadratic(element(tet,outer));
        rejects([]{quadratic({});});
        rejects([&]{q.apply(Vector(q.nv-3));});
        rejects([&]{q.apply(Vector(q.nv,std::numeric_limits<double>::infinity()));});
        rejects([&]{q.mass(Vector(q.nv-3));});
        rejects([&]{q.strain(Vector(q.nv,std::numeric_limits<double>::infinity()));});
        std::cout<<"P2/P1 polyhedral VEM flux, projection, mass, stress and kernel checks passed\n";
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
