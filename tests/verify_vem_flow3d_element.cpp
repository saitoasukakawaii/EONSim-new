#include "eonsim/vem_flow3d_element.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
using Points=std::vector<Point>;
using Faces=std::vector<Face>;

void close(double a,double b,const char* label) {
    if(!std::isfinite(a)||std::abs(a-b)>3e-11*(1+std::abs(b))) {
        std::cerr<<label<<": "<<a<<" vs "<<b<<'\n';
        throw std::runtime_error("VEM flow3d patch failure");
    }
}
double row(const Vector& a,std::size_t i,const Vector& u) {
    return std::inner_product(u.begin(),u.end(),a.begin()+i*u.size(),0.);
}
double form(const Vector& u,const Vector& a,const Vector& v) {
    double f=0;
    for(std::size_t i=0;i<u.size();++i) f+=u[i]*row(a,i,v);
    return f;
}
void kinetic_power(const Element& e) {
    const auto n=e.B.size();
    Vector u(n),du(n),plus(n),minus(n),q(n),dq(n),qp(n),qm(n);
    constexpr double h=1./32;
    for(std::size_t i=0;i<n;++i) {
        u[i]=std::cos(.27*i);
        du[i]=std::sin(.91*i);
        plus[i]=u[i]+h*du[i];
        minus[i]=u[i]-h*du[i];
    }
    e.kinetic_flux(u,u,q);
    e.kinetic_flux(u,du,dq);
    e.kinetic_flux(plus,plus,qp);
    e.kinetic_flux(minus,minus,qm);
    for(std::size_t i=0;i<n;++i) close((qp[i]-qm[i])/(2*h),2*dq[i],"kinetic tangent");

    // Independent cubic triangle rule for the outward kinetic energy flux.
    double power=0;
    for(const auto& t:e.triangles) {
        const auto a=e.nodes[t[0]],b=e.nodes[t[1]],c=e.nodes[t[2]];
        for(int k=0;k<4;++k) {
            Point v{};
            for(int j=0;j<3;++j) for(int d=0;d<3;++d)
                v[d]+=(k==3?1./3:(k==j?.6:.2))*u[3*t[j]+d];
            double flux=0;
            for(int d=0;d<3;++d) {
                const int l=(d+1)%3,m=(d+2)%3;
                flux+=v[d]*((b[l]-a[l])*(c[m]-a[m])-(b[m]-a[m])*(c[l]-a[l]));
            }
            power+=(k==3?-27.:25.)/192*flux*std::inner_product(v.begin(),v.end(),v.begin(),0.);
        }
    }
    close(row(q,0,u),power,"outward kinetic power");
}
void mesh_balance(const Element& old,const Points& points,const Faces& faces,
                  const std::vector<Vector>& affine) {
    const double dt=.125;
    const Point shift{.375,-.25,.5};
    const auto n=old.B.size();
    for(bool translation:{false,true}) {
        auto moved=points,mid=points;
        for(std::size_t i=0;i<points.size();++i) for(int d=0;d<3;++d) {
            double speed=shift[d];
            if(!translation) speed+=(d+1)*.25*points[i][d]-.125*points[i][(d+1)%3];
            moved[i][d]+=dt*speed;
            mid[i][d]+=.5*dt*speed;
        }
        const auto now=element(moved,faces);
        const auto f=swept_mass_flux(old,now,dt);
        const auto b=balanced_mesh_transport(old,now,dt,f);
        if(f.size()!=n*n||b.size()!=n*n) throw std::runtime_error("Wrong ALE matrix dimensions");
        for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<n;++j) {
            close(f[i*n+j],f[j*n+i],"swept mass symmetry");
            if(i%3!=j%3) close(f[i*n+j],0,"swept cross-component flux");
            close(b[i*n+j]+b[j*n+i],(now.mass[i*n+j]-old.mass[i*n+j])/dt-f[i*n+j],
                  "mesh transport symmetric part");
        }
        for(int c=0;c<3;++c) {
            const auto& one=affine[4*c];
            close(form(one,f,one),(now.volume-old.volume)/dt,"swept volume rate");
            for(std::size_t i=0;i<n;++i) close(row(b,i,one),0,"constant mesh transport");
        }
        // Independently integrate the cubic spatial trace at three times
        // to resolve the quadratic motion of the oriented triangle area.
        Vector w(n),u(n),v(n);
        for(std::size_t i=0;i<n;++i) {
            w[i]=(now.nodes[i/3][i%3]-old.nodes[i/3][i%3])/dt;
            u[i]=std::cos(.57*i);
            v[i]=std::sin(.73*i);
        }
        auto power=[&](const Element& e) {
            Vector q(n);
            e.kinetic_flux(u,v,q);
            return 2*row(q,0,w);
        };
        close(form(u,f,v),(power(old)+4*power(element(mid,faces))+power(now))/6,"swept work");
        if(!translation) continue;
        // For u = e_c (x_d - center_d), -w.grad u = -w_d e_c exactly.
        // Test all rows including the non-polynomial virtual degrees of freedom.
        for(int c=0;c<3;++c) for(int k=0;k<4;++k) {
            const auto& p=affine[4*c+k];
            for(std::size_t i=0;i<n;++i) {
                const double exact=k?-shift[k-1]*now.volume*now.mean[c*n+i]:0.;
                close(row(b,i,p),exact,"rigid translation of affine velocity");
            }
        }
    }
}
void patch(const Points& points,Faces faces,double volume,Point center) {
    const auto e=element(points,faces);
    close(e.volume,volume,"volume");
    for(int c=0;c<3;++c) close(e.center[c],center[c],"centroid");
    const auto n=e.nodes.size()*3;
    if(n!=3*(points.size()+faces.size())||e.B.size()!=n||e.mass.size()!=n*n||
       e.stiffness.size()!=n*n||e.gradient.size()!=9*n||e.mean.size()!=3*n||
       e.slope.size()!=9*n||e.first_moment.size()!=9*n)
        throw std::runtime_error("Wrong element dimensions");
    // Independent second moments from the divergence theorem. Each
    // quadratic boundary integral uses only the three edge midpoints.
    double G[4][4]{};
    for(const auto& t:e.triangles) {
        const auto a=e.nodes.at(t[0]),b=e.nodes.at(t[1]),c=e.nodes.at(t[2]);
        double height=0;
        for(int r=0;r<3;++r) {
            const int j=(r+1)%3,k=(r+2)%3;
            height+=(a[r]-center[r])*((b[j]-a[j])*(c[k]-a[k])-(c[j]-a[j])*(b[k]-a[k]))/2;
        }
        for(int k=0;k<3;++k) {
            double m[4]={1};
            for(int d=0;d<3;++d)
                m[1+d]=.5*(e.nodes[t[k]][d]+e.nodes[t[(k+1)%3]][d])-center[d];
            for(int i=0;i<4;++i) for(int j=0;j<4;++j)
                G[i][j]+=height*m[i]*m[j]/(3*(3+(i>0)+(j>0)));
        }
    }
    close(G[0][0],volume,"oriented faces");
    kinetic_power(e);
    std::vector<Vector> affine(12,Vector(n));
    for(int i=0;i<12;++i) {
        const int c=i/4,k=i%4;
        auto& u=affine[i];
        for(std::size_t j=0;j<e.nodes.size();++j)
            u[3*j+c]=k?e.nodes[j][k-1]-center[k-1]:1;
        close(row(e.B,0,u),c+1==k?volume:0,"divergence");
        for(int a=0;a<3;++a) {
            close(row(e.mean,a,u),c==a&&!k,"mean");
            for(int b=0;b<3;++b) {
                const int r=3*a+b;
                close(row(e.gradient,r,u),c==a&&k==b+1,"gradient");
                close(row(e.slope,r,u),c==a&&k==b+1,"L2 gradient");
                close(row(e.first_moment,r,u),c==a?G[k][b+1]:0,"first moment");
            }
        }
    }
    mesh_balance(e,points,faces,affine);
    for(int i=0;i<12;++i) for(int j=0;j<12;++j) {
        const double mass=i/4==j/4?G[i%4][j%4]:0;
        close(form(affine[i],e.mass,affine[j]),mass,"mass");
        close(form(affine[i],e.stiffness,affine[j]),i==j&&i%4?volume:0,"diffusion");
        Vector conv(n,.125);
        e.advect(affine[i],affine[j],conv);
        for(auto& z:conv) z-=.125;
        for(int k=0;k<12;++k)
            close(row(conv,0,affine[k]),(i/4+1==j%4&&k/4==j/4)?G[i%4][k%4]:0,"ALE convection");
        // For q = u.v/2 check the boundary form on every virtual test:
        // integral(q test.n) = integral(grad q . test + q div test).
        Vector flux(n,.125);
        e.kinetic_flux(affine[i],affine[j],flux);
        for(std::size_t k=0;k<n;++k) {
            auto moment=[&](int a,int b) {
                if(!a) return 0.;
                if(!b) return volume*e.mean[(a-1)*n+k];
                return e.first_moment[(3*(a-1)+b-1)*n+k];
            };
            const double grad=i/4==j/4?moment(i%4,j%4)+moment(j%4,i%4):0.;
            close(flux[k]-.125,.5*(grad+mass*e.B[k]/volume),"Bernoulli integration by parts");
        }
    }
    // Opposite face windings leave the local velocity and pressure operators unchanged.
    for(std::size_t j=0;j<faces.size();j+=2) std::reverse(faces[j].begin(),faces[j].end());
    const auto alt=element(points,faces);
    for(std::size_t i=0;i<n;++i) close(e.B[i],alt.B[i],"orientation");
    for(std::size_t i=0;i<n*n;++i) {
        close(e.mass[i],alt.mass[i],"oriented mass");
        close(e.stiffness[i],alt.stiffness[i],"oriented stiffness");
    }
}
void reject(const Points& v,const Faces& f) {
    try { element(v,f); }
    catch(const std::runtime_error&) { return; }
    throw std::runtime_error("Accepted invalid VEM flow3d mesh");
}
Faces prism(int n) {
    Faces faces(2);
    for(int i=0;i<n;++i) {
        const int j=(i+1)%n;
        faces[0].push_back(i);
        faces[1].push_back(i+n);
        faces.push_back({i,j,j+n,i+n});
    }
    return faces;
}
Points extrude(Points p) {
    const auto n=p.size();
    for(std::size_t i=0;i<n;++i) p.push_back({p[i][0],p[i][1],1});
    return p;
}
} // namespace

int main() {
    try {
        const Points tet{{0,0,0},{1,0,0},{0,2,0},{0,0,3}};
        const Faces f{{0,1,2},{0,1,3},{1,2,3},{2,0,3}};
        patch(tet,f,1,{.25,.5,.75});
        patch(extrude({{0,0,0},{2,0,0},{0,3,0}}),prism(3),3,{2./3,1,.5});
        auto box=extrude({{0,0,0},{2,0,0},{2,1,0},{0,1,0}});
        patch(box,prism(4),2,{1,.5,.5});
        // The volume centroid is outside this L-shaped prism.
        auto lfaces=prism(7);
        // Split each cap because a single arithmetic fan would leave it.
        lfaces[0]={0,1,2,3,6}; lfaces[1]={7,8,9,10,13};
        lfaces.push_back({3,4,5,6}); lfaces.push_back({10,11,12,13});
        auto l=extrude({{0,0,0},{2,0,0},{2,.5,0},{.5,.5,0},{.5,2,0},{0,2,0},{0,.5,0}});
        patch(l,lfaces,1.75,{19./28,19./28,.5});
        const auto rotate=[](Point p)->Point {
            const double c=std::cos(4.),s=std::sin(4.);
            const auto [x,y,z]=p;
            return {c*x-s*y,c*(s*x+c*y)-s*z,s*(s*x+c*y)+c*z};
        };
        for(auto& a:l) a=rotate(a);
        patch(l,lfaces,1.75,rotate({19./28,19./28,.5}));
        box[6][2]=1.2;
        const auto moving=element(box,prism(4));
        close(moving.volume,2.1,"warped face");
        patch(box,prism(4),2.1,moving.center);
        auto invalid=f;
        invalid.back()[1]=4;
        reject(tet,invalid);
        invalid=f;
        invalid[1]=f.front();
        reject(tet,invalid);
        invalid=f;
        invalid.pop_back();
        reject(tet,invalid);
        reject({{0,0,0},{1,0,0},{1,1,0},{0,1,0}},f);
        reject(extrude({{0,0,0},{2,2,0},{0,2,0},{2,0,0}}),prism(4));
        std::cout<<"VEM flow3d affine, divergence, convection and geometry checks passed\n";
    } catch(const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
