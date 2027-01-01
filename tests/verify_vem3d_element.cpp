#include "eonsim/vem3d_element.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using eonsim::SolidLaw;
using eonsim::SolidCoefficients;
using eonsim::VolumeLaw;
using namespace eonsim::vem3d;
using Points=std::vector<Vec3>;
using Faces=std::vector<Face>;

const Points prism{{0,0,0},{3,0,0},{3,1,0},{1,2,0},{0,2,0},
                   {.5,-.25,2},{3.5,-.25,2},{3.5,.75,2},{1.5,1.75,2},{.5,1.75,2}};
const Faces rings{{0,1,2,3,4},{8,7,6,5,9},{0,5,6,1},{1,2,7,6},{2,3,8,7},{4,9,8,3},{4,0,5,9}};
constexpr double E=28,nu=.25;
double value_error=0,work_error=0,tangent_error=0,action_error=0,diagonal_error=0,saddle_error=0;
double saddle_action_error=0;

void near(double actual,double expected,const char* label,double& worst=value_error,double tol=2e-11) {
    const double error=std::abs(actual-expected)/std::max(1.0,std::abs(expected));
    if(!(error<=tol))throw std::runtime_error(std::string(label)+" got "+
        std::to_string(actual)+" expected "+std::to_string(expected));
    worst=std::max(worst,error);
}

template<class Error=std::runtime_error,class Work> void rejects(Work work) {
    try {work();} catch(const Error&) {return;}
    throw std::runtime_error("Invalid input accepted");
}

void geometry() {
    // A 3x2 rectangle minus a right triangle of area 1. The prism has a
    // translated top face, so its centroid differs from the vertex average.
    auto x=prism;
    auto faces=rings;
    x.push_back({1,0,0});
    faces[0]={0,10,1,2,3,4};
    faces[2].push_back(10);
    const auto g=project(x,faces);
    near(g.volume,10,"prism volume");
    double mass=0,area=0;
    Vec3 moment{},face_moment{},sum{};
    for(std::size_t i=0;i<x.size();++i) {
        if(!(g.weights[i]>0))throw std::runtime_error("Nonpositive nodal mass");
        mass+=g.weights[i];
        for(int k=0;k<3;++k) {
            moment[k]+=g.weights[i]*x[i][k];
            sum[k]+=g.gradient[i][k];
        }
    }
    for(std::size_t i=0;i<faces[0].size();++i) {
        const double w=g.face_weights[0][i];
        if(!(w>0))throw std::runtime_error("Nonpositive area weight");
        area+=w;
        for(int k=0;k<3;++k)face_moment[k]+=w*x[faces[0][i]][k];
    }
    near(mass,10,"total weight");
    near(area,5,"base area");
    const Vec3 base{4./3,13./15,0},center{4./3+.25,13./15-.125,1};
    for(int k=0;k<3;++k) {
        near(moment[k],10*center[k],"mass moment");
        near(face_moment[k],5*base[k],"face moment");
        near(sum[k],0,"constant gradient");
        for(int j=0;j<3;++j) {
            double derivative=0;
            for(std::size_t i=0;i<x.size();++i)derivative+=g.gradient[i][k]*x[i][j];
            near(derivative,k==j?1:0,"linear gradient");
        }
    }
    for(auto& p:x)p[2]*=-1.75;
    faces[0]={2,1,10,0,4,3};
    const auto neighbor=project(x,faces);
    if(!g.reverse[0]||!neighbor.reverse[0])throw std::runtime_error("Incorrect face orientation");
    near(g.normals[0][2],-1,"bottom normal");
    near(neighbor.normals[0][2],1,"neighbor normal");
    for(std::size_t i=0;i<6;++i)
        near(g.face_weights[0][i],neighbor.face_weights[0][(9-i)%6],"shared face trace");

    x=prism;
    for(auto& p:x)for(double& v:p)v=1e12+2*v;
    near(project(x,rings).volume,80,"translated and scaled volume");
    const auto tet=project({{0,0,0},{1,0,0},{0,1,0},{0,0,1}},
                           {{0,1,2},{1,2,3},{0,2,3},{1,0,3}});
    near(tet.volume,1./6,"tetrahedron volume");
    for(double w:tet.weights)near(w,1./24,"tetrahedron weight");
    for(double r:tet.complement)near(r,0,"P1 tetrahedron complement");
}

void affine_load() {
    // b=(1+y,2+z,3+x). On the unit tetrahedron the consistent P1
    // load is (sum_j b_j + b_i) / 120, including the off-diagonal terms.
    const Vec3 value{1,2,3};
    const std::array<Vec3,3> gradient{{{0,1,0},{0,0,1},{1,0,0}}};
    const Points tet{{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const auto f=affine_body_load(tet,{{0,1,2},{1,2,3},{0,2,3},{1,0,3}},value,gradient);
    for(std::size_t i=0;i<tet.size();++i)for(int c=0;c<3;++c)
        near(f.at(i)[c],(5*value[c]+1+tet[i][(c+1)%3])/120,"P1 body force");

    const auto g=cell_geometry(prism,rings,Formulation::standard);
    const auto constant=affine_body_load(prism,rings,value,{});
    const auto load=affine_body_load(prism,rings,value,gradient);
    auto x=prism;
    const Vec3 shift{1.e12,-1.e12,1.e12};
    for(auto& p:x)for(int c=0;c<3;++c)p[c]+=shift[c];
    auto faces=rings;
    for(auto& face:faces)std::reverse(face.begin(),face.end());
    const auto remote=affine_body_load(x,faces,value,gradient,shift);
    // Prism coordinates are (x_base+z/4, y_base-z/8, z), 0 <= z <= 2.
    const Vec3 mean{4./3+1./4,13./15-1./8,1},mean_zx{4./3+1./3,13./15-1./6,4./3};
    for(int c=0;c<3;++c) {
        double total=0.,moment=0.;
        for(std::size_t i=0;i<prism.size();++i) {
            near(constant.at(i)[c],value[c]*g.weights[i],"constant body weight");
            near(remote.at(i)[c],load.at(i)[c],"translated reversed body load");
            total+=load[i][c];
            moment+=prism[i][2]*load[i][c];
        }
        near(total,10*(value[c]+mean[(c+1)%3]),"affine body resultant");
        near(moment,10*(value[c]+mean_zx[(c+1)%3]),"affine body work against z");
    }
    auto bad=gradient;
    bad[0][1]=std::numeric_limits<double>::infinity();
    rejects<std::invalid_argument>([&]{affine_body_load(prism,rings,value,bad);});
}

void shear_equilibrium() {
    // Validate the continuous problem used by the pressure refinement test
    // against the actual constitutive law, independently of mesh quadrature.
    // A proportional boundary lift and body load require a quadratic term
    // in load factor t in the pressure, even though J remains one.
    constexpr double h=.01;
    for(double t:{.125,.25,.5,.75,1.}) for(double gauge:{0.,-90.,150.})
        for(double x:{.13,.47,.86}) for(double y:{.03,.29,.52,.81,.96}) {
            Vec3 body{};
            // A four-point centered derivative is exact for this cubic P.
            for(int j=0;j<3;++j) for(int k:{-2,-1,1,2}) {
                Vec3 X{x,y,.5};
                X[j]+=k*h;
                const double p=t*(100*X[0]+(385-25*t)*X[1]*X[1]/3)+gauge;
                const std::array<double,9> grad{0.,.5*t*X[1]};
                const auto r=eonsim::mixed_nhk_from_displacement_gradient(grad,800.,0.,p,false);
                const double weight=(k<0?-1.:1.)*(std::abs(k)==2?-1.:8.)/(12*h);
                for(int i=0;i<3;++i) body[i]-=weight*r.first_piola[3*i+j];
            }
            const Vec3 exact{-100*t,770*t*y/3,0.};
            for(int i=0;i<3;++i) near(body[i],exact[i],"manufactured -Div P",work_error,1.e-9);
        }
}

Points rotate(const Points& u) {
    Points out=prism;
    for(std::size_t a=0;a<u.size();++a) {
        const auto& x=prism[a];
        out[a]={1-x[1]-u[a][1]-x[0],2+x[0]+u[a][0]-x[1],-1+u[a][2]};
    }
    return out;
}

void check_diagonal(const Response& r,const std::vector<double>& diagonal) {
    const auto m=r.force.size();
    if(diagonal.size()!=m||r.tangent.size()!=m*m) throw std::runtime_error("SFVEM diagonal dimensions");
    for(std::size_t i=0;i<m;++i)
        near(diagonal[i],r.tangent[i*m+i],"SFVEM diagonal vs assembled",diagonal_error);
}

void check_saddle_direction(const Projection& g,const Points& u,double p,double young,SolidLaw law,
                            const SolidCoefficients& c,const Response& r) {
    const auto m=3*u.size(),n=m+1;
    // Joint perturbation differentiates both coupling blocks and the pressure Hessian.
    std::vector<double> v(n);
    for(std::size_t j=0;j<n;++j) v[j]=std::sin(.43*j+.27);
    Points direction(u.size());
    for(std::size_t j=0;j<m;++j) direction[j/3][j%3]=v[j];
    const auto action=apply_incompressible_tangent(g,u,p,direction,v[m],young,law,c);
    const auto unit_p=apply_incompressible_tangent(g,u,p,Points(u.size()),1.,young,law,c);
    if(action.size()!=n||unit_p.size()!=n||unit_p.back()!=0.)
        throw std::runtime_error("Expected saddle action with zero pressure diagonal");
    const auto sample=[&](double t) {
        Points x=u;
        for(std::size_t j=0;j<m;++j) x[j/3][j%3]+=t*v[j];
        return evaluate_incompressible(g,x,p+t*v[m],young,law,false,c);
    };
    constexpr double h=2.e-6;
    const auto hi=sample(h),lo=sample(-h);
    for(std::size_t i=0;i<n;++i) {
        double y=0.;
        for(std::size_t j=0;j<n;++j) y+=r.tangent[i*n+j]*v[j];
        near(action[i],y,"saddle action vs assembled",saddle_action_error);
        near(unit_p[i],r.tangent[i*n+m],"saddle pressure column",saddle_action_error);
        near((hi.force[i]-lo.force[i])/(2*h),y,"saddle derivative",saddle_error,5.e-8);
    }
}

void check_saddle(const Projection& g,const Points& u,SolidLaw law,const SolidCoefficients& c,
                  const Response& condensed) {
    const auto m=3*u.size(),n=m+1;
    // Match mu only. Setting the multiplier to the condensed pressure must
    // reproduce the finite-bulk forces but omit the rank-one Schur update.
    constexpr double mu=E/(2*(1+nu)),bulk=E/(3*(1-2*nu));
    const double p=condensed.pressure;
    const auto r=evaluate_incompressible(g,u,p,3*mu,law,true,c);
    if(r.force.size()!=n||r.tangent.size()!=n*n||r.tangent.back()!=0.)
        throw std::runtime_error("Expected saddle tangent with zero pp block");
    const double dv=-r.force[m]/g.volume;
    const auto volume=law==SolidLaw::linear?eonsim::CondensedVolume{.5*bulk*dv*dv,-bulk*dv,bulk}:
        eonsim::condensed_volume(dv,bulk,law,c);
    near(p,volume.pressure,"saddle constraint");
    near(r.energy+g.volume*volume.energy,condensed.energy,"saddle energy");
    for(int i=0;i<9;++i) near(r.cauchy[i],condensed.cauchy[i],"saddle Cauchy");
    for(std::size_t i=0;i<m;++i) {
        near(r.force[i],condensed.force[i],"saddle force");
        near(r.tangent[m*n+i],r.tangent[i*n+m],"pressure transpose");
        for(std::size_t j=0;j<m;++j)
            near(r.tangent[i*n+j]+volume.curvature/g.volume*r.tangent[i*n+m]*r.tangent[m*n+j],
                 condensed.tangent[i*m+j],"reconstructed condensed tangent");
    }
    check_saddle_direction(g,u,p,3*mu,law,c,r);
}

void response(const Projection& g,SolidLaw law,const SolidCoefficients& p={}) {
    Points u(prism.size());
    const auto sample=[&](const Points& displacement,bool tangent=false) {
        return evaluate(g,displacement,E,nu,law,tangent,p);
    };
    const auto initial=sample(u);
    near(initial.energy,0,"reference energy");
    near(initial.pressure,0,"reference pressure");
    for(double f:initial.force)near(f,0,"reference force");
    for(double s:initial.cauchy)near(s,0,"reference stress");
    for(std::size_t a=0;a<u.size();++a) {
        const auto& x=prism[a];
        u[a]={.1*x[0]+.2*x[1],-.05*x[1]-.1*x[2],.2*x[2]};
    }
    const auto affine=sample(u,true);
    near(affine.jacobian,1.1*.95*1.2,"affine Jacobian");
    const auto stretch=[](const Vec3& n) {
        return std::hypot(1.1*n[0]+.2*n[1],.95*n[1]-.1*n[2],1.2*n[2]);
    };
    near(affine.fiber_stretch,stretch(p.fiber),"affine fiber stretch");
    near(affine.sheet_stretch,stretch(p.sheet),"affine sheet stretch");
    if(law!=SolidLaw::linear) {
        const std::array<double,9> F{1.1,.2,0,0,.95,-.1,0,0,1.2};
        const auto ref=[&] {
            switch(law) {
                case SolidLaw::neo_hookean: return eonsim::neo_hookean(F,E,nu);
                case SolidLaw::nhk_st91: return eonsim::nhk_st91(F,E,nu);
                case SolidLaw::nhk_m94: return eonsim::nhk_m94(F,E,nu);
                case SolidLaw::nhk_quad: return eonsim::nhk_quad(F,E,nu);
                default: return eonsim::passive_solid(F,E,nu,law,p);
            }
        }();
        near(affine.energy,g.volume*ref.energy,"affine energy");
        for(int i=0;i<9;++i)near(affine.cauchy[i],ref.cauchy[i],"affine stress");
        for(std::size_t a=0;a<u.size();++a)for(int i=0;i<3;++i) {
            double expected=0;
            for(int j=0;j<3;++j)expected+=g.volume*ref.first_piola[3*i+j]*g.gradient[a][j];
            near(affine.force[3*a+i],expected,"affine force");
        }
    }
    u[2][1]+=.09;
    u[5][2]-=.04;
    const auto r=sample(u,true);
    if(g.mixed_pressure) check_saddle(g,u,law,p,r);
    const auto m=3*u.size();
    if(r.tangent.size()!=m*m||r.force.size()!=m)throw std::runtime_error("VEM response dimensions");
    if(law!=SolidLaw::linear) {
        const auto rigid=sample(rotate(Points(u.size())));
        near(rigid.energy,0,"finite rotation energy");
        for(double f:rigid.force)near(f,0,"finite rotation force");
        const auto q=sample(rotate(u));
        near(r.energy,q.energy,"superposed rotation energy");
        near(r.pressure,q.pressure,"superposed rotation pressure");
        near(r.fiber_stretch,q.fiber_stretch,"superposed rotation fiber stretch");
        near(r.sheet_stretch,q.sheet_stretch,"superposed rotation sheet stretch");
        const int perm[3]={1,0,2},sign[3]={-1,1,1};
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            near(q.cauchy[3*i+j],sign[i]*sign[j]*r.cauchy[3*perm[i]+perm[j]],"rotated stress");
        for(std::size_t a=0;a<m;a+=3) {
            near(q.force[a],-r.force[a+1],"rotated force x");
            near(q.force[a+1],r.force[a],"rotated force y");
            near(q.force[a+2],r.force[a+2],"rotated force z");
        }
    }
    if(g.quadratic) {
        std::vector<double> force;
        check_diagonal(r,tangent_diagonal(g,u,E,nu,law,p,&force));
        for(std::size_t i=0;i<m;++i) near(force.at(i),r.force[i],"SFVEM force with diagonal");
        if(law!=SolidLaw::linear) {
            // A superposed quarter turn exchanges the x and y diagonal entries.
            const auto rotated=tangent_diagonal(g,rotate(u),E,nu,law,p);
            constexpr int perm[3]={1,0,2};
            for(std::size_t a=0;a<m;a+=3) for(int i=0;i<3;++i) {
                const auto j=a+perm[i];
                near(rotated.at(a+i),r.tangent[j*m+j],"rotated SFVEM diagonal",diagonal_error);
            }
        }
        Points v(u.size());
        for(std::size_t j=0;j<m;++j) v[j/3][j%3]=std::sin(1.3*j+.17);
        const auto action=apply_tangent(g,u,v,E,nu,law,p);
        for(std::size_t i=0;i<m;++i) {
            double kv=0;
            for(std::size_t j=0;j<m;++j) kv+=r.tangent[i*m+j]*v[j/3][j%3];
            near(action.at(i),kv,"SFVEM action vs assembled",action_error,1.e-10);
        }
    }
    // Differentiate every energy and force component at a non-affine state.
    constexpr double step=2e-6;
    for(std::size_t j=0;j<m;++j) {
        auto plus=u,minus=u;
        plus[j/3][j%3]+=step;
        minus[j/3][j%3]-=step;
        const auto high=sample(plus),low=sample(minus);
        if(!high.tangent.empty())throw std::runtime_error("Unexpected VEM tangent");
        near((high.energy-low.energy)/(2*step),r.force[j],"energy derivative",work_error,5e-8);
        for(std::size_t i=0;i<m;++i) {
            near(r.tangent[i*m+j],r.tangent[j*m+i],"tangent symmetry");
            near((high.force[i]-low.force[i])/(2*step),r.tangent[i*m+j],"force derivative",tangent_error,5e-8);
        }
    }
    for(std::size_t i=0;i<u.size();++i)u[i]={0,0,-2*prism[i][2]};
    rejects<std::domain_error>([&]{sample(u);});
    if(g.quadratic) {
        auto force=r.force;
        rejects<std::domain_error>([&]{tangent_diagonal(g,u,E,nu,law,p,&force);});
        if(force!=r.force) throw std::runtime_error("Rejected SFVEM diagonal overwrote force");
    }
}

void materials(const Projection& g) {
    for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::nhk_st91,
                  SolidLaw::nhk_quad,SolidLaw::stvk,SolidLaw::modified_stvk}) {
        if(g.mixed_pressure&&(law==SolidLaw::neo_hookean||law==SolidLaw::stvk||law==SolidLaw::modified_stvk))
            rejects<std::invalid_argument>([&]{evaluate(g,prism,E,nu,law,false);});
        else response(g,law);
    }
    SolidCoefficients mr;
    mr.c1=3; mr.c2=1.5;
    response(g,SolidLaw::mooney_rivlin,mr);

    SolidCoefficients hgo;
    hgo.volume=VolumeLaw::quad;
    hgo.fiber={.8,.6,0}; hgo.sheet={.8,-.6,0};
    hgo.a4=2; hgo.b4=1.4; hgo.a6=3; hgo.b6=1.2; hgo.kappa=.12;
    response(g,SolidLaw::hgo,hgo);
    response(g,SolidLaw::hgo_ma,hgo);

    SolidCoefficients cardiac;
    cardiac.volume=VolumeLaw::m94;
    cardiac.fiber={.8,.6,0}; cardiac.sheet={-.6,.8,0};
    cardiac.c=1.2; cardiac.bf=2.3; cardiac.bs=1.4; cardiac.bfs=1.5;
    response(g,SolidLaw::guccione,cardiac);
    cardiac.a=2; cardiac.b=1.5; cardiac.afs=.6; cardiac.k=8;
    cardiac.a4f=3; cardiac.b4f=1.2; cardiac.a4s=1.7; cardiac.b4s=1.3;
    response(g,SolidLaw::ho,cardiac);
    response(g,SolidLaw::ho_ma,cardiac);

    cardiac.sheet=cardiac.fiber;
    rejects<std::invalid_argument>([&]{evaluate(g,prism,E,nu,SolidLaw::ho,false,cardiac);});
    hgo.kappa=.4;
    rejects<std::invalid_argument>([&]{evaluate(g,prism,E,nu,SolidLaw::hgo,false,hgo);});
    // Trial dilation F=2I overflows the unsplit HGO fiber exponent.
    hgo.kappa=.12; hgo.b4=100;
    rejects<std::domain_error>([&]{evaluate(g,prism,E,nu,SolidLaw::hgo_ma,true,hgo);});
}

void stabilization() {
    const Points x{{0,0,0},{2,0,0},{2,2,0},{0,2,0},{0,0,2},{2,0,2},{2,2,2},{0,2,2}};
    const auto g=project(x,{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}});
    Points u(8);
    for(int i=0;i<8;++i)u[i][0]=(i%2?-.1:.1);
    const auto r=evaluate(g,u,E,nu,SolidLaw::neo_hookean,false);
    const double alpha=2*E/(1+nu);
    near(r.energy,.5*alpha*.08,"checkerboard energy");
    for(int i=0;i<8;++i)near(r.force[3*i],alpha*u[i][0],"checkerboard restoring force");
}

void sfvem_tetrahedron() {
    const auto g=project({{0,0,0},{1,0,0},{0,1,0},{0,0,1}},
                         {{0,1,2},{1,2,3},{0,2,3},{1,0,3}},Formulation::sfvem);
    const Points u{{0,0,0},{.1,0,0},{.2,-.05,0},{0,-.1,.2}};
    const auto tet=project({{0,0,0},{1,0,0},{0,1,0},{0,0,1}},
                      {{0,1,2},{1,2,3},{0,2,3},{1,0,3}},Formulation::sfvem_adaptive);
    if(tet.order!=1) throw std::runtime_error("Expected tetrahedron P1 gradient");
    const auto r=evaluate(g,u,E,nu,SolidLaw::neo_hookean,true);
    const auto ref=eonsim::neo_hookean({1.1,.2,0,0,.95,-.1,0,0,1.2},E,nu);
    const Points grad{{-1,-1,-1},{1,0,0},{0,1,0},{0,0,1}};
    near(r.energy,ref.energy/6,"SFVEM P1 energy");
    near(r.min_jacobian,ref.jacobian,"SFVEM P1 minimum J");
    for(int a=0;a<12;++a) {
        double force=0;
        for(int j=0;j<3;++j)force+=grad[a/3][j]*ref.first_piola[3*(a%3)+j]/6;
        near(r.force[a],force,"SFVEM P1 force");
        for(int b=0;b<12;++b) {
            double k=0;
            for(int j=0;j<3;++j)for(int l=0;l<3;++l)
                k+=grad[a/3][j]*ref.tangent[9*(3*(a%3)+j)+3*(b%3)+l]*grad[b/3][l]/6;
            near(r.tangent[12*a+b],k,"SFVEM P1 stiffness");
        }
    }
}

void sfvem_rigid_modes(const Points& x,const Projection& g) {
    auto k=evaluate(g,Points(8),E,nu,SolidLaw::linear,true).tangent;
    // Every row must annihilate the three translations and three rotations.
    for(int row=0;row<24;++row)for(int i=0;i<3;++i) {
        const int j=(i+1)%3,l=(i+2)%3;
        double translation=0,rotation=0;
        for(int a=0;a<8;++a) {
            const auto* entry=&k[24*row+3*a];
            translation+=entry[i];
            rotation+=entry[l]*x[a][j]-entry[j]*x[a][l];
        }
        near(translation,0,"SFVEM rigid translation");
        near(rotation,0,"SFVEM rigid rotation");
    }
    // Pin 0:xyz, 1:yz and 3:z. Any seventh null mode would also give
    // a zero pivot after these six independent rank-one updates.
    for(int d:{0,1,2,4,5,11})k[24*d+d]+=E;
    for(int i=0;i<24;++i)for(int j=0;j<=i;++j) {
        double& pivot=k[24*i+j];
        for(int l=0;l<j;++l)pivot-=k[24*i+l]*k[24*j+l];
        if(i==j) {
            if(!(pivot>1.e-10*E))throw std::runtime_error("SFVEM spurious cube mode");
            pivot=std::sqrt(pivot);
        } else pivot/=k[24*j+j];
    }
}

void sfvem_cube() {
    const Points x{{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
                   {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
    const auto g=project(x,{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}},
                         Formulation::sfvem);
    sfvem_rigid_modes(x,g);
    constexpr double a=.1,mu=E/(2*(1+nu)),lambda=2*mu*nu/(1-2*nu);
    Points u(8);
    // The xyz mode is invisible to both constant and linear gradient
    // projection. On x=1 the fan trace is sign(yz)*min(|y|,|z|).
    // Its yz moment is 8/15, so the projected x derivative is (6/5)yz.
    for(int i=0;i<8;++i)u[i]={a*x[i][0]*x[i][1]*x[i][2],0,0};
    const auto hourglass=evaluate(g,u,E,nu,SolidLaw::linear,false);
    near(hourglass.energy,16./25*a*a*(lambda+4*mu),"SFVEM xyz energy");
    // Pairwise products have exact projected gradients on this cube.
    for(int i=0;i<8;++i)u[i]={-a*x[i][1]*x[i][2],a*x[i][0]*x[i][2],0};
    const auto twist=evaluate(g,u,E,nu,SolidLaw::linear,false);
    near(twist.energy,8./3*mu*a*a,"SFVEM torsion energy");
    near(twist.jacobian,1+a*a/3,"SFVEM mean J");
    for(int i=0;i<8;++i)u[i]={0,0,a*x[i][0]*x[i][1]};
    const auto shear=evaluate(g,u,E,nu,SolidLaw::neo_hookean,false);
    near(shear.cauchy[8],2*mu*a*a/3,"SFVEM mean Cauchy stress");
    // J=1+c*y has unit mean for any c. A local inversion must still
    // reject the entire trial, including a residual-only evaluation.
    for(int i=0;i<8;++i)u[i]={a*x[i][0]*x[i][1],0,0};
    const auto bend=evaluate(g,u,E,nu,SolidLaw::neo_hookean,false);
    near(bend.jacobian,1,"SFVEM bending mean J");
    if(!(bend.min_jacobian<.99&&bend.min_jacobian>=.9-1.e-12))
        throw std::runtime_error("SFVEM minimum J not resolved");
    for(int i=0;i<8;++i)u[i][0]=4*x[i][0]*x[i][1];
    rejects<std::domain_error>([&]{evaluate(g,u,E,nu,SolidLaw::neo_hookean,false);});
}

void sfvem_rank_defect() {
    // The octagonal prism admits an alternating mode orthogonal to the
    // quadratic flux moments. For 24 vertices even 60 strain moments
    // cannot span 3*n-6 modes. Both geometries are valid convex prisms.
    for(int n:{8,12}) {
        Points vertices;
        Faces faces(2);
        for(int layer=0;layer<2;++layer)for(int i=0;i<n;++i) {
            const double t=2*std::acos(-1.)*i/n;
            vertices.push_back({std::cos(t),std::sin(t),double(layer)});
            faces[layer].push_back(layer*n+i);
        }
        for(int i=0;i<n;++i) {
            const int j=(i+1)%n;
            faces.push_back({i,j,n+j,n+i});
        }
        near(project(vertices,faces).volume,.5*n*std::sin(2*std::acos(-1.)/n),"regular prism volume");
        rejects([&]{project(vertices,faces,Formulation::sfvem);});
        rejects([&]{project(vertices,faces,Formulation::sfvem_adaptive,n/2-1,true);});
        const auto a=project(vertices,faces,Formulation::sfvem_adaptive,6,true);
        if(a.order!=n/2) throw std::runtime_error("Unexpected regular prism order");
        Points twist;
        for(const auto& x:vertices) twist.push_back({0.,0.,.01*x[0]});
        const auto r=evaluate(a,twist,E,nu,SolidLaw::linear,true);
        check_diagonal(r,tangent_diagonal(a,twist,E,nu,SolidLaw::linear));
        near(r.energy,.5*a.volume*E/(2*(1+nu))*1.e-4,"adaptive prism shear");
        near(r.jacobian,1.,"adaptive prism shear J");
        near(r.pressure,0.,"adaptive prism shear pressure");
        const auto kv=apply_tangent(a,twist,twist,E,nu,SolidLaw::linear);
        for(std::size_t i=0;i<kv.size();++i) near(kv[i],r.force[i],"linear adaptive action");
        if(n==8) {
            // Non-affine P4 compression makes the condensed pressure curvature
            // dominate the diagonal near incompressibility.
            twist.back()[2]-=.03;
            check_diagonal(evaluate(a,twist,E,.4999,SolidLaw::nhk_m94,true),
                           tangent_diagonal(a,twist,E,.4999,SolidLaw::nhk_m94));
        }
    }
}

void mixed_projection() {
    const auto g=project(prism,rings,Formulation::sfvem_adaptive,6,true);
    materials(g);
    rejects<std::invalid_argument>([&]{apply_tangent(g,prism,Points(3),E,nu,SolidLaw::linear);});
    rejects<std::invalid_argument>([&]{project(prism,rings,Formulation::standard,6,true);});
    rejects<std::invalid_argument>([&]{project(prism,rings,Formulation::sfvem_adaptive,0);});
    // The pressure equation must use mean(J-1), not det(mean F)-1.
    // On [-1,1]^3, u=(a*x*z,b*y*z,0) yields J=(1+a*z)(1+b*z).
    const Points x{{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
                   {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
    const Faces faces{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
    const auto cube=project(x,faces,Formulation::sfvem_adaptive,6,true);
    if(cube.order!=2) throw std::runtime_error("Unexpected adaptive cube order");
    sfvem_rigid_modes(x,cube);
    constexpr double a=.2,b=-.1,bulk=E/(3*(1-2*nu));
    Points u;
    for(const auto& v:x) u.push_back({a*v[0]*v[2],b*v[1]*v[2],0.});
    const auto r=evaluate(cube,u,E,nu,SolidLaw::nhk_quad,true);
    near(r.jacobian,1+a*b/3,"mean J of non-affine compression");
    near(r.pressure,-bulk*a*b/3,"P0 pressure from mean volume change");
    const auto pointwise=project(x,faces,Formulation::sfvem);
    const auto ref=evaluate(pointwise,u,E,nu,SolidLaw::nhk_quad,false);
    const auto free=evaluate_incompressible(cube,u,0.,E,SolidLaw::nhk_quad,false);
    near(free.force.back(),-cube.volume*a*b/3,"non-affine incompressible constraint");
    // Along u, d<J>/dt = 2ab/3. Changing the independent pressure
    // must modify the displacement block through D(cof F), not this row.
    const auto base=apply_incompressible_tangent(cube,u,0.,u,0.,E,SolidLaw::nhk_quad);
    const auto loaded=apply_incompressible_tangent(cube,u,7.,u,0.,E,SolidLaw::nhk_quad);
    // Leave just one displacement component free. Its Schur eigenvalue
    // must agree with the squared, mass-normalized constraint derivative.
    std::vector<std::array<int,3>> mask(x.size(),{1,1,1});
    mask[0][0]=0;
    const auto spectrum=pressure_spectrum(x,{faces},mask,Formulation::sfvem_adaptive,6,u,{SolidLaw::nhk_quad});
    const auto metric=evaluate_incompressible(cube,Points(x.size()),0.,3.,SolidLaw::linear,true);
    const auto tangent=evaluate_incompressible(cube,u,0.,E,SolidLaw::nhk_quad,true);
    const auto m=x.size()*3;
    const double b0=metric.tangent[m],bt=tangent.tangent[m];
    near(spectrum.beta,std::abs(bt)/std::sqrt(cube.volume*metric.tangent[0]+b0*b0),
         "non-affine projected pressure spectrum");
    near(base.back(),-2*cube.volume*a*b/3,"non-affine incompressible constraint derivative");
    near(loaded.back(),base.back(),"pressure-independent constraint derivative");
    double geometric=0;
    for(std::size_t j=0;j<3*u.size();++j) geometric+=u[j/3][j%3]*(loaded[j]-base[j]);
    near(geometric,7.*base.back(),"non-affine pressure geometric action");
    near(evaluate_incompressible(cube,u,1.e12,E,SolidLaw::nhk_quad,false).energy,
         free.energy,"physical energy independent of multiplier");
    near(evaluate_incompressible(cube,u,2.,E,SolidLaw::linear,false).force.back(),0.,"mean divergence");
    rejects<std::invalid_argument>([&]{evaluate_incompressible(pointwise,u,0.,E,SolidLaw::linear,false);});
    rejects<std::invalid_argument>([&]{evaluate_incompressible(cube,u,0.,E,SolidLaw::stvk,false);});
    rejects<std::domain_error>([&]{evaluate_incompressible(cube,u,std::nan(""),E,SolidLaw::linear,false);});
    rejects<std::invalid_argument>([&]{apply_incompressible_tangent(pointwise,u,0.,u,0.,E,SolidLaw::linear);});
    rejects<std::invalid_argument>([&]{apply_incompressible_tangent(cube,u,0.,Points(7),0.,E,SolidLaw::linear);});
    rejects<std::domain_error>([&]{apply_incompressible_tangent(cube,u,0.,u,std::nan(""),E,SolidLaw::linear);});
    const double variance=(a+b)*(a+b)/3+4*a*a*b*b/45;
    near(ref.energy-r.energy,.5*bulk*cube.volume*variance,"condensed volume energy");
    // Switching U at fixed displacement changes only V*U(mean J). The
    // full-invariant HGO-MA fibers carry normal stress even at fixed p.
    SolidCoefficients c;
    c.fiber={1,0,0}; c.sheet={0,1,0};
    c.a4=2; c.b4=1.4; c.a6=3; c.b6=1.2;
    const double v=a*b/3,J=1+v;
    const double quad=.5*bulk*v*v;
    c.volume=VolumeLaw::quad;
    // The base gradient is constant, but the perturbation u is bilinear.
    // Compare the modal contraction with full quadrature at nonzero p, dp.
    const std::array<double,9> h{.1,.6,0.,0.,0.,.35,0.,0.,0.};
    Points affine;
    for(auto t:x) affine.push_back({.1*t[0]+.6*t[1],.35*t[2],0.});
    for(auto law:{SolidLaw::linear,SolidLaw::nhk_quad,SolidLaw::hgo_ma}) {
        auto full=apply_incompressible_tangent(cube,affine,1.3,u,.27,E,law,c);
        auto modal=apply_affine_incompressible_tangent(cube,h,1.3,u,.27,E,law,c);
        for(std::size_t i=0;i<full.size();++i)
            near(modal[i],full[i],"affine saddle action",saddle_action_error);
    }
    rejects<std::domain_error>([&] {
        apply_affine_incompressible_tangent(cube,{-2.},0.,u,0.,E,SolidLaw::nhk_quad);
    });
    const auto fiber=evaluate(cube,u,E,nu,SolidLaw::hgo_ma,false,c);
    const auto local=evaluate(pointwise,u,E,nu,SolidLaw::hgo_ma,false,c);
    near(fiber.pressure,-bulk*v,"HGO-MA quad pressure");
    near(local.energy-fiber.energy,.5*bulk*cube.volume*variance,"HGO-MA volume variance");
    // U' is linear for quad, so averaging the full Cauchy stress must
    // preserve the fiber trace as well as the deviatoric components.
    for(int i=0;i<9;++i) near(fiber.cauchy[i],local.cauchy[i],"HGO-MA mean stress");
    const auto check_volume=[&](SolidLaw law,VolumeLaw volume,double energy,double pressure) {
        c.volume=volume;
        const auto matrix=evaluate(cube,u,E,nu,law,false);
        const auto tissue=evaluate(cube,u,E,nu,SolidLaw::hgo_ma,false,c);
        near(matrix.pressure,pressure,"mixed nHK pressure");
        near(tissue.pressure,pressure,"mixed HGO-MA pressure");
        near(matrix.energy-r.energy,cube.volume*(energy-quad),"mixed nHK volume difference");
        near(tissue.energy-fiber.energy,cube.volume*(energy-quad),"mixed HGO-MA volume difference");
        for(int i=0;i<9;++i)
            near(tissue.cauchy[i]-fiber.cauchy[i],i%4==0?fiber.pressure-pressure:0.,"HGO-MA stress shift");
    };
    check_volume(SolidLaw::nhk_m94,VolumeLaw::m94,bulk*(v-std::log1p(v)),-bulk*v/J);
    check_volume(SolidLaw::nhk_st91,VolumeLaw::st91,.25*bulk*(J*J-1-2*std::log1p(v)),-.5*bulk*(J-1/J));
    // u_z = a*x*y gives |F e_x| = sqrt(1+a^2*y^2) and similarly for e_y.
    // The rule integrates y^2 and y^4 exactly. Bound the next Taylor term
    // using y^6 <= y^4. Both |mean F e_x| and RMS lie outside this interval.
    for(std::size_t i=0;i<u.size();++i) u[i]={0,0,a*x[i][0]*x[i][1]};
    const auto shear=evaluate(cube,u,E,nu,SolidLaw::hgo_ma,false,c);
    constexpr double a2=a*a,lower=1+a2/6-a2*a2/40,upper=lower+a2*a2*a2/80;
    for(double length:{shear.fiber_stretch,shear.sheet_stretch})
        if(!(length>lower&&length<upper)) throw std::runtime_error("Expected mean physical stretch");
    // Affine shear preserves volume. The independent pressure acts as -pI.
    for(std::size_t i=0;i<u.size();++i) u[i]={a*x[i][1],0.,0.};
    for(auto law:{SolidLaw::linear,SolidLaw::nhk_st91}) {
        const auto iso=evaluate_incompressible(cube,u,2.,E,law,true);
        near(iso.force.back(),0.,"isochoric saddle residual");
        near(iso.cauchy[1],E*a/3,"incompressible shear modulus");
        near(iso.cauchy[0]+iso.cauchy[4]+iso.cauchy[8],-6.,"hydrostatic multiplier");
        near(iso.energy,cube.volume*E*a*a/6,"incompressible simple shear");
    }
    // Tiny changes survive even when 1+H rounds to the identity.
    for(std::size_t i=0;i<u.size();++i) u[i]={1.e-18*x[i][0],0,0};
    for(auto law:{SolidLaw::nhk_quad,SolidLaw::nhk_m94,SolidLaw::nhk_st91}) {
        near(evaluate_incompressible(cube,u,0.,E,law,false).force.back()/1.e-18,
             -cube.volume,"sub-ulp multiplier residual");
        const auto tiny=evaluate(cube,u,E,.49999,law,false);
        near(tiny.pressure/1.e-18,-E/(3*(1-2*.49999)),"sub-ulp pressure");
    }
}

void star_geometry() {
    // Unit-height L prism, with a 1-by-1 notch in a 3-by-3 square.
    Points x{{0,0,0},{3,0,0},{3,2,0},{2,2,0},{2,3,0},{0,3,0}};
    Faces f{{0,1,2,3,4,5},{11,10,9,8,7,6}};
    for(int a=0;a<6;++a) {
        const int b=(a+1)%6;
        x.push_back({x[a][0],x[a][1],1.});
        f.push_back({a,b,b+6,a+6});
    }
    rejects([&]{project(x,f);});
    const auto star=Formulation::sfvem_adaptive;
    const auto g=project(x,f,star,6,true);
    const auto pre=cell_geometry(x,f,star);
    near(g.volume,8,"star volume");
    Vec3 first{};
    for(int a=0;a<12;++a) {
        near(g.weights[a],pre.weights[a],"star mass agreement");
        for(int i=0;i<3;++i) first[i]+=x[a][i]*g.weights[a];
    }
    near(first[0],11,"star first x moment");
    near(first[1],11,"star first y moment");
    near(first[2],4,"star first z moment");
    // Deepening the notch moves the vertex mean outside the kernel.
    auto deep=x;
    for(auto& a:deep) for(double& v:a) if(v==2) v=1;
    rejects([&]{project(deep,f,star);});
    // All edge sectors of this regular star polygon point the same
    // way, but its boundary winds twice. Reject overlapping sectors.
    auto crossed=prism;
    for(int a=0;a<10;++a) {
        const double t=4*std::acos(-1.)*(a%5)/5;
        crossed[a]={std::cos(t),std::sin(t),double(a/5)};
    }
    rejects([&]{cell_geometry(crossed,rings,star);});
}

PressureSpectrum mixed_grid(int n,bool irregular,double length) {
    // Each interior square in the irregular family becomes four triangles
    // sharing an off-plane vertex. Both cells use exactly the same trace.
    // The resulting star-shaped polyhedra include re-entrant edges.
    const int width=2*n+1;
    Points x(width*width*width);
    std::vector<bool> boundary(x.size());
    auto vertex=[&](const std::array<int,3>& p,int axis=-1) {
        const int id=(p[0]*width+p[1])*width+p[2];
        bool fixed=false;
        for(int k=0;k<3;++k) {
            if(p[k]==0||p[k]==2*n) fixed=true;
            const double perturb=axis<0?0.:(axis==k?.13:.06)*std::sin(.7*id+1.3*k);
            x[id][k]=length*(.5*p[k]+perturb)/n;
        }
        boundary[id]=fixed;
        return id;
    };
    std::vector<Faces> cells;
    for(int i=1;i<2*n;i+=2) for(int j=1;j<2*n;j+=2) for(int k=1;k<2*n;k+=2) {
        Faces faces;
        for(int axis=0;axis<3;++axis) for(int sign:{-1,1}) {
            std::array<int,3> p{i,j,k};
            p[axis]+=sign;
            Face ring;
            for(int l=0;l<4;++l) {
                auto q=p;
                q[(axis+1)%3]+=(l==0||l==3)?-1:1;
                q[(axis+2)%3]+=l<2?-1:1;
                ring.push_back(vertex(q));
            }
            if(irregular&&p[axis]!=0&&p[axis]!=2*n) {
                const int center=vertex(p,axis);
                for(int l=0;l<4;++l) faces.push_back({ring[l],ring[(l+1)%4],center});
            } else faces.push_back(ring);
        }
        cells.push_back(faces);
    }
    // Compact the sparse lattice to match a real input mesh.
    Points vertices;
    std::vector<int> ids(x.size(),-1);
    std::vector<std::array<int,3>> fixed;
    for(auto& cell:cells) for(auto& face:cell) for(int& i:face) {
        if(ids[i]<0) {
            ids[i]=static_cast<int>(vertices.size());
            vertices.push_back(x[i]);
            const int held=boundary[i];
            fixed.push_back({held,held,held});
        }
        i=ids[i];
    }
    return pressure_spectrum(vertices,cells,fixed,Formulation::sfvem_adaptive,6);
}

void mixed_stability() {
    for(int n:{2,3,4}) for(bool irregular:{false,true}) {
        const auto result=mixed_grid(n,irregular,1.);
        const auto& eig=result.eigenvalues;
        if(result.constant_modes!=1) throw std::runtime_error("Missing constant pressure gauge");
        const int extra=result.extra_null;
        // The regular hexahedral grid has 3n-2 spurious modes: checkerboards
        // in two axes times any vector in the third, with a shared triple mode.
        if(extra!=(irregular?0:3*n-2)) throw std::runtime_error("Unexpected pressure nullity");
        const double beta=result.beta;
        if(irregular&&!(beta>.35)) throw std::runtime_error("Small polyhedral inf-sup constant");
        if(irregular&&n==3) {
            const auto small=mixed_grid(n,true,.001).eigenvalues;
            for(std::size_t k=0;k<eig.size();++k) near(small[k],eig[k],"pressure spectrum scale");
        }
        std::cout<<"sfvem_inf_sup grid="<<(irregular?"polyhedra":"hex")<<" n="<<n
                 <<" extra_null="<<extra<<" beta="<<(extra?0.:beta)<<'\n';
    }
}


void finite_pressure_spectrum() {
    // Two tetrahedra have all boundary vertices clamped. Their common
    // face supplies a single increment q along the reference normal.
    const Points x{{0,0,0},{1,0,0},{0,1,0},{0,0,-1},{0,0,1},{1./3,1./3,0}};
    std::vector<Faces> cells;
    for(int a:{3,4}) cells.push_back({{0,1,5},{1,2,5},{2,0,5},{0,1,a},{1,2,a},{2,0,a}});
    std::vector<std::array<int,3>> fixed(x.size(),{1,1,1});
    fixed[5]={};
    const std::vector<NormalFace> normal{{5,{0,1,2},{0,0,1}}};
    const auto mode=Formulation::sfvem_adaptive;
    const std::vector<SolidLaw> laws(2,SolidLaw::nhk_quad);
    const auto ref=pressure_spectrum(x,cells,fixed,mode,6,{},{},normal);
    if(ref.free_dofs!=1||ref.constant_modes!=1||ref.extra_null||!(ref.beta>0))
        throw std::runtime_error("Incorrect normal pressure space");

    // At det F=1 a homogeneous stretch diag(4,1,1/4) multiplies
    // cof(F) n by 4. Keep the denominator in the reference configuration.
    Points u;
    for(auto p:x) u.push_back({3*p[0],0.,-.75*p[2]});
    const auto stretched=pressure_spectrum(x,cells,fixed,mode,6,u,laws,normal);
    near(stretched.beta,4*ref.beta,"deformed pressure coupling");
    const std::vector<SolidLaw> linear(2,SolidLaw::linear);
    near(pressure_spectrum(x,cells,fixed,mode,6,u,linear,normal).beta,ref.beta,"linear coupling");
    // Unequal rows in the two cells destroy the constant gauge but
    // leave a nonconstant null vector, which must be reported separately.
    const auto mixed=pressure_spectrum(x,cells,fixed,mode,6,u,{laws[0],linear[0]},normal);
    if(mixed.constant_modes||mixed.extra_null!=1||mixed.beta!=0)
        throw std::runtime_error("Expected a nonconstant pressure kernel");

    // A rigid quarter turn around y maps n to the x direction.
    // The normal-only column then vanishes, unlike full xyz enrichment.
    u.clear();
    for(auto p:x) u.push_back({p[2]-p[0],0.,-p[0]-p[2]});
    const auto rotated=pressure_spectrum(x,cells,fixed,mode,6,u,laws,normal);
    const auto vector=pressure_spectrum(x,cells,fixed,mode,6,u,laws);
    if(rotated.constant_modes!=1||rotated.extra_null!=1||rotated.beta!=0||
       vector.free_dofs!=3||vector.constant_modes!=1||vector.extra_null||!(vector.beta>0))
        throw std::runtime_error("Quarter turn must reveal the lost normal coupling");
    const std::vector<NormalFace> moving{{5,{0,1,2},{0,0,1},true}};
    const auto quarter=pressure_spectrum(x,cells,fixed,mode,6,u,laws,moving);
    // Current normal = R e_z. With the reference displacement metric
    // restricted to this direction, beta need not be rotation invariant.
    for(double angle:{0.,.45,1.4,1.7,2.8,std::acos(-1.)}) {
        const double c=std::cos(angle),s=std::sin(angle);
        Points v;
        for(auto p:x) v.push_back({(c-1)*p[0]+s*p[2],0.,-s*p[0]+(c-1)*p[2]});
        const auto d=pressure_spectrum(x,cells,fixed,mode,6,v,laws,moving);
        if(d.free_dofs!=1||d.constant_modes!=1||d.extra_null||!(d.beta>0))
            throw std::runtime_error("Moving normal lost pressure coupling");
        near(1/(d.beta*d.beta),c*c/(ref.beta*ref.beta)+s*s/(quarter.beta*quarter.beta),
             "rotated face metric");
    }
    if(quarter.free_dofs!=1||quarter.constant_modes!=1||quarter.extra_null||!(quarter.beta>0))
        throw std::runtime_error("Moving normal lost the quarter-turn pressure column");
    std::cout<<"sfvem_finite_pressure reference="<<ref.beta<<" stretched="<<stretched.beta
             <<" rotated_normal="<<rotated.beta<<" rotated_vector="<<vector.beta
             <<" rotated_follower="<<quarter.beta<<'\n';
    rejects<std::invalid_argument>([&]{pressure_spectrum(x,cells,fixed,mode,6,u);});
    rejects<std::invalid_argument>([&]{pressure_spectrum(x,cells,fixed,mode,6,u,laws,{normal[0],normal[0]});});
    u[4][0]=-1.;
    rejects<std::domain_error>([&]{pressure_spectrum(x,cells,fixed,mode,6,u,laws,normal);});

    // Free one corner component as well as q. Tilting the common face
    // makes d(normal)/d(corner) visible in both A and B. Compute the
    // two-dimensional Schur trace independently using centered differences
    // of the physical displacements and the actual volume equation.
    fixed[1][0]=0;
    constexpr double tilt=.26,offset=.04,h=1.e-5;
    const auto state=[&](double dx,double q) {
        Points v(x.size());
        v[1]={dx,0.,tilt};
        const double scale=q/std::hypot(1+dx,tilt);
        v[5]={dx/3-tilt*scale,0.,tilt/3+(1+dx)*scale};
        return v;
    };
    const auto trial=state(0.,offset);
    const auto current=pressure_spectrum(x,cells,fixed,mode,6,trial,laws,moving);
    if(current.free_dofs!=2||current.constant_modes||current.extra_null)
        throw std::runtime_error("Unexpected moving face pressure kernel");
    double a[2][2]{},b[2][2]{};
    for(int e=0;e<2;++e) {
        const auto local=[&](const Points& v){return Points{v[0],v[1],v[2],v[3+e],v[5]};};
        auto faces=cells[e];
        for(auto& f:faces) for(int& j:f) if(j>=3) j=j==5?4:3;
        const auto g=project(local(x),faces,mode,6,true);
        const auto r=evaluate_incompressible(g,Points(5),0.,3.,SolidLaw::linear,true);
        const auto volume=[&](const Points& v) {
            return evaluate_incompressible(g,v,0.,3.,laws[e],false).force.back();
        };
        double t[2][15]{};
        for(int d=0;d<2;++d) {
            const auto hi=local(state(d?0.:h,offset+(d?h:0.)));
            const auto lo=local(state(d?0.:-h,offset-(d?h:0.)));
            b[e][d]=(volume(hi)-volume(lo))/(2*h*std::sqrt(g.volume));
            for(int i=0;i<15;++i) t[d][i]=(hi[i/3][i%3]-lo[i/3][i%3])/(2*h);
        }
        for(int d=0;d<2;++d) for(int k=0;k<2;++k)
            for(int i=0;i<15;++i) for(int j=0;j<15;++j)
                a[d][k]+=t[d][i]*t[k][j]*(r.tangent[16*i+j]+r.tangent[240+i]*r.tangent[240+j]/g.volume);
    }
    double trace=0.;
    for(const auto& v:b) trace+=a[1][1]*v[0]*v[0]-2*a[0][1]*v[0]*v[1]+a[0][0]*v[1]*v[1];
    trace/=a[0][0]*a[1][1]-a[0][1]*a[1][0];
    near(current.eigenvalues[0]+current.eigenvalues[1],trace,"moving pressure Schur trace",value_error,1.e-8);
    rejects<std::invalid_argument>([&]{pressure_spectrum(x,cells,fixed,mode,6,trial,laws,normal);});
    auto invalid=trial;
    invalid[5][1]=1.e-4;
    rejects<std::invalid_argument>([&]{pressure_spectrum(x,cells,fixed,mode,6,invalid,laws,moving);});
}

void small_face_pressure() {
    // Two unequal frusta meet at a square of side 0.02. In-plane
    // simple shear preserves its normal pressure traction exactly.
    Points x,u;
    for(int layer=0;layer<3;++layer) {
        const double h=layer?layer:.01;
        const double z=layer==0?0.:(layer==1?-1.:1.);
        x.insert(x.end(),{{-h,-h,z},{h,-h,z},{h,h,z},{-h,h,z}});
    }
    x.push_back({0.,0.,0.});
    for(const auto& p:x) u.push_back({.6*p[1],0.,0.});
    std::vector<Faces> cells;
    for(int a:{4,8}) {
        Faces faces{{0,1,12},{1,2,12},{2,3,12},{3,0,12},{a,a+1,a+2,a+3}};
        for(int i=0;i<4;++i) faces.push_back({i,(i+1)%4,(i+1)%4+a,i+a});
        cells.push_back(faces);
    }
    std::vector<std::array<int,3>> fixed(x.size(),{1,1,1});
    fixed.back()={};
    const std::vector<NormalFace> normal{{12,{0,1,2,3},{0,0,1}}};
    const auto mode=Formulation::sfvem_adaptive;
    const auto ref=pressure_spectrum(x,cells,fixed,mode,6,{},{},normal);
    const auto shear=pressure_spectrum(x,cells,fixed,mode,6,u,std::vector<SolidLaw>(2,SolidLaw::nhk_quad),normal);
    if(shear.constant_modes!=1||shear.extra_null||!(ref.beta>0))
        throw std::runtime_error("Spurious pressure mode on a small shared face");
    near(shear.beta,ref.beta,"in-plane shear of small face");

    // Halve the side again, shear, then rotate 90 degrees. Roundoff
    // in the high modes used to misclassify the hydrostatic gauge.
    for(int i=0;i<4;++i) for(double& v:x[i]) v*=.5;
    for(std::size_t i=0;i<x.size();++i) {
        const auto& p=x[i];
        u[i]={p[2]-p[0],0.,-p[0]-.6*p[1]-p[2]};
    }
    auto follower=normal;
    follower[0].follower=true;
    const auto spectrum=[&] {
        return pressure_spectrum(x,cells,fixed,mode,6,u,std::vector<SolidLaw>(2,SolidLaw::nhk_quad),follower);
    };
    const auto turn=spectrum();
    if(turn.constant_modes!=1||turn.extra_null||!(turn.beta>0.))
        throw std::runtime_error("Lost gauge on rotated small face");
    u[4][1]+=1.e-8; // tangential perturbation on the outer base
    if(spectrum().constant_modes!=0)
        throw std::runtime_error("Ignored non-affine flux on small face");
}

void boundary_volume_tangent() {
    const auto mode=Formulation::sfvem_adaptive;
    rejects<std::invalid_argument>([&]{project(prism,rings,mode,6,false,true);});
    const auto g=project(prism,rings,mode,6,true,true);
    const auto rigid=evaluate_incompressible(g,rotate(Points(prism.size())),0.,E,SolidLaw::nhk_quad,false);
    near(rigid.min_fan_jacobian,1.,"rotated and translated boundary fan");
    Points u,v,tiny;
    for(const auto& x:prism) {
        u.push_back({.1*x[0]+.6*x[1],.35*x[2],0.});
        v.push_back({.02*x[0]*x[2],.04*x[0]*x[1],-.03*x[1]*x[2]});
        tiny.push_back({1.e-18*x[0],0.,0.});
    }
    constexpr double p=7.;
    const std::array<double,9> h{.1,.6,0.,0.,0.,.35,0.,0.,0.};
    SolidCoefficients c;
    c.fiber={1,0,0}; c.sheet={0,1,0};
    c.a4=2; c.b4=1.4; c.a6=3; c.b6=1.2;
    c.volume=VolumeLaw::quad;
    for(auto law:{SolidLaw::nhk_quad,SolidLaw::hgo_ma}) {
        const auto r=evaluate_incompressible(g,v,p,E,law,true,c);
        check_saddle_direction(g,v,p,E,law,c,r);
        const auto n=r.force.size();
        for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<i;++j)
            near(r.tangent[i*n+j],r.tangent[j*n+i],"boundary volume symmetry");
        const auto affine=evaluate_incompressible(g,u,p,E,law,false,c);
        near(affine.force.back(),-.1*g.volume,"affine enclosed volume");
        near(affine.min_fan_jacobian,1.1,"affine boundary fan");
        const auto modal=apply_affine_incompressible_tangent(g,h,p,v,.27,E,law,c);
        const auto full=apply_incompressible_tangent(g,u,p,v,.27,E,law,c);
        for(std::size_t i=0;i<n;++i)
            near(modal[i],full[i],"affine boundary pressure action",saddle_action_error);
    }
    near(evaluate_incompressible(g,tiny,0.,E,SolidLaw::nhk_quad,false).force.back()/1.e-18,
         -g.volume,"sub-ulp boundary volume");
}

void boundary_fan_guard() {
    constexpr auto mode=Formulation::sfvem_adaptive;
    constexpr auto law=SolidLaw::nhk_quad;
    const auto rejected=[](auto work) {
        try {work();} catch(const std::domain_error& e) {
            if(std::string(e.what()).find("boundary fan Jacobian")!=std::string::npos)return;
            throw;
        }
        throw std::runtime_error("Boundary fan threshold ignored");
    };
    // Opposite shifts preserve the signed base area while edge 0-1
    // collapses, then edges 1-2 and 3-0 cross at (0,1/11,0).
    const Points x{{0,0,0},{.125,0,0},{1,1,0},{0,1,0},{.25,.5,1}};
    const Faces faces{{0,1,2,3},{0,1,4},{1,2,4},{2,3,4},{3,0,4}};
    rejects<std::invalid_argument>([&]{project(x,faces,mode,6,true,false,0.);});
    rejects<std::invalid_argument>([&]{project(x,faces,mode,6,true,true,std::numeric_limits<double>::quiet_NaN());});
    const auto diagnostic=project(x,faces,mode,6,true,true);
    const auto guard=project(x,faces,mode,6,true,true,0.);
    for(double d:{.125,.25}) {
        Points u(x.size());
        u[1][0]=-d; u[2][0]=d;
        const auto r=evaluate_incompressible(diagnostic,u,0.,E,law,false);
        near(r.force.back(),0.,"folded pyramid volume residual");
        near(r.min_fan_jacobian,1.-8*d,"folded pyramid fan");
        if(!(r.min_jacobian>0.))throw std::runtime_error("Expected positive projected J");
        for(bool tangent:{false,true})
            rejected([&]{evaluate_incompressible(guard,u,0.,E,law,tangent);});
        rejected([&]{apply_incompressible_tangent(guard,u,0.,u,1.,E,law);});
        // A Krylov vector may fold the mesh at unit amplitude. Only the
        // base point is subject to the guard.
        apply_incompressible_tangent(guard,Points(x.size()),0.,u,1.,E,law);
        std::vector<std::array<int,3>> fixed(x.size(),{1,1,1});
        fixed.back()[2]=0;
        rejected([&]{pressure_spectrum(x,{faces},fixed,mode,6,u,{law},{},true,0.);});
    }
    // z -> z + 3xy warps both horizontal faces but preserves every fan volume.
    const Points box{{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const Faces sides{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
    const auto cube=project(box,sides,mode,6,true,true,.5);
    Points warp(box.size());
    warp[2][2]=warp[6][2]=3.;
    const auto r=evaluate_incompressible(cube,warp,1.,E,law,true);
    near(r.min_fan_jacobian,1.,"warped cube fan");
    near(r.force.back(),0.,"warped cube volume residual");
    rejected([&]{apply_affine_incompressible_tangent(cube,{-.5},0.,warp,1.,E,law);});
}

void nonaffine_pressure_gauge() {
    // Lower frustum and upper cube share a unit square. Prescribe all
    // corners, lifting just one of them. Only the face amplitude is free.
    Points x;
    for(double z:{0.,-1.,1.}) {
        const double a=z<0?-.25:0.,b=1.-a;
        x.insert(x.end(),{{a,a,z},{b,a,z},{b,b,z},{a,b,z}});
    }
    x.push_back({.5,.5,0.});
    std::vector<Faces> cells;
    for(int a:{4,8}) {
        Faces f{{0,1,12},{1,2,12},{2,3,12},{3,0,12},{a,a+1,a+2,a+3}};
        for(int i=0;i<4;++i) f.push_back({i,(i+1)%4,(i+1)%4+a,i+a});
        cells.push_back(f);
    }
    std::vector<std::array<int,3>> fixed(x.size(),{1,1,1});
    fixed.back()={};
    const std::vector<NormalFace> moving{{12,{0,1,2,3},{0,0,1},true}};
    const auto mode=Formulation::sfvem_adaptive;
    const std::vector<SolidLaw> laws(2,SolidLaw::nhk_quad);
    constexpr double h=.4,q=.04;
    const double area=std::sqrt(1.+h*h/2.);
    const Vec3 n{-.5*h/area,.5*h/area,1./area};
    Points u(x.size());
    u[1][2]=h;
    u[12]={q*n[0],q*n[1],h/4+q*n[2]};
    const auto projected=pressure_spectrum(x,cells,fixed,mode,6,u,laws,moving);
    const auto boundary=pressure_spectrum(x,cells,fixed,mode,6,u,laws,moving,true);
    if(projected.constant_modes||projected.extra_null!=1||projected.beta!=0.)
        throw std::runtime_error("Expected a nonconstant projected pressure mode on the warped face");
    if(boundary.free_dofs!=1||boundary.constant_modes!=1||boundary.extra_null||!(boundary.beta>0.))
        throw std::runtime_error("Boundary volume lost the hydrostatic gauge on the warped face");

    // Only the four shared triangles move when q changes. Their signed
    // volume derivative is one third of the vector area dotted with n.
    double mismatch=0.,balance=0.;
    for(int e=0;e<2;++e) {
        const int a=e?8:4;
        auto f=cells[e];
        for(auto& face:f) for(int& i:face) if(i>=4) i=i==12?8:i+4-a;
        const auto local=[&](const Points& v) {
            return Points{v[0],v[1],v[2],v[3],v[a],v[a+1],v[a+2],v[a+3],v[12]};
        };
        Points direction(9);
        direction.back()=n;
        for(bool use_boundary:{false,true}) {
            const auto g=project(local(x),f,mode,6,true,use_boundary);
            const auto action=apply_incompressible_tangent(g,local(u),0.,direction,0.,3.,laws[e]);
            if(use_boundary) {
                const double flux=(e?1.:-1.)*area/3.;
                near(action.back(),flux,"warped face normal flux");
                auto mean=local(u);
                mean.back()={0.,0.,h/4};
                const auto volume=[&](const Points& v) {
                    return evaluate_incompressible(g,v,0.,3.,laws[e],false).force.back();
                };
                near(volume(local(u))-volume(mean),q*flux,"warped face volume increment");
                balance+=action.back();
            } else mismatch+=action.back();
        }
    }
    if(!(std::abs(mismatch)>1.e-4)) throw std::runtime_error("Missing projected flux mismatch");
    near(balance,0.,"shared face volume cancellation");
    std::cout<<"sfvem_nonaffine_pressure projected_flux="<<mismatch<<" boundary_flux="<<balance
             <<" beta="<<boundary.beta<<'\n';
}

void normal_kinematics() {
    // Warped pentagon, independently perturbing each corner component
    // and the scalar. Check the Hessian even when q starts at zero.
    const Points x(prism.begin(),prism.begin()+5);
    const Points u{{.1,-.3,.2},{-.2,.1,.7},{-.4,0.,-.1},{.2,.4,.5},{-.1,-.1,.3}};
    const Vec3 force{-.7,1.4,.8};
    const auto m=x.size();
    double worst=0.;
    constexpr double h=1.e-5;
    for(double q:{0.,-.23}) {
        const NormalKinematics k(x,u,q);
        Points f(m);
        const double fq=k.pull(force,f);
        for(std::size_t j=0;j<=3*m;++j) {
            Points du(m);
            const double dq=j==3*m?1.:0.;
            if(!dq) du[j/3][j%3]=1.;
            const auto sample=[&](double step) {
                auto trial=u;
                if(!dq) trial[j/3][j%3]+=step;
                return NormalKinematics(x,trial,q+dq*step);
            };
            const auto hi=sample(h),lo=sample(-h);
            const auto v=k.push(du,dq);
            double work=0.;
            for(int a=0;a<3;++a) {
                near(v[a],(hi.displacement[a]-lo.displacement[a])/(2*h),"normal increment",worst,1.e-9);
                work+=force[a]*v[a];
            }
            near(work,dq?fq:f[j/3][j%3],"normal virtual work");
            Points df(m),plus(m),minus(m);
            const double g=k.geometric(force,du,dq,df);
            near(g,(hi.pull(force,plus)-lo.pull(force,minus))/(2*h),"normal q curvature",worst,1.e-9);
            for(std::size_t i=0;i<m;++i) for(int a=0;a<3;++a)
                near(df[i][a],(plus[i][a]-minus[i][a])/(2*h),"normal corner curvature",worst,1.e-9);
        }
    }
    // A 180-degree turn reverses the area vector. Do not reorient it
    // to match the reference half-space, even at a distant origin.
    Points remote=x,turn(m),collapse(m);
    for(std::size_t i=0;i<m;++i) {
        for(double& a:remote[i]) a+=1.e14;
        turn[i]={0.,-2*x[i][1],0.};
        collapse[i]={0.,-x[i][1],0.};
    }
    const NormalKinematics spun(remote,turn,.25);
    near(spun.normal[2],-1.,"rotated normal sign");
    near(spun.displacement[2],-.25,"rotated normal correction");
    rejects<std::domain_error>([&]{NormalKinematics k(x,collapse,0.);});
    rejects<std::invalid_argument>([&]{NormalKinematics k(x,Points(2),0.);});
    std::cout<<"sfvem_normal_kinematics max_derivative_error="<<worst<<'\n';
}

void invalid_geometry() {
    auto faces=rings;
    faces.pop_back();
    rejects([&]{project(prism,faces);});
    faces=rings;
    faces.push_back(rings[0]);
    rejects([&]{project(prism,faces);});
    for(const Face& invalid:Faces{{0,1,2,3,10},{0,1,2,3,0},{0,2,1,3,4},{0,1,-1}}) {
        faces=rings;
        faces[0]=invalid;
        rejects([&]{project(prism,faces);});
    }
    auto x=prism;
    x[0][2]=0.05;
    rejects([&]{project(x,rings);});
    x=prism;
    x[1]={1,1,0};
    x[6]={1.5,.75,2};
    rejects([&]{project(x,rings);});
    x=prism;
    x[6][0]=std::numeric_limits<double>::infinity();
    rejects([&]{project(x,rings);});
    const auto g=project(prism,rings);
    rejects<std::invalid_argument>([&]{tangent_diagonal(g,prism,E,nu,SolidLaw::linear);});
    rejects<std::invalid_argument>([&]{evaluate(g,prism,E,.5,SolidLaw::stvk,false);});
    rejects<std::invalid_argument>([&]{evaluate(g,prism,E,nu,SolidLaw::mooney_rivlin,false);});
}

} // namespace

int main() {
    try {
        geometry();
        affine_load();
        shear_equilibrium();
        stabilization();
        materials(project(prism,rings));
        materials(project(prism,rings,Formulation::sfvem));
        mixed_projection();
        sfvem_tetrahedron();
        sfvem_cube();
        sfvem_rank_defect();
        star_geometry();
        mixed_stability();
        finite_pressure_spectrum();
        small_face_pressure();
        boundary_volume_tangent();
        boundary_fan_guard();
        nonaffine_pressure_gauge();
        normal_kinematics();
        invalid_geometry();
        std::cout<<"VEM3D max scaled errors: values="<<value_error<<" work="<<work_error
                 <<" tangent="<<tangent_error<<" action="<<action_error<<" diagonal="<<diagonal_error
                 <<" saddle="<<saddle_error<<" saddle_action="<<saddle_action_error<<'\n';
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
