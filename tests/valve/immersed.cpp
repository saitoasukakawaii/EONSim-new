#include "eonsim/valve/immersed.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::valve;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

const Points grid0{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,-1}};
const Tets tets0{{0,1,2,3},{0,2,1,4}};
const Points plate{{.10,.10,.10},{.40,.10,.10},{.10,.30,.10}};
const Faces face{{0,1,2}};

void fixed_and_moving() {
    // Traverse both sides of a shared face by moving the ALE grid. The
    // background velocity changes the geometry, never the penalty slip.
    auto grid = grid0;
    auto tets = tets0;
    // Force a BVH split including a branch overlapping the shared face.
    for (int i=1; i<11; ++i) {
        const int j = static_cast<int>(grid.size());
        for (int a=0; a<4; ++a) {
            auto y = grid0[a];
            y[0] += (i%2==0 ? 2*i : -2*i);
            grid.push_back(y);
        }
        tets.push_back({j,j+1,j+2,j+3});
    }
    const Points u(grid.size(),Vec{1,-2,3});
    const Points v(3);
    for (double move : {0., .20}) {
        auto g = grid;
        for (auto& y : g) y[2] += move;
        for (int sub : {1,3}) {
            Points rf(g.size()), rs(3,Vec{1,1,1});
            const auto r = immersed(g,tets,u,plate,face,v,4,2,rf,rs,{},{},sub);
            require(std::abs(r.area-.03)<1.e-14 && std::abs(r.slip-3)<1.e-14,
                    "constant normal slip or area");
            require(std::abs(r.flux-.09)<1.e-14 && std::abs(r.abs_flux-.09)<1.e-14,
                    "constant plate flux");
            require(std::abs(r.power-.03*46)<1.e-13,"anisotropic penalty power");
            for (const auto& s : rs)
                require(std::abs(s[0]-.98)+std::abs(s[1]-1.04)+std::abs(s[2]-.88)<1.e-13,
                        "reaction or accumulation");
            const int active = move==0 ? 3 : 4;
            require(std::abs(rf[active][2]-.036)<1.e-14 && rf[7-active]==Vec{},
                    "ALE crossing did not remap quadrature hosts");
        }
        // A plate carried by the same affine velocity must exert zero load.
        auto field=[](Points p) {
            for (auto& y : p) y={1-y[1],.1+y[0],.3+.22*y[2]};
            return p;
        };
        Points rf(g.size()), rs(3);
        const auto r = immersed(g,tets,field(g),plate,face,field(plate),5,7,rf,rs);
        require(r.slip<1.e-14 && r.power<1.e-28,"co-moving patch has spurious slip");
        require(std::abs(r.flux)<1.e-14 && r.abs_flux<1.e-14,"spurious co-moving flux");
    }
}

void cancelling_flux() {
    // Two disjoint, equally oriented patches moving in opposite directions.
    auto pair=plate;
    for(auto p:plate) { p[2]+=.05; pair.push_back(p); }
    Points v(6);
    for(int i=0;i<6;++i) v[i][2]=i<3 ? 2. : -2.;
    Points rf(grid0.size()),rs(6);
    const auto q=immersed(grid0,tets0,Points(grid0.size()),pair,{{0,1,2},{3,4,5}},v,5,7,rf,rs);
    require(std::abs(q.flux)<1.e-14 && std::abs(q.abs_flux-.12)<1.e-14,
            "opposing relative fluxes must not disappear from the absolute integral");
    std::vector<double> lambda{2.,3.}, residual(2);
    const IBMultiplier split{lambda,residual,{}};
    immersed(grid0,tets0,Points(grid0.size()),pair,{{0,1,2},{3,4,5}},v,5,7,rf,rs,{},{},2,&split);
    require(std::abs(residual[0]+.06)+std::abs(residual[1]-.06)<1.e-14,
            "independent constraints cannot cancel across two faces");
    const IBMultiplier invalid{lambda,residual,{0,2}};
    bool rejected=false;
    try {
        immersed(grid0,tets0,Points(grid0.size()),pair,{{0,1,2},{3,4,5}},v,5,7,rf,rs,{},{},2,&invalid);
    } catch (const std::invalid_argument&) { rejected=true; }
    require(rejected,"out of bounds multiplier group accepted");
}

void cut_integrals() {
    // Plane z=x-.30. With respect to area, z has density (h-z)/(2 h^2)
    // on [-h,h]. Hence |z| is uniform on [0,h]. The continuous fluid
    // field |z| n is P1 on each host and the plate translates at c n.
    constexpr double h=.2,c=.06;
    const Points x{{.10,.10,-h},{.50,.10,h},{.10,.40,-h}};
    const double area=.5*.40*.30*std::sqrt(2.);
    const auto normal=[](double s) {
        const double d=s/std::sqrt(2.);
        return Vec{-d,0,d};
    };
    Points u;
    for (const auto& p:grid0) u.push_back(normal(std::abs(p[2])));
    const Points v(3,normal(c));
    const double mean=.5*h-c;
    const double absolute=(c*c+(h-c)*(h-c))/(2*h);
    const double square=h*h/3-h*c+c*c;
    for (int sign:{1,-1}) {
        const Faces surface{sign==1 ? Tri{0,1,2} : Tri{0,2,1}};
        Points rf(grid0.size()),rs(x.size());
        const auto q=immersed(grid0,tets0,u,x,surface,v,4,2,rf,rs,{},{},0);
        require(std::abs(q.area-area)<1.e-14,"incomplete cut triangle area");
        require(std::abs(q.flux-sign*area*mean)<1.e-14,"cut P1 signed relative flux");
        require(std::abs(q.abs_flux-area*absolute)<1.e-14,"cut P1 absolute relative flux");
        require(std::abs(q.slip*q.slip-square)<1.e-14 &&
                std::abs(q.power-4*area*square)<1.e-14,"cut P1 quadratic moments");
    }
}

void coplanar_cut() {
    // Both closed tetrahedra contain every point on this plate. The
    // assembled surface must be counted exactly once, in either ordering.
    auto x=plate;
    for (auto& p:x) p[2]=0;
    auto cells=tets0;
    for (int order=0;order<2;++order) {
        if (order) std::reverse(cells.begin(),cells.end());
        for (int sign:{1,-1}) {
            const Faces surface{sign==1 ? Tri{0,1,2} : Tri{0,2,1}};
            Points rf(grid0.size()),rs(x.size());
            const Points u(grid0.size(),Vec{0,0,2}),v(x.size());
            const auto q=immersed(grid0,cells,u,x,surface,v,4,2,rf,rs,{},{},0);
            require(std::abs(q.area-.03)<1.e-14 && std::abs(q.flux-sign*.06)<1.e-14 &&
                    std::abs(q.abs_flux-.06)<1.e-14,"coplanar cut counted twice or missed");
            for (const auto& f:rs)
                require(std::abs(f[2]+.08)<1.e-14,"wrong coplanar reaction");
            require(std::abs(rf[3][2])+std::abs(rf[4][2])<1.e-14,
                    "coplanar force on opposite vertex");
        }
    }
}

void almost_coplanar() {
    // A thin crossing of the same facet computed independently from
    // opposite apex nodes. Rounding barycentric offsets before clipping
    // used to create a measurable hole or double count in the interface.
    const Points g{{0,0,.37},{1,0,.37},{0,1,.37},{.1,.2,1.38},{.1,.2,-.293}};
    const Tets cells{{3,1,2,0},{4,2,1,0}};
    const Points x{{.1,.1,.37-2.e-10},{.5,.1,.37+1.e-10},{.1,.5,.37+4.e-10}};
    Points rf(g.size()),rs(x.size());
    const auto q=immersed(g,cells,Points(g.size(),Vec{0,0,1}),x,face,Points(3),
                          0.,0.,rf,rs,{},{},0);
    require(std::abs(q.coverage[0]-1.)<1.e-13 && std::abs(q.flux-.08)<1.e-13,
            "almost coplanar interface coverage");
}

void affine_slip() {
    // A single Tri3 wholly inside a Tet4. With s=B0-B1, integral s=0
    // but integral |s|=A/3 and integral B0*s=-integral B1*s=A/12.
    Points u(grid0.size()),v(3),rf(u.size()),rs(v.size());
    v[0][2]=-1.; v[1][2]=1.;
    std::vector<double> l(3),r(3);
    const IBMultiplier m{l,r,{},true};
    const auto q=immersed(grid0,tets0,u,plate,face,v,0,0,rf,rs,{},{},0,&m);
    const double A=.03;
    require(std::abs(r[0])<1.e-14 && std::abs(r[2])<1.e-14 &&
            std::abs(r[1]-A/std::sqrt(6.))<1.e-14,"undetected linear normal mode");
    require(q.max_face_flux()<1.e-14 && std::abs(q.max_linear_moment()-A/12)<1.e-14 &&
            std::abs(q.abs_flux-A/3)<1.e-14,"unresolved counterflow on one triangle");
    auto reject=[&](const IBMultiplier& invalid) {
        try {immersed(grid0,tets0,u,plate,face,v,0,0,rf,rs,{},{},0,&invalid);}
        catch(const std::invalid_argument&) {return true;}
        return false;
    };
    require(reject({l,r,{0},true}) && reject({l,r,{},true,-1.}) &&
            reject({l,r,{},false}),"invalid linear space accepted");
}

void variation(bool mixed,int subdivisions,bool linear=false,double compliance=0.) {
    // Nonuniform velocities and a sloped triangle spanning two hosts.
    const Points x{{.11,.12,.18},{.46,.15,-.27},{.16,.52,.053}};
    const Points u{{.6,.1,.5},{.2,.3,-.1},{.2,-.3,.1},{.7,.4,-.3},{.6,.2,.1}};
    const Points v{{.2,.1,.8},{.1,-.5,.3},{.5,-.7,.2}};
    const int n=24+(mixed?(linear?3:1):0);
    double Jv[27][27]{}, Jx[27][27]{};
    std::vector<double> lambda{1.35,-.5,.32};
    if(!linear) lambda.resize(1);
    std::vector<double> residual(lambda.size());
    const std::vector<int> groups=linear?std::vector<int>{}:std::vector<int>{0};
    const IBMultiplier normal{lambda,residual,groups,linear,compliance};
    Points rf(grid0.size()), rs(x.size());
    const auto q = immersed(grid0,tets0,u,x,face,v,7,1.3,rf,rs,
        [&](int i,int j,double s){Jv[i][j]+=s;},
        [&](int i,int j,double s){Jx[i][j]+=s;},subdivisions,mixed?&normal:nullptr);
    require(rf[3]!=Vec{} && rf[4]!=Vec{},"missing one of two active hosts");
    Vec force{},moment{};
    double work=0;
    auto check=[&](const Points& xyz, const Points& vel, const Points& f) {
        for (std::size_t i=0; i<f.size(); ++i)
            for (int k=0; k<3; ++k) {
                const int a=(k+1)%3, b=(k+2)%3;
                force[k] += f[i][k];
                moment[k] += xyz[i][a]*f[i][b]-xyz[i][b]*f[i][a];
                work += vel[i][k]*f[i][k];
            }
    };
    check(grid0,u,rf);
    check(x,v,rs);
    for (int k=0; k<3; ++k)
        require(std::abs(force[k])+std::abs(moment[k])<1.e-14,"net force or moment");
    require(std::abs(work-q.power-q.constraint_power)<1.e-14 && q.power>0,"discrete interface power");
    double defect_work=0;
    for(std::size_t i=0;i<lambda.size();++i) defect_work+=lambda[i]*residual[i];
    require(std::abs(q.constraint_power-defect_work-q.moment_power)<1.e-14,"constraint work");
    if(linear) require(std::abs(q.moment_power-compliance*q.area*
        (lambda[1]*lambda[1]+lambda[2]*lambda[2]))<1.e-14,"linear mode dissipation");
    if (mixed) require(std::abs(residual[0]-q.flux)<1.e-14,"flux residual");

    // Central differences against every Cartesian basis direction. The
    // perturbed triangle still crosses the interior facet transversally.
    // Every sample recomputes the moving intersection from scratch.
    for (bool geometry : {false,true}) {
        const auto& J = geometry ? Jx : Jv;
        double diff=0, scale=0;
        for (int j=0; j<(geometry?24:n); ++j) {
            auto sample=[&](double delta) {
                auto g=grid0, w=u, p=x, z=v;
                auto l=lambda;
                std::vector<double> r(l.size());
                const IBMultiplier multiplier{l,r,groups,linear,compliance};
                const int node=j/3;
                if (j>=24) l[j-24]+=delta;
                else if (node<5) (geometry ? g : w)[node][j%3] += delta;
                else (geometry ? p : z)[node-5][j%3] += delta;
                Points f(g.size()), s(p.size());
                immersed(g,tets0,w,p,face,z,7,1.3,f,s,{},{},subdivisions,mixed?&multiplier:nullptr);
                f.insert(f.end(),s.begin(),s.end());
                if (mixed) f.push_back({r[0],linear?r[1]:0.,linear?r[2]:0.});
                return f;
            };
            constexpr double h=1.e-6;
            const auto a=sample(h), b=sample(-h);
            for (int i=0; i<n; ++i) {
                const double d=(a[i/3][i%3]-b[i/3][i%3])/(2*h);
                scale=std::max(scale,std::abs(d));
                diff=std::max(diff,std::abs(d-J[i][j]));
                if (!geometry) require(std::abs(J[i][j]-J[j][i])<1.e-14,"velocity symmetry");
            }
        }
        std::cout<<(subdivisions==0?"cut ":"")<<(linear?"linear ":(mixed?"mixed ":""))
                 <<(geometry ? "IB geometry" : "IB velocity")
                 <<" tangent relative "<<diff/scale<<'\n';
        require(diff<1.e-8*scale,"immersed tangent inconsistent");
    }
}

void invalid_geometry() {
    auto check=[](Points grid,Points p,int subdivisions=1) {
        Points rf(grid.size()),rs(p.size());
        try {
            immersed(grid,tets0,grid,p,face,p,1,0,rf,rs,{},{},subdivisions);
        } catch (const std::domain_error&) {
            return true;
        }
        return false;
    };
    auto grid=grid0;
    grid[3]=grid[0];
    require(check(grid,plate),"collapsed fluid cell accepted");
    auto p=plate;
    p[2]=p[1];
    require(check(grid0,p),"collapsed shell accepted");
    p=plate;
    p[2][1]=3;
    require(check(grid0,p),"unlocated point was silently skipped");
    // A corner protrudes even though all three ordinary quadrature points
    // are inside. Serial clipping must explicitly check area coverage.
    p=plate;
    p[0][0]=-.01;
    require(check(grid0,p,0),"partially covered cut face accepted");
}

} // namespace

int main() {
    try {
        fixed_and_moving();
        cancelling_flux();
        affine_slip();
        almost_coplanar();
        cut_integrals();
        coplanar_cut();
        for (int subdivisions:{2,0}) {
            variation(false,subdivisions);
            variation(true,subdivisions);
            variation(true,subdivisions,true,.013);
            variation(true,subdivisions,true,0.);
        }
        invalid_geometry();
        return 0;
    } catch (const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
