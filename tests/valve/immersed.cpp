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
}

void variation() {
    // Nonuniform velocities and a sloped triangle spanning two hosts.
    const Points x{{.11,.12,.18},{.46,.15,-.27},{.16,.52,.053}};
    const Points u{{.6,.1,.5},{.2,.3,-.1},{.2,-.3,.1},{.7,.4,-.3},{.6,.2,.1}};
    const Points v{{.2,.1,.8},{.1,-.5,.3},{.5,-.7,.2}};
    constexpr int n=24;
    double Jv[n][n]{}, Jx[n][n]{};
    Points rf(grid0.size()), rs(x.size());
    const auto q = immersed(grid0,tets0,u,x,face,v,7,1.3,rf,rs,
        [&](int i,int j,double s){Jv[i][j]+=s;},
        [&](int i,int j,double s){Jx[i][j]+=s;},2);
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
    require(std::abs(work-q.power)<1.e-14 && work>0,"discrete interface power");

    // Central differences against every Cartesian basis direction. The
    // perturbations stay within the original host on either side of z=0.
    for (bool geometry : {false,true}) {
        const auto& J = geometry ? Jx : Jv;
        double diff=0, scale=0;
        for (int j=0; j<n; ++j) {
            auto sample=[&](double delta) {
                auto g=grid0, w=u, p=x, z=v;
                const int node=j/3;
                if (node<5) (geometry ? g : w)[node][j%3] += delta;
                else (geometry ? p : z)[node-5][j%3] += delta;
                Points f(g.size()), s(p.size());
                immersed(g,tets0,w,p,face,z,7,1.3,f,s,{},{},2);
                f.insert(f.end(),s.begin(),s.end());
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
        std::cout<<(geometry ? "IB geometry" : "IB velocity")<<" tangent relative "<<diff/scale<<'\n';
        require(diff<1.e-8*scale,"immersed tangent inconsistent");
    }
}

void invalid_geometry() {
    auto check=[](Points grid,Points p) {
        Points rf(grid.size()),rs(p.size());
        try {
            immersed(grid,tets0,grid,p,face,p,1,0,rf,rs);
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
}

} // namespace

int main() {
    try {
        fixed_and_moving();
        cancelling_flux();
        variation();
        invalid_geometry();
        return 0;
    } catch (const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
