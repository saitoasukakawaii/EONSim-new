#include "eonsim/valve/model.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eonsim::valve {
namespace {
constexpr double pi=3.14159265358979323846;
constexpr double levels[]={-1.25,-.45,0.,.62,1.25,2.};
constexpr int layers=sizeof(levels)/sizeof(double);
Vec mix(const Vec& a,const Vec& b,double f) {
    Vec c{};
    for(int d=0;d<3;++d) c[d]=(1-f)*a[d]+f*b[d];
    return c;
}
int append_tet(const Points& grid,Tets& cells,Tet t) {
    Vec a{},b{},c{};
    for(int k=0;k<3;++k) {
        a[k]=grid[t[1]][k]-grid[t[0]][k];
        b[k]=grid[t[2]][k]-grid[t[0]][k];
        c[k]=grid[t[3]][k]-grid[t[0]][k];
    }
    const double det=a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])
                    +a[2]*(b[0]*c[1]-b[1]*c[0]);
    if(std::abs(det)<1e-12) throw std::domain_error("collapsed root tet");
    if(det<0) std::swap(t[1],t[2]);
    cells.push_back(t);
    return det<0?-1:1;
}
} // namespace

bool Anatomy::end(int i) const {
    if (!tags.empty()) return tags[i].end;
    const int k=i<nf?i/stride:(i-nf)/(stride-outer);
    return k==0 || k==layers-1;
}
bool Anatomy::boundary(int i) const {
    return tags.empty() ? i>=nf || i%stride>=outer : tags[i].boundary;
}
bool Anatomy::inlet(int i) const {
    return tags.empty() ? i<stride : tags[i].inlet;
}

Anatomy anatomy(const Parameters& p) {
    const int n=p.sectors;
    const bool elastic=p.model==Case::elastic || p.model==Case::root;
    const int count=p.model==Case::double_valve?2:
                  (p.model==Case::triple || p.model==Case::root?3:1);
    const int sectors=count==1?3:count;
    if(n<6 || n>36 || n%sectors || !(p.thickness>0 && p.thickness<.12))
        throw std::invalid_argument("choose 6..36 sectors divisible by leaflet sectors and 0<t<0.12");
    Anatomy m;
    m.stride=2*n+1;
    m.outer=n+1;
    m.nf=layers*m.stride;
    const auto node=[&](int k,int ring,int i){
        return ring==0?k*m.stride:ring==3?m.nf+k*n+i%n:k*m.stride+(ring-1)*n+1+i%n;
    };
    m.grid.resize(m.nf+(elastic?layers*n:0));
    for(int k=0;k<layers;++k) {
        m.grid[node(k,0,0)]={0,0,levels[k]};
        for(int i=0;i<n;++i) {
            const double a=2*pi*i/n;
            // Three sinus bulges above the annulus, smoothly returning to the tube.
            const double bulge=p.model==Case::root && k==3?.19-.10*std::cos(3*a):0.;
            for(int j=1;j<=(elastic?3:2);++j) {
                const double r=j==1?.5:1.+bulge+(j==3?.14:0.);
                m.grid[node(k,j,i)]={r*std::cos(a),r*std::sin(a),levels[k]};
            }
        }
    }
    for(int k=0;k<layers-1;++k) {
        // A common ordering of the lower triangle induces the same diagonals
        // on every shared rectangular side, including fluid/wall interfaces.
        const auto prism=[&](Tets& cells,Tri lo) {
            std::sort(lo.begin(),lo.end());
            const int a=lo[0],b=lo[1],c=lo[2];
            const auto up=[&](int i){return i+(i<m.nf?m.stride:n);};
            const int sign=append_tet(m.grid,cells,{a,b,c,up(c)});
            // Check the unswapped signs. Normalizing each element alone
            // would hide a folded prism containing overlapping tetrahedra.
            if(append_tet(m.grid,cells,{a,b,up(b),up(c)})!=-sign ||
               append_tet(m.grid,cells,{a,up(a),up(b),up(c)})!=sign)
                throw std::domain_error("folded root prism");
        };
        for(int i=0;i<n;++i) {
            prism(m.fluid,{node(k,0,i),node(k,1,i),node(k,1,i+1)});
            for(int j=1;j<=(elastic?2:1);++j) {
                Tets& region=j==1?m.fluid:m.wall;
                int a=node(k,j,i),b=node(k,j,i+1),c=node(k,j+1,i),d=node(k,j+1,i+1);
                // Split wall quads from the lower inner ID to the higher
                // outer ID even across the angular wrap. The opposite
                // diagonal can fold the thin wall at a sinus transition.
                if(j==2 && b<a) {
                    prism(region,{a,c,b});
                    prism(region,{b,c,d});
                } else {
                    prism(region,{a,c,d});
                    prism(region,{a,d,b});
                }
            }
        }
    }
    // Each patch is a fan with a second row. Keep commissures separate:
    // a small cutback on each end prevents initially intersecting midsurfaces.
    const int width=n/sectors;
    for(int id=0;id<count;++id) {
        const double angle=2*pi*(id+.5)/sectors;
        const double gap=1.12*p.thickness;
        // Two neighboring end points straddle the same annular vertex.
        // Require valid interpolation weights and no initial overlap there.
        const double cutback=p.setback*gap/std::sin(2*pi/n);
        if(!(cutback>0. && cutback<1.) || (count>1 && 2*p.setback*gap<p.thickness))
            throw std::invalid_argument("valve: invalid commissure setback");
        const double r=gap/(2*std::sin(pi/sectors));
        Vec tip={r*std::cos(angle),r*std::sin(angle),.52};
        const int first=static_cast<int>(m.leaf.size());
        for(int j=0;j<=width;++j) {
            int i=id*width+j;
            int a=node(2,2,i),b=node(2,2,j==width?i-1:i+1);
            const double f=(j==0 || j==width)?cutback:0;
            m.leaf.push_back(mix(m.grid[a],m.grid[b],f));
            m.seam.push_back({a,b,f});
        }
        const int mid=first+width+1;
        for(int j=0;j<=width;++j) {
            auto x=mix(m.leaf[first+j],tip,.53);
            x[2]-=.055;
            m.leaf.push_back(x);
            m.seam.push_back({});
        }
        const int apex=static_cast<int>(m.leaf.size());
        m.tips.push_back(apex);
        m.leaf.push_back(tip);
        m.seam.push_back({});
        for(int j=0;j<width;++j) {
            m.faces.push_back({first+j,first+j+1,mid+j+1});
            m.faces.push_back({first+j,mid+j+1,mid+j});
            m.faces.push_back({mid+j,mid+j+1,apex});
            m.label.insert(m.label.end(),3,id);
        }
    }
    return m;
}
} // namespace eonsim::valve
