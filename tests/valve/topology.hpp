#pragma once

#include "eonsim/valve/model.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

namespace eonsim::valve {

// A positive determinant per Tet4 alone misses overlaps if each inverted
// cell was independently reoriented. Rebuild adjacency from node IDs and
// test the side occupied by both cells incident on every shared facet.
inline void check_topology() {
    using Edge=std::array<int,2>;
    struct Face {
        int fluid=0, wall=0;
        double side=0;
    };
    for (int n=6;n<=36;n+=3) {
        Parameters p;
        p.model=Case::root;
        p.sectors=n;
        const auto m=anatomy(p);
        const auto check=[n](bool ok,const char* why) {
            if (!ok) throw std::runtime_error("root sectors="+std::to_string(n)+": "+why);
        };
        constexpr int layers=6;
        check(m.nf==layers*(2*n+1) && int(m.grid.size())==m.nf+layers*n,"node count");
        check(int(m.fluid.size())==9*n*(layers-1) && int(m.wall.size())==6*n*(layers-1),
              "cell count");
        const auto det=[&](const Tri& f,int other) {
            Vec a{},b{},c{};
            for (int i=0;i<3;++i) {
                a[i]=m.grid[f[1]][i]-m.grid[f[0]][i];
                b[i]=m.grid[f[2]][i]-m.grid[f[0]][i];
                c[i]=m.grid[other][i]-m.grid[f[0]][i];
            }
            return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])
                  +a[2]*(b[0]*c[1]-b[1]*c[0]);
        };
        std::map<Tri,Face> faces;
        for (const Tets* cells : {&m.fluid,&m.wall}) for (const auto& t : *cells) {
            const bool fluid=cells==&m.fluid;
            for (int i : t) {
                check(i>=0 && i<int(m.grid.size()),"invalid index");
                check(fluid ? i<m.nf : m.boundary(i),"wrong cell region");
            }
            check(det({t[0],t[1],t[2]},t[3])>0,"nonpositive cell");
            for (int i=0;i<4;++i) {
                Tri f{t[(i+1)%4],t[(i+2)%4],t[(i+3)%4]};
                std::sort(f.begin(),f.end());
                auto& count=faces[f];
                const double side=det(f,t[i]);
                if (count.fluid+count.wall)
                    check(count.side*side<0,"tetrahedra overlap across a shared face");
                count.side=side;
                ++(fluid ? count.fluid : count.wall);
                check(count.fluid+count.wall<=2,"nonmanifold face");
            }
        }
        int interface=0, exterior=0, lower[2]{}, upper[2]{};
        std::map<Edge,int> interface_edges, skin_edges;
        const auto record=[](std::map<Edge,int>& counts,const Tri& f) {
            ++counts[{f[0],f[1]}];
            ++counts[{f[1],f[2]}];
            ++counts[{f[0],f[2]}];
        };
        for (const auto& [f,c] : faces) {
            if (c.fluid+c.wall==1) {
                record(skin_edges,f);
                if (m.end(f[0]) && m.end(f[1]) && m.end(f[2])) {
                    const double z=m.grid[f[0]][2];
                    check(z==m.grid[f[1]][2] && z==m.grid[f[2]][2],"nonplanar end");
                    ++(z<0 ? lower : upper)[c.wall];
                } else {
                    check(c.wall==1 && f[0]>=m.nf,"unmatched internal facet");
                    ++exterior;
                }
            } else if (c.wall==1 && c.fluid==1) {
                for (int i : f) check(i<m.nf && m.boundary(i),"misplaced interface");
                record(interface_edges,f);
                ++interface;
            }
        }
        for (const int* end : {lower,upper})
            check(end[0]==3*n && end[1]==2*n,"incomplete end cap");
        check(interface==2*n*(layers-1) && exterior==interface,"missing side faces");
        for (const auto& entry : skin_edges) check(entry.second==2,"open boundary");
        for (const auto& [e,count] : interface_edges)
            check(count==(m.end(e[0]) && m.end(e[1]) ? 1 : 2),"open fluid-wall seam");
        check(m.seam.size()==m.leaf.size(),"missing attachment data");
        int anchors=0;
        for (size_t i=0;i<m.seam.size();++i) {
            const auto& a=m.seam[i];
            if (a.left<0) continue;
            ++anchors;
            const Edge e{std::min(a.left,a.right),std::max(a.left,a.right)};
            check(interface_edges.count(e) && a.fraction>=0 && a.fraction<=1,
                  "invalid attachment edge");
            for (int j=0;j<3;++j) {
                const double x=(1-a.fraction)*m.grid[a.left][j]+a.fraction*m.grid[a.right][j];
                check(std::abs(x-m.leaf[i][j])<1.e-13,"detached leaflet");
            }
        }
        check(anchors==n+3,"incomplete leaflet attachment");
    }
}

} // namespace eonsim::valve
