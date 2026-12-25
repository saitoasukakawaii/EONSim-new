#include "eonsim/valve/solve.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim::valve {

// This is a diagnostic control surface in the generated zero-thickness
// geometry. It carries neither traction nor a no-slip constraint. Follow
// the same orientation as the leaflets, positive from inlet to outlet.
GapFlux gap_flux(const Anatomy& m,const State& s,int resolution,std::vector<double>* coverage) {
    if(resolution<1 || resolution>32) throw std::invalid_argument("invalid gap resolution");
    const int count=int(m.tips.size());
    if(count!=2 && count!=3) throw std::invalid_argument("gap flux requires multiple leaflets");
    const int width=int(m.faces.size())/(3*count);
    const int stride=2*(width+1)+1;
    if(width<2 || int(m.faces.size())!=count*3*width ||
       int(m.leaf.size())!=stride*count || s.x.size()!=m.leaf.size() || s.v.size()!=s.x.size() ||
       m.seam.size()!=s.x.size() || s.velocity.size()!=m.grid.size() ||
       s.displacement.size()!=m.grid.size() || m.nf<=0 || std::size_t(m.nf)>m.grid.size())
        throw std::invalid_argument("gap flux requires generated two- or three-leaflet geometry");

    Points grid(m.grid.begin(),m.grid.begin()+m.nf);
    for(int i=0;i<m.nf;++i) for(int c=0;c<3;++c) grid[i][c]+=s.displacement[i][c];
    Points u(s.velocity.begin(),s.velocity.begin()+m.nf),x=s.x,v=s.v;
    Faces outer,alternate;
    // The same bilinear coefficients transport patch positions and
    // velocities. Refine the patch independently of the fluid and shell.
    const int N=resolution;
    auto strip=[&](int a,int b,int c,int d) {
        const int first=int(x.size());
        for(int j=0;j<=N;++j) for(int i=0;i<=N;++i) {
            const double r=double(i)/N,t=double(j)/N;
            auto interpolate=[&](Points& y) {
                Vec p{};
                for(int k=0;k<3;++k)
                    p[k]=(1-t)*((1-r)*y[a][k]+r*y[b][k])+t*((1-r)*y[d][k]+r*y[c][k]);
                y.push_back(p);
            };
            interpolate(x);
            interpolate(v);
        }
        for(int j=0;j<N;++j) for(int i=0;i<N;++i) {
            const int l=first+j*(N+1)+i, h=l+N+1;
            outer.push_back({l,l+1,h+1});
            outer.push_back({l,h+1,h});
            alternate.push_back({l,l+1,h});
            alternate.push_back({l+1,h+1,h});
        }
    };
    for(int j=0;j<count;++j) {
        const int next=(j+1)%count;
        const int a=j*stride+width,b=next*stride;
        const int c=a+width+1,d=b+width+1;
        const int t=m.tips[j],z=m.tips[next];
        const int anchor=m.seam[a].left;
        if(anchor<0 || anchor>=m.nf || anchor!=m.seam[b].left ||
           t!=c+1 || z!=(next+1)*stride-1)
            throw std::invalid_argument("gap flux: inconsistent seam topology");
        // The commissure follows the shared material corner on the wall.
        // Adjacent free sides each contain two segments (base, mid, tip).
        const int w=int(x.size());
        x.push_back(grid[anchor]);
        v.push_back(m.wall.empty()?Vec{}:u[anchor]);
        outer.push_back({a,w,b});
        alternate.push_back({a,w,b});
        strip(a,b,d,c);
        strip(c,d,z,t);
    }

    if(coverage) coverage->clear();
    auto measure=[&](const Faces& surface) {
        Points rf(u.size()),rs(x.size());
        const std::vector<unsigned char> local;
        const auto q=immersed(grid,m.fluid,u,x,surface,v,0.,0.,rf,rs,{},{},0,
                              nullptr,coverage?&local:nullptr);
        if(coverage) coverage->insert(coverage->end(),q.coverage.begin(),q.coverage.end());
        if(!std::isfinite(q.flux) || !std::isfinite(q.abs_flux) || !std::isfinite(q.area))
            throw std::domain_error("gap flux: nonfinite integral");
        return SurfaceFlow{q.area,q.flux,q.abs_flux};
    };
    GapFlux result;
    // Average both triangulations of each ruled patch. A single diagonal
    // can bias the signed flux when opposing flows nearly cancel.
    const auto q=measure(outer),r=measure(alternate);
    result.outer={.5*(q.area+r.area),.5*(q.net+r.net),.5*(q.absolute+r.absolute)};
    // With two leaflets the two strips already share the tip-to-tip edge.
    if(count==3) result.center=measure({{m.tips[0],m.tips[1],m.tips[2]}});
    return result;
}

} // namespace eonsim::valve
