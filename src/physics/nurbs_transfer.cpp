#include "nurbs_fsi_detail.hpp"
#include <stdexcept>

namespace eonsim::iga {
namespace {
using Index=std::size_t;
using Vector=std::vector<double>;

// Nonzero support at one Greville abscissa on an open degree 1–3 axis.
struct Stencil {
    Index first;
    int count=1;
    std::array<long double,4> basis{1.};

    Stencil(const Vector& t,int p,Index row):first(row) {
        // Endpoints, C0 knots and every linear row are interpolatory.
        if(t[row+1]==t[row+p]) return;
        // For p=2,3 center at the penultimate knot of the average. The
        // middle term for cubic bases vanishes, including exact knot hits.
        const long double origin=t[row+p-1];
        const long double x=((t[row+1]-origin)+(t[row+p]-origin))/p;
        Index span=row+1;
        while(span<row+p && t[span+1]-origin<=x) ++span;
        first=span-p;
        count=p+1;
        for(int r=1;r<=p;++r) {
            long double carry=0;
            for(int j=0;j<r;++j) {
                const auto lo=span+1+j-r,hi=span+1+j;
                const auto b=basis[j]/(static_cast<long double>(t[hi])-t[lo]);
                basis[j]=carry+(t[hi]-origin-x)*b;
                carry=(x-(t[lo]-origin))*b;
            }
            basis[r]=carry;
        }
    }
};

struct Collocation {
    std::array<std::vector<Stencil>,3> axes;
    const Vector& weights;

    template<bool fluid>
    explicit Collocation(const detail::Volume<fluid>& v):weights(v.weights) {
        for(int d=0;d<3;++d) {
            axes[d].reserve(v.shape[d]);
            for(Index i=0;i<v.shape[d];++i) axes[d].emplace_back(v.knots[d],v.degree[d],i);
        }
    }

    template<class Slot>
    void append(GrevilleTransfer& out,Index begin,Index end,Index keep,int components,
                Slot slot,double dt=0.) const {
        const Index nu=axes[0].size(),nv=axes[1].size();
        for(Index a=begin;a<end;++a) {
            const auto& u=axes[0][a%nu];
            const auto& v=axes[1][(a/nu)%nv];
            const auto& w=axes[2][a/(nu*nv)];
            // In u-fast order the reduced slot maps are strictly increasing,
            // even across the solid's first layer of shared fluid velocities.
            Index ids[64],n=0;
            long double basis[64],scale=0;
            for(int k=0;k<w.count;++k) for(int j=0;j<v.count;++j) for(int i=0;i<u.count;++i) {
                const auto b=u.basis[i]*v.basis[j]*w.basis[k];
                if(b==0.) continue;
                const auto id=u.first+i+nu*(v.first+j+nv*(w.first+k));
                ids[n]=id;
                basis[n++]=b;
                scale=std::max(scale,static_cast<long double>(weights[id]));
            }
            long double den=0;
            for(Index i=0;i<n;++i) {
                basis[i]*=weights[ids[i]]/scale;
                den+=basis[i];
            }
            if(!(den>0.) || !std::isfinite(den)) throw std::invalid_argument("Invalid Greville denominator");
            // Normalize before restriction. Trial mesh rows may lift shared
            // velocity columns, which precede all interior mesh columns.
            const auto split=static_cast<Index>(std::lower_bound(ids,ids+n,keep)-ids);
            for(int c=0;c<components;++c) {
                auto add=[&](Index i,Index column,double factor) {
                    const double value=static_cast<double>(basis[i]/den)*factor;
                    if(!(value>0.)) throw std::invalid_argument("Invalid Greville transfer coefficient");
                    out.graph.columns.push_back(column+c);
                    out.values.push_back(value);
                };
                if(dt>0.) for(Index i=split;i<n;++i) add(i,4*ids[i],dt);
                for(Index i=0;i<split;++i) add(i,slot(ids[i]),1.);
                out.graph.offsets.push_back(out.values.size());
            }
        }
    }
};
} // namespace

GrevilleTransfer FsiPatch::greville_transfer(double dt) const {
    if(!std::isfinite(dt) || dt<0.) throw std::invalid_argument("Invalid Greville lift time step");
    const auto& g=*pair_;
    GrevilleTransfer out;
    out.graph.offsets.reserve(g.n+1);
    out.graph.offsets.push_back(0);
    const Collocation fluid(g.fluid),solid(g.solid);
    fluid.append(out,0,g.nf,g.nf,4,[](Index a){return 4*a;});
    fluid.append(out,0,g.inner,g.inner,3,[&](Index a){return g.mesh(a);},dt);
    solid.append(out,g.nt,g.ns,g.ns,3,[&](Index b){return g.velocity(b);});
    return out;
}
} // namespace eonsim::iga
