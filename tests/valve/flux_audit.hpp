#pragma once

#include "eonsim/valve/types.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace eonsim::valve {

struct FluxAudit {
    double area=0, flux=0, abs_flux=0, face_abs_flux=0;
    double max_coverage_error=0;
    double max_linear_moment=0; // max |integral_T B_i (u-v).n dA| over Tri3 faces and local vertices
    int pieces=0;
    std::vector<double> face_flux;
};

namespace clip_detail {
using Real=long double;
using V=std::array<Real,3>;
using Polygon=std::vector<V>;
using Bary=std::array<Real,4>;

inline V extend(const Vec& a) { return {a[0],a[1],a[2]}; }
inline V sub(const V& a,const V& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
inline V cross(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline Real dot(const V& a,const V& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline Real norm(const V& a) {return std::sqrt(dot(a,a));}
inline V unit(const V& a,Real length) {
    if (!(length>0 && std::isfinite(length))) throw std::domain_error("flux audit: invalid geometry");
    return {a[0]/length,a[1]/length,a[2]/length};
}

// Clip a polygon of Tri3 barycentric coordinates by the affine inequality
// dot(p,f)>=0. f holds the function values at the original triangle nodes.
inline Polygon clip(const Polygon& polygon,const V& f) {
    if (polygon.empty()) return {};
    Polygon out;
    out.reserve(polygon.size()+1);
    V a=polygon.back();
    Real fa=dot(a,f);
    for (const V& b:polygon) {
        const Real fb=dot(b,f);
        if ((fa<0 && fb>0) || (fa>0 && fb<0)) {
            const Real t=fa/(fa-fb);
            V v{};
            for (int k=0;k<3;++k) v[k]=(1-t)*a[k]+t*b[k];
            out.push_back(v);
        }
        if (fb>=0) out.push_back(b);
        a=b; fa=fb;
    }
    return out;
}

// Return the area and first moment divided by the original triangle area.
inline std::pair<Real,Real> integrate(const Polygon& p,const V& f,V* linear=nullptr) {
    Real area=0,moment=0;
    for (std::size_t j=2;j<p.size();++j) {
        const V a=sub(p[j-1],p[0]),b=sub(p[j],p[0]);
        const Real fraction=std::abs(a[1]*b[2]-a[2]*b[1]);
        area+=fraction;
        const Real f0=dot(p[0],f), f1=dot(p[j-1],f), f2=dot(p[j],f);
        const Real sum=f0+f1+f2;
        moment+=fraction*sum/3;
        // Exact product integral using the subtriangle P1 mass matrix
        // A/12 (I + 11^T). The p coordinates retain the parent Tri3 basis.
        if (linear) for (int i=0;i<3;++i)
            (*linear)[i]+=fraction*(p[0][i]*(sum+f0)+p[j-1][i]*(sum+f1)+p[j][i]*(sum+f2))/12;
    }
    return {area,moment};
}

struct Cell {
    Tet t;
    V o;
    std::array<V,3> g;
    bool owns[4]={true,true,true,true};

    Cell(const Points& grid,const Tet& tet):t(tet),o(extend(grid.at(t[0]))) {
        V e[3];
        for (int k=0;k<3;++k) e[k]=sub(extend(grid.at(t[k+1])),o);
        const Real det=dot(e[0],cross(e[1],e[2]));
        if (std::abs(det)<=64*std::numeric_limits<Real>::epsilon()*norm(e[0])*norm(e[1])*norm(e[2]))
            throw std::domain_error("flux audit: degenerate Tet4");
        for (int k=0;k<3;++k) {
            V normal=cross(e[(k+1)%3],e[(k+2)%3]);
            for (int l=0;l<3;++l) g[k][l]=normal[l]/det;
        }
    }
    Bary bary(const Vec& x) const {
        const V d=sub(extend(x),o);
        Bary h{1,0,0,0};
        for (int k=0;k<3;++k) h[0]-=(h[k+1]=dot(d,g[k]));
        return h;
    }
};
} // namespace clip_detail

/// Independent postprocessing on complete, conforming current Tet4 and Tri3
/// meshes. Integrate the instantaneous P1 relative normal velocity per Tri3,
/// intersecting each triangle with the four barycentric half spaces of each
/// Tet4. Split again at the zero set to integrate its absolute value exactly
/// up to roundoff. No effects on assembled residuals or linearization.
/// Face normals follow input winding. No finite thickness or gap flow.
inline FluxAudit audit_flux(const Points& grid,const Tets& tets,const Points& u,
                            const Points& x,const Faces& faces,const Points& v) {
    using namespace clip_detail;
    if (grid.size()!=u.size() || x.size()!=v.size())
        throw std::invalid_argument("flux audit: unmatched positions and velocities");
    std::vector<Cell> cells;
    std::map<Tri,int> incidence;
    for (const auto& t:tets) {
        cells.emplace_back(grid,t);
        for (int j=0;j<4;++j) {
            Tri key{t[(j+1)%4],t[(j+2)%4],t[(j+3)%4]};
            std::sort(key.begin(),key.end());
            const int count=++incidence[key];
            if (count>2) throw std::domain_error("flux audit: nonmanifold volume");
            cells.back().owns[j]=(count==1);
        }
    }
    FluxAudit result;
    for (const auto& tri:faces) {
        auto X=[&](int i) {return extend(x.at(tri[i]));};
        const V normal=cross(sub(X(1),X(0)),sub(X(2),X(0)));
        const Real area=.5L*norm(normal);
        const V n=unit(normal,2*area);
        Real area_fraction=0,flux=0,absolute=0;
        V linear{};
        for (const auto& cell:cells) {
            Bary h[3];
            for (int j=0;j<3;++j) h[j]=cell.bary(x[tri[j]]);
            V side[4]{};
            bool outside=false;
            for (int k=0;k<4;++k) {
                Real scale=1;
                for (int j=0;j<3;++j) scale=std::max(scale,std::abs(h[j][k]));
                for (int j=0;j<3;++j)
                    if (std::abs(h[j][k])>128*std::numeric_limits<Real>::epsilon()*scale)
                        side[k][j]=h[j][k];
                const auto bounds=std::minmax_element(side[k].begin(),side[k].end());
                // Lower-dimensional intersections carry no area. When the
                // entire Tri3 is coplanar, keep only the first adjacent Tet4.
                if (*bounds.second<=0 && (*bounds.first<0 || !cell.owns[k])) {
                    outside=true;
                    break;
                }
            }
            if (outside) continue;
            Polygon p{{1,0,0},{0,1,0},{0,0,1}};
            for (const auto& f:side) p=clip(p,f);
            if (p.size()<3) continue;
            V slip{};
            for (int j=0;j<3;++j) for (int k=0;k<4;++k) {
                const V rel=sub(extend(u[cell.t[k]]),extend(v[tri[j]]));
                slip[j]+=h[j][k]*dot(rel,n);
            }
            const auto part=integrate(p,slip,&linear);
            if (!(part.first>0)) continue;
            const V reverse{-slip[0],-slip[1],-slip[2]};
            const Real pos=integrate(clip(p,slip),slip).second;
            const Real neg=integrate(clip(p,reverse),reverse).second;
            if (std::abs(pos-neg-part.second)>1.e-13L*(1+std::abs(pos)+std::abs(neg)))
                throw std::logic_error("flux audit: inconsistent split moments");
            ++result.pieces;
            area_fraction+=part.first;
            flux+=area*part.second;
            absolute+=area*(pos+neg);
        }
        const double error=static_cast<double>(std::abs(area_fraction-1));
        if (!(error<1.e-9 && std::isfinite(flux) && std::isfinite(absolute)))
            throw std::domain_error("flux audit: incomplete or overlapping coverage, or bad velocities");
        // Sum all cut contributions on this face before taking magnitudes.
        const Real check=area*(linear[0]+linear[1]+linear[2])-flux;
        if (!(std::abs(check)<=1.e-13L*(1+absolute)))
            throw std::logic_error("flux audit: linear moments do not sum to face flux");
        for (Real m:linear)
            result.max_linear_moment=std::max(result.max_linear_moment,static_cast<double>(area*std::abs(m)));
        result.max_coverage_error=std::max(result.max_coverage_error,error);
        result.area+=static_cast<double>(area);
        result.flux+=static_cast<double>(flux);
        result.abs_flux+=static_cast<double>(absolute);
        result.face_abs_flux+=static_cast<double>(std::abs(flux));
        result.face_flux.push_back(static_cast<double>(flux));
    }
    return result;
}
} // namespace eonsim::valve
