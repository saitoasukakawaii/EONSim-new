#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>

namespace eonsim::fsi_mg_detail {
// Setup only. H is a symmetric patch, V spans the nullspace of the
// restricted moments, G includes off-patch gradient contributions.
// Return -V (V^T H V)^(-1) V^T G. All arrays are row-major.
inline std::vector<double> patch_energy_delta(
    std::size_t n, std::size_t k, std::size_t m,
    const std::vector<double>& h, const std::vector<double>& v,
    const std::vector<double>& g) {
    if (!n || !m || k>n || h.size()/n!=n || h.size()%n ||
        v.size()/n!=k || v.size()%n || g.size()/n!=m || g.size()%n)
        throw std::invalid_argument("Invalid patch dimensions");
    for (auto p : {&h,&v,&g})
        for (double x : *p)
            if (!std::isfinite(x)) throw std::domain_error("Nonfinite input");
    std::vector<double> d(g.size()), hv(v.size()), l(k*k), r(k*m);
    for (std::size_t i=0;i<n;++i)
        for (std::size_t j=0;j<n;++j) {
            if (h[i*n+j]!=h[j*n+i]) throw std::invalid_argument("Asymmetric energy");
            for (std::size_t a=0;a<k;++a) hv[i*k+a]+=h[i*n+j]*v[j*k+a];
        }
    for (std::size_t a=0;a<k;++a) {
        for (std::size_t b=0;b<=a;++b) {
            double t=0;
            for (std::size_t i=0;i<n;++i) t+=v[i*k+a]*hv[i*k+b];
            for (std::size_t j=0;j<b;++j) t-=l[a*k+j]*l[b*k+j];
            if (!std::isfinite(t) || (a==b && !(t>0)))
                throw std::domain_error("Invalid reduced Cholesky pivot");
            l[a*k+b]=a==b ? std::sqrt(t) : t/l[b*k+b];
        }
        for (std::size_t c=0;c<m;++c) {
            double t=0;
            for (std::size_t i=0;i<n;++i) t-=v[i*k+a]*g[i*m+c];
            for (std::size_t j=0;j<a;++j) t-=l[a*k+j]*r[j*m+c];
            r[a*m+c]=t/l[a*k+a];
        }
    }
    for (std::size_t a=k;a-- > 0;)
        for (std::size_t c=0;c<m;++c) {
            double t=r[a*m+c];
            for (std::size_t j=a+1;j<k;++j) t-=l[j*k+a]*r[j*m+c];
            r[a*m+c]=t/l[a*k+a];
            for (std::size_t i=0;i<n;++i) d[i*m+c]+=v[i*k+a]*r[a*m+c];
        }
    for (double x : d)
        if (!std::isfinite(x)) throw std::overflow_error("Nonfinite correction");
    return d;
}
} // namespace eonsim::fsi_mg_detail
