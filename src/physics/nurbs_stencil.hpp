#pragma once
#include <array>
#include <cstddef>
#include <vector>

namespace eonsim::iga::detail::greville {
// Nonzero support at one Greville abscissa on an open degree 1–3 axis.
struct Stencil {
    std::size_t first;
    int count=1;
    std::array<long double,4> basis{1.};

    Stencil(const std::vector<double>& t,int p,std::size_t row):first(row) {
        // Endpoints, C0 knots and every linear row are interpolatory.
        if(t[row+1]==t[row+p]) return;
        // For p=2,3 center at the penultimate knot of the average. The
        // middle term for cubic bases vanishes, including exact knot hits.
        const long double origin=t[row+p-1];
        const long double x=((t[row+1]-origin)+(t[row+p]-origin))/p;
        std::size_t span=row+1;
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
} // namespace eonsim::iga::detail::greville
