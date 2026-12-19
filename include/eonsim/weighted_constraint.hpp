#pragma once
/** @file Small affine trace constraints shared by fixed scalar/elastic and moving FSI.
 * Weights act on primal values and transpose on integrated nodal dual forces.
 * No surface lumping or second quadrature weight belongs in the transpose.
 */
#include <array>
#include <cstddef>
#include <vector>
namespace eonsim {
template<class Index> struct WeightedEntry { Index column=-1,local=-1;double weight=0; };
template<class Index> struct WeightedConstraint {
    std::array<WeightedEntry<Index>,3> terms{};
    unsigned char count=0;
    double lifting=0;
    double value(const std::vector<double>& q) const {
        double v=lifting;for(unsigned char a=0;a<count;++a)v+=terms[a].weight*q.at(terms[a].local);return v;
    }
    bool needs_ghost(Index owned) const {
        for(unsigned char a=0;a<count;++a)if(terms[a].local>=owned)return true;
        return false;
    }
    template<class F> void each(F&& f) const {for(unsigned char a=0;a<count;++a)f(terms[a]);}
};
}
