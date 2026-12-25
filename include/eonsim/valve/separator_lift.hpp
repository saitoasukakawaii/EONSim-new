#pragma once

#include "eonsim/tet4.hpp"

#include <cmath>
#include <stdexcept>

namespace eonsim::valve {

/// Fluid column for a single constant normal multiplier on a complete
/// separator in Tet4 Stokes flow (fixed or prescribed moving surface).
/// H is the indicator of the positive side of the oriented separator.
/// Reclassify nodes on every trial. Use a consistent side for nodes on it.
/// Assume H-I_h H vanishes on open boundaries and zero normal velocity
/// tests on the rest. An open leaflet or an unclosed gap has no such H.
///
/// With p = p_h - lambda*(H-I_h H), integrate the enrichment by parts.
/// Its distributional gradient -lambda*n*delta cancels the fluid IB term.
/// The remaining regular gradient lambda*grad(I_h H) acts on the momentum
/// tests and on tau*grad(q) in PSPG. Replace only the fluid/lambda column
/// of immersed() by this column, retaining the surface constraint row
/// and the full reaction on the plate. tau is the same fixed per-cell
/// PSPG coefficient used for p_h. The output uses Tet4Flow local ordering.
inline Tet4Flow::State<double> separator_lift(const Tet4Geometry& cell,
                                             const Tet4Topology::Nodal<bool>& positive,
                                             double tau) {
    if (!(cell.volume>0 && tau>=0) || !std::isfinite(cell.volume) || !std::isfinite(tau))
        throw std::invalid_argument("separator lift: invalid volume or PSPG coefficient");
    Tet4Flow::State<double> column{};
    // Form differences to give exact zero on completely uncut cells.
    Point grad{};
    for (int a=1;a<4;++a) for (int k=0;k<3;++k)
        grad[k]+=(int(positive[a])-int(positive[0]))*cell.gradients[a][k];
    for (int a=0;a<4;++a) for (int k=0;k<3;++k) {
        column[Tet4Flow::dof(a,k)]=cell.volume*Tet4Topology::mean_weight*grad[k];
        column[Tet4Flow::dof(a,3)]+=cell.volume*tau*cell.gradients[a][k]*grad[k];
    }
    return column;
}

} // namespace eonsim::valve
