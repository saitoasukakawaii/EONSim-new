#pragma once
/** @file @brief Conservative orientation check on entire rational knot spans. */
#include "eonsim/nurbs.hpp"

namespace eonsim::iga {

/// Certify a positive local Jacobian everywhere on every closed knot span.
/// This does not rule out global self-intersections. Requires IEEE round-to-
/// nearest arithmetic without fast-math. False includes inconclusive bounds.
class Orientation {
public:
    /// Validate and copy the reference patch. A nonpositive or uncertifiable
    /// reference map throws std::invalid_argument.
    explicit Orientation(const Patch& patch);

    /// Displacements have patch.control order and units. A size mismatch,
    /// nonfinite trial, or unresolved subdivision returns false.
    bool positive(const std::vector<std::array<double,3>>& displacement) const;

private:
    struct Extraction {
        std::size_t first;
        bool identity=true;
        // Bounds on the univariate Bezier extraction coefficients.
        std::array<std::array<double,4>,4> lower{},upper{};
    };
    std::array<std::vector<Extraction>,3> spans_;
    std::array<int,3> degree_;
    std::array<std::size_t,3> shape_;
    std::vector<std::array<double,3>> control_;
    std::vector<double> weights_;
};

} // namespace eonsim::iga
