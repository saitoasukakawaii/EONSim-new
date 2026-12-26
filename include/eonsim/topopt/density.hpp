#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace eonsim::topopt {

enum class Region { Design, Solid, Void };

struct Cell {
    std::array<double, 3> center;
    double volume;
    Region region = Region::Design;
};

/// Stiffness relative to the solid material. The void modulus stays positive.
struct Simp {
    double penalty = 3.0;
    double minimum = 1e-6;

    double scale(double rho) const;
    double derivative(double rho) const;
};

/// A positive radius (mesh length units) averages only design cells,
/// with weights V_j max(0,1-|c_i-c_j|/radius). Zero radius is the identity
/// on design cells. Solid and void rows are constant, independent of x.
class DensityFilter {
public:
    /// Cells are ordered owned first, followed by the complete radius halo.
    /// Omit owned for serial meshes. Empty and all-passive ranks are valid.
    DensityFilter(const std::vector<Cell>& cells, double radius, std::size_t owned = SIZE_MAX);

    /// Input contains synchronized owned and halo densities. Output is owned.
    std::vector<double> physical(const std::vector<double>& design) const;

    /// Apply the transpose of the normalized filter Jacobian to owned
    /// sensitivities. Sum halo contributions back to their owners afterwards.
    std::vector<double> pullback(const std::vector<double>& physical_gradient) const;

private:
    struct Entry {
        std::size_t column;
        double weight;
    };

    std::size_t columns_;
    std::vector<std::size_t> active_;
    std::vector<double> fixed_;
    std::vector<std::size_t> offsets_;
    std::vector<Entry> entries_;
};

/// Optimality-criteria step with a binding physical volume constraint.
/// All fields except cells are owned-only. Pass the assembled non-positive
/// compliance gradient and the gradient of the total volume fraction, both
/// with respect to design. free_target excludes the fixed solid fraction.
/// sum and maximum perform global scalar reductions (identity in serial).
std::vector<double> oc_update(const std::vector<Cell>& cells,
                              const std::vector<double>& design,
                              const std::vector<double>& gradient,
                              const std::vector<double>& volume_gradient,
                              double free_target, double move_limit,
                              const std::function<double(double)>& sum,
                              const std::function<double(double)>& maximum);

} // namespace eonsim::topopt
