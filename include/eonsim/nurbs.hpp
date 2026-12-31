#pragma once
/** @file @brief Open tensor-product NURBS volumes and matrix-free span contractions. */
#include <array>
#include <cstddef>
#include <memory>
#include <vector>

namespace eonsim::iga {

/// Non-periodic, clamped knot vectors, degrees 1–3 (independent per axis).
/// Cartesian control points and positive rational weights, u fastest, then v, w.
struct Patch {
    std::array<int,3> degree{};
    std::array<std::vector<double>,3> knots;
    std::vector<std::array<double,3>> control;
    std::vector<double> weights;

    /// Validate the three knot vectors and return their control counts.
    std::array<std::size_t,3> shape() const;
};

/// Refine one axis (0=u, 1=v, 2=w) without changing the rational volume.
/// Insertions must be nondecreasing, strictly interior, with total multiplicity
/// at most the degree. Optionally prolong one scalar control field in place.
/// The field must be separate from the patch and is unchanged on failure.
Patch insert_knots(const Patch& patch, int axis, const std::vector<double>& knots,
                   std::vector<double>* field=nullptr);

/// First derivatives in knot coordinates, before physical pullback.
struct Sample {
    double value{};
    std::array<double,3> grad{};
};

/// One nonempty knot box. Local controls and Gauss points both use u-fast order.
/// With overintegration, weights().size() can exceed indices().size().
/// Immutable after setup. Reuse caller-owned output capacity between applications.
class Span {
public:
    const std::vector<std::size_t>& indices() const { return indices_; }
    /// Tensor Gauss weights including knot-interval scaling, without geometry det.
    const std::vector<double>& weights() const { return gauss_; }
    const std::array<double,3>& lengths() const { return lengths_; }
    /// Overwrite out with rational values only, skipping all derivative channels.
    /// Input and output vectors must be distinct.
    void evaluate_values(const std::vector<double>& local, std::vector<double>& out) const;
    /// Overwrite out with rational values and derivatives at all Gauss points.
    void evaluate(const std::vector<double>& local, std::vector<Sample>& out) const;
    /// Also overwrite hessian with knot-coordinate second derivatives ordered
    /// uu, vv, ww, vw, wu, uv. Mixed entries are unscaled.
    void evaluate_second(const std::vector<double>& local, std::vector<Sample>& out,
                         std::vector<std::array<double,6>>& hessian) const;
    /// Euclidean transpose of evaluate, overwriting local. Supply quadrature
    /// weights and any geometry factors in the input exactly once.
    void transpose(const std::vector<Sample>& in, std::vector<double>& local) const;

private:
    friend std::vector<Span> make_spans(const Patch&, int);
    Span() = default;
    struct Axis;
    std::array<std::shared_ptr<const Axis>,3> axes_; // shared by boxes on this knot interval
    std::array<double,3> lengths_{};
    std::vector<std::size_t> indices_;
    std::vector<double> gauss_, rational_;
    std::vector<Sample> inverse_; // (1/D, grad D) for the rational denominator D
    std::vector<std::array<double,6>> denominator_second_;
};

/// Validate patch data and use max(p+1, minimum_rule) Gauss points per axis.
/// The optional lower bound is 0 through 4. It never reduces the default rule.
/// The physical map and its orientation must be checked by the geometry consumer.
std::vector<Span> make_spans(const Patch& patch, int minimum_rule=0);

} // namespace eonsim::iga
