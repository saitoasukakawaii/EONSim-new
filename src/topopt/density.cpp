#include "eonsim/topopt/density.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::topopt {
namespace {

constexpr double volume_tolerance = 64.0 * std::numeric_limits<double>::epsilon();

bool unit(double x) { return 0.0 <= x && x <= 1.0; }

void validate(const Simp& simp, double rho) {
    if (!unit(rho) || !(simp.minimum > 0 && simp.minimum < 1) ||
        !(simp.penalty >= 1 && std::isfinite(simp.penalty)))
        throw std::invalid_argument("SIMP needs density in [0,1], minimum in (0,1) and penalty >= 1");
}

void check_field(const std::vector<double>& x, std::size_t size, bool density) {
    if (x.size() != size)
        throw std::invalid_argument("topopt field size does not match the cell count");
    for (double value : x)
        if (density ? !unit(value) : !std::isfinite(value))
            throw std::invalid_argument("invalid topopt density or sensitivity");
}

// A balanced kd-tree stored in-place in an index permutation. Only needed
// during setup. This avoids mesh-dependent bucket counts and length cutoffs.
using Iterator = std::vector<std::size_t>::iterator;

void partition(const std::vector<Cell>& cells, Iterator first, Iterator last, int axis) {
    if (last - first <= 1) return;
    const auto mid = first + (last - first) / 2;
    std::nth_element(first, mid, last, [&](std::size_t a, std::size_t b) {
        const double x = cells[a].center[axis], y = cells[b].center[axis];
        return x == y ? a < b : x < y;
    });
    partition(cells, first, mid, (axis + 1) % 3);
    partition(cells, mid + 1, last, (axis + 1) % 3);
}

template<class Visit>
void neighbors(const std::vector<Cell>& cells, Iterator first, Iterator last, int axis,
               const Cell& cell, double radius, const Visit& visit) {
    if (first == last) return;
    const auto mid = first + (last - first) / 2;
    const auto& x = cell.center;
    const auto& y = cells[*mid].center;
    const double distance = std::hypot(x[0] - y[0], x[1] - y[1], x[2] - y[2]);
    if (distance < radius) visit(*mid, 1.0 - distance / radius);
    const double split = x[axis] - y[axis];
    if (split < radius) neighbors(cells, first, mid, (axis + 1) % 3, cell, radius, visit);
    if (split > -radius) neighbors(cells, mid + 1, last, (axis + 1) % 3, cell, radius, visit);
}

} // namespace

double Simp::scale(double rho) const {
    validate(*this, rho);
    return minimum + (1.0 - minimum) * std::pow(rho, penalty);
}

double Simp::derivative(double rho) const {
    validate(*this, rho);
    return (1.0 - minimum) * penalty * (penalty == 1.0 ? 1.0 : std::pow(rho, penalty - 1.0));
}

DensityFilter::DensityFilter(const std::vector<Cell>& cells, double radius, std::size_t owned)
    : columns_(cells.size()) {
    if (!(radius >= 0 && std::isfinite(radius)))
        throw std::invalid_argument("filter radius must be finite and non-negative");
    if (owned == SIZE_MAX) owned = cells.size();
    if (owned > cells.size()) throw std::invalid_argument("invalid filter ownership");
    fixed_.resize(owned);
    std::vector<std::size_t> tree;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const Cell& c = cells[i];
        for (double x : c.center)
            if (!std::isfinite(x)) throw std::invalid_argument("non-finite cell center");
        if (!(c.volume > 0 && std::isfinite(c.volume)))
            throw std::invalid_argument("cell volume must be finite and positive");
        switch (c.region) {
        case Region::Design:
            tree.push_back(i);
            if (i < owned) active_.push_back(i);
            break;
        case Region::Solid:
            if (i < owned) fixed_[i] = 1;
            break;
        case Region::Void: break;
        default: throw std::invalid_argument("unknown topopt region");
        }
    }
    if (radius > 0) partition(cells, tree.begin(), tree.end(), 0);
    offsets_.push_back(0);
    for (auto i : active_) {
        if (radius == 0) {
            entries_.push_back({i, 1});
        } else {
            long double sum = 0;
            neighbors(cells, tree.begin(), tree.end(), 0, cells[i], radius,
                      [&](std::size_t j, double kernel) {
                const double weight = cells[j].volume * kernel;
                entries_.push_back({j, weight});
                sum += weight;
            });
            // Every row contains itself, so its sum is strictly positive.
            for (auto k = offsets_.back(); k < entries_.size(); ++k)
                entries_[k].weight = static_cast<double>(entries_[k].weight / sum);
        }
        offsets_.push_back(entries_.size());
    }
}

std::vector<double> DensityFilter::physical(const std::vector<double>& x) const {
    check_field(x, columns_, true);
    auto rho = fixed_;
    for (std::size_t row = 0; row < active_.size(); ++row) {
        long double value = 0;
        for (auto k = offsets_[row]; k < offsets_[row + 1]; ++k)
            value += entries_[k].weight * x[entries_[k].column];
        rho[active_[row]] = std::min(1.0, static_cast<double>(value));
    }
    return rho;
}

std::vector<double> DensityFilter::pullback(const std::vector<double>& g) const {
    check_field(g, fixed_.size(), false);
    std::vector<double> result(columns_);
    for (std::size_t row = 0; row < active_.size(); ++row)
        for (auto k = offsets_[row]; k < offsets_[row + 1]; ++k)
            result[entries_[k].column] += entries_[k].weight * g[active_[row]];
    return result;
}

std::vector<double> oc_update(const std::vector<Cell>& cells,
                              const std::vector<double>& x,
                              const std::vector<double>& gradient,
                              const std::vector<double>& dv,
                              double target, double move_limit,
                              const std::function<double(double)>& sum,
                              const std::function<double(double)>& maximum) {
    bool invalid = cells.size() < x.size() || gradient.size() != x.size() || dv.size() != x.size() ||
                   !(move_limit > 0 && move_limit <= 1) || !unit(target);
    struct Bound {
        std::size_t index;
        double low, high, log_gain;
    };
    std::vector<Bound> bounds;
    bounds.reserve(x.size());
    std::vector<double> next(x.size());
    double max_positive = 0;
    double max_magnitude = 0;
    constexpr double no_gain = -std::numeric_limits<double>::max();
    double best = no_gain;
    for (std::size_t i = 0; i < x.size() && !invalid; ++i) {
        if (cells[i].region != Region::Design) {
            next[i] = cells[i].region == Region::Solid ? 1.0 : 0.0;
            continue;
        }
        invalid = !unit(x[i]) || !std::isfinite(gradient[i]) || !(dv[i] > 0 && std::isfinite(dv[i]));
        if (invalid) break;
        max_magnitude = std::max(max_magnitude, std::abs(gradient[i]));
        max_positive = std::max(max_positive, gradient[i]);
        const double gain = gradient[i] < 0 ? std::log(-gradient[i]) - std::log(dv[i]) : no_gain;
        best = std::max(best, gain);
        bounds.push_back({i, std::max(0.0, x[i] - move_limit), std::min(1.0, x[i] + move_limit), gain});
    }
    // Reject inconsistent data collectively, before entering bisection.
    if (maximum(invalid ? 1.0 : 0.0) > 0)
        throw std::invalid_argument("invalid OC fields, move limit or volume target");
    max_magnitude = maximum(max_magnitude);
    if (maximum(max_positive) > 1e-12 * max_magnitude)
        throw std::invalid_argument("OC requires non-positive compliance sensitivities");
    best = maximum(best);

    // Absorb the largest gain into the multiplier. Tiny relative floors keep
    // zero-energy cells available to meet a binding volume or move limit.
    double upper = 0;
    std::vector<double> factors;
    factors.reserve(bounds.size());
    for (const auto& b : bounds) {
        const double gain = best == no_gain ? 1.0 : std::exp(0.5 * (b.log_gain - best));
        const double factor = std::max(1e-12, x[b.index]) * std::max(1e-12, gain);
        factors.push_back(factor);
        upper = std::max(upper, b.high / factor);
    }
    upper = maximum(upper);
    auto trial = [&](double multiplier) {
        long double volume = 0;
        for (std::size_t row = 0; row < bounds.size(); ++row) {
            const auto& b = bounds[row];
            next[b.index] = std::clamp(factors[row] * multiplier, b.low, b.high);
            volume += dv[b.index] * next[b.index];
        }
        return sum(static_cast<double>(volume)) - target;
    };

    // The inverse square root of the Lagrange multiplier is monotone
    // increasing. First bracket by doubling to avoid excessive reductions
    // when zero-energy cells would make the full interval very large.
    const double lower_error = trial(0);
    if (std::abs(lower_error) <= volume_tolerance) return next;
    if (lower_error > 0) throw std::invalid_argument("volume target below OC move bounds");
    double lower = 0;
    double right = std::min(1.0, upper);
    while (true) {
        const double error = trial(right);
        if (std::abs(error) <= volume_tolerance) return next;
        if (error > 0) break;
        if (right >= upper) throw std::invalid_argument("volume target above OC move bounds");
        lower = right;
        right = std::min(upper, 2 * right);
    }
    for (int iteration = 0; iteration < 64; ++iteration) {
        const double mid = 0.5 * (lower + right);
        const double error = trial(mid);
        if (std::abs(error) <= volume_tolerance) return next;
        if (error > 0) right = mid;
        else lower = mid;
    }
    throw std::runtime_error("OC volume bisection failed to converge");
}

} // namespace eonsim::topopt
