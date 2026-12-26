#include "eonsim/topopt/density.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::topopt;
using Field = std::vector<double>;

void close(double actual, double expected, double tolerance = 1e-12) {
    if (!(std::abs(actual - expected) <= tolerance))
        throw std::runtime_error("topopt density check failed: got " + std::to_string(actual) +
                                 ", expected " + std::to_string(expected));
}

template<class F>
void rejects(F f) {
    try { f(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("topopt accepted invalid input");
}

double dot(const Field& a, const Field& b) {
    if (a.size() != b.size()) throw std::runtime_error("field size mismatch");
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

double identity(double x) { return x; }

void verify_density() {
    const std::vector<Cell> cells = {
        {{0, 0, 0}, 1}, {{0, 0, 1}, 2}, {{0, 0, 2}, 3},
        {{0, 0.1, 0}, 2, Region::Solid}, {{0.1, 0, 1}, 2, Region::Void}
    };
    const Field v{0.1, 0.2, 0.3, 0.2, 0.2};
    const Field x{0.2, 0.5, 0.8, 1, 0};
    const DensityFilter filter(cells, 2);
    const auto rho = filter.physical(x);
    close(rho[0], 0.35);
    close(rho[1], 0.575);
    close(rho[2], 0.725);
    close(rho[3], 1);
    close(rho[4], 0);
    close(dot(v, DensityFilter(cells, 0).physical(x)), dot(v, x));
    const auto dv = filter.pullback(v);
    close(dot(dv, x), dot(v, rho) - v[3]);

    // A single owned filter row still has an off-rank derivative.
    const DensityFilter part(cells, 2, 1);
    const auto owned = part.physical(x);
    close(owned.at(0), rho[0]);
    const auto back = part.pullback({2});
    close(back.at(0), 1);
    close(back.at(1), 1);
    close(back.at(2), 0);
    close(DensityFilter({}, 1, 0).physical({}).size(), 0);
    close(DensityFilter({cells[3]}, 1).pullback({7}).at(0), 0);

    // Differentiate a scalar spring compliance through SIMP and the
    // non-symmetric volume-weighted filter, including the passive rows.
    const Simp law{2.8, 1e-4};
    close(law.scale(0), law.minimum);
    close(law.scale(1), 1);
    close(Simp{1, 0.2}.derivative(0), 0.8);
    auto compliance = [&](const Field& z) {
        auto stiffness = filter.physical(z);
        for (double& k : stiffness) k = law.scale(k);
        return 1.0 / dot(v, stiffness);
    };
    Field sensitivity(x.size());
    const double c = compliance(x);
    for (std::size_t i = 0; i < x.size(); ++i)
        sensitivity[i] = -v[i] * c * c * law.derivative(rho[i]);
    const auto dc = filter.pullback(sensitivity);
    close(dc[3], 0);
    close(dc[4], 0);
    constexpr double h = 1e-6;
    for (std::size_t i = 0; i < 3; ++i) {
        auto plus = x, minus = x;
        plus[i] += h;
        minus[i] -= h;
        close(dc[i], (compliance(plus) - compliance(minus)) / (2 * h), 1e-9);
        close(dv[i], dot(v, filter.physical(plus)) / (2 * h) -
                     dot(v, filter.physical(minus)) / (2 * h), 1e-10);
    }

    const double target = dot(dv, x);
    const auto y = oc_update(cells, x, dc, dv, target, 0.15, identity, identity);
    close(dot(v, filter.physical(y)), dot(v, rho));
    close(y[3], 1);
    close(y[4], 0);
    for (std::size_t i = 0; i < x.size(); ++i)
        if (std::abs(y[i] - x[i]) > 0.15 + 1e-14)
            throw std::runtime_error("OC move limit exceeded");
    if (!(compliance(y) < c)) throw std::runtime_error("OC did not reduce spring compliance");
    for (double scale : {1e-200, 1e200}) {
        auto g = dc;
        for (double& value : g) value *= scale;
        const auto scaled = oc_update(cells, x, g, dv, target, 0.15, identity, identity);
        for (std::size_t i = 0; i < x.size(); ++i) close(scaled[i], y[i]);
    }
    for (const Field& g : {Field(5, 0), Field{-1, 0, 0, 0, 0}}) {
        const auto trial = oc_update(cells, x, g, dv, target, 0.15, identity, identity);
        close(dot(dv, trial), target);
    }
    rejects([&] { DensityFilter invalid(cells, -1); });
    rejects([&] { DensityFilter invalid({{{0, 0, 0}, 0}}, 1); });
    rejects([&] { filter.physical({0.5}); });
    rejects([&] { law.scale(std::numeric_limits<double>::quiet_NaN()); });
    rejects([&] { oc_update(cells, x, dc, dv, 0.1, 0.01, identity, identity); });
    rejects([&] { oc_update(cells, x, dv, dv, target, 0.1, identity, identity); });
}
} // namespace

int main() {
    verify_density();
    std::cout << "topopt density, transpose, SIMP and OC checks passed\n";
}
