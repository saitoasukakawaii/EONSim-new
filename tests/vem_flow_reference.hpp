#pragma once
#include "eonsim/vem_flow.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eonsim::vem_flow::test {
/// Small serial test oracle. Sum duplicate entries and pivot the indefinite
/// matrix without invoking the production sparse solver.
inline Vector dense_solve(std::size_t n, const std::vector<Triplet>& entries, const Vector& rhs) {
    if (!n || n > 1500 || rhs.size() != n)
        throw std::runtime_error("invalid reference system size");
    Vector a(n*n), b(rhs);
    for (const auto& t : entries) {
        if (t.row >= n || t.col >= n || !std::isfinite(t.value))
            throw std::runtime_error("invalid reference matrix entry");
        a[t.row*n + t.col] += t.value;
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k+1; i < n; ++i)
            if (std::abs(a[i*n+k]) > std::abs(a[p*n+k])) p = i;
        if (a[p*n+k] == 0) throw std::runtime_error("singular reference system");
        for (std::size_t j = k; j < n; ++j) std::swap(a[k*n+j], a[p*n+j]);
        std::swap(b[k], b[p]);
        for (std::size_t i = k+1; i < n; ++i) {
            if (a[i*n+k] == 0) continue;
            const double factor = a[i*n+k] / a[k*n+k];
            for (std::size_t j = k+1; j < n; ++j) a[i*n+j] -= factor * a[k*n+j];
            b[i] -= factor * b[k];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = i+1; j < n; ++j) b[i] -= a[i*n+j] * b[j];
        b[i] /= a[i*n+i];
        if (!std::isfinite(b[i])) throw std::runtime_error("invalid reference solution");
    }
    return b;
}
} // namespace eonsim::vem_flow::test
