#include "eonsim/topopt/optimizer.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "halo.hpp"
#include "../core/collective_stage.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <stdexcept>

namespace eonsim::topopt {
namespace {

std::vector<Cell> geometry(MPI_Comm comm, const MeshPartition& mesh, const TopologyOptimization& o) {
    std::vector<Cell> cells;
    std::map<int, Region> fixed;
    std::map<int, int> present;
    collective::local_stage(comm, "Topology reference volumes", [&] {
        for (int tag : o.solid_tags) fixed.emplace(tag, Region::Solid);
        for (int tag : o.void_tags) fixed.emplace(tag, Region::Void);
        if (fixed.size() != o.solid_tags.size() + o.void_tags.size())
            throw std::invalid_argument("Duplicate passive region");
        MechanicsCells<> batches;
        batches.prepare(mesh);
        cells.resize(batches.size());
        batches.visit([&](auto type, std::size_t e, const auto& nodes, const auto& g) {
            const int tag = mesh.general3d ? mesh.cells3[e].physical_tag : mesh.cells[e].physical_tag;
            auto& cell = cells[e];
            if (auto p = fixed.find(tag); p != fixed.end()) {
                cell.region = p->second;
                present[tag] = 1;
            }
            cell.volume = g.volume;
            // Integrate the first moment. Vertex means are generally biased
            // for warped bricks and collapsed pyramids.
            using T = decltype(type);
            for_each_volume_point<T>(g, [&](const auto& q) {
                for (int a = 0; a < T::nodes; ++a)
                    for (int d = 0; d < 3; ++d)
                        cell.center[d] += q.weight * q.value[a] * mesh.nodes[nodes[a]].position[d];
            });
            for (double& x : cell.center) x /= cell.volume;
        });
    });
    for (const auto& entry : fixed) {
        int local = present.count(entry.first) ? 1 : 0, found = 0;
        collective::check(comm, MPI_Allreduce(&local, &found, 1, MPI_INT, MPI_MAX, comm));
        if (!found) throw std::invalid_argument("Unknown passive volume tag " + std::to_string(entry.first));
    }
    return cells;
}

double global(MPI_Comm comm, double value, MPI_Op op) {
    double result;
    collective::check(comm, MPI_Allreduce(&value, &result, 1, MPI_DOUBLE, op, comm));
    return result;
}

} // namespace

Result optimize(MPI_Comm comm, const MeshPartition& mesh, const Config& config) {
    if (!config.solid.topology_optimization)
        throw std::invalid_argument("Expected solid.topology_optimization");
    const auto& o = *config.solid.topology_optimization;
    const Simp simp{o.penalty, o.minimum_stiffness};
    const auto sum = [comm](double v) { return global(comm, v, MPI_SUM); };
    const auto maximum = [comm](double v) { return global(comm, v, MPI_MAX); };

    const auto cells = geometry(comm, mesh, o);
    const auto n = cells.size();
    const Halo halo(comm, cells, o.filter_radius);
    std::optional<DensityFilter> filter;
    collective::local_stage(comm, "Topology density filter", [&] {
        filter.emplace(halo.cells(), o.filter_radius, n);
    });

    long double active = 0, solid = 0, empty = 0;
    for (const auto& cell : cells) {
        if (cell.region == Region::Solid) solid += cell.volume;
        else if (cell.region == Region::Void) empty += cell.volume;
        else active += cell.volume;
    }
    const double design_volume = sum(active);
    const double solid_volume = sum(solid);
    const double total = design_volume + solid_volume + sum(empty);
    if (!(design_volume > 0 && std::isfinite(total)))
        throw std::invalid_argument("Topology optimization needs a nonempty design region");
    const double target = o.volume_fraction - solid_volume / total;
    const double capacity = design_volume / total;
    if (!(target >= -1e-14 && target <= capacity + 1e-14))
        throw std::invalid_argument("Topology volume_fraction infeasible with passive regions");
    const double free_target = std::clamp(target, 0., capacity);
    std::vector<double> x(n), weights(n), dv;
    collective::local_stage(comm, "Topology volume derivative", [&] {
        for (std::size_t i = 0; i < n; ++i) {
            x[i] = cells[i].region == Region::Design ? free_target / capacity :
                   (cells[i].region == Region::Solid ? 1. : 0.);
            weights[i] = cells[i].volume / total;
        }
        dv = filter->pullback(weights);
    });
    dv = halo.reduce(dv);

    Result result;
    double change = 0;
    for (int k = 0; ; ++k) {
        std::vector<double> rho, scale(n), energy, dc;
        const auto neighbors = halo.expand(x);
        long double local_volume = 0;
        collective::local_stage(comm, "Topology material interpolation", [&] {
            rho = filter->physical(neighbors);
            for (std::size_t i = 0; i < n; ++i) {
                scale[i] = simp.scale(rho[i]);
                local_volume += weights[i] * rho[i];
            }
        });
        const double fraction = sum(local_volume);
        if (!(std::abs(fraction - o.volume_fraction) <= 1e-10))
            throw std::runtime_error("Filtered material volume differs from topology budget");

        auto state = solve_scaled_solid(comm, mesh, config, scale, energy);
        const double compliance = 2 * state.strain_energy;
        if (!(compliance > 0 && std::isfinite(compliance)))
            throw std::runtime_error("Topology optimization requires positive finite compliance");
        collective::local_stage(comm, "Topology compliance derivative", [&] {
            // Fixed loads and homogeneous supports give C = f^T u = 2 U.
            // U_e already contains both the SIMP multiplier and the volume.
            for (std::size_t i = 0; i < n; ++i)
                energy[i] *= -2 * simp.derivative(rho[i]) / scale[i];
            dc = filter->pullback(energy);
        });
        dc = halo.reduce(dc);
        const bool converged = k > 0 && change <= o.change_tolerance;
        result.history.push_back({k, compliance, fraction, change, converged});
        if (mesh.rank == 0)
            std::cout << std::setprecision(16) << "topopt_iteration=" << k
                      << " compliance=" << compliance << " volume_fraction=" << fraction
                      << " max_change=" << change << " topopt_converged=" << int(converged) << '\n';
        if (converged || k >= o.max_iterations) {
            auto& fields = state.cell_fields;
            fields.push_back({"design_density", 1, std::move(x)});
            fields.push_back({"physical_density", 1, std::move(rho)});
            fields.push_back({"stiffness_scale", 1, std::move(scale)});
            fields.push_back({"compliance_gradient", 1, std::move(dc)});
            fields.push_back({"volume_gradient", 1, std::move(dv)});
            result.solid = std::move(state);
            return result;
        }

        auto next = oc_update(cells, x, dc, dv, free_target, o.move_limit, sum, maximum);
        double local_change = 0;
        for (std::size_t i = 0; i < n; ++i)
            local_change = std::max(local_change, std::abs(next[i] - x[i]));
        change = maximum(local_change);
        x.swap(next);
    }
}

} // namespace eonsim::topopt
