#include "../src/topopt/halo.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::topopt;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void compare(int rank, int ranks, double radius) {
    // Unequal volumes and asymmetrical stencils exercise both normalization
    // and the direction of accumulation at a partition boundary.
    const std::vector<Cell> mesh{
        {{-8, 0, 0}, 1.1}, {{0, 0, 0}, 2.0}, {{0.1, 0, 0}, 4.2, Region::Solid},
        {{0.3, -0.2, 0.2}, 0.4}, {{0.4, 0, 0}, 0.3}, {{0.58, 0.03, 0}, 1.5},
        {{0.9, 0, 0}, 2.1, Region::Void}, {{8, 0, 0}, 1.0}};
    const std::vector<double> x{0.12, 0.34, 1, 0.95, 0.61, 0.09, 0, 0.31};
    const std::vector<double> y{1.1, -9, 18, 4.1, -2, 7.3, 14, 0.3};
    const DensityFilter serial(mesh, radius);
    const auto hx = serial.physical(x);
    const auto hty = serial.pullback(y);

    const auto first = mesh.size() * rank / ranks;
    const auto end = mesh.size() * (rank+1) / ranks;
    const std::vector<Cell> local(mesh.begin()+first, mesh.begin()+end);
    const Halo halo(MPI_COMM_WORLD, local, radius);
    const DensityFilter filter(halo.cells(), radius, local.size());
    const auto physical = filter.physical(halo.expand({x.begin()+first, x.begin()+end}));
    const auto gradient = halo.reduce(filter.pullback({y.begin()+first, y.begin()+end}));
    require(physical.size() == local.size() && gradient.size() == local.size(), "Wrong local size");
    for (std::size_t i = 0; i < local.size(); ++i) {
        require(std::abs(physical[i] - hx[first+i]) < 2e-14, "Distributed density mismatch");
        require(std::abs(gradient[i] - hty[first+i]) < 2e-13, "Distributed pullback mismatch");
    }
    if (radius == 0 || ranks == 1) require(halo.cells().size() == local.size(), "Unexpected ghosts");
    for (auto i = local.size(); i < halo.cells().size(); ++i) {
        const auto& ghost = halo.cells()[i];
        require(ghost.region == Region::Design, "Exchanged a passive cell");
        if (ranks == 2 && radius < 1) require(std::abs(ghost.center[0]) < 1, "Exchanged a distant cell");
    }
}

void check_empty_and_errors(int rank, int ranks) {
    std::vector<Cell> cells;
    if (!rank) cells.push_back({{0,0,0}, 1.0});
    for (int trial = 0; trial < 2; ++trial) {
        if (trial && rank) cells.push_back({{0.1,0,0}, 2.0, Region::Void});
        const Halo halo(MPI_COMM_WORLD, cells, 0.5);
        require(halo.cells().size() == cells.size(), "Ghosts on an inactive rank");
        std::vector<double> x(cells.size(), rank ? 0 : 0.25);
        require(halo.reduce(halo.expand(x)) == x, "Empty exchange mismatch");
        if (!rank) x.push_back(0);
        bool failed = false;
        try { halo.expand(x); }
        catch (const std::runtime_error&) { failed = true; }
        require(failed, "A local field size error must fail collectively");
    }
    if (ranks > 1) {
        bool failed = false;
        try { Halo bad(MPI_COMM_WORLD, cells, rank ? 1.0 : 0.0); }
        catch (const std::runtime_error&) { failed = true; }
        require(failed, "Inconsistent radii were accepted");
    }
}
} // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    try {
        for (double radius : {0.0, 0.45, 20.0}) compare(rank, ranks, radius);
        check_empty_and_errors(rank, ranks);
        if (!rank) std::cout << "topopt halo passed on " << ranks << " rank(s)\n";
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
