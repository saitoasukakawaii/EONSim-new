#include "halo.hpp"
#include "../core/collective_stage.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::topopt {
namespace {

// Gather six bounds and the filter radius per rank. An inverted interval
// indicates that this rank owns no design rows and needs no ghosts.
constexpr int width = 7;

bool candidate(const Cell& cell, const double* box, double radius) {
    for (int d = 0; d < 3; ++d) {
        if (box[d] - cell.center[d] > radius || cell.center[d] - box[d+3] > radius)
            return false;
    }
    return true;
}

} // namespace

Halo::Halo(MPI_Comm comm, const std::vector<Cell>& owned, double radius)
    : comm_(comm), owned_(owned.size()) {
    int rank, ranks;
    collective::check(comm, MPI_Comm_rank(comm, &rank));
    collective::check(comm, MPI_Comm_size(comm, &ranks));

    constexpr double inf = std::numeric_limits<double>::infinity();
    std::array<double, width> local{inf, inf, inf, -inf, -inf, -inf, radius};
    std::vector<double> boxes;
    collective::local_stage(comm, "Topopt halo geometry", [&] {
        if (!std::isfinite(radius) || radius < 0)
            throw std::invalid_argument("Invalid filter radius");
        boxes.resize(std::size_t(ranks) * width);
        cells_ = owned;
        for (const auto& cell : owned) {
            if (!std::isfinite(cell.volume) || cell.volume <= 0)
                throw std::invalid_argument("Invalid cell volume");
            for (int d = 0; d < 3; ++d) {
                const double x = cell.center[d];
                if (!std::isfinite(x)) throw std::invalid_argument("Invalid cell center");
                if (cell.region != Region::Design) continue;
                local[d] = std::min(local[d], x);
                local[d+3] = std::max(local[d+3], x);
            }
        }
    });
    collective::check(comm, MPI_Allgather(local.data(), width, MPI_DOUBLE, boxes.data(),
                                        width, MPI_DOUBLE, comm));

    constexpr int limit = std::numeric_limits<int>::max();
    std::vector<double> outgoing, incoming;
    collective::local_stage(comm, "Topopt halo exports", [&] {
        send_.resize(ranks);
        recv_.resize(ranks);
        send_start_.resize(ranks);
        recv_start_.resize(ranks);
        for (int r = 0; r < ranks; ++r) {
            const double* box = boxes.data() + std::size_t(r) * width;
            if (radius != box[6]) throw std::invalid_argument("Filter radius differs across ranks");
            if (r == rank || !radius || box[0] > box[3]) continue;
            // Skip disjoint rank pairs before searching individual centers.
            bool disjoint = false;
            for (int d = 0; d < 3; ++d)
                if (box[d] - local[d+3] > radius || local[d] - box[d+3] > radius)
                    disjoint = true;
            if (disjoint) continue;
            send_start_[r] = static_cast<int>(exports_.size());
            for (std::size_t i = 0; i < owned_; ++i) {
                const auto& cell = owned[i];
                if (cell.region != Region::Design || !candidate(cell, box, radius)) continue;
                if (exports_.size() == limit) throw std::overflow_error("Too many halo exports");
                exports_.push_back(i);
                outgoing.insert(outgoing.end(), cell.center.begin(), cell.center.end());
                outgoing.push_back(cell.volume);
            }
            send_[r] = static_cast<int>(exports_.size()) - send_start_[r];
        }
    });
    collective::check(comm, MPI_Alltoall(send_.data(), 1, MPI_INT, recv_.data(), 1, MPI_INT, comm));
    collective::local_stage(comm, "Topopt halo imports", [&] {
        int ghosts = 0;
        for (int r = 0; r < ranks; ++r) {
            recv_start_[r] = ghosts;
            if (recv_[r] > limit - ghosts) throw std::overflow_error("Too many halo imports");
            ghosts += recv_[r];
        }
        incoming.resize(std::size_t(ghosts) * 4);
        cells_.resize(owned_ + ghosts);
    });

    // One record per cell, so the same counts and offsets apply to the
    // geometry exchange and all subsequent scalar exchanges in either direction.
    MPI_Datatype geometry;
    collective::check(comm, MPI_Type_contiguous(4, MPI_DOUBLE, &geometry));
    collective::check(comm, MPI_Type_commit(&geometry));
    collective::check(comm, MPI_Alltoallv(outgoing.data(), send_.data(), send_start_.data(), geometry,
                                         incoming.data(), recv_.data(), recv_start_.data(), geometry, comm));
    collective::check(comm, MPI_Type_free(&geometry));
    for (std::size_t i = 0; i < incoming.size(); i += 4)
        cells_[owned_ + i/4] = {{incoming[i], incoming[i+1], incoming[i+2]}, incoming[i+3], Region::Design};
}

std::vector<double> Halo::expand(const std::vector<double>& owned) const {
    std::vector<double> outgoing, all;
    collective::local_stage(comm_, "Topopt halo expansion", [&] {
        if (owned.size() != owned_) throw std::invalid_argument("Expected an owned field");
        all.resize(cells_.size());
        std::copy(owned.begin(), owned.end(), all.begin());
        outgoing.reserve(exports_.size());
        for (auto index : exports_) outgoing.push_back(owned[index]);
    });
    collective::check(comm_, MPI_Alltoallv(outgoing.data(), send_.data(), send_start_.data(), MPI_DOUBLE,
                                          all.empty() ? nullptr : all.data() + owned_, recv_.data(),
                                          recv_start_.data(), MPI_DOUBLE, comm_));
    return all;
}

std::vector<double> Halo::reduce(const std::vector<double>& all) const {
    std::vector<double> incoming, owned;
    collective::local_stage(comm_, "Topopt halo transpose", [&] {
        if (all.size() != cells_.size()) throw std::invalid_argument("Expected an owned plus ghost field");
        owned.assign(all.begin(), all.begin() + owned_);
        incoming.resize(exports_.size());
    });
    collective::check(comm_, MPI_Alltoallv(all.empty() ? nullptr : all.data() + owned_, recv_.data(),
                                          recv_start_.data(), MPI_DOUBLE, incoming.data(), send_.data(),
                                          send_start_.data(), MPI_DOUBLE, comm_));
    for (std::size_t i = 0; i < exports_.size(); ++i) owned[exports_[i]] += incoming[i];
    return owned;
}

} // namespace eonsim::topopt
