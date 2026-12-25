#pragma once
#include <array>
#include <cstddef>
#include <stdexcept>
#include <functional>
#include <vector>

namespace eonsim::valve {
using Vec = std::array<double,3>;
using Tri = std::array<int,3>;
using Tet = std::array<int,4>;
// Disjoint strided work on a shared surface halo. Local kernels have no
// communicator. A serial caller evaluates every term by default.
struct SurfaceSlice {
    std::size_t first=0, stride=1;
    void validate() const {
        if(first>=stride) throw std::invalid_argument("valve: invalid surface slice");
    }
};
using Points = std::vector<Vec>;
using Faces = std::vector<Tri>;
using Tets = std::vector<Tet>;
// Add one scalar entry. Local Cartesian indices are node-major, zero-based.
using Add = std::function<void(int,int,double)>;
} // namespace eonsim::valve
