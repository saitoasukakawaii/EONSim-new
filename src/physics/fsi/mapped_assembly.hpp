#pragma once
#include "mapped_element.hpp"
#include "eonsim/solid_integrand.hpp"
#include "eonsim/config.hpp"
#include <tuple>

namespace eonsim::fsi_detail {
template<class T> struct MappedBatch {
    std::vector<MappedFlow<T>> flow;
    std::vector<MappedSolidGeometry<T>> solid;
    // Unit Young's modulus, physical scale applied from the original
    // cell's material on each call. Nonlinear laws never use this cache.
    std::vector<typename NodalLayout<T,3>::template Matrix<double>> linear;
};

/// Original partition index -> compact typed data, never a second mesh.
/// Pure Tet4 has the identity map and no additional arrays.
struct FsiVolumeStorage {
    struct Offset { std::size_t flow=0,solid=0; };
    std::vector<Offset> offsets;
    std::tuple<MappedBatch<Pyramid5Topology>,MappedBatch<Prism6Topology>,MappedBatch<Hex8Topology>> batches;
    std::size_t tet_slot(std::size_t e) const noexcept {return offsets.empty()?e:offsets[e].flow;}
    void reserve(const MeshPartition&,const FsiConfig&);
    void add(std::size_t e,const MeshPartition&,const FsiConfig&,bool fluid,bool solid,
             const Space3::Tensor<double>& diffusion,double mean_volume,bool high_order,
             unsigned pressure_faces,unsigned backflow_faces);
    void prepare_step(std::size_t e,const MeshPartition&,const FsiConfig&,int components,
             const std::vector<bool>& interface,const std::vector<double>& reference,
             const std::vector<double>& physical,double mesh_dt,double interior_mesh_dt,
             double integration_dt,double stabilization_dt,double dt,double pressure);
    void prepare_elasticity(std::size_t e,VolumeView cell,int components,
                            const std::vector<double>& physical,double poisson);
};

/// Fixed reference face mass times the identity or the varying normal projector.
struct MappedWall {
    int count;
    std::array<int,4> nodes;
    std::array<double,144> matrix{};
    double stiffness,damping;
    MappedWall(const MeshPartition&,VolumeView,int face,const WallSupport&);
    WallSupportBalance apply(const double* displacement,const double* velocity,double dt,
                             double* residual=nullptr,double* tangent=nullptr,int stride=0,
                             int offset=0,int vertices=0,const double* direction=nullptr) const;
};
} // namespace eonsim::fsi_detail
