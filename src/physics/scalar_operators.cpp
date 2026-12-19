#include "eonsim/scalar_operators.hpp"

namespace eonsim {

ScalarLocalSystem::ScalarLocalSystem(int count):dofs(count) {
    if(count!=2&&count!=3&&count!=4&&count!=6)throw std::runtime_error("Unsupported scalar local system size");
}

void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             double diffusivity,double mass_coefficient,double source,
                             const double* reference,double reaction_coefficient) {
    scalar_point::with_volume_size(system.dofs,[&](auto size) {
        scalar_point::add_volume<decltype(size)::value>(system,point,diffusivity,mass_coefficient,
                                                        source,reference,reaction_coefficient);
    });
}

void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             const ScalarDiffusion2D& diffusivity,double mass_coefficient,
                             double source,const double* reference,double reaction_coefficient) {
    scalar_point::with_volume_size(system.dofs,[&](auto size) {
        scalar_point::add_volume<decltype(size)::value>(system,point,diffusivity,mass_coefficient,
                                                        source,reference,reaction_coefficient);
    });
}

void add_scalar_boundary_point(ScalarLocalSystem& system,const ScalarBoundaryPoint& point,
                               double load,double robin_coefficient) {
    scalar_point::with_trace_size(system.dofs,[&](auto size) {
        scalar_point::boundary<decltype(size)::value>(system,point,load,robin_coefficient);
    });
}

} // namespace eonsim
