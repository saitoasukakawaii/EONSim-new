#include "eonsim/solid_integrand.hpp"

namespace eonsim {
template<class T>
MappedSolidGeometry<T>::MappedSolidGeometry(const std::array<Point,T::nodes>& coordinates)
    :volume_(make_volume_geometry<T>(coordinates))
{
    for_each_volume_point<T>(volume_,[&](const auto& q) {
        for(int a=0;a<T::nodes;++a) for(int b=0;b<T::nodes;++b)
            mass_[T::nodes*a+b]+=q.weight*q.value[a]*q.value[b];
    });
    for(double m:mass_)
        if(!(m>0)||!std::isfinite(m)) throw std::runtime_error("Invalid solid mass");
}

template class MappedSolidGeometry<Pyramid5Topology>;
template class MappedSolidGeometry<Prism6Topology>;
template class MappedSolidGeometry<Hex8Topology>;
} // namespace eonsim
