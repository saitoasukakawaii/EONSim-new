#pragma once
#include "eonsim/fsi_element.hpp"

namespace eonsim::fluid_detail {
// Restrict the moving-domain residual and its exact linearization to w=d=0.
// Pressure tractions are assembled separately from the backflow operator.
template<bool Tangent>
auto fixed_ale_flow(const FsiElementData& data,const Tet4Flow::State<double>& state) {
    typename VolumeKernel<Tet4Topology,Tangent>::Result out{};
    Tet4Ale::State<double> x{};
    const auto slot=[](int i){return Tet4Ale::dof(i/Tet4Flow::components,i%Tet4Flow::components);};
    for(int i=0;i<Tet4Flow::dofs;++i) x[slot(i)]=state[i];
    if constexpr(Tangent) {
        const auto a=fsi_element(data,x);
        for(int i=0;i<Tet4Flow::dofs;++i) {
            out.residual[i]=a.residual[slot(i)];
            for(int j=0;j<Tet4Flow::dofs;++j)
                out.tangent[Tet4Flow::matrix(i,j)]=a.tangent[Tet4Ale::matrix(slot(i),slot(j))];
        }
    } else {
        const auto r=fsi_element_residual(data,x);
        for(int i=0;i<Tet4Flow::dofs;++i) out.residual[i]=r[slot(i)];
    }
    return out;
}
}
