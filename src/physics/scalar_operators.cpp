#include "eonsim/scalar_operators.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim {
namespace {
void finite(double value,const char* message) {
    if(!std::isfinite(value))throw std::runtime_error(message);
}

double diffusion_product(double diffusivity,const std::array<double,2>& left,
                         const std::array<double,2>& right) {
    return diffusivity*(left[0]*right[0]+left[1]*right[1]);
}

double diffusion_product(const ScalarDiffusion2D& diffusivity,const std::array<double,2>& left,
                         const std::array<double,2>& right) {
    const double x=diffusivity.xx()*right[0]+diffusivity.xy()*right[1];
    const double y=diffusivity.xy()*right[0]+diffusivity.yy()*right[1];
    return left[0]*x+left[1]*y;
}

template<int Dofs,class Diffusivity>
void volume(ScalarLocalSystem& system,const ScalarVolumePoint& point,
            const Diffusivity& diffusivity,double mass_coefficient,double source,const double* reference,
            double reaction_coefficient) {
    if(reference&&mass_coefficient!=0)for(int j=0;j<Dofs;++j) {
        source+=mass_coefficient*point.value[j]*reference[j];
    }
    finite(source,"Non-finite scalar effective source");
    for(int i=0;i<Dofs;++i) {
        system.rhs[i]+=point.weight*point.value[i]*source;
        if(system.load_only)continue;
        for(int j=i;j<Dofs;++j) {
            double mass=0;
            if(mass_coefficient!=0) {
                // Retain each existing path's multiplication association.
                if constexpr(Dofs==6)mass=mass_coefficient*point.value[i]*point.value[j];
                else mass=mass_coefficient*(point.value[i]*point.value[j]);
            }
            // Keep zero-reaction arithmetic identical to the historical path.
            // The independent sink has no reference-field contribution.
            if(reaction_coefficient!=0)mass+=reaction_coefficient*point.value[i]*point.value[j];
            const double entry=point.weight*(diffusion_product(diffusivity,point.gradient[i],point.gradient[j])+mass);
            system.matrix[Dofs*i+j]+=entry;
            if(i!=j)system.matrix[Dofs*j+i]+=entry;
        }
    }
}

template<int Dofs>
void boundary(ScalarLocalSystem& system,const ScalarBoundaryPoint& point,double load,double robin) {
    for(int i=0;i<Dofs;++i) {
        system.rhs[i]+=point.weight*point.value[i]*load;
        if(system.load_only)continue;
        // P1/Q1 historically visits every entry; P2 generates symmetric pairs.
        // Keep both orders to preserve the existing scalar solve arithmetic.
        for(int j=(Dofs==2?0:i);j<Dofs;++j) {
            const double entry=point.weight*robin*point.value[i]*point.value[j];
            system.matrix[Dofs*i+j]+=entry;
            if constexpr(Dofs==3)if(i!=j)system.matrix[Dofs*j+i]+=entry;
        }
    }
}
} // namespace

ScalarLocalSystem::ScalarLocalSystem(int count):dofs(count) {
    if(count!=2&&count!=3&&count!=4&&count!=6)throw std::runtime_error("Unsupported scalar local system size");
}

void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             double diffusivity,double mass_coefficient,double source,
                             const double* reference,double reaction_coefficient) {
    finite(diffusivity,"Non-finite scalar diffusivity");
    finite(mass_coefficient,"Non-finite scalar mass coefficient");
    finite(reaction_coefficient,"Non-finite scalar reaction coefficient");
    finite(source,"Non-finite scalar source");
    finite(point.weight,"Non-finite scalar operator weight");
    switch(system.dofs) {
    case 3:volume<3>(system,point,diffusivity,mass_coefficient,source,reference,reaction_coefficient);break;
    case 4:volume<4>(system,point,diffusivity,mass_coefficient,source,reference,reaction_coefficient);break;
    case 6:volume<6>(system,point,diffusivity,mass_coefficient,source,reference,reaction_coefficient);break;
    default:throw std::runtime_error("Unsupported scalar volume system size");
    }
}

void add_scalar_volume_point(ScalarLocalSystem& system,const ScalarVolumePoint& point,
                             const ScalarDiffusion2D& diffusivity,double mass_coefficient,
                             double source,const double* reference,double reaction_coefficient) {
    if(diffusivity.is_isotropic()) {
        add_scalar_volume_point(system,point,diffusivity.xx(),mass_coefficient,source,reference,reaction_coefficient);
        return;
    }
    finite(mass_coefficient,"Non-finite scalar mass coefficient");
    finite(reaction_coefficient,"Non-finite scalar reaction coefficient");
    finite(source,"Non-finite scalar source");
    finite(point.weight,"Non-finite scalar operator weight");
    switch(system.dofs) {
    case 3:volume<3>(system,point,diffusivity,mass_coefficient,source,reference,reaction_coefficient);break;
    case 4:volume<4>(system,point,diffusivity,mass_coefficient,source,reference,reaction_coefficient);break;
    case 6:volume<6>(system,point,diffusivity,mass_coefficient,source,reference,reaction_coefficient);break;
    default:throw std::runtime_error("Unsupported scalar volume system size");
    }
}

void add_scalar_boundary_point(ScalarLocalSystem& system,const ScalarBoundaryPoint& point,
                               double load,double robin_coefficient) {
    finite(load,"Non-finite scalar boundary load");
    finite(robin_coefficient,"Non-finite scalar Robin coefficient");
    finite(point.weight,"Non-finite scalar boundary operator weight");
    switch(system.dofs) {
    case 2:boundary<2>(system,point,load,robin_coefficient);break;
    case 3:boundary<3>(system,point,load,robin_coefficient);break;
    default:throw std::runtime_error("Unsupported scalar boundary system size");
    }
}

} // namespace eonsim
