#pragma once

namespace eonsim {
/// Isotropic small-strain material in SI units. Heat capacity is per volume at fixed strain.
struct ThermoelasticMaterial {
    double young=100,poisson=.3; ///< Young's modulus (Pa) and Poisson ratio.
    double conductivity=1,expansion=0; ///< W/(m K) and linear strain per K.
    double heat_capacity=1,source=0; ///< J/(m³ K) and power supplied per volume (W/m³).
};
} // namespace eonsim
