#pragma once
/** @file Bounded static 3D scalar input, independent of MPI/PETSc. */
#include <array>
#include <string>
#include <vector>

namespace eonsim {
/** Physical XYZ polynomial: 1,x,y,z,x²,xy,xz,y²,yz,z². The data is
 * static and finite; callers validate the resulting values on actual support.
 */
struct ScalarFunction3D {
    std::array<double,10> polynomial{};
    double evaluate(const std::array<double,3>& x) const {
        const auto& a=polynomial;
        return a[0]+a[1]*x[0]+a[2]*x[1]+a[3]*x[2]+a[4]*x[0]*x[0]+a[5]*x[0]*x[1]
             +a[6]*x[0]*x[2]+a[7]*x[1]*x[1]+a[8]*x[1]*x[2]+a[9]*x[2]*x[2];
    }
    std::array<double,3> gradient(const std::array<double,3>& x) const {
        const auto& a=polynomial;
        return {a[1]+2*a[4]*x[0]+a[5]*x[1]+a[6]*x[2],
                a[2]+a[5]*x[0]+2*a[7]*x[1]+a[8]*x[2],
                a[3]+a[6]*x[0]+a[8]*x[1]+2*a[9]*x[2]};
    }
    double laplacian() const {return 2*(polynomial[4]+polynomial[7]+polynomial[9]);}
};
struct ScalarBoundary3D {
    enum class Type { dirichlet,neumann,robin };
    std::string region;
    Type type=Type::dirichlet;
    ScalarFunction3D value;
    double coefficient=0; ///< Positive finite constant for Robin; zero sentinel otherwise.
};
struct Scalar3DConfig {
    double diffusivity=1;
    std::string manufactured; ///< Empty for explicit data, or "linear" / "quadratic".
    ScalarFunction3D source;
    std::vector<ScalarBoundary3D> boundaries;
};
} // namespace eonsim
