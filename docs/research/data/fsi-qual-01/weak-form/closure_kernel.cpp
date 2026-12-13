// Local M94 experiment only. No changes to the production solve or stored history.
#include "eonsim/time_integration.hpp"
#include "eonsim/solid_element.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main() {
    using namespace eonsim;
    using State = Tet4Vector::State<double>;
    double h, af, am, gamma, q, E, nu, rho;
    if (!(std::cin >> h >> af >> am >> gamma >> q >> E >> nu >> rho)) return 2;
    const double spectral = 1/af-1;
    auto map = AlphaStep::svfsi_wall(h, spectral);
    const auto matches = [&](const AlphaStep& m) {
        return m.p.alpha_f == af && m.p.alpha_m == am && m.p.gamma == gamma
               && m.p.beta/m.p.gamma == q;
    };
    if (!matches(map)) map = AlphaStep(h, spectral, true);
    if (!matches(map)) throw std::runtime_error("unregistered wall time map");
    const SolidParameters p{E, nu, rho, map.effective_dt(), SolidLaw::nhk_m94, map.displacement_dt()};
    std::cout << std::setprecision(17);
    int row;
    while (std::cin >> row) {
        if (row < 0 || row >= 12) return 2;
        Tet4Topology::Nodal<Point> xyz{};
        for (auto& node : xyz) for (double& x : node) if (!(std::cin >> x)) return 2;
        const auto g = tet4_geometry(xyz);
        State d{}, v{}, a{}, x{}, vn{}, original{}, shifted{};
        for (auto input : {&d, &v, &a, &x})
            for (double& value : *input) if (!(std::cin >> value)) return 2;
        for (int i=0; i<12; ++i) {
            const int k=i%3;
            vn[i]=map.reference(v[i],a[i]);
            original[i]=map.displacement_reference(d[i],v[i],a[i]);
            shifted[i]=map.displacement_reference(d[i]-d[k],v[i]-v[k],a[i]-a[k])
                       -p.displacement_dt*x[k];
        }
        // Both calls use the actual inertial state. Only the gradient reference shifts.
        for (const State& ref : {original, shifted}) {
            const auto e=solid_element(g,p,x,ref,vn,true);
            const auto residual=solid_element(g,p,x,ref,vn,false);
            const auto cache=solid_prepare_action(g,p,x,ref);
            double error=0, scale=0, diff=0;
            for (int j=0; j<12; ++j) {
                State unit{};
                unit[j]=1;
                const auto action=solid_element_action(cache,unit);
                diff=std::max(diff,std::abs(residual.residual[j]-e.residual[j]));
                for (int i=0; i<12; ++i) {
                    const double assembled=e.tangent[Tet4Vector::matrix(i,j)];
                    if (!std::isfinite(assembled) || !std::isfinite(action[i])
                        || !std::isfinite(e.residual[i]) || !std::isfinite(residual.residual[i])) return 3;
                    error=std::max(error,std::abs(action[i]-assembled));
                    scale=std::max(scale,std::abs(assembled));
                }
            }
            std::cout << e.residual[row] << ' ' << diff << ' ' << error << ' ' << scale << '\n';
        }
    }
    return std::cin.eof() ? 0 : 2;
}
