#include "../src/algebra/multigrid/patch_energy.hpp"
#include <iostream>
using eonsim::fsi_mg_detail::patch_energy_delta;

int main() {
    const auto d=patch_energy_delta(2,1,2,{2,1,1,2},{1,-1},{3,1,1,5});
    const double expected[]={-1,2,1,-2};
    for (int i=0;i<4;++i) if (std::abs(d[i]-expected[i])>1e-13) return 1;
    if (patch_energy_delta(1,0,1,{1},{},{1})[0]!=0) return 2;
    try { patch_energy_delta(1,1,1,{-1},{1},{1}); return 3; }
    catch (const std::domain_error&) {}
    try { patch_energy_delta(2,1,1,{1,0,1,1},{1,0},{1,1}); return 4; }
    catch (const std::invalid_argument&) {}
    try { patch_energy_delta(1,1,1,{1},{},{1}); return 5; }
    catch (const std::invalid_argument&) {}
    std::cout << "patch energy checks passed\n";
}
