#include "fsi_rcr_port.hpp"

namespace eonsim::fsi_detail {
double outlet_flux(const OutletTrace& port,const std::vector<double>& state,int components) {
    double flux=0;
    outlet_weights(port,state,components,[&](std::size_t slot,double weight){flux+=weight*state[slot];});
    return flux;
}

} // namespace eonsim::fsi_detail
