#include "eonsim/config.hpp"
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace eonsim;

namespace {
void require(bool condition,const char* message) {
    if(!condition)throw std::runtime_error(message);
}
}

int main() {
    try {
        ScalarFunction function;
        function.polynomial={1,2,3,4,5,6};
        function.cubic={7,8,9,10};
        function.time_series=std::make_shared<const ScalarTimeSeries>(
            ScalarTimeSeries{{0,-3},{.5,5},{1.5,1}});
        // At (1,1) the ten distinct spatial coefficients sum to 55.
        for(const auto& sample:ScalarTimeSeries{{0,-3},{.125,-1},{.25,1},{.5,5},{1,3},{1.5,1},{9,1}})
            require(function.evaluate(1,1,sample[0])==55*sample[1],"Polynomial/time interpolation or endpoint hold changed");

        const double largest=std::numeric_limits<double>::max();
        for(double sign:{-1.,1.}) {
            function.time_series=std::make_shared<const ScalarTimeSeries>(
                ScalarTimeSeries{{0,sign*largest},{1,-sign*largest}});
            require(function.time_factor(.5)==0,"Opposite-sign finite endpoints overflowed at midpoint");
            require(std::abs(function.time_factor(.25)/largest-.5*sign)<4e-16,
                    "Opposite-sign interpolation differs beyond floating-point rounding");
            require(function.time_factor(0)==sign*largest&&function.time_factor(1)==-sign*largest,
                    "Exact table endpoints were changed");
            function.time_series=std::make_shared<const ScalarTimeSeries>(
                ScalarTimeSeries{{0,sign*largest},{1,sign*(largest/2)}});
            const double middle=function.time_factor(.5);
            require(std::isfinite(middle)&&std::abs(middle/largest-.75*sign)<4e-16,
                    "Same-sign finite endpoints overflowed or lost the interpolation");
        }
        function.time_series.reset();
        function.rate=-.5;
        require(function.evaluate(1,1,2)==55*std::exp(-1.),"Historical exponential law changed");
        std::cout<<"scalar_time_series_oracles=pass\n";
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
