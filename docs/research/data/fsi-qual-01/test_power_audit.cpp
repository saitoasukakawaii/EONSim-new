// Standalone C++17 regression, with the patched repository's src/physics on -I.
#include "fsi/power_audit.hpp"
#include <array>
#include <iostream>
#include <string>

int main(int argc,char** argv) {
    if(argc!=2) return 2;
    using namespace eonsim::fsi_detail;
    // Synthetic rank-order FP64 reduction. Rank 0 loses one locally;
    // ranks 1,2,3 lose a second unit across ranks. Rank 4 has no trace.
    constexpr double h=0x1p54;
    std::array<std::vector<PowerOperands>,5> terms{{
        {{11,1,0,false,-1,h,-3},{12,1,0,false,-1,1,0},{13,1,0,false,-1,-h,0}},
        {{14,2,1,false,1,-h,0}},
        {{77,2,1,true,-0.5,2,0}},
        {{15,3,2,false,1,h,0}},
        {}
    }};
    double local[5][4]{},global[4]{};
    for(int rank=0;rank<5;++rank) {
        for(const auto& p:terms[rank]) {
            local[rank][2]-=p.fluid_residual*p.velocity;
            if(!p.outlet) local[rank][3]+=p.solid_residual*p.velocity;
        }
        global[2]+=local[rank][2];
        global[3]+=local[rank][3];
    }
    if(local[0][2]!=0||global[2]!=0||global[3]!=3) return 1;
    for(int rank=0;rank<5;++rank)
        write_power_audit(std::string(argv[1])+"_rank"+std::to_string(rank),
            13,1.,0.25,0.875,rank,5,terms[rank],local[rank],global);
    std::ifstream summary(std::string(argv[1])+"_rank0_sums.csv");
    std::string header,fluid;
    std::getline(summary,header);
    std::getline(summary,fluid);
    if(fluid.find(",fluid,3,0,1,")==std::string::npos) return 1;
    std::cout<<"PASS signed local cancellation and compensated unit\n";
}
