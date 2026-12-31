#include "eonsim/vem_mesh.hpp"
#include <iostream>
#include <algorithm>
#include <numeric>
#include <string>
using namespace eonsim;
int main(){
    std::string name;
    std::size_t n,m;
    while(std::cin>>name>>n>>m) {
        VemMesh mesh;
        mesh.points.resize(n);
        mesh.cells.resize(m);
        for(auto& p: mesh.points)std::cin>>p[0]>>p[1];
        std::size_t lo=n,hi=0;
        for(auto& cell:mesh.cells) {
            std::size_t count;
            std::cin>>count;
            cell.resize(count);
            for(auto& id:cell)std::cin>>id;
            hi=std::max(hi,count);
            lo=std::min(lo,count);
        }
        if(!std::cin)return 1;
        std::cout<<name<<' '<<n<<' '<<m<<" vertices="<<lo<<'-'<<hi;
        try {
            const auto g=prepare_vem_mesh(mesh);
            double area=0;
            for(const auto& p:g.projections)area+=p.area;
            std::cout<<" ok boundary="<<g.boundary.size()<<" area="<<area<<'\n';
        } catch(const std::exception& e) {
            std::cout<<" failed "<<e.what()<<'\n';
        }
    }
}
