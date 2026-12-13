#include "eonsim/meshopt_kernels.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
using Geometry=Tet4Topology::Nodal<Point>;
// Independent oracle: target is the unit right tetrahedron. F is formed
// directly from edges and the inverse harmonic energy uses the cofactor norm.
double energy(const Geometry& x,bool huang=false) {
    double f[3][3],cof[3][3];
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)f[i][j]=x[j+1][i]-x[0][i];
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)
        cof[i][j]=f[(i+1)%3][(j+1)%3]*f[(i+2)%3][(j+2)%3]
                 -f[(i+1)%3][(j+2)%3]*f[(i+2)%3][(j+1)%3];
    double J=0,norm=0;
    for(int j=0;j<3;++j)J+=f[0][j]*cof[0][j];
    for(const auto& row:cof)for(double v:row)norm+=v*v;
    if(!(J>0))throw std::runtime_error("Oracle invalid determinant");
    if(huang)return (norm*norm*norm/(3*std::pow(J,5))+9/J+18*J-36)/6;
    return (.5*norm/J+J-1-std::log(J))/6;
}
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
}
int main() {
    try {
        Geometry reference{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
        Geometry current{{{.13,.04,-.02},{1.2,.16,.01},{.07,.91,.12},{.21,.08,1.4}}};
        const auto g=tet4_geometry(reference);
        for(bool huang:{false,true}) {
            const auto e=huang?huang_element(g,current,true):regularized_winslow_element(g,current,true);
            require(std::abs(e.strain_energy-energy(current,huang))<1e-11,"Inverse-map energy");
            const double h=2e-5;
            for(int k=0;k<12;++k) {
                auto plus=current,minus=current;
                plus[k/3][k%3]+=h;minus[k/3][k%3]-=h;
                const auto fd=(energy(plus,huang)-energy(minus,huang))/(2*h);
                require(std::abs(fd-e.residual[k])<2e-8*std::max(1.,std::abs(fd)),"Inverse-map gradient FD");
                for(int l=0;l<12;++l) {
                    auto pp=plus,pm=plus,mp=minus,mm=minus;
                    pp[l/3][l%3]+=h;pm[l/3][l%3]-=h;
                    mp[l/3][l%3]+=h;mm[l/3][l%3]-=h;
                    const auto fd2=(energy(pp,huang)-energy(pm,huang)-energy(mp,huang)+energy(mm,huang))/(4*h*h);
                    require(std::abs(fd2-e.tangent[12*k+l])<3e-6*std::max(1.,std::abs(fd2)),"Inverse-map Hessian FD");
                }
            }
        }
        const auto rest=huang_element(g,reference,true);
        require(std::abs(rest.strain_energy)<1e-13,"Huang stress-free target energy");
        for(double v:rest.residual)require(std::abs(v)<1e-13,"Huang stress-free target residual");
        Space3::Tensor<double> d{{1,0,0,0,1,0,0,0,1}};
        validate_metric(d);const auto k=tensor_diffusion(g,d);
        const auto old=vector_laplace(g);
        for(int i=0;i<144;++i)require(std::abs(k[i]-old[i])<1e-15,"Identity metric diffusion");
        d[4]=-1;bool rejected=false;
        try{validate_metric(d);}catch(const std::invalid_argument&){rejected=true;}
        require(rejected,"Non-SPD metric rejection");
        std::cout<<"Independent Winslow energy/tangent and diffusion checks passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
