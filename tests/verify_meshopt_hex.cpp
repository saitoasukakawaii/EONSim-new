#include "eonsim/meshopt_hex.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
void require(bool valid,const char* msg){if(!valid)throw std::runtime_error(msg);}
std::vector<Point> unit_nodes(int p) {
    std::vector<Point> x;
    for(int k=0;k<=p;++k)for(int j=0;j<=p;++j)for(int i=0;i<=p;++i)
        x.push_back({double(i)/p,double(j)/p,double(k)/p});
    return x;
}
void local_check(int p) {
    auto x=unit_nodes(p);HexTarget t;
    const auto q=hex_quality(p,x);require(q.certified_minimum>.999999&&std::abs(q.volume-1)<1e-13,"Unit curved Hex certificate");
    const auto rest=hex_tmop_element(p,x,t,false);require(std::abs(rest.energy)<1e-13,"Unit Hex target energy");
    auto folded=x;for(auto& v:folded)v[0]=v[0]*v[0]-.05*v[0];
    bool rejected=false;try{(void)certify_hex_jacobian(p,folded);}catch(const std::exception&){rejected=true;}
    require(rejected,"Curved Hex negative between quadrature samples not rejected");
    const int n=p+1;const int center=1+n*(1+n);
    x[center][0]+=.027;x[center][1]-=.018;
    t.metric={{2,.1,.2,.1,1.3,0,.2,0,.8}};
    const auto e=hex_tmop_element(p,x,t,true);
    std::vector<double> d(3*x.size());
    for(std::size_t a=0;a<x.size();++a)for(int i=0;i<3;++i)d[3*a+i]=.05*std::sin(double(3*a+i+1));
    auto xp=x,xm=x;const double h=2e-6;
    double expected=0;
    for(std::size_t a=0;a<x.size();++a)for(int i=0;i<3;++i) {
        xp[a][i]+=h*d[3*a+i];xm[a][i]-=h*d[3*a+i];expected+=e.residual[3*a+i]*d[3*a+i];
    }
    const auto plus=hex_tmop_element(p,xp,t,false),minus=hex_tmop_element(p,xm,t,false);
    require(std::abs((plus.energy-minus.energy)/(2*h)-expected)<2e-8,"Hex target gradient FD");
    const auto jv=hex_tmop_action(p,x,t,d);
    for(std::size_t row=0;row<d.size();++row) {
        double dense=0;for(std::size_t col=0;col<d.size();++col)dense+=e.tangent[row*d.size()+col]*d[col];
        require(std::abs(dense-jv[row])<2e-10*(1+std::abs(dense)),"Hex dense/action mismatch");
        require(std::abs((plus.residual[row]-minus.residual[row])/(2*h)-jv[row])<2e-7*(1+std::abs(jv[row])),"Hex target tangent FD");
    }
}
MeshPartition cube() {
    MeshPartition m;m.general3d=true;const auto& top=cell_topology3d(8);
    for(int a=0;a<8;++a)m.nodes.push_back({10+a,top.reference[a]});
    Cell3D cell;cell.global_id=101;cell.physical_tag=10;cell.vertices=8;cell.nodes={0,1,2,3,4,5,6,7};m.cells3.push_back(cell);
    for(int f=0;f<6;++f) {
        BoundaryFace3D face;face.global_id=200+f;face.physical_tag=1;face.vertices=4;
        for(int a=0;a<4;++a)face.nodes[a]=top.face_nodes[f][a];m.faces3.push_back(face);
    }
    initialize_serial_partition(m);return m;
}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    try {
        const auto m=cube();
        for(int p:{2,3}) {
            local_check(p);
            const auto space=prepare_scalar_hex_space(m,{0},m,p);
            auto x=space.points;bool distorted=false;
            for(std::size_t a=0;a<x.size();++a)if(space.boundary_tags[a].empty()&&!distorted) {
                x[a][0]+=.025;x[a][1]-=.015;distorted=true;
            }
            require(distorted,"Missing Qp interior");
            HexOptions o;o.matrix_free=p==3;o.iterations=30;
            const auto r=optimize_hex(PETSC_COMM_WORLD,m,space,x,o);
            require(r.energy_after<r.energy_before&&r.after.sample_mean_ratio>r.before.sample_mean_ratio,
                    "Curved Hex target did not improve geometry");
            for(std::size_t a=0;a<x.size();++a) {
                if(!space.boundary_tags[a].empty())require(r.coordinates[a]==x[a],"Curved Hex boundary changed");
                for(int c=0;c<3;++c)require(std::abs(r.coordinates[a][c]-space.points[a][c])<2e-7,"Unit target coordinate mismatch");
            }
            std::cout<<"Q"<<p<<" target energy "<<r.energy_before<<" -> "<<r.energy_after
                     <<" certified minimum "<<r.after.certified_minimum<<'\n';
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);return 1;}
    return PetscFinalize()?1:0;
}
