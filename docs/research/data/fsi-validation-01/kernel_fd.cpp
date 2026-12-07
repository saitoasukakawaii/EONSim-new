#include "eonsim/fsi_element.hpp"
#include "eonsim/hyperelastic.hpp"
#include "eonsim/solid_element.hpp"
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace eonsim;

// Run only on smooth branches. The face opposite vertex 3 has outward normal near -z.
template<std::size_t N, class Evaluate>
void sweep(const char* name, const std::array<double,N>& x,
           const std::array<double,N>& direction, const std::array<double,N*N>& jac,
           Evaluate residual) {
    std::array<double,N> jv{};
    double scale=0;
    for(std::size_t i=0;i<N;++i) {
        for(std::size_t j=0;j<N;++j) jv[i]+=jac[i*N+j]*direction[j];
        scale=std::hypot(scale,jv[i]);
    }
    if(!(scale>0)) throw std::runtime_error("Zero reference norm");
    for(int k=1;k<=13;++k) {
        const double h=std::pow(10.,-k);
        auto plus=x,minus=x;
        for(std::size_t j=0;j<N;++j) {
            plus[j]+=h*direction[j];
            minus[j]-=h*direction[j];
        }
        const auto rp=residual(plus),rm=residual(minus);
        double abs_error=0,fd_norm=0;
        for(std::size_t i=0;i<N;++i) {
            const double d=(rp[i]-rm[i])/(2*h);
            abs_error=std::hypot(abs_error,d-jv[i]);
            fd_norm=std::hypot(fd_norm,d);
        }
        std::cout<<name<<','<<h<<','<<scale<<','<<fd_norm<<','<<abs_error<<','<<abs_error/scale<<'\n';
    }
}

void material_samples() {
    const Space3::Tensor<double> direction{.61,-.14,.42,.23,-.53,.31,-.38,.39,.48};
    const std::array<Space3::Tensor<double>,6> samples{{
        {1e-18,0,0,0,0,0,0,0,0}, {-1e-18,0,0,0,0,0,0,0,0},
        {.06,0,0,0,.06,0,0,0,.06}, {-.06,0,0,0,-.06,0,0,0,-.06},
        {0,.12,0,0,0,0,0,0,0}, {.12,.13,-.03,.07,-.10,.05,-.03,.07,.04}
    }};
    std::cout<<std::setprecision(17)<<"sample,component,H,V,W,P,Av\n";
    for(std::size_t n=0;n<samples.size();++n) {
        const auto m=nhk_m94_from_displacement_gradient(samples[n],1e7,.3);
        for(int i=0;i<9;++i) {
            double av=0;
            for(int j=0;j<9;++j) av+=m.tangent[9*i+j]*direction[j];
            std::cout<<n<<','<<i<<','<<samples[n][i]<<','<<direction[i]<<','<<m.energy
                     <<','<<m.first_piola[i]<<','<<av<<'\n';
        }
    }
}

int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--material-samples") {
        material_samples();
        return 0;
    }
    std::cout<<std::setprecision(17)<<"kernel,h,jv_norm,fd_norm,absolute_error,relative_error\n";
    const Space3::Tensor<double> H{.12,.13,-.03,.07,-.10,.05,-.03,.07,.04};
    const Space3::Tensor<double> V{.61,-.14,.42,.23,-.53,.31,-.38,.39,.48};
    const auto material=nhk_m94_from_displacement_gradient(H,1e7,.3);
    sweep("M94_dP",H,V,material.tangent,[](const auto& trial) {
        return nhk_m94_from_displacement_gradient(trial,1e7,.3,false).first_piola;
    });
    const Tet4Topology::Nodal<Point> xyz{{{0.,0.,0.},{1.,.02,0.},{.01,1.,0.},{0.,0.,1.1}}};
    const auto g=tet4_geometry(xyz);
    Tet4Vector::State<double> d{},v{},v0{},direction{};
    for(int i=0;i<Tet4Vector::dofs;++i) {
        d[i]=.04*std::sin(i+.2); v[i]=.14*std::cos(i+.51);
        v0[i]=.08*std::cos(i+.9); direction[i]=.6*std::sin(i*.83+.27);
    }
    const double dt=.02;
    const SolidParameters p{1e7,.3,1.,(8./15)*dt,SolidLaw::nhk_m94,(49./96)*dt};
    sweep("solid_stage",v,direction,solid_element(g,p,v,d,v0,true).tangent,[&](const auto& trial) {
        return solid_element(g,p,trial,d,v0,false).residual;
    });
    FsiElementData cell(xyz);
    cell.fluid={1.,.04,(8./15)*dt,0.,true,0.};
    cell.regular_metric_dt=dt; cell.inlet_faces={{0,1,2}};
    cell.inlet_pressure=5e4; cell.backflow_stabilization=.2;
    Tet4Ale::State<double> state{},mesh_dir{},flow_dir{},pressure_dir{};
    Tet4Vector::State<double> accepted_mesh{};
    for(int a=0;a<4;++a) {
        cell.node_mesh_dt[a]=(a%2==0?49./96:8./15)*dt;
        for(int c=0;c<3;++c) {
            const int u=Tet4Ale::dof(a,c),m=Tet4Ale::dof(a,Tet4Ale::mesh_offset+c);
            state[u]=(c==2?1.:.1)+.09*std::cos(a+c+.1);
            state[m]=.0005*std::sin(a+.41*c);
            accepted_mesh[3*a+c]=.5*state[m];
            cell.previous_mesh[a][c]=accepted_mesh[3*a+c];
            cell.previous_fluid[Tet4Flow::dof(a,c)]=.04*std::sin(a+c+.3);
            mesh_dir[m]=.011*std::cos(2*a+.57*c);
            flow_dir[u]=.25*std::sin(a+.7*c+.8);
        }
        state[Tet4Ale::dof(a,3)]=3.+.1*a;
        pressure_dir[Tet4Ale::dof(a,3)]=.7*std::cos(a+.2);
    }
    const FsiStepMeshElasticity mesh(xyz,accepted_mesh,.3);
    cell.step_mesh_elasticity=&mesh;
    const auto run=[&](const char* name, const auto& dir) {
        sweep(name,state,dir,fsi_element(cell,state).tangent,[&](const auto& trial) {
            return fsi_element_residual(cell,trial);
        });
    };
    run("ALE_loaded_geometry",mesh_dir);
    // Remove the large constant pressure load to resolve the small volume/face velocity derivatives.
    cell.inlet_pressure=0;
    run("ALE_unloaded_geometry",mesh_dir);
    run("ALE_velocity",flow_dir);
    run("ALE_pressure",pressure_dir);
}
