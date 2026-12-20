#include "eonsim/fsi_element.hpp"
#include "eonsim/time_integration.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
using namespace eonsim;
using State=Tet4Ale::State<double>;
void require(bool pass,const char* message) {
    if(!pass) throw std::runtime_error(message);
}

void verify_config(const std::filesystem::path& sample) {
    std::ifstream input(sample);
    std::ostringstream buffer;
    buffer<<input.rdbuf();
    const std::string original=buffer.str(),model="  stabilization_model: regular_tet";
    const auto pos=original.find(model);
    require(pos!=std::string::npos,"Missing regular-Tet sample");
    require(!read_config(sample).fsi.svfsi_grad_div,"Default must be off");
    auto parse=[&](std::string replacement) {
        auto text=original;
        text.replace(pos,model.size(),replacement);
        const std::filesystem::path path="verify-svfsi-grad-div-case.yaml";
        {std::ofstream out(path); out<<text; require(bool(out),"Cannot write test case");}
        try {
            auto cfg=read_config(path);
            std::filesystem::remove(path);
            return cfg.fsi.svfsi_grad_div;
        } catch(...) {
            std::filesystem::remove(path);
            throw;
        }
    };
    require(parse(model+"\n  svfsi_grad_div: true"),"Explicit true ignored");
    require(!parse(model+"\n  svfsi_grad_div: false"),"Explicit false ignored");
    for(const auto& bad:{std::string("  stabilization_model: volume\n  svfsi_grad_div: true"),
                         std::string("  stabilization_model: svfsi_vms\n  svfsi_grad_div: true"),
                         model+"\n  svfsi_grad_div: nonsense",model+"\n  svfsi_grad_div: true\n  grad_div_viscosity: 1"}) {
        bool rejected=false;
        try {(void)parse(bad);} catch(const std::exception&) {rejected=true;}
        require(rejected,"Incompatible stabilization config accepted");
    }
}

void verify_cell(const std::filesystem::path& path) {
    std::ifstream in(path);
    int version,cell,faces;
    double h,rho,mu,beta,load;
    in>>version>>cell>>faces>>h>>rho>>mu>>beta>>load;
    require(in&&version==1&&cell==103000&&faces==1,"Wrong reference fixture");
    Tet4Topology::Nodal<Point> X{},d{},w{},u{},acceleration{};
    Tet4Topology::Nodal<double> p{};
    const std::array<int,4> nodes{674,1185,697,11097};
    for(int a=0;a<4;++a) {
        int id; in>>id;
        for(auto* vec:{&X[a],&d[a],&u[a]}) for(auto& x:*vec) in>>x;
        in>>p[a];
        for(auto* vec:{&acceleration[a],&w[a]}) for(auto& x:*vec) in>>x;
        require(in&&id==nodes[a],"Unexpected local vertex order");
    }
    FsiElementData data(X);
    const AlphaStep flow(h,.5,false),grid(h,.5,true);
    const auto wall=AlphaStep::svfsi_wall(h,.5);
    data.fluid={rho,mu,flow.effective_dt(),0.,true,0.};
    data.regular_metric_dt=h;
    data.inlet_pressure=load; data.backflow_stabilization=beta; data.inlet_faces={{0,1,2}};
    State x{};
    for(int a=0;a<4;++a) {
        data.node_mesh_dt[a]=nodes[a]==697?wall.displacement_dt():grid.displacement_dt();
        x[Tet4Ale::dof(a,3)]=p[a];
        for(int i=0;i<3;++i) {
            x[Tet4Ale::dof(a,i)]=u[a][i];
            x[Tet4Ale::dof(a,4+i)]=d[a][i];
            data.previous_mesh[a][i]=d[a][i]-data.node_mesh_dt[a]*w[a][i];
            data.previous_fluid[Tet4Flow::dof(a,i)]=u[a][i]-data.fluid.dt*acceleration[a][i];
        }
    }
    const auto baseline=fsi_element(data,x);
    data.svfsi_grad_div_dt=h;
    auto incompatible=data;
    incompatible.residual_vms=true;
    bool mixed=false;
    try { (void)fsi_element_residual(incompatible,x); } catch(const std::runtime_error&) { mixed=true; }
    require(mixed,"Incompatible VMS and svFSI grad-div terms accepted");
    const auto result=fsi_element(data,x);
    const auto residual=fsi_element_residual(data,x);
    // Recorded in receipts/1-common/103000.{svfsi,eon-volume}.txt at the
    // exact stage in the fixture. Other weak terms cancel in on-minus-off.
    const double sv[4][3]={{-.5976889601577029,-4.152401239889391,5.215047306637845},
        {3.208088083653128,3.1282941842703664,-1.376388846881949},
        {-2.610399123495425,1.024107055619024,1.119893583226457},{0.,4.663993929312942e-16,-4.958552042982354}};
    const double eon[4][3]={{-.7165952714925487,-4.978494320958195,6.252546875820804},
        {3.846316235573178,3.750647861547076,-1.65021241006433},
        {-3.129720964080629,1.2278464594111194,1.3426890904981412},{0.,0.,-5.945023556254616}};
    double max_delta_error=0;
    for(int row=0;row<Tet4Ale::dofs;++row) {
        const auto a=Tet4Ale::node(row),c=Tet4Ale::component(row);
        const double expected=c<3?sv[a][c]-eon[a][c]:0.;
        const auto diff=residual[row]-baseline.residual[row];
        require(std::abs(residual[row]-result.residual[row])<2e-12,"Residual/AD primal mismatch");
        require(std::abs(diff-expected)<2e-11,"Unexpected single-term residual difference");
        max_delta_error=std::max(max_delta_error,std::abs(diff-expected));
        if(c>=3) require(result.residual[row]==baseline.residual[row],"Changed continuity or mesh row");
        for(int b=0;b<4;++b) {
            const auto k=Tet4Ale::matrix(row,Tet4Ale::dof(b,3));
            require(result.tangent[k]==baseline.tangent[k],"Changed analytic pressure column");
        }
    }

    // Compare the derivative of the *isolated change*, including ALE gradients,
    // moving relative velocity, tauC(q), and volume. Also check the full Jv.
    double max_direction_error=0;
    for(int group=0;group<3;++group) {
        State direction{},xp=x,xm=x;
        constexpr double eps=1e-4;
        for(int k=0;k<Tet4Ale::dofs;++k) {
            const int c=Tet4Ale::component(k);
            const int field=c<3?0:c==3?1:2;
            if(field==group) direction[k]=(c<3?1.:c==3?300.:.004)*std::sin(.73*(k+1));
            xp[k]+=eps*direction[k]; xm[k]-=eps*direction[k];
        }
        const auto rp=fsi_element_residual(data,xp),rm=fsi_element_residual(data,xm);
        auto old=data; old.svfsi_grad_div_dt=0;
        const auto op=fsi_element_residual(old,xp),om=fsi_element_residual(old,xm);
        for(int i=0;i<Tet4Ale::dofs;++i) {
            double full=0,delta=0;
            for(int k=0;k<Tet4Ale::dofs;++k) {
                const auto slot=Tet4Ale::matrix(i,k);
                full+=result.tangent[slot]*direction[k];
                delta+=(result.tangent[slot]-baseline.tangent[slot])*direction[k];
            }
            const double fd=(rp[i]-rm[i])/(2*eps);
            const double fd_delta=((rp[i]-op[i])-(rm[i]-om[i]))/(2*eps);
            require(std::abs(fd-full)<3e-7*(1+std::abs(full)),"Full directional derivative mismatch");
            require(std::abs(fd_delta-delta)<3e-8*(1+std::abs(delta)),"Grad-div directional derivative mismatch");
            max_direction_error=std::max(max_direction_error,std::abs(fd_delta-delta));
        }
    }
    bool rejected=false;
    try {(void)fsi_prepare_action(data,x);} catch(const std::runtime_error& e) {
        rejected=std::string(e.what()).find("grad-div")!=std::string::npos;
    }
    require(rejected,"Unsupported partial assembly cache accepted");
    std::cout<<std::setprecision(10)<<"cell="<<cell<<" max_grad_div_delta_error="<<max_delta_error
             <<" max_direction_delta_error="<<max_direction_error<<'\n';
}
}

int main(int argc,char** argv) {
    try {
        require(argc==3,"Expected Tet4 fixture and baseline YAML");
        verify_config(argv[2]); verify_cell(argv[1]);
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
}
