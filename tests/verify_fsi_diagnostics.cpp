#include "eonsim/fsi_diagnostics.hpp"
#include "eonsim/fsi.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/fluid.hpp"
#include "eonsim/time_step.hpp"
#include <petscsys.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace eonsim;
namespace {
void check_follower_pressure(bool quad) {
    const auto require=[](bool ok) {
        if(!ok) throw std::runtime_error("Solid follower pressure face check failed");
    };
    MeshPartition mesh;
    MPI_Comm_rank(PETSC_COMM_WORLD,&mesh.rank);
    MPI_Comm_size(PETSC_COMM_WORLD,&mesh.ranks);
    mesh.general3d=quad;
    AlgebraLayout layout;
    // Leave rank zero without any local faces in the two-rank test.
    const bool active=mesh.rank==mesh.ranks-1;
    if(active) {
        mesh.nodes={{1,{0,0,0}},{2,{1,0,0}},{3,{0,1,0}},{4,{1,1,0}},{5,{0,0,-1}}};
        mesh.owned_nodes=mesh.nodes.size();
        mesh.node_boundary_tags.resize(mesh.owned_nodes);
        if(quad) mesh.faces3.push_back({1,{0,1,3,2},7,4});
        else {
            mesh.cells.push_back({1,{0,2,1,4},1});
            mesh.boundary.push_back({1,{0,2,1},7}); // Inward input winding, outward is +z.
        }
        for(int n=0;n<5;++n) for(int c=0;c<3;++c) layout.local_to_global.push_back(3*(4-n)+c);
    }
    FluidBoundary b;
    b.tag=7; b.type=FluidBoundary::Type::follower_pressure; b.pressure=4;
    const auto plan=prepare_vector_boundaries(PETSC_COMM_WORLD,mesh,layout,{b},3,false);
    require(plan.loads.empty()&&plan.followers.size()==std::size_t(active));
    // The shared boundary API must never add pressure rows to displacement data.
    for(bool mean:{false,true}) {
        bool rejected=false;
        const auto gauge=mean?std::optional<PressureGauge>{}:PressureGauge{1,0};
        try { prepare_vector_boundaries(PETSC_COMM_WORLD,mesh,layout,{b},3,false,gauge,mean); }
        catch(const std::runtime_error& e) {
            rejected=std::string(e.what()).find("velocity-pressure layout")!=std::string::npos;
        }
        require(rejected);
    }
    FluidConfig config;
    config.boundaries={b};
    const auto signature=fluid_boundary_signature(config);
    config.boundaries[0].type=FluidBoundary::Type::pressure;
    require(signature!=fluid_boundary_signature(config));
    if(!active) return;
    const auto& face=plan.followers.front();
    require(face.dofs==(quad?12:9));
    std::vector<double> x(15),v(15);
    for(int n=0;n<4;++n) {
        const auto& p=mesh.nodes[n].position;
        // Warp the square into (2r,3s,0.4rs). Rotate the triangle into the xz plane.
        x[3*n]=p[0];
        x[3*n+1]=(quad?2.:-1.)*p[1];
        x[3*n+2]=quad?.4*p[0]*p[1]:3.*p[1];
    }
    for(std::size_t i=0;i<v.size();++i) v[i]=std::cos(.62*i);
    const auto initial=face.evaluate(std::vector<double>(15),1.,false);
    const auto result=face.evaluate(x,.5,true);
    const auto action=face.action(x,v,.5);
    require(result.residual==face.evaluate(x,.5,false).residual);
    require(initial.tangent==std::array<double,144>{});
    for(int a=0;a<face.dofs/3;++a) {
        const int n=face.nodes[a];
        require(std::abs(initial.residual[3*a+2]-(quad?1.:2./3))<2e-14);
        // Integrate A=(-1.2s,-0.8r,6) against each bilinear test function.
        const auto& p=mesh.nodes[n].position;
        const Point exact=quad?Point{-.2*(1+p[1]),-(.4/3)*(1+p[0]),3}:Point{0,-2,0};
        for(int c=0;c<3;++c) {
            require(face.ids[3*a+c]==layout.local_to_global[3*n+c]);
            require(std::abs(result.residual[3*a+c]-exact[c])<2e-14);
        }
    }
    std::array<double,12> product{};
    double skew=0;
    for(int j=0;j<face.dofs;++j) {
        const int slot=3*face.nodes[j/3]+j%3;
        constexpr double h=1e-5;
        auto xp=x,xm=x;
        xp[slot]+=h; xm[slot]-=h;
        const auto rp=face.evaluate(xp,.5,false),rm=face.evaluate(xm,.5,false);
        for(int i=0;i<face.dofs;++i) {
            const double t=result.tangent[i*face.dofs+j];
            require(std::abs((rp.residual[i]-rm.residual[i])/(2*h)-t)<2e-10);
            product[i]+=t*v[slot];
            skew=std::max(skew,std::abs(t-result.tangent[j*face.dofs+i]));
        }
    }
    require(skew>.1);
    for(int i=0;i<face.dofs;++i) require(std::abs(action[i]-product[i])<2e-14);
    // A folded corner can evade all interior quadrature points.
    x.assign(15,0.);
    x[quad?9:3]=quad?-1.01:-1.;
    for(int path=0;path<3;++path) {
        bool rejected=false;
        try {
            if(path==2) (void)face.action(x,v,0.);
            else (void)face.evaluate(x,0.,path==1);
        } catch(const StepRejected&) { rejected=true; }
        require(rejected);
    }
}
}
int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    try {
        check_follower_pressure(false);
        check_follower_pressure(true);
        auto check=[](bool ok){if(!ok) throw std::runtime_error("FSI diagnostic oracle failed");};
        Tet4Topology::Nodal<Point> ref{Point{0,0,0},Point{1,0,0},Point{0,1,0},Point{0,0,1}},current=ref;
        for(auto& x:current){x[0]*=2;x[1]*=3;x[2]*=4;}
        check(std::abs(fsi_volume_ratio(ref,current)-24)<1e-12);
        // The inclined face has area sqrt(61) and outward normal (6,4,3)/sqrt(61).
        // Off-diagonal velocity gradients contribute to its normal viscous stress.
        Tet4Topology::Nodal<Point> flow;
        Tet4Topology::Nodal<double> pressure;
        for(int a=0;a<4;++a) {
            const auto& x=current[a];
            flow[a]={1+2*x[1],-1+x[2],2-x[0]};
            pressure[a]=1+x[0]+2*x[1]-x[2];
        }
        const double area=std::sqrt(61.);
        const auto inclined=fsi_pressure_face_integrals(current,flow,pressure,0,1.5);
        const auto left=fsi_pressure_face_integrals(current,flow,pressure,1,1.5);
        const std::array<double,4> inclined_exact{area,area*7/3,area*(-7./3+126./61),70./3};
        const std::array<double,4> left_exact{6,10,-10,-18};
        for(std::size_t i=0;i<inclined.size();++i) {
            check(std::abs(inclined[i]-inclined_exact[i])<1e-12);
            check(std::abs(left[i]-left_exact[i])<1e-12);
        }
        // Three-axis moving tetrahedron: V(t) is cubic, unlike the coarse wall pilot.
        const double t=.37;Tet4Topology::Nodal<Point> moving{},speed{};
        for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
            moving[a][c]=(1+(c+1)*t)*ref[a][c]+.2*t;
            speed[a][c]=(c+1)*ref[a][c]+.2;
        }
        const auto mass=fsi_tet_mass_observation(moving,speed);
        const double exact_volume=(1+t)*(1+2*t)*(1+3*t)/6;
        const double exact_rate=((1+2*t)*(1+3*t)+2*(1+t)*(1+3*t)+3*(1+t)*(1+2*t))/6;
        double surface=0;for(int i=2;i<6;++i)surface+=mass[i];
        check(std::abs(mass[0]-exact_volume)<1e-12);
        check(std::abs(mass[1]-exact_rate)<1e-12&&std::abs(surface-exact_rate)<1e-12);
        // Translation has nonzero individual face fluxes but zero total volume rate.
        for(auto& u:speed)u={.2,-.4,.7};
        const auto translation=fsi_tet_mass_observation(moving,speed);
        surface=0;for(int i=2;i<6;++i)surface+=translation[i];
        check(std::abs(translation[1])<1e-12&&std::abs(surface)<1e-12);
        auto stage=ref,endpoint=ref;stage[1][0]=.25;endpoint[1][0]=-.5;
        check(fsi_volume_ratio(ref,stage)>0);bool rejected=false;
        try{(void)fsi_volume_ratio(ref,endpoint);}catch(const StepRejected&){rejected=true;}check(rejected);
        Tri3Topology::Nodal<Point> face{Point{0,0,0},Point{2,0,0},Point{0,3,0}},moved=face,d{},v{};
        for(int a=0;a<3;++a){d[a]={face[a][0],2*face[a][1],1};v[a]={2,3,4};for(int c=0;c<3;++c)moved[a][c]+=d[a][c];}
        auto obs=fsi_surface_observation(face,moved,d,v);
        check(std::abs(obs[0]-3)<1e-12&&std::abs(obs[1]-18)<1e-12);
        check(std::abs(obs[2]-2)<1e-12&&std::abs(obs[3]-6)<1e-12&&std::abs(obs[7]-12)<1e-12);
        MeshPartition mesh;MPI_Comm_rank(PETSC_COMM_WORLD,&mesh.rank);MPI_Comm_size(PETSC_COMM_WORLD,&mesh.ranks);
        // Stop on communicator disagreement before layout or projection
        // validation. The intentionally empty mesh must never be consumed.
        if(mesh.ranks==2) {
            for(const char* key:{"-fluid_domain_report","-fluid_boundary_history","inspect"}) {
                Config config;
                const bool inspect=std::string(key)=="inspect";
                if(inspect)config.inspect=mesh.rank!=0;
                else EONSIM_PETSC(PetscOptionsSetValue(nullptr,key,mesh.rank?"true":"false"));
                bool caught=false;
                try {(void)solve_fluid(PETSC_COMM_WORLD,mesh,config);}
                catch(const std::runtime_error& error) {
                    caught=std::string(error.what()).find("Fluid execution options differ between ranks")!=std::string::npos;
                }
                if(!inspect)EONSIM_PETSC(PetscOptionsClearValue(nullptr,key));
                check(caught);
            }
            auto expect_failure=[&](const Config& config,const char* message) {
                bool caught=false;
                try {(void)solve_fsi(PETSC_COMM_WORLD,mesh,config);}
                catch(const std::runtime_error& error) {caught=std::string(error.what()).find(message)!=std::string::npos;}
                check(caught);
            };
            for(const char* key:{"-fsi_coo","-fsi_residual_coo","-fsi_assembly_report","-fsi_overlap",
                                 "-verify_reference_projection_action"}) {
                EONSIM_PETSC(PetscOptionsSetValue(nullptr,key,mesh.rank?"true":"false"));
                expect_failure(Config{},"FSI execution options differ between ranks");
                EONSIM_PETSC(PetscOptionsClearValue(nullptr,key));
            }
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-fsi_threads",mesh.rank?"0":"1"));
            expect_failure(Config{},"-fsi_threads must be between");
            EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-fsi_threads"));
            Config different;
            different.time_control.events={mesh.rank?.02:.04};
            expect_failure(different,"FSI time controls differ between ranks");
        }
        check(mesh.ranks<=2);mesh.nodes.resize(5);for(int i=0;i<5;++i)mesh.nodes[i].global_id=i+1;
        if(mesh.rank==0) mesh.cells.push_back({1,{0,1,2,3},10});
        if(mesh.ranks==1||mesh.rank==1) mesh.cells.push_back({2,{0,2,1,4},10});
        auto faces=fsi_interface_faces(PETSC_COMM_WORLD,mesh,std::vector<bool>(5,true),0);
        int count=faces.size(),total;MPI_Allreduce(&count,&total,1,MPI_INT,MPI_SUM,PETSC_COMM_WORLD);check(total==6);
        for(auto& c:mesh.cells) if(c.global_id==2) c.physical_tag=20;
        faces=fsi_interface_faces(PETSC_COMM_WORLD,mesh,std::vector<bool>(5,true),10);
        count=faces.size();MPI_Allreduce(&count,&total,1,MPI_INT,MPI_SUM,PETSC_COMM_WORLD);check(total==1);
        if(mesh.rank==0)std::cout<<"FSI geometry, affine surface and distributed face cancellation passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);}
    PetscFinalize();
}
