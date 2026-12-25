#include "eonsim/valve/output.hpp"
#include "eonsim/valve/distributed.hpp"
#include <petscsys.h>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
int integer(const std::string& s) {
    std::size_t end=0;
    int n=std::stoi(s,&end);
    if(end!=s.size() || n<=0 || n>1000000) throw std::invalid_argument("invalid count "+s);
    return n;
}
double number(const std::string& s) {
    std::size_t end=0;
    double v=std::stod(s,&end);
    if(end!=s.size()) throw std::invalid_argument("invalid number "+s);
    return v;
}
}
int run(int argc,char** argv,int rank,int ranks) {
    using namespace eonsim::valve;
    try {
        if(argc<2 || std::string(argv[1])=="--help") {
            if(!rank) std::cerr<<"eonsim_valve single|double|triple|elastic|root [--steps N] [--dt T] "
                "[--scheme be|bdf2] [--metric-dt T] [--ib penalty|multiplier|linear] [--moment-compliance C] [--period T] [--closing-bias B] [--pressure P] [--sectors N] [--quadrature exact|N] [--normal B] "
                "[--tangential B] [--young E] [--wall-young E] [--thickness H] [--contact K] [--setback S] [--gap-flux N] "
                "[--viscosity V] [--vtk PREFIX] [--stride N] [--check-jacobian] [--solver petsc|dense] [--petsc OPTIONS...]\n";
            return argc<2?2:0;
        }
        Parameters p;
        const std::string mode=argv[1];
        if(mode=="single") p.model=Case::single;
        else if(mode=="double") p.model=Case::double_valve;
        else if(mode=="triple") p.model=Case::triple;
        else if(mode=="elastic") p.model=Case::elastic;
        else if(mode!="root") throw std::invalid_argument("unknown case "+mode);
        std::string prefix;
        int steps=48,stride=1;
        bool check=false,distributed=true;
        for(int i=2;i<argc;++i) {
            const std::string key=argv[i];
            if(key=="--check-jacobian") { check=true; continue; }
            if(++i>=argc) throw std::invalid_argument("missing value for "+key);
            const std::string val=argv[i];
            if(key=="--solver") {
                if(val!="petsc" && val!="dense") throw std::invalid_argument("choose petsc or dense");
                distributed=val=="petsc";
            } else if(key=="--scheme") {
                if(val!="be" && val!="bdf2") throw std::invalid_argument("choose be or bdf2");
                p.bdf2=val=="bdf2";
            } else if(key=="--ib") {
                if(val!="penalty" && val!="multiplier" && val!="linear")
                    throw std::invalid_argument("choose penalty, multiplier or linear");
                p.multiplier=val!="penalty";
                p.linear_multiplier=val=="linear";
            } else if(key=="--moment-compliance") p.moment_compliance=number(val);
            else if(key=="--metric-dt") p.metric_dt=number(val);
            else if(key=="--steps") steps=integer(val);
            else if(key=="--sectors") p.sectors=integer(val);
            else if(key=="--quadrature") p.quadrature=val=="exact"?0:integer(val);
            else if(key=="--dt") p.dt=number(val);
            else if(key=="--period") p.period=number(val);
            else if(key=="--closing-bias") p.closing_bias=number(val);
            else if(key=="--pressure") p.pressure=number(val);
            else if(key=="--normal") p.normal=number(val);
            else if(key=="--tangential") p.tangential=number(val);
            else if(key=="--young") p.young=number(val);
            else if(key=="--wall-young") p.wall_young=number(val);
            else if(key=="--gap-flux") p.gap_resolution=integer(val);
            else if(key=="--setback") p.setback=number(val);
            else if(key=="--contact") p.contact_k=number(val);
            else if(key=="--viscosity") p.viscosity=number(val);
            else if(key=="--thickness") p.thickness=number(val);
            else if(key=="--vtk") prefix=val;
            else if(key=="--stride") stride=integer(val);
            else throw std::invalid_argument("unknown option "+key);
        }
        if(!distributed && ranks!=1)
            throw std::invalid_argument("dense reference requires one MPI rank");
        if(check) {
            const double e=check_linearization(p);
            if(!rank) std::cerr<<"scaled Jv error="<<e<<'\n';
            if(!(e<1.e-6)) throw std::runtime_error("coupled tangent check failed");
        }
        std::cout<<std::setprecision(12);
        if(!rank) std::cout<<"step,t,load,inlet,outlet,dVdt,imbalance,tip_radius,tip_z,wall_max,"
            "contact_pairs,penetration,slip_rms,penalty_power,shell_energy,min_volume_ratio,residual,newton,retries,"
            "leaflet_pairs,last_dt,mesh_flux,continuity_error,ib_flux,ib_abs_flux,"
            "ib_max_face_flux,ib_max_linear_moment,ib_constraint_power,ib_moment_power";
        if(!rank && p.gap_resolution)
            std::cout<<",gap_net,gap_abs,gap_outer_net,gap_outer_abs,gap_outer_area,"
                        "gap_center_net,gap_center_abs,gap_center_area";
        if(!rank) std::cout<<'\n';
        Observer frame;
        if(!prefix.empty()) frame=[&](int k,const Anatomy& m,const State& s,const Diagnostics&) {
            Points grid=m.grid;
            for(std::size_t j=0;j<grid.size();++j) for(int c=0;c<3;++c) grid[j][c]+=s.displacement[j][c];
            write_frame(prefix,k,s.time,grid,m.fluid,m.wall,s.velocity,s.pressure,s.displacement,
                        s.x,m.faces,s.v,m.label);
        };
        const Monitor monitor=[&](int k,double time,const Diagnostics& d) {
            std::cout<<k<<','<<time<<','<<d.load<<','<<d.flow_in<<','<<d.flow_out<<','<<d.volume_rate
                <<','<<d.flow_in-d.flow_out-d.volume_rate<<','<<d.tip_radius<<','<<d.tip_height<<','<<d.wall_motion
                <<','<<d.contact.active<<','<<d.contact.penetration<<','<<d.ib.slip<<','<<d.ib.power
                <<','<<d.energy<<','<<d.min_volume_ratio<<','<<d.residual<<','<<d.iterations<<','<<d.retries
                <<','<<d.contact.interfaces()<<','<<d.last_dt<<','<<d.mesh_flux
                <<','<<d.flow_in-d.flow_out-d.mesh_flux<<','<<d.ib.flux<<','<<d.ib.abs_flux
                <<','<<d.ib.max_face_flux()<<','<<d.ib.max_linear_moment()
                <<','<<d.ib.constraint_power<<','<<d.ib.moment_power;
            if(p.gap_resolution) {
                const auto& a=d.gaps.outer;
                const auto& b=d.gaps.center;
                std::cout<<','<<a.net+b.net<<','<<a.absolute+b.absolute
                         <<','<<a.net<<','<<a.absolute<<','<<a.area
                         <<','<<b.net<<','<<b.absolute<<','<<b.area;
            }
            std::cout<<'\n';
        };
        if(distributed) {
            const auto stats=solve_distributed(PETSC_COMM_WORLD,p,steps,frame,stride,monitor);
            if(!rank) std::cerr<<"PETSc ranks="<<ranks<<" dofs="<<stats.global
                <<" KSP_iterations="<<stats.linear_iterations<<" COO_plans="<<stats.graph_builds
                <<" max_true_relative_residual="<<stats.worst_linear_relative_residual<<'\n';
        } else solve(p,steps,[&](int k,const Anatomy& m,const State& s,const Diagnostics& d){
            monitor(k,s.time,d);
            if(frame && (k%stride==0 || k==steps)) frame(k,m,s,d);
        });
    } catch(const std::exception& ex) {
        if(!rank) std::cerr<<"eonsim_valve: "<<ex.what()<<'\n';
        return 1;
    }
    return 0;
}

int main(int argc,char** argv) {
    // Keep case flags distinct from native PETSc options and MPI launch flags.
    std::vector<char*> args{argv[0]};
    for(int i=1;i<argc;++i) if(std::string(argv[i])=="--petsc") {
        args.insert(args.end(),argv+i+1,argv+argc);
        argc=i;
        break;
    }
    int count=static_cast<int>(args.size());
    args.push_back(nullptr);
    auto* options=args.data();
    if(PetscInitialize(&count,&options,nullptr,nullptr)) return 1;
    PetscPushErrorHandler(PetscReturnErrorHandler,nullptr);
    int rank=0,ranks=1;
    MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
    MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
    const int result=run(argc,argv,rank,ranks);
    PetscPopErrorHandler();
    return PetscFinalize()?1:result;
}
