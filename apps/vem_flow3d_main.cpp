#include "eonsim/vem_flow3d_transient2.hpp"
#ifdef EONSIM_VEM_WITH_PETSC
#include "eonsim/vem_flow3d_petsc.hpp"
#include <petscsys.h>
#endif
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace {
using namespace eonsim::flow3d;
constexpr const char* usage =
    "Usage: eonsim-vem-flow3d {shear|ale|ale-rotation|membrane|membrane-balanced|centroid|gradient|vortex|quadratic|quadratic-ns|vessel|quadratic-ale|quadratic-vessel|quadratic-rcr}"
    " output_prefix [n] [steps] [--bdf2] [--step-sizes=h1,h2,...]"
    " [--rcr=Rp,Rd,C[,reference,initial]] [--backflow=coefficient]"
    " [--matrix-free|--petsc-fieldsplit|--petsc-schur-gmres]\n"
    "  n >= 3 (default 3, vessel uses 8 sectors). Time flags and PETSc require a quadratic transient case.\n";

int positive(std::string_view arg) {
    int n=0;
    const auto end=arg.data()+arg.size();
    const auto parsed=std::from_chars(arg.data(),end,n);
    if(parsed.ec!=std::errc{}||parsed.ptr!=end||n<1)
        throw std::runtime_error("Expected a positive integer");
    return n;
}

Vector numbers(std::string_view args) {
    Vector sizes;
    for(;;) {
        const auto comma=args.find(',');
        const auto token=args.substr(0,comma);
        std::size_t end=0;
        const double h=std::stod(std::string(token),&end);
        if(end!=token.size()||!std::isfinite(h))
            throw std::runtime_error("Expected a finite number");
        sizes.push_back(h);
        if(comma==args.npos) break;
        args.remove_prefix(comma+1);
    }
    if(sizes.size()>std::numeric_limits<int>::max()) throw std::runtime_error("Too many values");
    return sizes;
}

bool tube_case(std::string_view name) {
    return name=="vessel"||name=="quadratic-vessel"||name=="quadratic-rcr";
}

Problem example(std::string_view name,int n,int steps) {
    if(n<3) throw std::runtime_error("Use at least three cells per axis");
    if(tube_case(name)) {
        Problem p;
        p.mesh=tube(n,2,1,3,true);
        p.vessel=vessel(1,.15,3,1.1,2,4);
        p.dt=.04;
        p.steps=steps;
        p.viscosity=.15;
        p.linear_tolerance=name=="vessel"?1e-10:1e-12;
        p.energy_balanced_ale=true;
        p.pressure_robust=p.rotational=name=="vessel";
        p.boundary=[](Point x,double t)->Point {
            return {0,0,(1-x[0]*x[0]-x[1]*x[1])*(x[2]==0?.3*t:.1*t)};
        };
        if(name=="quadratic-rcr") {
            p.outlet=RCR{.35,1.4,.2};
            p.backflow=.5;
            p.boundary=[](Point x,double t)->Point {
                const double a=.012*(1-std::cos(2*std::acos(-1.)*t/.32));
                return {0,0,x[2]==0?a*(1-x[0]*x[0]-x[1]*x[1]):0.};
            };
        }
        return p;
    }
    const long double m=n;
    const auto nodes=(m+1)*(m+1)*(m+1)+3*m*m*(m+1);
    if(3*nodes+m*m*m+4>std::numeric_limits<int>::max())
        throw std::runtime_error("Mesh exceeds 32-bit DoF range");
    Problem p;
    p.viscosity=.1;
    p.steps=steps;
    if(name=="quadratic" || name=="quadratic-ns") {
        if(steps!=1) throw std::runtime_error("Quadratic flow takes one steady step");
        p.viscosity=.2;
        p.convection=name=="quadratic-ns";
        p.density=p.convection?.5:1.25;
        p.boundary=[](Point x,double)->Point {
            const auto [a,b,c]=x;
            return {a*a,-2*a*b+c*c,b*b};
        };
        p.force=[rho=p.convection?p.density:0](Point x,double)->Point {
            const auto [a,b,c]=x;
            return {.8+rho*2*a*a*a,-1.1+rho*(2*a*a*b-2*a*c*c+2*b*b*c),
                    1.9+rho*(-4*a*b*b+2*b*c*c)};
        };
    } else if(name=="shear") {
        if(steps!=1) throw std::runtime_error("Steady shear takes one step");
        p.boundary=[](Point x,double) -> Point { return {x[1],0,0}; };
    } else if(name=="centroid" || name=="gradient") {
        if(steps!=1) throw std::runtime_error("Gradient balance takes one steady step");
        p.viscosity=.05;
        p.convection=false;
        p.pressure_robust=name=="gradient";
        // f=grad(x^3+2xy-z^2), with zero velocity and a nontrivial pressure.
        p.force=[](Point x,double)->Point { return {3*x[0]*x[0]+2*x[1],2*x[0],-2*x[2]}; };
    } else if(name=="vortex") {
        p.dt=.025;
        p.viscosity=.08;
        p.pressure_robust=p.rotational=true;
        p.initial=[](Point a,double)->Point {
            const auto [x,y,z]=a;
            const double X=x*(1-x),Y=y*(1-y),w=256*X*Y*z*(1-z);
            return {w*X*(1-2*y),-w*Y*(1-2*x),0};
        };
    } else if(name=="ale"||name=="quadratic-ale") {
        p.dt=.05;
        p.initial=p.boundary=[](Point,double) -> Point { return {.25,-.1,.2}; };
        p.motion=[](Point x,double t) {
            constexpr double pi=3.14159265358979323846;
            // The exterior stays fixed. A spatially constant fluid velocity
            // should survive the interior mesh motion without a pressure wave.
            x[0]+=.025*std::sin(2*pi*t)*std::sin(pi*x[0])*std::sin(pi*x[1])*std::sin(pi*x[2]);
            return x;
        };
    } else if(name=="ale-rotation") {
        // Shear plus transverse through-flow on a uniformly stretching box.
        // Static pressure is 2xy + z^3 - 0.3*rho*x, up to the pressure gauge.
        p.dt=.05;
        p.density=1.25;
        p.viscosity=.15;
        p.tolerance=1e-10;
        p.pressure_robust=p.rotational=true;
        p.initial=p.boundary=[](Point x,double)->Point{return {x[1],.3,0};};
        p.force=[](Point x,double)->Point{return {2*x[1],2*x[0],3*x[2]*x[2]};};
        p.motion=[](Point x,double t){x[1]*=1+.4*t;return x;};
    } else if(name=="membrane" || name=="membrane-balanced") {
        p.dt=.05;
        p.pressure_robust=p.rotational=p.energy_balanced_ale=(name=="membrane-balanced");
        p.wall=membrane(1,3);
        p.wall_load=[](double) -> Vector { return {1,-.5,.25,-.25}; };
    } else {
        throw std::runtime_error("Unknown 3D VEM flow case");
    }
    p.mesh=box(n,n,n);
    if(name=="centroid" || name=="gradient") {
        // Avoid the accidental cancellation of a centroid load on uniform cubes.
        constexpr Point stretch{-.52,.32,-.16};
        for(auto& x:p.mesh.vertices) for(int d=0;d<3;++d)
            x[d]+=stretch[d]*x[d]*(1-x[d]);
    }
    return p;
}

void write_owned(const std::string& prefix,int rank,const Result& result,bool bernoulli,
                 const std::vector<QuadraticProjection>& fields,bool quadratic_output) {
    std::ofstream file;
    file.exceptions(std::ios::badbit|std::ios::failbit);
    file.open(prefix+".rank"+std::to_string(rank)+".csv");
    file.imbue(std::locale::classic());
    file<<std::setprecision(std::numeric_limits<double>::max_digits10)
        <<"cell_id,x,y,z,volume,"<<(bernoulli?"bernoulli_pressure":"pressure")
        <<",divergence,mean_ux,mean_uy,mean_uz"<<(bernoulli?",static_pressure":"");
    if(quadratic_output) {
        file<<",h,p_X,p_Y,p_Z";
        for(char d:std::string("xyz")) for(auto term:{"1","X","Y","Z","XX","XY","XZ","YY","YZ","ZZ"})
            file<<",u"<<d<<"_"<<term;
    }
    file<<'\n';
    std::size_t idx=0;
    for(const auto& c:result.local) {
        file<<c.id;
        for(double a:c.center) file<<','<<a;
        file<<','<<c.volume<<','<<c.pressure<<','<<c.divergence;
        for(double a:c.mean_velocity) file<<','<<a;
        if(bernoulli) file<<','<<c.static_pressure;
        if(quadratic_output) {
            const auto& field=fields.at(idx++);
            file<<','<<field.h;
            for(int j=1;j<4;++j) file<<','<<field.pressure[j];
            for(double a:field.velocity) file<<','<<a;
        }
        file<<'\n';
    }
    file.close();
}

void report(const Result& result,bool outlet) {
    std::cout.imbue(std::locale::classic());
    std::cout<<std::setprecision(std::numeric_limits<double>::max_digits10);
    for(const auto& s:result.history) {
        std::cout<<"time="<<s.time<<" newton="<<s.iterations<<" krylov="<<s.krylov_iterations
                 <<" actions="<<s.jacobian_actions<<" residual="<<s.residual<<" divergence_l2="<<s.divergence_l2
                 <<" gcl="<<s.gcl<<" volume="<<s.volume<<" power_defect="<<s.power_defect
                 <<" viscous_dissipation="<<s.viscous_dissipation<<" be_dissipation="<<s.be_dissipation
                 <<" kinetic_energy="<<s.kinetic_energy<<" convective_power="<<s.convective_power
                 <<" rotation_power="<<s.rotation_power<<" mesh_power="<<s.mesh_power
                 <<" boundary_power="<<s.boundary_power<<" mesh_boundary_power="<<s.mesh_boundary_power
                 <<" mass_change_power="<<s.mass_change_power<<" grid_power_defect="<<s.grid_power_defect
                 <<" wall_strain_energy="<<s.wall_strain_energy<<" wall_energy="<<s.wall_energy<<" wall_be_dissipation="<<s.wall_be_dissipation
                 <<" wall_load_power="<<s.wall_load_power<<" body_power="<<s.body_power
                 <<" prescribed_power="<<s.prescribed_power<<" pressure_power="<<s.pressure_power
                 <<" step_size="<<s.step_size<<" bdf2="<<s.bdf2<<" energy_rate="<<s.energy_rate
                 <<" fluid_time_remainder="<<s.fluid_time_remainder<<" wall_time_remainder="<<s.wall_time_remainder
                 <<" energy_residual="<<s.energy_residual;
        if(outlet)
            std::cout<<" outlet_flow="<<s.outlet_flow<<" outlet_pressure="<<s.outlet_pressure
                     <<" capacitor_pressure="<<s.capacitor_pressure<<" outlet_power="<<s.outlet_power
                     <<" outlet_residual="<<s.outlet_residual<<" outlet_energy="<<s.outlet_energy
                     <<" outlet_energy_rate="<<s.outlet_energy_rate<<" outlet_loss="<<s.outlet_loss
                     <<" outlet_time_remainder="<<s.outlet_time_remainder
                     <<" backflow_power="<<s.backflow_power;
        std::cout<<'\n';
        for(std::size_t i=0;i<s.wall_displacement.size();++i)
            std::cout<<"control="<<i<<" displacement="<<s.wall_displacement[i]
                     <<" velocity="<<s.wall_velocity.at(i)<<" fluid_on_wall="<<s.fluid_on_wall.at(i)<<'\n';
    }
}
} // namespace

int main(int argc,char** argv) {
    bool split=false,nested=false,matrix_free=false,bdf2=false,invalid=false;
    std::string sizes,rcr,backflow;
    auto parse=[&](std::string_view flag,std::string_view prefix,std::string& value) {
        if(flag.substr(0,prefix.size())!=prefix) return false;
        if(!value.empty()||flag.size()==prefix.size()) invalid=true;
        value=flag.substr(prefix.size());
        return true;
    };
    while(argc>3) {
        const std::string_view flag=argv[argc-1];
        if(flag=="--matrix-free"||flag=="--petsc-fieldsplit"||flag=="--petsc-schur-gmres") {
            if(split||matrix_free) invalid=true;
            matrix_free=flag=="--matrix-free";
            split=!matrix_free;
            nested=flag=="--petsc-schur-gmres";
        } else if(flag=="--bdf2") {
            if(bdf2) invalid=true;
            bdf2=true;
        } else if(!parse(flag,"--step-sizes=",sizes)&&!parse(flag,"--rcr=",rcr)&&
                  !parse(flag,"--backflow=",backflow)) break;
        argv[--argc]=nullptr;
    }
#ifdef EONSIM_VEM_WITH_PETSC
    if(split) {
        if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    } else
#endif
    if(MPI_Init(&argc,&argv)!=MPI_SUCCESS) return 1;
    const auto finish=[&]() {
#ifdef EONSIM_VEM_WITH_PETSC
        if(split) return PetscFinalize()==0;
#endif
        return MPI_Finalize()==MPI_SUCCESS;
    };
    int rank=0,local=0,global=0;
    if(MPI_Comm_rank(MPI_COMM_WORLD,&rank)!=MPI_SUCCESS) {
        finish();
        return 1;
    }
    Result result;
    long long pressure_iterations=0;
    bool outlet=false;
    try {
        if(invalid||argc<3||argc>5) throw std::runtime_error(usage);
#ifndef EONSIM_VEM_WITH_PETSC
        if(split) throw std::runtime_error("This build has no PETSc backend");
#endif
        const std::string_view name=argv[1];
        const auto prefix=std::filesystem::path(argv[2]).filename();
        if(prefix.empty()||prefix=="."||prefix=="..") throw std::runtime_error("Invalid output prefix");
        outlet=name=="quadratic-rcr";
        if(!outlet&&(!rcr.empty()||!backflow.empty())) throw std::runtime_error(usage);
        const bool transient=name=="quadratic-ale"||name=="quadratic-vessel"||outlet;
        if(!transient&&(split||bdf2||!sizes.empty())) throw std::runtime_error(usage);
        const bool second_order=transient||name=="quadratic"||name=="quadratic-ns";
        const bool steady=(second_order&&!transient) || name=="shear" || name=="centroid" || name=="gradient";
        Vector intervals=sizes.empty()?Vector{}:numbers(sizes);
        const int count=argc>4?positive(argv[4]):(!intervals.empty()?int(intervals.size()):(steady?1:2));
        auto p=example(name,argc>3?positive(argv[3]):(tube_case(name)?8:3),count);
        if(!rcr.empty()) {
            const auto a=numbers(rcr);
            if(a.size()!=3&&a.size()!=5) throw std::runtime_error(usage);
            p.outlet=RCR{a[0],a[1],a[2],a.size()==5?a[3]:0.,a.size()==5?a[4]:0.};
        }
        if(!backflow.empty()) {
            const auto a=numbers(backflow);
            if(a.size()!=1) throw std::runtime_error(usage);
            p.backflow=a.front();
        }
        p.bdf2=bdf2;
        p.step_sizes=std::move(intervals);
        std::vector<QuadraticProjection> fields;
        if(second_order) {
            BlockSolver2 backend;
#ifdef EONSIM_VEM_WITH_PETSC
            auto stats=std::make_shared<FieldSplitStats>();
            if(split) backend=make_petsc_fieldsplit_solver(nested?PressurePC::gmres:PressurePC::jacobi,stats);
#endif
            auto solved=transient?solve_quadratic_transient(MPI_COMM_WORLD,p,backend):
                (p.convection?solve_quadratic_navier_stokes(MPI_COMM_WORLD,p):
                              solve_quadratic_stokes(MPI_COMM_WORLD,p));
#ifdef EONSIM_VEM_WITH_PETSC
            pressure_iterations=stats->pressure_iterations;
#endif
            fields=std::move(solved.projections);
            result=std::move(static_cast<Result&>(solved));
        } else result=matrix_free?solve_matrix_free(MPI_COMM_WORLD,p):solve(MPI_COMM_WORLD,p);
        if(result.history.size()!=static_cast<std::size_t>(p.steps))
            throw std::runtime_error("Incomplete flow history");
        for(const auto& step:result.history)
            if(step.wall_displacement.size()!=step.wall_velocity.size()||
               step.wall_displacement.size()!=step.fluid_on_wall.size())
                throw std::runtime_error("Incomplete wall response");
        write_owned(argv[2],rank,result,p.rotational,fields,second_order);
    } catch(const std::exception& error) {
        std::cerr<<"eonsim-vem-flow3d rank "<<rank<<": "<<error.what()<<'\n';
        local=1;
    }
    if(MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD)!=MPI_SUCCESS) global=1;
    if(!global && rank==0) {
        report(result,outlet);
        if(nested) std::cout<<"pressure_iterations="<<pressure_iterations<<'\n';
    }
    if(!finish()) return 1;
    return global;
}
