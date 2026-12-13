#include "eonsim/meshopt_hex_transport.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <stdexcept>

namespace fs=std::filesystem;
using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
int integer(const std::string& s) {
    std::size_t count=0;const int x=std::stoi(s,&count);
    if(count!=s.size())throw std::invalid_argument("Invalid integer option");
    return x;
}
double real(const std::string& s) {
    std::size_t count=0;const double x=std::stod(s,&count);
    if(count!=s.size()||!std::isfinite(x))throw std::invalid_argument("Invalid real option");
    return x;
}
bool occupied(const fs::path& p){return fs::exists(p)||fs::is_symlink(p);}
void quality(std::ostream& out,const HexQuality& q) {
    out<<"{\"certified_minimum\":"<<q.certified_minimum<<",\"sample_mean_ratio\":"
       <<q.sample_mean_ratio<<",\"volume\":"<<q.volume<<'}';
}
}
int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="--version") {
        std::cout<<"eonsim-meshopt-hex EONHEX 1\n";return 0;
    }
    if(argc==2&&std::string(argv[1])=="--help") {
        std::cout<<"eonsim-meshopt-hex --topology HEX8.msh --degree 2|3 --output NEW_DIR "
                   "[--geometry-in geometry.eonhex] [--initialize-only] [--iterations N] "
                   "[--matrix-free 0|1] [--min-relative-jacobian V] "
                   "[--metric-x X --metric-y Y --metric-z Z] [-- PETSc options]\n";
        return 0;
    }
    try {
        fs::path topology,input,output;int degree=0,end=argc;bool initialize=false;HexOptions options;
        for(int i=1;i<argc;++i) {
            const std::string key=argv[i];if(key=="--"){end=i;break;}
            if(key=="--initialize-only"){initialize=true;continue;}
            if(i+1>=argc)throw std::invalid_argument("Missing curved meshopt option value");
            const std::string v=argv[++i];
            if(key=="--topology")topology=v;
            else if(key=="--geometry-in")input=v;
            else if(key=="--output")output=v;
            else if(key=="--degree")degree=integer(v);
            else if(key=="--iterations")options.iterations=integer(v);
            else if(key=="--min-relative-jacobian")options.min_relative_jacobian=real(v);
            else if(key=="--metric-x")options.target.metric[0]=real(v);
            else if(key=="--metric-y")options.target.metric[4]=real(v);
            else if(key=="--metric-z")options.target.metric[8]=real(v);
            else if(key=="--matrix-free") {
                const auto flag=integer(v);
                if(flag!=0&&flag!=1)throw std::invalid_argument("matrix-free requires 0 or 1");
                options.matrix_free=flag!=0;
            } else throw std::invalid_argument("Unknown curved meshopt option: "+key);
        }
        if(topology.empty()||output.empty()||(degree!=2&&degree!=3)||occupied(output)||
           (initialize&&!input.empty()))throw std::invalid_argument("Require Hex8 topology, degree 2/3 and a new output directory");
        std::vector<char*> args{argv[0]};for(int i=end+1;i<argc;++i)args.push_back(argv[i]);
        int n=static_cast<int>(args.size());args.push_back(nullptr);char** p=args.data();
        if(PetscInitialize(&n,&p,nullptr,nullptr))return 1;
        int code=0;
        try {
            int ranks=0;if(MPI_Comm_size(PETSC_COMM_WORLD,&ranks)!=MPI_SUCCESS||ranks!=1)
                throw std::runtime_error("EONHEX transport and optimization require one MPI rank");
            const auto mesh=read_gmsh3d(topology);
            const auto space=prepare_scalar_hex_space(mesh,std::vector<int>(mesh.cells3.size(),0),mesh,degree);
            auto x=space.points;
            if(!input.empty()) {
                std::ifstream in(input);if(!in)throw std::runtime_error("Cannot open EONHEX geometry");
                x=read_hex_geometry(in,mesh,space);
            }
            HexResult result;
            if(initialize) {
                result.coordinates=x;result.status="initialized";
                result.before={std::numeric_limits<double>::infinity(),1,0};
                for(const auto& cell:space.cells) {
                    std::vector<Point> local;for(auto a:cell)local.push_back(x.at(a));
                    const auto q=hex_quality(degree,local);
                    result.before.certified_minimum=std::min(result.before.certified_minimum,q.certified_minimum);
                    result.before.sample_mean_ratio=std::min(result.before.sample_mean_ratio,q.sample_mean_ratio);
                    result.before.volume+=q.volume;
                }
                result.after=result.before;
            }else result=optimize_hex(PETSC_COMM_WORLD,mesh,space,x,options);
            // One atomic directory publication, never merge with old output.
            const fs::path stage=output.string()+".tmp";
            if(occupied(output)||occupied(stage)||!fs::create_directory(stage))
                throw std::runtime_error("Curved meshopt staging path collision");
            try {
                fs::copy_file(topology,stage/"topology.msh");
                {
                    std::ofstream out(stage/"geometry.eonhex");
                    out.exceptions(std::ios::failbit|std::ios::badbit);
                    write_hex_geometry(out,mesh,space,result.coordinates);out.close();
                }
                {
                    std::ifstream in(stage/"geometry.eonhex");
                    if(read_hex_geometry(in,mesh,space)!=result.coordinates)
                        throw std::runtime_error("EONHEX roundtrip coordinate mismatch");
                }
                std::ofstream out(stage/"report.json");out.exceptions(std::ios::failbit|std::ios::badbit);
                out.imbue(std::locale::classic());
                out<<std::setprecision(17)<<"{\"protocol\":1,\"degree\":"<<degree<<",\"nodes\":"<<space.points.size()
                   <<",\"cells\":"<<space.cells.size()<<",\"status\":\""<<result.status
                   <<"\",\"energy_before\":"<<result.energy_before<<",\"energy_after\":"<<result.energy_after
                   <<",\"linear_iterations\":"<<result.linear_iterations<<",\"nonlinear_iterations\":"<<result.nonlinear_iterations
                   <<",\"rejected_trials\":"<<result.rejected_trials<<",\"before\":";
                quality(out,result.before);out<<",\"after\":";quality(out,result.after);out<<"}\n";out.close();
                if(occupied(output))throw std::runtime_error("Curved meshopt output already exists");
                fs::rename(stage,output);
            }catch(...) {
                std::error_code error;fs::remove_all(stage,error);throw;
            }
        }catch(const std::exception& e){std::cerr<<"eonsim-meshopt-hex: "<<e.what()<<'\n';code=1;}
        if(PetscFinalize())code=1;
        return code;
    }catch(const std::exception& e){std::cerr<<"eonsim-meshopt-hex: "<<e.what()<<'\n';return 1;}
}
