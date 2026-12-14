#include "eonsim/meshopt_kkt.hpp"
#include "eonsim/linear_system.hpp"
#include "../src/core/collective_stage.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <string>

namespace fs=std::filesystem;
using namespace eonsim;
using namespace eonsim::meshopt;
namespace {
bool occupied(const fs::path& p){return fs::exists(p)||fs::is_symlink(p);}
void array(std::ostream& out,const std::vector<double>& v){
    out<<'[';for(std::size_t i=0;i<v.size();++i){if(i)out<<',';out<<v[i];}out<<']';
}
}
int main(int argc,char** argv){
    if(argc<3||argc>4||(argc==4&&std::string(argv[3])!="--unscaled")){
        std::cerr<<"Usage: eonsim-meshopt-kkt INPUT NEW_OUTPUT_DIRECTORY [--unscaled]\n";return 2;
    }
    const fs::path input=argv[1],output=argv[2],stage=output.string()+".tmp";
    const bool scaled=argc==3;
    int n=1;char* args[]={argv[0],nullptr};char** ptr=args;
    if(PetscInitialize(&n,&ptr,nullptr,nullptr))return 1;
    int status=0;
    try{
        const auto comm=PETSC_COMM_WORLD;int rank=0,ranks=0;
        collective::check(comm,MPI_Comm_rank(comm,&rank));
        collective::check(comm,MPI_Comm_size(comm,&ranks));
        VelocityKktProblem p;
        collective::local_stage(comm,"Read native KKT deck",[&]{
            if(rank!=0)return;
            if(occupied(output)||occupied(stage))throw std::runtime_error("KKT output must be new");
            std::ifstream in(input);in.imbue(std::locale::classic());
            if(!in)throw std::runtime_error("Cannot read KKT input");
            p=read_velocity_kkt(in);
        });
        const auto result=solve_velocity_kkt(comm,std::move(p),scaled);
        collective::local_stage(comm,"Publish native KKT result",[&]{
            if(rank!=0)return;
            if(occupied(output)||occupied(stage))throw std::runtime_error("KKT output appeared during solve");
            if(!output.parent_path().empty())fs::create_directories(output.parent_path());
            if(!fs::create_directory(stage))throw std::runtime_error("Cannot create KKT staging directory");
            try{
                std::ofstream out(stage/"report.json");
                out.exceptions(std::ios::failbit|std::ios::badbit);out.imbue(std::locale::classic());
                out<<std::setprecision(17)<<"{\"protocol\":1,\"method\":\"petsc-minres\",\"ranks\":"<<ranks
                   <<",\"scaling\":\""<<(scaled?"mass-schur-diagonal":"none")<<"\""
                   <<",\"iterations\":"<<result.iterations<<",\"stationarity_max\":"<<result.stationarity_max
                   <<",\"feasibility_max\":"<<result.feasibility_max<<",\"correction\":";
                array(out,result.correction);out<<",\"multipliers\":";array(out,result.multipliers);out<<"}\n";out.close();
                if(occupied(output))throw std::runtime_error("KKT output appeared during publication");
                fs::rename(stage,output);
            }catch(...){std::error_code ec;fs::remove_all(stage,ec);throw;}
        });
    }catch(const std::exception& e){std::cerr<<"eonsim-meshopt-kkt: "<<e.what()<<'\n';status=1;}
    if(PetscFinalize())status=1;
    return status;
}
