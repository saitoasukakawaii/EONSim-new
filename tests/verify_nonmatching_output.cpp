/** Actual projected FSI accepted state through the atomic sampled-output consumer. */
#include "eonsim/fsi.hpp"
#include <csignal>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#if defined(__unix__)
#include <sys/resource.h>
#endif
using namespace eonsim;
namespace {
void require(bool valid,const char* message){if(!valid)throw std::runtime_error(message);}
std::string contents(const std::filesystem::path& path){std::ifstream in(path,std::ios::binary);require(bool(in),"Missing output artifact");return {std::istreambuf_iterator<char>(in),{}};}
void verify(MPI_Comm comm) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    char case_path[4096]{},partition[4096]{},output[4096]{};PetscBool binary=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-case",case_path,sizeof(case_path),nullptr));
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-partition",partition,sizeof(partition),nullptr));
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-output",output,sizeof(output),nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-binary",&binary,nullptr));
    require(*case_path&&*partition&&*output,"Provide -case, -partition and -output");
    auto config=read_config(case_path);config.output=output;config.fsi.steps=2;config.stop_after=2;
    config.fsi.output_interval=0;config.fsi.pressure_face_history=false;config.checkpoint.clear();config.restart.clear();
    const auto mesh=read_partition(partition,rank,ranks);
    require(mesh.reference_projection,"Output consumer verification requires projected FSI");
    VtuOptions policy;policy.binary=binary;policy.boundary=false;configure_vtu_output(policy,comm);
    const auto result=solve_fsi(comm,mesh,config);
    require(!result.fields.empty()&&!result.solid_fields.empty()&&result.position>0,"Missing physical accepted FSI state");
    write_fsi_fields(comm,config.output,result);
    std::map<std::filesystem::path,std::string> published;
    if(rank==0)for(const auto& entry:std::filesystem::recursive_directory_iterator(config.output.parent_path()))
        if(entry.is_regular_file())published.emplace(entry.path(),contents(entry.path()));
    bool failed=false;
#if defined(__unix__)
    struct rlimit previous{};void (*handler)(int)=SIG_DFL;
    if(rank==ranks-1) {
        require(getrlimit(RLIMIT_FSIZE,&previous)==0,"getrlimit failed");handler=std::signal(SIGXFSZ,SIG_IGN);
        auto limit=previous;limit.rlim_cur=0;require(setrlimit(RLIMIT_FSIZE,&limit)==0,"setrlimit failed");
    }
    try {write_fsi_fields(comm,config.output,result);}catch(const std::runtime_error&){failed=true;}
    if(rank==ranks-1){require(setrlimit(RLIMIT_FSIZE,&previous)==0,"restore limit failed");std::signal(SIGXFSZ,handler);}
    require(failed,"A real rank-local FSI output failure was not synchronized");
    if(rank==0)for(const auto& [path,bytes]:published)require(contents(path)==bytes,"Failed projected output changed a previously published artifact");
#else
    throw std::runtime_error("Actual local file failure verification requires POSIX resource limits");
#endif
    write_fsi_fields(comm,config.output,result);
    if(rank==0&&ranks>1) {
        auto fluid=config.output;fluid.replace_extension(".pvtu");
        const auto solid=config.output.parent_path()/(config.output.stem().string()+"_solid.pvtu");
        require(contents(fluid)!=published.at(fluid)&&contents(solid)!=published.at(solid),"Recovery did not publish complete new fluid/solid generations");
    }
    EONSIM_PETSC(PetscPrintf(comm,"projected_output ranks=%d binary=%d accepted_steps=2 actual_io_failure=1 previous_artifacts_preserved=1 recovery=1\n",ranks,int(binary)));
}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    try{EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));verify(PETSC_COMM_WORLD);EONSIM_PETSC(PetscPopErrorHandler());}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);}
    return PetscFinalize();
}
