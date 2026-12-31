#include "eonsim/vem_flow_driver.hpp"
#include "eonsim/vem_flow_vtu.hpp"
#include <petscsys.h>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc,char** argv) {
    using namespace eonsim::vem_flow;
    if(argc<3) {
        std::cerr<<"Usage: eonsim-vem-flow case.yaml output.vtu [PETSc options]\n";
        return argc==2 && std::string(argv[1])=="--help" ? 0 : 2;
    }
    const std::filesystem::path input=argv[1],output=argv[2];
    argv[2]=argv[0];
    argv+=2;
    argc-=2;
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int status=0;
    try {
        int size=0;
        if(MPI_Comm_size(PETSC_COMM_WORLD,&size)!=MPI_SUCCESS || size!=1)
            throw std::runtime_error("Polygonal flow requires one MPI rank");
        if(output.extension()!=".vtu" ||
           (std::filesystem::exists(output) && std::filesystem::equivalent(input,output)))
            throw std::runtime_error("Expected a separate .vtu output file");
        const auto problem=read_case(input);
        const auto result=solve(problem,petsc_solve);
        write_vtu(output,problem,result);
        std::cout<<std::setprecision(15)<<"dofs="<<result.dofs<<" steps="<<problem.steps
                 <<" newton_updates="<<result.iterations<<" residual="<<result.residual
                 <<" divergence_l2="<<result.divergence_l2<<'\n';
    } catch(const std::exception& e) {
        std::cerr<<"eonsim-vem-flow: "<<e.what()<<'\n';
        status=1;
    }
    if(PetscFinalize()) status=1;
    return status;
}
