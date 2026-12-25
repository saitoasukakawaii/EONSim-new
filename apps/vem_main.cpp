#include "eonsim/vem_problem.hpp"
#include <petscsys.h>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc,char** argv) {
    if(argc<3) {
        std::cerr<<"Usage: eonsim-vem input.yaml output.vtu [PETSc options]\n";
        return 2;
    }
    const std::filesystem::path input=argv[1],output=argv[2];
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    int status=0;
    try {
        int size=0;
        if(MPI_Comm_size(PETSC_COMM_WORLD,&size)!=MPI_SUCCESS||size!=1)
            throw std::runtime_error("VEM requires exactly one MPI rank");
        if(output.extension()!=".vtu"||
           (std::filesystem::exists(output)&&std::filesystem::equivalent(input,output)))
            throw std::runtime_error("Expected a separate .vtu output file");
        const auto problem=eonsim::read_vem_problem(input);
        const auto result=eonsim::solve_vem(problem);
        eonsim::write_vem_vtu(output,problem,result);
        std::cout<<std::setprecision(16)<<"method=VEM1 cells="<<problem.mesh.cells.size()
                 <<" dofs="<<result.values.size()<<" iterations="<<result.iterations
                 <<" true_residual="<<result.true_residual<<" rhs_norm="<<result.rhs_norm;
        if(problem.thermal)std::cout<<" thermal_residual="<<result.thermal_residual
                                    <<" thermal_rhs_norm="<<result.thermal_rhs_norm;
        std::cout<<'\n';
    } catch(const std::exception& error) {
        std::cerr<<"eonsim-vem: "<<error.what()<<'\n';
        status=1;
    }
    return PetscFinalize()?1:status;
}
