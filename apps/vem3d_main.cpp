#include "eonsim/vem3d.hpp"
#include <iostream>

int main(int argc,char** argv) {
    if(argc<3) {
        std::cerr<<"Usage: eonsim-vem3d case.yaml output.pvtu [PETSc options]\n";
        return argc==2&&std::string(argv[1])=="--help"?0:2;
    }
    const std::string input=argv[1],output=argv[2];
    argv[2]=argv[0];
    argv+=2;
    argc-=2;
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int status=0,rank=0;
    MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
    try {
        auto problem=eonsim::vem3d::read_case(PETSC_COMM_WORLD,input);
        eonsim::vem3d::run(PETSC_COMM_WORLD,problem,output);
    } catch(const std::exception& error) {
        if(!rank) std::cerr<<"eonsim-vem3d: "<<error.what()<<'\n';
        status=1;
    }
    if(PetscFinalize()) status=1;
    return status;
}
