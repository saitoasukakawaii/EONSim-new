#include "eonsim/vem_flow_driver.hpp"
#include <petscsys.h>

int verify_vem_flow(const eonsim::vem_flow::LinearSolve& linear);

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    const int status=verify_vem_flow(eonsim::vem_flow::petsc_solve);
    if(PetscFinalize()) return 1;
    return status;
}
