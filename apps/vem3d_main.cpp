#include "eonsim/vem3d.hpp"
#include <iostream>
#include <stdexcept>

namespace {
int spectrum(const eonsim::vem3d::Problem& problem) {
    using namespace eonsim::vem3d;
    const auto& mesh=problem.mesh;
    if(!problem.options.incompressible) throw std::invalid_argument("--pressure-spectrum requires incompressible");
    std::vector<Vec3> points;
    std::vector<std::array<int,3>> fixed;
    std::vector<std::vector<Face>> cells;
    for(const auto& node:mesh.nodes) {
        points.push_back(node.x);
        fixed.push_back(node.mask);
    }
    for(const auto& cell:mesh.cells) {
        auto faces=cell.faces;
        for(auto& face:faces) for(auto& vertex:face) vertex=cell.nodes.at(vertex);
        cells.push_back(std::move(faces));
    }
    const auto diag=pressure_spectrum(points,cells,fixed,problem.options.formulation,problem.options.max_order);
    std::cout<<"sfvem_pressure_spectrum cells="<<cells.size()<<" free_dofs="<<diag.free_dofs
             <<" internal_face_nodes="<<problem.options.internal_face_nodes
             <<" constant_modes="<<diag.constant_modes<<" extra_null="<<diag.extra_null<<" beta=";
    if(diag.constant_modes==static_cast<int>(cells.size())) std::cout<<"undefined";
    else std::cout<<diag.beta;
    std::cout<<" eigenvalues=";
    for(std::size_t i=0;i<diag.eigenvalues.size();++i) std::cout<<(i?",":"")<<diag.eigenvalues[i];
    std::cout<<'\n';
    return diag.extra_null?3:0;
}
}

int main(int argc,char** argv) {
    if(argc<3) {
        std::cerr<<"Usage: eonsim-vem3d case.yaml (output.pvtu | --pressure-spectrum | --pressure-rank) [PETSc options]\n";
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
        const bool check=output=="--pressure-spectrum"||output=="--pressure-rank";
        int ranks=0;
        MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
        if(check&&ranks!=1) throw std::invalid_argument(output+" requires a single rank");
        auto problem=eonsim::vem3d::read_case(PETSC_COMM_WORLD,input);
        if(output=="--pressure-rank") {
            const auto r=eonsim::vem3d::enriched_pressure_rank(problem);
            std::cout<<"sfvem_pressure_rank cells="<<problem.mesh.cells.size()
                     <<" internal_face_nodes="<<problem.options.internal_face_nodes
                     <<" components="<<r.components<<" constant_modes="<<r.constant_modes
                     <<" rank="<<r.rank<<'\n';
        } else if(check) status=spectrum(problem);
        else eonsim::vem3d::run(PETSC_COMM_WORLD,problem,output);
    } catch(const std::exception& error) {
        if(!rank) std::cerr<<"eonsim-vem3d: "<<error.what()<<'\n';
        status=1;
    }
    if(PetscFinalize()) status=1;
    return status;
}
