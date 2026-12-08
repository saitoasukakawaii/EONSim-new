#pragma once
/** @file Fixed-interface scalar diffusion and linear elasticity with independent Tet4 meshes.
 * Public C++ solve API: geometry is read/prepared through the ordinary mesh API;
 * materials, sources, natural data and prescribed values are caller supplied.
 * Surface data are per outward area. Missing natural data mean zero flux/traction.
 */
#include "eonsim/trace_layout.hpp"
#include "eonsim/trace_search.hpp"
#include <functional>
namespace eonsim {
using TraceScalarField=std::function<double(const Point&)>;
using TraceVectorField=std::function<Point(const Point&)>;
struct ReferenceInterfaceOptions {
    int slave_tag=2,master_tag=12;
    double tolerance=1e-10;
    bool inspect=false; ///< Build and validate the native geometry/constraints/form graph without solving.
    SolverConfig solver{};
};
struct ReferenceScalarOptions : ReferenceInterfaceOptions {
    std::map<int,double> diffusivity; ///< Every participating volume tag needs positive finite k.
    std::map<int,TraceScalarField> source;
    std::map<int,TraceScalarField> dirichlet;
    std::map<int,TraceScalarField> outward_flux;
};
struct TraceVectorDirichlet {
    int tag=0;
    std::vector<int> components{0,1,2};
    TraceVectorField value;
};
struct ReferenceElasticOptions : ReferenceInterfaceOptions {
    std::map<int,SolidMaterial> materials; ///< Linear elasticity only; Young>0, -1<Poisson<0.5.
    std::map<int,TraceVectorField> body_force;
    std::vector<TraceVectorDirichlet> dirichlet;
    std::map<int,TraceVectorField> traction;
};
struct ReferenceInterfaceResult {
    LinearResult linear; ///< Independent algebra values; physical values are separate below.
    std::vector<double> values; ///< Physical node-major scalar or xyz, owned then ghost.
    TraceSearchReport search;
    PetscInt independent_dofs=0,owned_dofs=0;
    std::uint64_t owned_graph_entries=0;
    std::uint64_t graph_nonzeros=0;
    double strain_energy=0,trace_jump=0,interface_residual=0,virtual_work_error=0;
};
/// Collective. Exact affine lifting and H^T transfer, positive material validation,
/// distributed candidate search, remote donors and true linear-residual acceptance.
void run_fixed_interface(MPI_Comm,const MeshPartition&,const Config&);
ReferenceInterfaceResult solve_reference_scalar(MPI_Comm,const MeshPartition&,const ReferenceScalarOptions&);
ReferenceInterfaceResult solve_reference_elastic(MPI_Comm,const MeshPartition&,const ReferenceElasticOptions&);
}
