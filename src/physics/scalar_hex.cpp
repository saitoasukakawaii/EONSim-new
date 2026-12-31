#include "../algebra/linear/gpu_solver.hpp"
#ifdef EONSIM_HAVE_CUDA
#include "scalar_hex_gpu.hpp"
#endif
#include "eonsim/scalar_hex.hpp"
#include "../core/collective_stage.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/scalar_hex_element.hpp"
#include "eonsim/scalar_hex_layout.hpp"
#include "eonsim/scalar3d_element.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/form_graph.hpp"
#include "eonsim/problem_plan.hpp"
#include "eonsim/sampled_output.hpp"
#include "eonsim/vtu.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sys/resource.h>

namespace eonsim {
namespace {
template<class Work> void stage(MPI_Comm comm,const char* name,const Work& work) {
    int rank=0;MPI_Comm_rank(comm,&rank);std::string error;
    try{work();}catch(const std::exception& e){error=e.what();}
    int failed=error.empty()?std::numeric_limits<int>::max():rank,first=0;
    MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm);if(first==std::numeric_limits<int>::max())return;
    int n=error.size();MPI_Bcast(&n,1,MPI_INT,first,comm);error.resize(n);MPI_Bcast(error.data(),n,MPI_CHAR,first,comm);
    throw std::runtime_error(std::string(name)+" failed on rank "+std::to_string(first)+": "+error);
}
void finite(double value,const char* message){if(!std::isfinite(value))throw std::runtime_error(message);}
double dot(const Point& a,const Point& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
struct Exact {double value=0,laplacian=0;Point gradient{};};
Exact exact(const std::string& name,const Point& x) {
    Exact result;result.value=1+x[0]+2*x[1]+3*x[2];result.gradient={1,2,3};
    if(name=="linear")return result;
    if(name=="quadratic"||name=="cubic") {
        const int power=name=="quadratic"?2:3;
        for(int d=0;d<3;++d) {
            result.value+=std::pow(x[d],power);result.gradient[d]+=power*std::pow(x[d],power-1);
            result.laplacian+=power*(power-1)*std::pow(x[d],power-2);
        }
        return result;
    }
    if(name=="sine") {
        const double pi=std::acos(-1.);Point s{},c{};
        for(int d=0;d<3;++d){s[d]=std::sin(pi*x[d]);c[d]=std::cos(pi*x[d]);}
        const double v=s[0]*s[1]*s[2];result.value+=v;result.laplacian=-3*pi*pi*v;
        for(int d=0;d<3;++d)result.gradient[d]+=pi*c[d]*s[(d+1)%3]*s[(d+2)%3];
        return result;
    }
    throw std::runtime_error("High-order Hex manufactured solution must be linear, quadratic, cubic or sine");
}
int boundary_tag(const MeshPartition& mesh,const std::string& name) {
    if(!name.empty()&&name.find_first_not_of("0123456789")==std::string::npos) {
        const auto value=std::stoll(name);if(value>0&&value<=std::numeric_limits<int>::max())return value;
    }
    int tag=0;for(const auto& item:mesh.physical_names)if(item.first.first==2&&item.second==name) {
        if(tag)throw std::runtime_error("Ambiguous Hex boundary name");
        tag=item.first.second;
    }
    if(!tag)throw std::runtime_error("Unknown Hex boundary: "+name);
    return tag;
}
struct Cell {
    std::array<Point,8> geometry{};
    std::vector<LocalId> dofs;
    HexQData quadrature;
    std::array<double,64> load{},diagonal{};
};
struct Trace {
    std::size_t cell=0;
    HexTraceData quadrature;
    std::vector<LocalId> dofs;
    std::array<double,16> load{},diagonal{};
};
struct Operator {
    HexBasis basis;
    const ScalarHexSpace* space=nullptr;
    std::vector<Cell> cells;
    std::vector<Trace> traces;
    std::vector<unsigned char> fixed;
    Vec diagonal=nullptr; // Borrowed from the same constrained solve as the shell.
    PetscOwner<Vec,VecDestroy> input,output;
    // make_scalar_hex_layout validated uniform Q2/Q3 connectivity, with
    // N^3 cell entries and N^2 trace entries, before constructing this operator.
    template<int N>
    void apply_elements(const PetscScalar* a,PetscScalar* b,bool constrained) const {
        for(const auto& cell:cells) {
            std::array<double,64> u{},v;
            for(int i=0;i<N*N*N;++i){const auto node=cell.dofs[i];u[i]=constrained&&fixed[node]?0.:a[node];}
            hex_detail::Tensor<N>::apply(basis,cell.quadrature,u,v);
            for(int i=0;i<N*N*N;++i)b[cell.dofs[i]]+=v[i];
        }
        for(const auto& trace:traces) {
            std::array<double,16> u{},v;
            for(int i=0;i<N*N;++i){const auto node=trace.dofs[i];u[i]=constrained&&fixed[node]?0.:a[node];}
            hex_detail::Tensor<N>::trace_apply(basis,trace.quadrature,u,v);
            for(int i=0;i<N*N;++i)b[trace.dofs[i]]+=v[i];
        }
    }
    PetscErrorCode apply(Vec x,Vec y,bool constrained) {
        PetscFunctionBeginUser;
        PetscCall(VecCopy(x,input.get()));PetscCall(VecGhostUpdateBegin(input.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(VecGhostUpdateEnd(input.get(),INSERT_VALUES,SCATTER_FORWARD));
        Vec in=nullptr,out=nullptr;PetscCall(VecGhostGetLocalForm(input.get(),&in));PetscCall(VecGhostGetLocalForm(output.get(),&out));
        PetscCall(VecSet(out,0.));const PetscScalar* a=nullptr;PetscScalar* b=nullptr;
        PetscCall(VecGetArrayRead(in,&a));PetscCall(VecGetArray(out,&b));
        if(basis.nodes==3)apply_elements<3>(a,b,constrained);
        else apply_elements<4>(a,b,constrained);
        PetscCall(VecRestoreArray(out,&b));PetscCall(VecRestoreArrayRead(in,&a));
        PetscCall(VecGhostRestoreLocalForm(input.get(),&in));PetscCall(VecGhostRestoreLocalForm(output.get(),&out));
        PetscCall(VecGhostUpdateBegin(output.get(),ADD_VALUES,SCATTER_REVERSE));
        PetscCall(VecGhostUpdateEnd(output.get(),ADD_VALUES,SCATTER_REVERSE));
        if(constrained) {
            PetscCall(VecGetArrayRead(x,&a));PetscCall(VecGetArray(output.get(),&b));
            for(std::size_t i=0;i<space->owned;++i)if(fixed[i])b[i]=a[i];
            PetscCall(VecRestoreArray(output.get(),&b));PetscCall(VecRestoreArrayRead(x,&a));
        }
        PetscCall(VecCopy(output.get(),y));PetscFunctionReturn(0);
    }
};
PetscErrorCode multiply(Mat matrix,Vec x,Vec y) {
    PetscFunctionBeginUser;Operator* context=nullptr;PetscCall(MatShellGetContext(matrix,&context));
    PetscCall(context->apply(x,y,true));PetscFunctionReturn(0);
}
PetscErrorCode get_diagonal(Mat matrix,Vec out) {
    PetscFunctionBeginUser;
    Operator* context=nullptr;
    PetscCall(MatShellGetContext(matrix,&context));
    PetscCall(VecCopy(context->diagonal,out));
    PetscFunctionReturn(0);
}
struct Preconditioner {
    bool active=false,diagonal_coarse=false;
    GlobalId free_coarse_dofs=0;
    PetscOwner<Mat,MatDestroy> coarse,interpolation;
    PetscOwner<Vec,VecDestroy> inverse_diagonal,coarse_rhs,coarse_solution,work;
    PetscOwner<KSP,KSPDestroy> solver;
};
PetscErrorCode precondition(PC pc,Vec x,Vec y) {
    PetscFunctionBeginUser;Preconditioner* p=nullptr;PetscCall(PCShellGetContext(pc,&p));
    PetscCall(VecPointwiseMult(y,p->inverse_diagonal.get(),x));
    if(!p->active)PetscFunctionReturn(0);
    PetscCall(MatMultTranspose(p->interpolation.get(),x,p->coarse_rhs.get()));
    PetscCall(KSPSolve(p->solver.get(),p->coarse_rhs.get(),p->coarse_solution.get()));
    KSPConvergedReason reason;PetscCall(KSPGetConvergedReason(p->solver.get(),&reason));
    PetscCheck(reason>=0,PetscObjectComm((PetscObject)pc),PETSC_ERR_NOT_CONVERGED,"Q1 coarse solve failed");
    PetscCall(MatMult(p->interpolation.get(),p->coarse_solution.get(),p->work.get()));
    PetscCall(VecAXPY(y,1.,p->work.get()));PetscFunctionReturn(0);
}
std::vector<PetscInt> global_ids(const ScalarHexSpace& space,const std::vector<LocalId>& local) {
    std::vector<PetscInt> result;result.reserve(local.size());for(auto i:local)result.push_back(space.algebra_ids[i]);return result;
}
void assemble_vector(Vec vector,const std::vector<PetscInt>& ids,const double* values) {
    EONSIM_PETSC(VecSetValues(vector,ids.size(),ids.data(),values,ADD_VALUES));
}
void finish(Vec vector){EONSIM_PETSC(VecAssemblyBegin(vector));EONSIM_PETSC(VecAssemblyEnd(vector));}
void finish(Mat matrix){EONSIM_PETSC(MatAssemblyBegin(matrix,MAT_FINAL_ASSEMBLY));EONSIM_PETSC(MatAssemblyEnd(matrix,MAT_FINAL_ASSEMBLY));}

void prepare_pc(MPI_Comm comm,const MeshPartition& mesh,const ScalarHexSpace& space,const Operator& op,
                const std::map<int,ScalarBoundary3D>& boundaries,bool nullspace,Vec diagonal,Preconditioner& pc) {
    auto layout=make_field_layout(mesh,1,{{"scalar",{0}}},{{DofDomain::scalar,DofQuantity::scalar_value,0,4}});
    const auto linear=make_hex_basis(1);std::vector<FormSupport> forms;
    std::vector<std::vector<PetscInt>> cells,traces;
    // Q1 tensor order differs from Gmsh at corners 2/3 and 6/7.
    constexpr int corner[8]{0,1,3,2,4,5,7,6};
    for(const auto& cell:mesh.cells3) {
        std::vector<PetscInt> ids;for(auto v:corner)ids.push_back(mesh.algebra_ids[cell.nodes[v]]);
        forms.push_back({ids,ids});cells.push_back(std::move(ids));
    }
    for(const auto& trace:op.traces) {
        const int f=trace.quadrature.face;std::vector<PetscInt> ids;
        for(int b=0;b<2;++b)for(int a=0;a<2;++a) {
            const int i=f==3?1:f==5?0:a,j=f==2?0:f==4?1:(f==3||f==5?a:b),k=f==0?0:f==1?1:b;
            ids.push_back(cells[trace.cell][i+2*(j+2*k)]);
        }
        forms.push_back({ids,ids});traces.push_back(std::move(ids));
    }
    const auto graph=build_form_graph(comm,layout,forms);
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,layout.global,layout.global,0,graph.diagonal.data(),0,graph.off_diagonal.data(),pc.coarse.put()));
    EONSIM_PETSC(MatSetOption(pc.coarse.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    for(std::size_t ci=0;ci<op.cells.size();++ci) {
        const auto matrix=hex_matrix(linear,op.cells[ci].quadrature);
        EONSIM_PETSC(MatSetValues(pc.coarse.get(),8,cells[ci].data(),8,cells[ci].data(),matrix.data(),ADD_VALUES));
    }
    for(std::size_t fi=0;fi<op.traces.size();++fi) {
        const auto matrix=hex_trace_matrix(linear,op.traces[fi].quadrature);
        EONSIM_PETSC(MatSetValues(pc.coarse.get(),4,traces[fi].data(),4,traces[fi].data(),matrix.data(),ADD_VALUES));
    }
    finish(pc.coarse.get());std::vector<unsigned char> fixed(mesh.nodes.size());std::vector<PetscInt> rows;
    for(std::size_t i=0;i<mesh.nodes.size();++i) {
        for(int tag:mesh.node_boundary_tags[i]) {
            const auto found=boundaries.find(tag);
            if(found!=boundaries.end()&&found->second.type==ScalarBoundary3D::Type::dirichlet)fixed[i]=1;
        }
        // A single pin belongs only to this coarse preconditioner. The physical
        // fine operator remains singular and its mean is normalized by volume.
        if(nullspace&&mesh.algebra_ids[i]==0)fixed[i]=1;
        if(i<mesh.owned_nodes&&fixed[i])rows.push_back(mesh.algebra_ids[i]);
    }
    EONSIM_PETSC(MatZeroRowsColumns(pc.coarse.get(),rows.size(),rows.data(),1.,nullptr,nullptr));
    EONSIM_PETSC(MatSetOption(pc.coarse.get(),MAT_SPD,PETSC_TRUE));
    std::map<GlobalId,std::size_t> vertices;for(std::size_t i=0;i<mesh.nodes.size();++i)vertices[mesh.nodes[i].global_id]=i;
    std::vector<PetscInt> d(space.owned),o(space.owned);
    for(std::size_t i=0;i<space.owned;++i)if(!op.fixed[i])for(int v=0;v<(1<<space.entities[i].dimension);++v) {
        const auto local=vertices.at(space.entities[i].vertices[v]);if(fixed[local])continue;
        if(mesh.owners[local]==mesh.rank)++d[i];else ++o[i];
    }
    EONSIM_PETSC(MatCreateAIJ(comm,space.owned,mesh.owned_nodes,space.global,mesh.global_nodes,0,d.data(),0,o.data(),pc.interpolation.put()));
    EONSIM_PETSC(MatSetOption(pc.interpolation.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    for(std::size_t i=0;i<space.owned;++i)if(!op.fixed[i]) {
        const auto& key=space.entities[i];int sum=0;for(int v=0;v<(1<<key.dimension);++v)sum+=key.weights[v];
        const PetscInt row=space.algebra_ids[i];
        for(int v=0;v<(1<<key.dimension);++v) {
            const auto local=vertices.at(key.vertices[v]);if(fixed[local])continue;
            const PetscInt column=mesh.algebra_ids[local];const double value=double(key.weights[v])/sum;
            EONSIM_PETSC(MatSetValues(pc.interpolation.get(),1,&row,1,&column,&value,INSERT_VALUES));
        }
    }
    finish(pc.interpolation.get());
    EONSIM_PETSC(VecDuplicate(diagonal,pc.inverse_diagonal.put()));EONSIM_PETSC(VecCopy(diagonal,pc.inverse_diagonal.get()));
    EONSIM_PETSC(VecReciprocal(pc.inverse_diagonal.get()));
    GlobalId local_free=mesh.owned_nodes-rows.size(),local_entries=0,entries=0;
    for(std::size_t i=0;i<space.owned;++i)local_entries+=d[i]+o[i];
    MPI_Allreduce(&local_free,&pc.free_coarse_dofs,1,MPI_INT64_T,MPI_SUM,comm);
    MPI_Allreduce(&local_entries,&entries,1,MPI_INT64_T,MPI_SUM,comm);pc.active=entries>0;
    // With no free coarse support P is zero, so the additive coarse term is
    // exactly zero. One free Q1 row leaves a diagonal constrained operator;
    // Jacobi is then its exact inverse. Do not ask AMG to aggregate either
    // degenerate graph (the deployed PETSc GAMG crashed on the all-fixed one).
    if(!pc.active)return;
    pc.diagonal_coarse=pc.free_coarse_dofs<=1;
    EONSIM_PETSC(VecDuplicate(diagonal,pc.work.put()));
    EONSIM_PETSC(MatCreateVecs(pc.coarse.get(),pc.coarse_solution.put(),pc.coarse_rhs.put()));
    EONSIM_PETSC(KSPCreate(comm,pc.solver.put()));EONSIM_PETSC(KSPSetOptionsPrefix(pc.solver.get(),"hex_coarse_"));
    EONSIM_PETSC(KSPSetType(pc.solver.get(),pc.diagonal_coarse?KSPPREONLY:KSPCG));EONSIM_PETSC(KSPSetOperators(pc.solver.get(),pc.coarse.get(),pc.coarse.get()));
    EONSIM_PETSC(KSPSetTolerances(pc.solver.get(),1e-9,1e-14,PETSC_DEFAULT,1000));
    PC coarse_pc=nullptr;EONSIM_PETSC(KSPGetPC(pc.solver.get(),&coarse_pc));EONSIM_PETSC(PCSetType(coarse_pc,pc.diagonal_coarse?PCJACOBI:PCGAMG));
    EONSIM_PETSC(KSPSetFromOptions(pc.solver.get()));EONSIM_PETSC(KSPSetUp(pc.solver.get()));
}
} // namespace

void solve_scalar_hex(MPI_Comm comm,const MeshPartition& mesh,const ScalarHexSpace& space,const Scalar3DConfig& config,
                      const SolverConfig& options,const std::filesystem::path& output,bool inspect,std::ostream& receipt) {
    const double started=MPI_Wtime();int rank=0;MPI_Comm_rank(comm,&rank);
    auto layout=make_scalar_hex_layout(comm,mesh,space);Operator op;op.space=&space;op.basis=make_hex_basis(space.degree);
    const int n=space.degree+1;std::map<int,ScalarBoundary3D> boundaries;
    std::vector<PetscInt> fixed;std::vector<double> prescribed;double local_volume=0,local_source=0,local_exact=0;
    std::set<int> observed_boundary_tags;
    int local_robin=0;const bool partial=config.assembly==Scalar3DAssembly::partial_assembly;
    const double geometry_started=MPI_Wtime();
    stage(comm,"High-order Hex geometry, coefficients and traces",[&] {
        if(config.degree!=space.degree||(config.assembly!=Scalar3DAssembly::assembled&&!partial))throw std::runtime_error("Hex field degree or execution mode disagrees with configuration");
        if(hdf5_output_enabled())throw std::runtime_error("High-order Hex requires VTU output");
        if(!(config.diffusivity>0)||!std::isfinite(config.diffusivity))throw std::runtime_error("Hex diffusivity must be positive and finite");
        if(!options.pc_recipe.empty()||!options.fields.empty())throw std::runtime_error("High-order Hex uses its Q1 coarse plus Jacobi preconditioner and scalar tolerances");
        if(!(options.relative_tolerance>0)||!(options.absolute_tolerance>0)||!std::isfinite(options.relative_tolerance)||
           !std::isfinite(options.absolute_tolerance)||options.maximum_iterations<1)throw std::runtime_error("Invalid Hex solver tolerance");
        if(!config.manufactured.empty())(void)exact(config.manufactured,{0,0,0});
        for(double value:config.source.polynomial)finite(value,"Nonfinite Hex source coefficient");
        for(const auto& bc:config.boundaries) {
            if(!boundaries.emplace(boundary_tag(mesh,bc.region),bc).second)throw std::runtime_error("Duplicate Hex boundary condition");
            for(double value:bc.value.polynomial)finite(value,"Nonfinite Hex boundary coefficient");
            if(bc.type==ScalarBoundary3D::Type::robin&&(!(bc.coefficient>0)||!std::isfinite(bc.coefficient)))throw std::runtime_error("Hex Robin coefficient must be positive and finite");
        }
        std::map<std::vector<LocalId>,std::pair<std::size_t,int>> faces;
        for(std::size_t ci=0;ci<mesh.cells3.size();++ci) {
            const auto& source_cell=mesh.cells3[ci];Cell cell;cell.dofs=space.cells[ci];
            for(int v=0;v<8;++v)cell.geometry[v]=mesh.nodes.at(source_cell.nodes[v]).position;
            cell.quadrature=make_hex_qdata(cell.geometry,config.diffusivity);std::array<double,64> source{};
            for(int q=0;q<64;++q) {
                const auto& x=cell.quadrature.position[q];source[q]=config.manufactured.empty()?config.source.evaluate(x):-config.diffusivity*exact(config.manufactured,x).laplacian;
                finite(source[q],"Nonfinite Hex source value");local_volume+=cell.quadrature.weight[q];
                local_source+=cell.quadrature.weight[q]*source[q];
                if(!config.manufactured.empty())local_exact+=cell.quadrature.weight[q]*exact(config.manufactured,x).value;
            }
            cell.load=hex_load(op.basis,cell.quadrature,source);cell.diagonal=hex_diagonal(op.basis,cell.quadrature);
            for(int i=0;i<n*n*n;++i){finite(cell.load[i],"Nonfinite Hex load");finite(cell.diagonal[i],"Nonfinite Hex diagonal");}
            op.cells.push_back(std::move(cell));const auto& topology=cell_topology3d(8);
            for(int f=0;f<6;++f) {
                std::vector<LocalId> key;for(int v:topology.face_nodes[f])key.push_back(source_cell.nodes[v]);
                std::sort(key.begin(),key.end());faces[key]={ci,f};
            }
        }
        std::set<std::vector<LocalId>> unique;
        for(const auto& face:mesh.faces3) {
            observed_boundary_tags.insert(face.physical_tag);
            std::vector<LocalId> key(face.nodes.begin(),face.nodes.end());std::sort(key.begin(),key.end());
            if(face.vertices!=4||!unique.insert(key).second||!faces.count(key))throw std::runtime_error("Invalid high-order Hex exterior face");
            const auto found=boundaries.find(face.physical_tag);if(found==boundaries.end())throw std::runtime_error("Every Hex exterior face requires a boundary condition");
            const auto& bc=found->second;if(bc.type==ScalarBoundary3D::Type::dirichlet)continue;
            Trace trace;trace.cell=faces.at(key).first;const int f=faces.at(key).second;
            const double robin=bc.type==ScalarBoundary3D::Type::robin?bc.coefficient:0.;local_robin|=robin>0;
            trace.quadrature=make_hex_trace_data(op.cells[trace.cell].geometry,f,robin);
            for(int i:hex_face_dofs(space.degree,f))trace.dofs.push_back(op.cells[trace.cell].dofs[i]);
            std::array<double,16> source{};
            for(int q=0;q<16;++q) {
                const auto& x=trace.quadrature.position[q];
                if(config.manufactured.empty())source[q]=bc.value.evaluate(x);
                else {const auto e=exact(config.manufactured,x);source[q]=config.diffusivity*dot(e.gradient,trace.quadrature.normal[q])+robin*e.value;}
                finite(source[q],"Nonfinite Hex natural data");
            }
            trace.load=hex_trace_load(op.basis,trace.quadrature,source);trace.diagonal=hex_trace_diagonal(op.basis,trace.quadrature);
            for(int i=0;i<n*n;++i){finite(trace.load[i],"Nonfinite Hex trace load");finite(trace.diagonal[i],"Nonfinite Hex trace diagonal");}
            op.traces.push_back(std::move(trace));
        }
        op.fixed.assign(space.points.size(),0);
        for(std::size_t i=0;i<space.points.size();++i) {
            bool set=false;double value=0;
            for(int tag:space.boundary_tags[i]) {
                const auto found=boundaries.find(tag);if(found==boundaries.end()||found->second.type!=ScalarBoundary3D::Type::dirichlet)continue;
                const double next=config.manufactured.empty()?found->second.value.evaluate(space.points[i]):exact(config.manufactured,space.points[i]).value;
                finite(next,"Nonfinite Hex prescribed value");
                if(set&&std::abs(next-value)>1e-12*std::max({1.,std::abs(next),std::abs(value)}))throw std::runtime_error("Conflicting Hex Dirichlet traces");
                value=next;set=true;
            }
            op.fixed[i]=set;if(set&&i<space.owned){fixed.push_back(space.algebra_ids[i]);prescribed.push_back(value);}
        }
        finite(local_volume,"Nonfinite Hex volume");finite(local_source,"Nonfinite Hex source integral");finite(local_exact,"Nonfinite Hex exact integral");
    });
    // A configured boundary may live entirely on another rank. Check the
    // assembled mesh before accepting a numeric tag or an unused physical name.
    std::vector<int> present;
    for(const auto& boundary:boundaries)present.push_back(observed_boundary_tags.count(boundary.first));
    MPI_Allreduce(MPI_IN_PLACE,present.data(),static_cast<int>(present.size()),MPI_INT,MPI_MAX,comm);
    std::size_t boundary_index=0;
    for(const auto& boundary:boundaries)if(!present[boundary_index++])
        throw std::runtime_error("Configured Hex boundary is absent from the mesh: "+boundary.second.region);
    const double geometry_done=MPI_Wtime();
    // These integrals are already known before algebra or inspect. A reduction
    // can overflow even when every rank's integral is finite.
    double local_known[3]{local_volume,local_source,local_exact},known[3]{};
    MPI_Allreduce(local_known,known,3,MPI_DOUBLE,MPI_SUM,comm);
    for(double value:known)finite(value,"Nonfinite global high-order Hex diagnostic integral");
    if(!(known[0]>0))throw std::runtime_error("Global high-order Hex volume must be positive");
    int global_robin=0;MPI_Allreduce(&local_robin,&global_robin,1,MPI_INT,MPI_MAX,comm);
    GlobalId local_fixed=fixed.size(),global_fixed=0;MPI_Allreduce(&local_fixed,&global_fixed,1,MPI_INT64_T,MPI_SUM,comm);
    const bool nullspace=!global_fixed&&!global_robin;
    PetscOwner<Vec,VecDestroy> solution,rhs,work,diagonal;const PetscInt ghosts=layout.local_to_global.size()-layout.owned;
    EONSIM_PETSC(VecCreateGhost(comm,layout.owned,layout.global,ghosts,ghosts?layout.local_to_global.data()+layout.owned:nullptr,solution.put()));
    for(auto* v:{rhs.put(),work.put(),diagonal.put(),op.input.put(),op.output.put()})EONSIM_PETSC(VecDuplicate(solution.get(),v));
    for(Vec v:{solution.get(),rhs.get(),diagonal.get()})EONSIM_PETSC(VecSet(v,0.));
    for(const auto& cell:op.cells){const auto ids=global_ids(space,cell.dofs);assemble_vector(rhs.get(),ids,cell.load.data());assemble_vector(diagonal.get(),ids,cell.diagonal.data());}
    for(const auto& trace:op.traces){const auto ids=global_ids(space,trace.dofs);assemble_vector(rhs.get(),ids,trace.load.data());assemble_vector(diagonal.get(),ids,trace.diagonal.data());}
    finish(rhs.get());finish(diagonal.get());
    EONSIM_PETSC(VecSetValues(solution.get(),fixed.size(),fixed.data(),prescribed.data(),INSERT_VALUES));finish(solution.get());
    EONSIM_PETSC(op.apply(solution.get(),work.get(),false));EONSIM_PETSC(VecAXPY(rhs.get(),-1.,work.get()));
    EONSIM_PETSC(VecSetValues(rhs.get(),fixed.size(),fixed.data(),prescribed.data(),INSERT_VALUES));finish(rhs.get());
    std::vector<double> ones(fixed.size(),1.);EONSIM_PETSC(VecSetValues(diagonal.get(),fixed.size(),fixed.data(),ones.data(),INSERT_VALUES));finish(diagonal.get());
    double minimum=0,maximum_diagonal=0;EONSIM_PETSC(VecMin(diagonal.get(),nullptr,&minimum));
    EONSIM_PETSC(VecNorm(diagonal.get(),NORM_INFINITY,&maximum_diagonal));
    if(!(minimum>0)||!std::isfinite(minimum)||!std::isfinite(maximum_diagonal))throw std::runtime_error("High-order Hex diagonal is not positive and finite");
    const double operator_started=MPI_Wtime();
    PetscOwner<Mat,MatDestroy> matrix;FormGraph graph;
    if(partial) {
        op.diagonal=diagonal.get();
        EONSIM_PETSC(MatCreateShell(comm,layout.owned,layout.owned,layout.global,layout.global,&op,matrix.put()));
        EONSIM_PETSC(MatShellSetOperation(matrix.get(),MATOP_MULT,reinterpret_cast<void(*)(void)>(multiply)));
        EONSIM_PETSC(MatShellSetOperation(matrix.get(),MATOP_MULT_TRANSPOSE,reinterpret_cast<void(*)(void)>(multiply)));
        EONSIM_PETSC(MatShellSetOperation(matrix.get(),MATOP_GET_DIAGONAL,reinterpret_cast<void(*)(void)>(get_diagonal)));
    } else {
        std::vector<FormSupport> forms;
        for(const auto& cell:op.cells){const auto ids=global_ids(space,cell.dofs);forms.push_back({ids,ids});}
        for(const auto& trace:op.traces){const auto ids=global_ids(space,trace.dofs);forms.push_back({ids,ids});}
        graph=build_form_graph(comm,layout,forms);
        EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,layout.global,layout.global,0,graph.diagonal.data(),0,graph.off_diagonal.data(),matrix.put()));
        EONSIM_PETSC(MatSetOption(matrix.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
        for(const auto& cell:op.cells) {
            const auto ids=global_ids(space,cell.dofs);const auto values=hex_matrix(op.basis,cell.quadrature);
            EONSIM_PETSC(MatSetValues(matrix.get(),ids.size(),ids.data(),ids.size(),ids.data(),values.data(),ADD_VALUES));
        }
        for(const auto& trace:op.traces) {
            const auto ids=global_ids(space,trace.dofs);const auto values=hex_trace_matrix(op.basis,trace.quadrature);
            EONSIM_PETSC(MatSetValues(matrix.get(),ids.size(),ids.data(),ids.size(),ids.data(),values.data(),ADD_VALUES));
        }
        finish(matrix.get());EONSIM_PETSC(MatZeroRowsColumns(matrix.get(),fixed.size(),fixed.data(),1.,nullptr,nullptr));
    }
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> null;
    if(nullspace) {
        double sum=0,l1=0;EONSIM_PETSC(VecSum(rhs.get(),&sum));EONSIM_PETSC(VecNorm(rhs.get(),NORM_1,&l1));
        if(std::abs(sum)>1e-11*std::max(1.,l1))throw std::runtime_error("Incompatible high-order Hex pure-Neumann load");
        EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_TRUE,0,nullptr,null.put()));PetscBool valid=PETSC_FALSE;
        EONSIM_PETSC(MatNullSpaceTest(null.get(),matrix.get(),&valid));if(!valid)throw std::runtime_error("High-order Hex constant nullspace failed");
        EONSIM_PETSC(MatSetNullSpace(matrix.get(),null.get()));EONSIM_PETSC(MatSetTransposeNullSpace(matrix.get(),null.get()));
        EONSIM_PETSC(MatNullSpaceRemove(null.get(),rhs.get()));
    }
    const double pc_started=MPI_Wtime();
    Preconditioner pc;
    PetscOwner<KSP,KSPDestroy> solver;EONSIM_PETSC(KSPCreate(comm,solver.put()));EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),"hex_"));
    EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));EONSIM_PETSC(KSPGMRESSetRestart(solver.get(),100));
    EONSIM_PETSC(KSPGMRESSetOrthogonalization(solver.get(),KSPGMRESModifiedGramSchmidtOrthogonalization));
    EONSIM_PETSC(KSPSetNormType(solver.get(),KSP_NORM_UNPRECONDITIONED));EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),matrix.get()));
    EONSIM_PETSC(KSPSetTolerances(solver.get(),.1*options.relative_tolerance,.1*options.absolute_tolerance,PETSC_DEFAULT,options.maximum_iterations));
    PC shell=nullptr;EONSIM_PETSC(KSPGetPC(solver.get(),&shell));EONSIM_PETSC(PCSetType(shell,PCSHELL));
    EONSIM_PETSC(KSPSetFromOptions(solver.get()));
    // A user-selected PC (notably GPU Jacobi) does not consume the Q1
    // hierarchy. Resolve the choice before assembling either auxiliary matrix.
    PetscBool use_shell=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(shell),PCSHELL,&use_shell));
    int paths[]{int(use_shell),!use_shell};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,paths,2,MPI_INT,MPI_MAX,comm));
    if(paths[0]&&paths[1]) throw std::runtime_error("Inconsistent Hex coarse PC selection across ranks");
    std::string pc_name="Qp Jacobi; empty free Q1 space";
    if(use_shell) {
        prepare_pc(comm,mesh,space,op,boundaries,nullspace,diagonal.get(),pc);
        if(pc.active) {
            PC coarse_pc=nullptr;
            PCType coarse_type=nullptr;
            EONSIM_PETSC(KSPGetPC(pc.solver.get(),&coarse_pc));
            EONSIM_PETSC(PCGetType(coarse_pc,&coarse_type));
            pc_name=std::string("Q1 coarse ")+coarse_type+" plus Qp Jacobi";
        }
        EONSIM_PETSC(PCShellSetName(shell,pc_name.c_str()));EONSIM_PETSC(PCShellSetContext(shell,&pc));
        EONSIM_PETSC(PCShellSetApply(shell,precondition));
    }
    const auto gpu_options=gpu::options(comm);
    gpu::OperatorFactory factory=nullptr;
#ifdef EONSIM_HAVE_CUDA
    if(partial) factory=[](const gpu::Team& team,gpu::Stream& stream)->std::unique_ptr<gpu::DeviceOperator> {
        return std::make_unique<hex_detail::DeviceHex<Operator>>(team,stream);
    };
#endif
    gpu::configure(solver.get(),gpu_options,factory);
    EONSIM_PETSC(KSPSetUp(solver.get()));
    PCType outer_type=nullptr;
    EONSIM_PETSC(PCGetType(shell,&outer_type));
    const double prepared=MPI_Wtime();
    if(inspect) {
        ProblemPlan plan;plan.model="scalar3d";plan.native_entry="solve_scalar_hex";plan.operator_kind=partial?"partial_assembly":"assembled";
        plan.preconditioner=std::string(outer_type)==PCSHELL ? pc_name : outer_type;
        plan.gauge=nullspace?"physical_volume_mean":"none";
        plan.stages_evaluated=1;
        plan.fields.push_back({"scalar","Hex Q"+std::to_string(space.degree)+" equispaced nodal",1,static_cast<GlobalId>(space.owned)});
        plan.owned_constraints=fixed.size();plan.owned_graph_entries=graph.row_columns.size();plan.output=output;
        plan.relative_tolerance=options.relative_tolerance;plan.absolute_tolerance=options.absolute_tolerance;
        emit_problem_plan(comm,mesh,plan);return;
    }
    EONSIM_PETSC(VecSet(solution.get(),0.));EONSIM_PETSC(KSPSolve(solver.get(),rhs.get(),solution.get()));
    PetscInt iterations=0;KSPConvergedReason reason;EONSIM_PETSC(KSPGetIterationNumber(solver.get(),&iterations));EONSIM_PETSC(KSPGetConvergedReason(solver.get(),&reason));
    double rhs_norm=0,residual=0;EONSIM_PETSC(VecNorm(rhs.get(),NORM_2,&rhs_norm));
    const double apply_started=MPI_Wtime();
    EONSIM_PETSC(MatMult(matrix.get(),solution.get(),work.get()));
    const double apply_done=MPI_Wtime();
    EONSIM_PETSC(VecAXPY(work.get(),-1.,rhs.get()));EONSIM_PETSC(VecNorm(work.get(),NORM_2,&residual));
    if(reason<0||!std::isfinite(residual)||residual>std::max(options.absolute_tolerance,options.relative_tolerance*rhs_norm))
        throw LinearSolveFailure("High-order Hex true residual exceeds tolerance or KSP failed");
    const double solved=MPI_Wtime();EONSIM_PETSC(VecGhostUpdateBegin(solution.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(solution.get(),INSERT_VALUES,SCATTER_FORWARD));
    std::vector<double> values(space.points.size());Vec local=nullptr;const PetscScalar* array=nullptr;
    EONSIM_PETSC(VecGhostGetLocalForm(solution.get(),&local));EONSIM_PETSC(VecGetArrayRead(local,&array));
    std::copy(array,array+values.size(),values.begin());EONSIM_PETSC(VecRestoreArrayRead(local,&array));EONSIM_PETSC(VecGhostRestoreLocalForm(solution.get(),&local));
    double local_integral=0;
    for(const auto& cell:op.cells) {
        std::array<double,64> u{},v{};for(int i=0;i<n*n*n;++i)u[i]=values[cell.dofs[i]];hex_values(op.basis,u,v);
        for(int q=0;q<64;++q)local_integral+=cell.quadrature.weight[q]*v[q];
    }
    double totals[4]{known[0],known[1],0.,known[2]};
    MPI_Allreduce(&local_integral,&totals[2],1,MPI_DOUBLE,MPI_SUM,comm);
    for(double value:totals)finite(value,"Nonfinite global high-order Hex diagnostic integral");
    if(!(totals[0]>0))throw std::runtime_error("Global high-order Hex volume must be positive");
    const double shift=nullspace?totals[2]/totals[0]:0.,exact_shift=nullspace?totals[3]/totals[0]:0.;
    finite(shift,"Nonfinite high-order Hex mean shift");finite(exact_shift,"Nonfinite high-order Hex exact mean shift");
    for(auto& value:values)value-=shift;
    double l2=0,h1=0,maximum=0;
    if(!config.manufactured.empty())stage(comm,"High-order Hex error integration",[&] {
        for(const auto& cell:op.cells) {
            std::array<double,64> u{},v{};std::array<std::array<double,64>,3> du{};
            for(int i=0;i<n*n*n;++i)u[i]=values[cell.dofs[i]];
            hex_values(op.basis,u,v);hex_reference_gradients(op.basis,u,du);const auto& gp=hex_gauss_points();
            for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i) {
                const int q=i+4*(j+4*k);const auto e=exact(config.manufactured,cell.quadrature.position[q]);
                const double delta=v[q]-(e.value-exact_shift);l2+=cell.quadrature.weight[q]*delta*delta;
                const auto map=hex_mapping(cell.geometry,{gp[i],gp[j],gp[k]});Point gradient{};
                for(int a=0;a<3;++a)for(int b=0;b<3;++b)gradient[a]+=map.inverse_transpose[a][b]*du[b][q];
                for(int a=0;a<3;++a)h1+=cell.quadrature.weight[q]*std::pow(gradient[a]-e.gradient[a],2);
            }
        }
        for(std::size_t i=0;i<space.owned;++i)maximum=std::max(maximum,std::abs(values[i]-(exact(config.manufactured,space.points[i]).value-exact_shift)));
    });
    double local_errors[2]{l2,h1},errors[2]{},global_maximum=0;MPI_Allreduce(local_errors,errors,2,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(&maximum,&global_maximum,1,MPI_DOUBLE,MPI_MAX,comm);
    for(double value:errors)if(value<0||!std::isfinite(value))throw std::runtime_error("Nonfinite global high-order Hex error integral");
    finite(global_maximum,"Nonfinite global high-order Hex nodal error");
    SampledGrid grid;std::vector<PointField> fields;
    stage(comm,"High-order Hex physical output sampling",[&] {
        grid.owners=space.owners;IntegerPointField dimension{"entity_dimension",1,{}},cell_id{"entity_source_cell",1,{}},algebra{"algebra_id",1,space.algebra_ids};
        PointField scalar{"scalar",1,values},reference{"exact",1,{}},error{"error",1,{}};
        for(std::size_t i=0;i<space.points.size();++i) {
            grid.points.push_back({space.entity_ids[i],space.points[i]});dimension.values.push_back(space.entities[i].dimension);cell_id.values.push_back(space.entities[i].cell);
            if(!config.manufactured.empty()) {const double e=exact(config.manufactured,space.points[i]).value-exact_shift;reference.values.push_back(e);error.values.push_back(values[i]-e);}
        }
        for(std::size_t ci=0;ci<space.cells.size();++ci)for(int k=0;k<space.degree;++k)for(int j=0;j<space.degree;++j)for(int i=0;i<space.degree;++i) {
            const int dx[8]{0,1,1,0,0,1,1,0},dy[8]{0,0,1,1,0,0,1,1},dz[8]{0,0,0,0,1,1,1,1};
            SampledCell cell;cell.global_id=mesh.cells3[ci].global_id;cell.physical_tag=mesh.cells3[ci].physical_tag;cell.vtk_type=12;
            for(int v=0;v<8;++v)cell.nodes.push_back(space.cells[ci][hex_tensor_index(n,i+dx[v],j+dy[v],k+dz[v])]);
            grid.cells.push_back(std::move(cell));
        }
        grid.integer_fields={std::move(dimension),std::move(cell_id),std::move(algebra)};fields.push_back(std::move(scalar));
        if(!config.manufactured.empty()){fields.push_back(std::move(reference));fields.push_back(std::move(error));}
    });
    const double io_started=MPI_Wtime();
    write_sampled_fields(comm,output,grid,fields);const double ended=MPI_Wtime();
    double local_times[]{prepared-started,solved-prepared,ended-solved,ended-started,
        geometry_done-geometry_started,pc_started-operator_started,prepared-pc_started,
        apply_done-apply_started,ended-io_started},times[9]{};
    MPI_Allreduce(local_times,times,9,MPI_DOUBLE,MPI_MAX,comm);
    if(options.table_interval) {
        if(rank==0) {
            console::linear(space.global,iterations,residual);
            if(!config.manufactured.empty())
                console::summary("Error",{{"L2",std::sqrt(errors[0])},{"H1 seminorm",std::sqrt(errors[1])},{"Max nodal",global_maximum}});
            console::summary("Max rank (s)",{{"Setup",times[0]},{"Solve",times[1]},{"Write",times[8]}});
        }
        return;
    }
    MatInfo matrix_info{},coarse_info{},interpolation_info{};
    if(!partial)EONSIM_PETSC(MatGetInfo(matrix.get(),MAT_GLOBAL_SUM,&matrix_info));
    if(use_shell) {
        EONSIM_PETSC(MatGetInfo(pc.coarse.get(),MAT_GLOBAL_SUM,&coarse_info));
        EONSIM_PETSC(MatGetInfo(pc.interpolation.get(),MAT_GLOBAL_SUM,&interpolation_info));
    }
    struct rusage usage{};getrusage(RUSAGE_SELF,&usage);std::uint64_t local_rss=static_cast<std::uint64_t>(usage.ru_maxrss)*1024,rss=0;
    MPI_Allreduce(&local_rss,&rss,1,MPI_UINT64_T,MPI_MAX,comm);
    std::uint64_t local_storage=op.cells.size()*(sizeof(Cell)+n*n*n*sizeof(LocalId))+op.traces.size()*(sizeof(Trace)+n*n*sizeof(LocalId));
    std::uint64_t storage=0;MPI_Allreduce(&local_storage,&storage,1,MPI_UINT64_T,MPI_SUM,comm);
    if(rank==0)receipt<<std::setprecision(17)<<"scalar_hex degree="<<space.degree<<" assembly="<<(partial?"partial_assembly":"assembled")
        <<" dofs="<<space.global<<" cells="<<mesh.global_cells<<" visual_subcells="<<mesh.global_cells*space.degree*space.degree*space.degree
        <<" iterations="<<iterations<<" true_residual="<<residual<<" rhs_norm="<<rhs_norm
        <<" volume="<<totals[0]<<" source_integral="<<totals[1]<<" solution_integral="<<totals[2]-shift*totals[0]
        <<" l2_error="<<std::sqrt(errors[0])<<" h1_error="<<std::sqrt(errors[1])<<" max_nodal_error="<<global_maximum
        <<" nullspace="<<nullspace<<" pc="<<(std::string(outer_type)!=PCSHELL?outer_type:
            !pc.active?"jacobi_empty_q1":pc.diagonal_coarse?"q1_diagonal_plus_jacobi":"q1_gamg_plus_jacobi")
        <<" coarse_pin="<<(use_shell&&nullspace)<<" coarse_active="<<pc.active<<" free_coarse_dofs="<<pc.free_coarse_dofs
        <<" high_matrix_nonzeros="<<matrix_info.nz_used<<" coarse_matrix_nonzeros="<<coarse_info.nz_used<<" interpolation_nonzeros="<<interpolation_info.nz_used
        <<" qdata_and_cell_storage_bytes_estimate="<<storage<<" max_rank_peak_rss_bytes="<<rss
        <<" setup_seconds_max="<<times[0]<<" solve_seconds_max="<<times[1]<<" output_seconds_max="<<times[2]<<" total_seconds_max="<<times[3]
        <<" geometry_qdata_seconds_max="<<times[4]<<" graph_operator_seconds_max="<<times[5]<<" pc_ksp_setup_seconds_max="<<times[6]
        <<" residual_matmult_seconds_max="<<times[7]<<" field_write_seconds_max="<<times[8]<<" status=success\n";
}
} // namespace eonsim
