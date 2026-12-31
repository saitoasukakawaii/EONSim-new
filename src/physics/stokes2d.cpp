#include "../algebra/linear/gpu_solver.hpp"
#include "eonsim/stokes2d.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/stokes2d_config.hpp"
#include "eonsim/stokes2d_element.hpp"
#include "eonsim/taylor_hood_space.hpp"
#include "eonsim/form_graph.hpp"
#include "eonsim/config.hpp"
#include "eonsim/vtu.hpp"
#include "eonsim/sampled_output.hpp"
#include "eonsim/problem_plan.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>

namespace eonsim {
namespace {
template<class Work> void local_stage(MPI_Comm comm,const char* phase,const Work& work) {
    int rank=0;MPI_Comm_rank(comm,&rank);std::string error;
    try{work();}catch(const std::exception& e){error=e.what();}
    int failed=error.empty()?std::numeric_limits<int>::max():rank,first=0;
    MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm);
    if(first==std::numeric_limits<int>::max())return;
    int count=error.size();MPI_Bcast(&count,1,MPI_INT,first,comm);error.resize(count);
    MPI_Bcast(error.data(),count,MPI_CHAR,first,comm);
    throw std::runtime_error(std::string(phase)+" failed on rank "+std::to_string(first)+": "+error);
}
struct Exact {
    std::array<double,2> u{},force{};
    std::array<std::array<double,2>,2> gradient{};
    double pressure=0;
};
Exact exact(const std::string& kind,double x,double y,double mu) {
    Exact result;
    if(kind=="patch") {
        result.u={1+x*x+2*x*y,2-2*x*y-y*y};
        result.gradient={{{2*x+2*y,2*x},{-2*y,-2*x-2*y}}};
        result.pressure=x+2*y-1.5;result.force={1-2*mu,2+2*mu};
    } else if(kind=="trigonometric") {
        const double pi=std::acos(-1.),sx=std::sin(pi*x),sy=std::sin(pi*y);
        const double s2x=std::sin(2*pi*x),s2y=std::sin(2*pi*y);
        const double c2x=std::cos(2*pi*x),c2y=std::cos(2*pi*y),pi2=pi*pi;
        result.u={1+pi*sx*sx*s2y,2-pi*s2x*sy*sy};
        result.gradient={{{pi2*s2x*s2y,2*pi2*sx*sx*c2y},
                          {-2*pi2*c2x*sy*sy,-pi2*s2x*s2y}}};
        result.pressure=sx*std::cos(pi*y);
        result.force={-mu*2*pi*pi2*(2*c2x-1)*s2y+pi*std::cos(pi*x)*std::cos(pi*y),
                      -mu*2*pi*pi2*s2x*(1-2*c2y)-pi*sx*sy};
    } else throw std::runtime_error("Unknown Stokes manufactured solution");
    return result;
}
int boundary_tag(const MeshPartition& mesh,const std::string& name) {
    if(!name.empty()&&name.find_first_not_of("0123456789")==std::string::npos) {
        const auto tag=std::stoll(name);
        if(tag>0&&tag<=std::numeric_limits<int>::max())return tag;
    }
    int tag=0;
    for(const auto& item:mesh.physical_names)if(item.first.first==1&&item.second==name) {
        if(tag)throw std::runtime_error("Ambiguous Stokes boundary name");
        tag=item.first.second;
    }
    if(!tag)throw std::runtime_error("Unknown Stokes boundary: "+name);
    return tag;
}
void write_solution(MPI_Comm comm,const MeshPartition& mesh,const ScalarP2Space& s,
    const TaylorHoodSpace2D& space,const std::vector<double>& coefficients,
    const std::filesystem::path& output,StokesVelocityBasis basis) {
    SampledGrid grid;std::vector<PointField> fields;
    local_stage(comm,"Stokes output sampling",[&] {
        const auto velocity=sample_stokes_velocity(mesh,s,space,coefficients,basis);
        const auto pressure=sample_stokes_pressure(mesh,s,space,coefficients);
        grid.owners=s.owners;
        IntegerPointField first{"entity_first",1,{}},second{"entity_second",1,{}};
        PointField u{"velocity",3,{}},raw{"velocity_coefficient",3,{}},p{"pressure",1,pressure};
        for(std::size_t i=0;i<s.points.size();++i) {
            // Vertex and edge entity_ids have separate namespaces. Existing P2
            // algebra IDs supply unique sample IDs; endpoints retain identity.
            grid.points.push_back({s.algebra_ids[i],s.points[i]});
            first.values.push_back(s.entities[i][0]);second.values.push_back(s.entities[i][1]);
            u.values.insert(u.values.end(),{velocity[i][0],velocity[i][1],0.});
            raw.values.insert(raw.values.end(),{coefficients[space.velocity_local[i][0]],coefficients[space.velocity_local[i][1]],0.});
        }
        for(std::size_t ci=0;ci<s.cells.size();++ci)
            grid.cells.push_back({mesh.cells2[ci].global_id,mesh.cells2[ci].physical_tag,22,
                                  std::vector<LocalId>(s.cells[ci].begin(),s.cells[ci].end())});
        grid.integer_fields={std::move(first),std::move(second)};
        fields={std::move(u),std::move(raw),std::move(p)};
    });
    write_sampled_fields(comm,output,grid,fields);
}

void check_boundary_flux(MPI_Comm comm,const ScalarP2Space& s,const TaylorHoodSpace2D& space,
                         StokesVelocityBasis basis,Vec lifting,Vec rhs) {
    // Use the imposed coefficients, including the owner's choice at corners.
    // Each CCW exterior edge is integrated once on its adjacent cell's rank.
    EONSIM_PETSC(VecGhostUpdateBegin(lifting,INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(lifting,INSERT_VALUES,SCATTER_FORWARD));
    Vec local=nullptr;const PetscScalar* values=nullptr;
    EONSIM_PETSC(VecGhostGetLocalForm(lifting,&local));
    EONSIM_PETSC(VecGetArrayRead(local,&values));
    enum {net,absolute_flux,normal_terms,trace_scale,continuity,absolute_rhs,count};
    long double sums[count]{};
    for(const auto& edge:s.boundaries) {
        const auto& a=s.points[edge[0]];const auto& b=s.points[edge[1]];
        const long double nx=static_cast<long double>(b[1])-a[1],ny=static_cast<long double>(a[0])-b[0];
        // Simpson's rule is exact for a straight P2 trace. The stored edge
        // order is endpoint, endpoint, midpoint. (nx,ny) already includes ds.
        for(int i=0;i<3;++i) {
            const long double weight=(i==2?4.L:1.L)/6.L;
            long double u[2]{};
            for(int d=0;d<2;++d) {
                u[d]=values[space.velocity_local[edge[i]][d]];
                if(i==2&&basis==StokesVelocityBasis::hierarchical)
                    for(int j=0;j<2;++j)u[d]+=.5L*values[space.velocity_local[edge[j]][d]];
            }
            const long double x=nx*u[0],y=ny*u[1];
            sums[net]+=weight*(x+y);
            sums[absolute_flux]+=weight*std::abs(x+y);
            sums[normal_terms]+=weight*(std::abs(x)+std::abs(y));
            sums[trace_scale]+=weight*(std::abs(nx)+std::abs(ny))*(std::abs(u[0])+std::abs(u[1]));
        }
    }
    EONSIM_PETSC(VecRestoreArrayRead(local,&values));
    EONSIM_PETSC(VecGhostRestoreLocalForm(lifting,&local));
    EONSIM_PETSC(VecGetArrayRead(rhs,&values));
    for(auto row:space.layout.fields.at("pressure")) {
        const double value=values[row-space.layout.begin];
        sums[continuity]+=value;sums[absolute_rhs]+=std::abs(value);
    }
    EONSIM_PETSC(VecRestoreArrayRead(rhs,&values));
    MPI_Allreduce(MPI_IN_PLACE,sums,count,MPI_LONG_DOUBLE,MPI_SUM,comm);
    for(auto sum:sums)if(!std::isfinite(sum))throw std::runtime_error("Non-finite Stokes boundary flux");
    // Only the normal products can cancel in the physical flux. The separate
    // volume check also allows roundoff from tangential velocities in the
    // 16-point divergence quadrature, assembly and elimination before projection.
    constexpr long double eps=std::numeric_limits<double>::epsilon();
    if(std::abs(sums[net])>1e-11L*sums[absolute_flux]+16*eps*sums[normal_terms]||
       std::abs(sums[continuity]-sums[net])>1e-11L*sums[absolute_rhs]+64*eps*sums[trace_scale])
        throw std::runtime_error("Incompatible Stokes velocity boundary flux");
}

std::vector<double> solve_system(MPI_Comm comm,const MeshPartition& mesh,const ScalarP2Space& s,const TaylorHoodSpace2D& space,
    const std::vector<Stokes2DElement>& elements,const std::vector<PetscInt>& fixed,
    const std::vector<double>& prescribed,const Config& config,
    double& residual,double& divergence_residual,PetscInt& iterations,double& nonzeros) {
    const auto& options=config.solver;
    auto layout=space.layout;std::vector<FormSupport> forms,preconditioning;
    for(std::size_t ci=0;ci<elements.size();++ci) {
        const std::vector<PetscInt> u(space.velocity_cells[ci].begin(),space.velocity_cells[ci].end());
        const std::vector<PetscInt> p(space.pressure_cells[ci].begin(),space.pressure_cells[ci].end());
        forms.push_back({u,u});forms.push_back({p,u});forms.push_back({u,p});
        preconditioning.push_back({u,u});preconditioning.push_back({p,p});
    }
    const auto graph=build_form_graph(comm,layout,forms),pc_graph=build_form_graph(comm,layout,preconditioning);
    PetscOwner<Mat,MatDestroy> matrix,pcmatrix;
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,layout.global,layout.global,
        0,graph.diagonal.data(),0,graph.off_diagonal.data(),matrix.put()));
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,layout.global,layout.global,
        0,pc_graph.diagonal.data(),0,pc_graph.off_diagonal.data(),pcmatrix.put()));
    for(Mat m:{matrix.get(),pcmatrix.get()})EONSIM_PETSC(MatSetOption(m,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    PetscOwner<Vec,VecDestroy> rhs,solution,work,nullvector;
    const PetscInt ghosts=layout.local_to_global.size()-layout.owned;
    EONSIM_PETSC(VecCreateGhost(comm,layout.owned,layout.global,ghosts,
        ghosts?layout.local_to_global.data()+layout.owned:nullptr,solution.put()));
    EONSIM_PETSC(VecDuplicate(solution.get(),rhs.put()));EONSIM_PETSC(VecDuplicate(solution.get(),work.put()));
    EONSIM_PETSC(VecDuplicate(solution.get(),nullvector.put()));
    EONSIM_PETSC(VecSet(rhs.get(),0.));EONSIM_PETSC(VecSet(solution.get(),0.));
    for(std::size_t ci=0;ci<elements.size();++ci) {
        const auto& e=elements[ci];const auto& u=space.velocity_cells[ci];const auto& p=space.pressure_cells[ci];
        std::array<double,36> gradient{};for(int i=0;i<3;++i)for(int j=0;j<12;++j)gradient[3*j+i]=e.divergence[12*i+j];
        EONSIM_PETSC(MatSetValues(matrix.get(),12,u.data(),12,u.data(),e.velocity.data(),ADD_VALUES));
        EONSIM_PETSC(MatSetValues(matrix.get(),3,p.data(),12,u.data(),e.divergence.data(),ADD_VALUES));
        EONSIM_PETSC(MatSetValues(matrix.get(),12,u.data(),3,p.data(),gradient.data(),ADD_VALUES));
        EONSIM_PETSC(MatSetValues(pcmatrix.get(),12,u.data(),12,u.data(),e.velocity.data(),ADD_VALUES));
        EONSIM_PETSC(MatSetValues(pcmatrix.get(),3,p.data(),3,p.data(),e.pressure_mass.data(),ADD_VALUES));
        EONSIM_PETSC(VecSetValues(rhs.get(),12,u.data(),e.load.data(),ADD_VALUES));
    }
    for(Mat m:{matrix.get(),pcmatrix.get()}) {
        EONSIM_PETSC(MatAssemblyBegin(m,MAT_FINAL_ASSEMBLY));EONSIM_PETSC(MatAssemblyEnd(m,MAT_FINAL_ASSEMBLY));
    }
    EONSIM_PETSC(VecAssemblyBegin(rhs.get()));EONSIM_PETSC(VecAssemblyEnd(rhs.get()));
    EONSIM_PETSC(VecSet(work.get(),0.));
    EONSIM_PETSC(VecSetValues(work.get(),fixed.size(),fixed.data(),prescribed.data(),INSERT_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(work.get()));EONSIM_PETSC(VecAssemblyEnd(work.get()));
    EONSIM_PETSC(MatZeroRowsColumns(matrix.get(),fixed.size(),fixed.data(),1.,work.get(),rhs.get()));
    EONSIM_PETSC(MatZeroRowsColumns(pcmatrix.get(),fixed.size(),fixed.data(),1.,nullptr,nullptr));
    EONSIM_PETSC(VecSet(nullvector.get(),0.));
    const auto& pfield=layout.fields.at("pressure");std::vector<double> ones(pfield.size(),1.);
    EONSIM_PETSC(VecSetValues(nullvector.get(),pfield.size(),pfield.data(),ones.data(),INSERT_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(nullvector.get()));EONSIM_PETSC(VecAssemblyEnd(nullvector.get()));
    EONSIM_PETSC(VecNormalize(nullvector.get(),nullptr));
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> nullspace;Vec basis=nullvector.get();
    EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_FALSE,1,&basis,nullspace.put()));
    PetscBool valid=PETSC_FALSE;EONSIM_PETSC(MatNullSpaceTest(nullspace.get(),matrix.get(),&valid));
    if(!valid)throw std::runtime_error("Stokes pressure constant is not a discrete nullspace");
    check_boundary_flux(comm,s,space,config.stokes2d.velocity_basis,work.get(),rhs.get());
    EONSIM_PETSC(MatSetNullSpace(matrix.get(),nullspace.get()));
    EONSIM_PETSC(MatSetTransposeNullSpace(matrix.get(),nullspace.get()));
    EONSIM_PETSC(MatNullSpaceRemove(nullspace.get(),rhs.get()));
    PetscOwner<KSP,KSPDestroy> solver;EONSIM_PETSC(KSPCreate(comm,solver.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),"stokes_"));
    EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));EONSIM_PETSC(KSPGMRESSetRestart(solver.get(),100));
    // Accurate block solves approach a small invariant Krylov subspace. MGS
    // avoids the observed classical-Gram-Schmidt residual drift near its end;
    // acceptance still uses the independently recomputed physical residual.
    EONSIM_PETSC(KSPGMRESSetOrthogonalization(solver.get(),KSPGMRESModifiedGramSchmidtOrthogonalization));
    EONSIM_PETSC(KSPSetNormType(solver.get(),KSP_NORM_UNPRECONDITIONED));
    EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),pcmatrix.get()));
    EONSIM_PETSC(KSPSetTolerances(solver.get(),options.relative_tolerance,options.absolute_tolerance,PETSC_DEFAULT,options.maximum_iterations));
    PC pc=nullptr;EONSIM_PETSC(KSPGetPC(solver.get(),&pc));EONSIM_PETSC(PCSetType(pc,PCFIELDSPLIT));
    EONSIM_PETSC(PCFieldSplitSetType(pc,PC_COMPOSITE_ADDITIVE));
    for(const char* name:{"velocity","pressure"}) {
        const auto& rows=layout.fields.at(name);PetscOwner<IS,ISDestroy> indices;
        EONSIM_PETSC(ISCreateGeneral(comm,rows.size(),rows.data(),PETSC_COPY_VALUES,indices.put()));
        EONSIM_PETSC(PCFieldSplitSetIS(pc,name,indices.get()));
    }
    EONSIM_PETSC(KSPSetFromOptions(solver.get()));
    gpu::configure(solver.get(),gpu::options(comm));
    EONSIM_PETSC(KSPSetUp(solver.get()));
    PetscBool split=PETSC_FALSE;EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCFIELDSPLIT,&split));
    if(split) {
        PetscInt count=0;KSP* sub=nullptr;EONSIM_PETSC(PCFieldSplitGetSubKSP(pc,&count,&sub));
        for(PetscInt i=0;i<count;++i) {
            EONSIM_PETSC(KSPSetType(sub[i],KSPCG));PC local=nullptr;EONSIM_PETSC(KSPGetPC(sub[i],&local));
            EONSIM_PETSC(PCSetType(local,PCJACOBI));
            EONSIM_PETSC(KSPSetTolerances(sub[i],1e-11,1e-13,PETSC_DEFAULT,2000));
            EONSIM_PETSC(KSPSetFromOptions(sub[i]));
        }
        EONSIM_PETSC(PetscFree(sub));
    }
    if(config.inspect) {
        const char* pc_type=nullptr;EONSIM_PETSC(PCGetType(pc,&pc_type));
        ProblemPlan plan;plan.model="stokes2d";plan.native_entry="solve_stokes2d";
        plan.fields={{"velocity",config.stokes2d.velocity_basis==StokesVelocityBasis::nodal?"Tri3/P2 nodal":"Tri3/P2 hierarchical",2,static_cast<GlobalId>(layout.fields.at("velocity").size())},
                     {"pressure","Tri3/P1",1,static_cast<GlobalId>(pfield.size())}};
        plan.owned_constraints=fixed.size();plan.owned_graph_entries=graph.row_columns.size();
        plan.preconditioner=pc_type?pc_type:"";plan.gauge="physical pressure integral zero";
        plan.stages_evaluated=1;
        plan.output=config.output;plan.relative_tolerance=options.relative_tolerance;plan.absolute_tolerance=options.absolute_tolerance;
        emit_problem_plan(comm,mesh,plan);return {};
    }
    const auto error=KSPSolve(solver.get(),rhs.get(),solution.get());KSPConvergedReason reason=KSP_CONVERGED_ITERATING;
    PCFailedReason pc_reason=PC_NOERROR;const auto re=KSPGetConvergedReason(solver.get(),&reason),pe=PCGetFailedReason(pc,&pc_reason);
    int failed=error||re||pe||reason<=0||pc_reason!=PC_NOERROR,any=0;MPI_Allreduce(&failed,&any,1,MPI_INT,MPI_MAX,comm);
    if(any)throw LinearSolveFailure("Stokes block-preconditioned solve did not converge");
    EONSIM_PETSC(KSPGetIterationNumber(solver.get(),&iterations));
    EONSIM_PETSC(MatMult(matrix.get(),solution.get(),work.get()));EONSIM_PETSC(VecAXPY(work.get(),-1.,rhs.get()));
    EONSIM_PETSC(VecNorm(work.get(),NORM_2,&residual));PetscReal rhsnorm=0,rtol=0,atol=0;
    EONSIM_PETSC(VecNorm(rhs.get(),NORM_2,&rhsnorm));EONSIM_PETSC(KSPGetTolerances(solver.get(),&rtol,&atol,nullptr,nullptr));
    if(!std::isfinite(residual)||residual>std::max(atol,rtol*rhsnorm))throw LinearSolveFailure("Stokes true residual exceeds tolerance");
    const PetscScalar* raw=nullptr;EONSIM_PETSC(VecGetArrayRead(work.get(),&raw));double local_div=0.;
    for(auto row:pfield)local_div+=raw[row-layout.begin]*raw[row-layout.begin];
    EONSIM_PETSC(VecRestoreArrayRead(work.get(),&raw));MPI_Allreduce(&local_div,&divergence_residual,1,MPI_DOUBLE,MPI_SUM,comm);
    divergence_residual=std::sqrt(divergence_residual);MatInfo info{};EONSIM_PETSC(MatGetInfo(matrix.get(),MAT_GLOBAL_SUM,&info));nonzeros=info.nz_used;
    EONSIM_PETSC(VecGhostUpdateBegin(solution.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(solution.get(),INSERT_VALUES,SCATTER_FORWARD));
    Vec local=nullptr;EONSIM_PETSC(VecGhostGetLocalForm(solution.get(),&local));
    EONSIM_PETSC(VecGetArrayRead(local,&raw));std::vector<double> result(raw,raw+layout.local_to_global.size());
    EONSIM_PETSC(VecRestoreArrayRead(local,&raw));EONSIM_PETSC(VecGhostRestoreLocalForm(solution.get(),&local));
    return result;
}
} // namespace

void solve_stokes2d(MPI_Comm comm,const MeshPartition& mesh,const ScalarP2Space& s,const Config& config) {
    const auto& c=config.stokes2d;std::map<int,Stokes2DBoundary> boundary;
    std::vector<Stokes2DQuadrature> quadrature;std::vector<Stokes2DElement> elements;
    local_stage(comm,"Stokes configuration",[&] {
        if(!(c.viscosity>0)||!std::isfinite(c.viscosity))throw std::runtime_error("Stokes viscosity must be positive and finite");
        if(!c.manufactured.empty()&&c.manufactured!="patch"&&c.manufactured!="trigonometric")throw std::runtime_error("Unknown Stokes manufactured solution");
        if(hdf5_output_enabled())throw std::runtime_error("Stokes mixed output requires VTU");
        if(!config.solver.pc_recipe.empty())throw std::runtime_error("Stokes uses its velocity/pressure-mass preconditioner; solver.pc_recipe is unsupported");
        for(const auto& bc:c.boundaries)if(!boundary.emplace(boundary_tag(mesh,bc.region),bc).second)
            throw std::runtime_error("Duplicate Stokes boundary tag/name");
        for(const auto& edge:mesh.edges)if(c.manufactured.empty()&&!boundary.count(edge.physical_tag))
            throw std::runtime_error("Stokes requires velocity data on every exterior edge");
        for(const auto& cell:mesh.cells2) {
            if(cell.vertices!=3)throw std::runtime_error("Taylor-Hood Stokes requires Tri3 geometry");
            std::array<Point,4> vertices{};for(int i=0;i<3;++i)vertices[i]=mesh.nodes.at(cell.nodes[i]).position;
            quadrature.push_back(make_stokes2d_quadrature(vertices,c.velocity_basis));std::array<std::array<double,2>,16> force{};
            for(std::size_t q=0;q<force.size();++q) {
                const auto& x=quadrature.back()[q].position;
                force[q]=c.manufactured.empty()?std::array<double,2>{c.source[0].evaluate(x[0],x[1]),c.source[1].evaluate(x[0],x[1])}:
                    exact(c.manufactured,x[0],x[1],c.viscosity).force;
            }
            elements.push_back(stokes2d_element(quadrature.back(),c.viscosity,force));
        }
    });
    for(const auto& entry:boundary) {
        int local=0,global=0;for(const auto& edge:mesh.edges)local|=edge.physical_tag==entry.first;
        MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);
        if(!global)throw std::runtime_error("Stokes boundary has no exterior edges");
    }
    const auto space=make_taylor_hood_space(comm,mesh,s,c.velocity_basis);
    std::vector<PetscInt> fixed;std::vector<double> prescribed;
    local_stage(comm,"Stokes trace lifting",[&] {
        std::map<GlobalId,Point> vertices;for(const auto& node:mesh.nodes)vertices[node.global_id]=node.position;
        for(std::size_t i=0;i<s.owned;++i)if(!s.boundary_tags.at(i).empty()) {
            for(int component=0;component<2;++component) {
                bool first=true;double value=0.;
                for(int tag:s.boundary_tags[i]) {
                    auto physical=[&](const Point& point) {
                        const double v=c.manufactured.empty()?boundary.at(tag).value[component].evaluate(point[0],point[1]):
                            exact(c.manufactured,point[0],point[1],c.viscosity).u[component];
                        if(!std::isfinite(v))throw std::runtime_error("Non-finite Stokes boundary velocity");
                        return v;
                    };
                    double next=physical(s.points[i]);
                    if(c.velocity_basis==StokesVelocityBasis::hierarchical&&s.entities[i][0]!=s.entities[i][1])
                        for(auto id:s.entities[i])next-=.5*physical(vertices.at(id));
                    if(!std::isfinite(next))throw std::runtime_error("Non-finite hierarchical Stokes lifting");
                    if(!first&&std::abs(next-value)>1e-12*std::max({1.,std::abs(next),std::abs(value)}))
                        throw std::runtime_error("Conflicting Stokes velocity traces at an entity");
                    first=false;value=next;
                }
                fixed.push_back(space.layout.local_to_global[space.velocity_local[i][component]]);prescribed.push_back(value);
            }
        }
    });
    const PetscInt local_fixed=fixed.size();PetscInt global_fixed=0;
    MPI_Allreduce(&local_fixed,&global_fixed,1,MPIU_INT,MPI_SUM,comm);
    // Necessary dimension condition, not a claimed inf-sup proof for arbitrary
    // meshes. For example two fully clamped triangles have too few free
    // velocities to determine all mean-free P1 pressure coefficients.
    if(2*s.global-global_fixed<mesh.global_nodes-1)
        throw std::runtime_error("Taylor-Hood has insufficient free velocity DoFs for mean-free pressure");
    double residual=0,weak_divergence=0,nonzeros=0;PetscInt iterations=0;
    auto coefficients=solve_system(comm,mesh,s,space,elements,fixed,prescribed,config,residual,weak_divergence,iterations,nonzeros);
    if(config.inspect)return;
    double local[3]{},global[3]{};
    for(std::size_t ci=0;ci<quadrature.size();++ci)for(const auto& q:quadrature[ci]) {
        double p=0;for(int j=0;j<3;++j)p+=q.pressure[j]*coefficients[space.pressure_local[mesh.cells2[ci].nodes[j]]];
        local[0]+=q.weight*p;local[1]+=q.weight;
        if(!c.manufactured.empty())local[2]+=q.weight*exact(c.manufactured,q.position[0],q.position[1],c.viscosity).pressure;
    }
    MPI_Allreduce(local,global,3,MPI_DOUBLE,MPI_SUM,comm);
    if(!(global[1]>0)||!std::isfinite(global[0]))throw std::runtime_error("Invalid Stokes pressure normalization");
    for(auto slot:space.pressure_local)coefficients[slot]-=global[0]/global[1];
    double error[5]{},total[5]{};
    for(std::size_t ci=0;ci<quadrature.size();++ci)for(const auto& q:quadrature[ci]) {
        std::array<double,2> u{};std::array<std::array<double,2>,2> gradient{};double p=0;
        for(int j=0;j<6;++j)for(int a=0;a<2;++a) {
            const double value=coefficients[space.velocity_local[s.cells[ci][j]][a]];
            u[a]+=q.velocity[j]*value;for(int b=0;b<2;++b)gradient[a][b]+=q.gradient[j][b]*value;
        }
        for(int j=0;j<3;++j)p+=q.pressure[j]*coefficients[space.pressure_local[mesh.cells2[ci].nodes[j]]];
        const double div=gradient[0][0]+gradient[1][1];error[3]+=q.weight*div*div;error[4]+=q.weight*p;
        if(!c.manufactured.empty()) {
            const auto target=exact(c.manufactured,q.position[0],q.position[1],c.viscosity);
            for(int a=0;a<2;++a) {
                error[0]+=q.weight*(u[a]-target.u[a])*(u[a]-target.u[a]);
                for(int b=0;b<2;++b)error[1]+=q.weight*(gradient[a][b]-target.gradient[a][b])*(gradient[a][b]-target.gradient[a][b]);
            }
            const double dp=p-target.pressure+global[2]/global[1];error[2]+=q.weight*dp*dp;
        }
    }
    MPI_Allreduce(error,total,5,MPI_DOUBLE,MPI_SUM,comm);
    local_stage(comm,"Stokes accepted field",[&] {
        for(double v:coefficients)if(!std::isfinite(v))throw std::runtime_error("Non-finite Stokes solution");
        for(double v:total)if(!std::isfinite(v))throw std::runtime_error("Non-finite Stokes diagnostic");
    });
    write_solution(comm,mesh,s,space,coefficients,config.output,c.velocity_basis);
    if(mesh.rank==0&&config.solver.table_interval) {
        console::linear(space.layout.global,iterations,residual);
        if(!c.manufactured.empty())
            console::summary("L2 error",{{"Velocity",std::sqrt(total[0])},{"Pressure",std::sqrt(total[2])}});
        console::summary("Divergence",{{"L2",std::sqrt(total[3])},{"Weak residual",weak_divergence}});
    } else if(mesh.rank==0)std::cout<<std::setprecision(16)<<"stokes2d dofs="<<space.layout.global<<" velocity_dofs="<<2*s.global
        <<" pressure_dofs="<<mesh.global_nodes<<" iterations="<<iterations<<" true_residual="<<residual
        <<" weak_divergence_residual="<<weak_divergence<<" velocity_l2_error="<<std::sqrt(total[0])
        <<" velocity_h1_error="<<std::sqrt(total[1])<<" pressure_l2_error="<<std::sqrt(total[2])
        <<" divergence_l2="<<std::sqrt(total[3])<<" pressure_integral="<<total[4]<<" area="<<global[1]
        <<" nnz="<<nonzeros<<'\n';
}
} // namespace eonsim
