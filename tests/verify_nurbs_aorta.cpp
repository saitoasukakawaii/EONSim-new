/** Two inlet samples in a dimensionless, synthetic aortic arch. The reference
 * solve uses a serial Q1 LU between tensor transfers. Both solves use the
 * same five patches, exact moving-domain action and physical residual.
 */
#include "eonsim/nurbs_fsi_solver.hpp"
#include "nurbs_aorta.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace {
using namespace eonsim;
using namespace eonsim::iga;
using Vector=std::vector<double>;
using Index=std::size_t;
void require(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
void option(const char* key,const char* value) { EONSIM_PETSC(PetscOptionsSetValue(nullptr,key,value)); }

// Regression data from a separate SciPy GMRES/Newton solve of the same
// discrete residual with free rows only. The values are dimensionless.
struct Sample { double drive,pressure,dz; };
constexpr std::array<Sample,2> pulse{{
    {.03,.2002229492401141,-7.897898512473197e-6},
    {.06,.2424019713313061,-1.424365374601132e-5}
}};
// Each sector has 3 angular, 9 axial and 3 radial fluid control layers.
constexpr Index nt=3*9,nf=3*nt;

Vector run(MPI_Comm comm,const aorta::Arch& arch,FsiPreconditioner mode) {
    int rank=0,ranks=0;
    MPI_Comm_size(comm,&ranks);
    MPI_Comm_rank(comm,&rank);
    const bool mg=mode==FsiPreconditioner::block_mg;
    const Index n=arch.fields.size();
    require(n==9*aorta::stride && arch.patches.size()==5,"Unexpected arch layout");
    AlgebraLayout layout;
    layout.global=static_cast<PetscInt>(n);
    // Partition complete axial layers among owners. Integrate whole patches
    // round-robin so both core and sector seams require off-rank assembly.
    const PetscInt split=5*aorta::stride;
    layout.begin=rank==0?0:split;
    layout.owned=ranks==1?layout.global:rank==0?split:layout.global-split;
    std::vector<PetscInt> slot(n,-1),constraints;
    Vector profile;
    for(PetscInt i=0;i<layout.owned;++i) {
        const auto row=layout.begin+i;
        slot[row]=i;
        layout.local_to_global.push_back(row);
        layout.fields[arch.fields[row]].push_back(row);
    }
    for(Index i=0;i<arch.constraints.size();++i) {
        const auto row=arch.constraints[i];
        if(slot.at(row)<0) continue;
        constraints.push_back(static_cast<PetscInt>(row));
        profile.push_back(arch.profile.at(i));
    }
    std::vector<LocalFsiPatch> local;
    std::vector<FsiHistory> history;
    for(Index k=rank;k<arch.patches.size();k+=ranks) {
        local.push_back({arch.patches[k],{}});
        history.push_back(local.back().patch.rest());
        for(auto row:arch.rows.at(k)) {
            if(slot.at(row)<0) {
                slot[row]=static_cast<PetscInt>(layout.local_to_global.size());
                layout.local_to_global.push_back(static_cast<PetscInt>(row));
            }
            local.back().local.push_back(slot[row]);
        }
    }
    FsiParameters p;
    SolverConfig config;
    config.maximum_iterations=12;
    config.absolute_tolerance=1.e-11;
    config.relative_tolerance=1.e-9;
    Vector initial(layout.local_to_global.size()),states,displacement(n);
    FsiSolver solver(comm,layout,local,mode);
    for(const auto& sample:pulse) {
        const double drive=sample.drive;
        Vector bc=profile;
        for(auto& v:bc) v*=drive;
        const auto start=MPI_Wtime();
        auto step=solver.solve(p,history,config,initial,constraints,bc);
        const double elapsed=MPI_Wtime()-start;
        const auto& solve=step.nonlinear;
        require(solve.matrix_free_actions>0 && solve.true_residual_checks>0 &&
                step.tensor_pc_applications>0,"Missing Jv, true residual or inverse tensor transfer");
        if(mg) require(step.velocity_levels>=2,"Velocity multigrid hierarchy not exercised");

        // Independent small-test oracle. Gather owner values and re-evaluate
        // patch residuals with the previous histories, including reactions.
        Vector x(n),r(n);
        std::copy_n(solve.values.begin(),layout.owned,x.begin()+layout.begin);
        MPI_Allreduce(MPI_IN_PLACE,x.data(),static_cast<int>(n),MPI_DOUBLE,MPI_SUM,comm);
        for(Index i=0;i<n;++i) displacement[i]+=p.dt*x[i];
        for(Index i=0;i<layout.local_to_global.size();++i)
            require(x[layout.local_to_global[i]]==solve.values.at(i),"Owner and ghost disagree");
        for(Index j=0;j<local.size();++j) {
            const auto k=rank+j*ranks;
            const auto& rows=arch.rows[k];
            const auto& next=step.next.at(j);
            const auto raw=local[j].patch.residual(p,history[j],next.state);
            for(Index i=0;i<rows.size();++i) {
                require(next.state.at(i)==x[rows[i]],"Inconsistent shared patch field");
                r[rows[i]]+=raw.at(i);
            }
            if(k==0) continue; // Fluid-only core.
            require(next.displacement.size()==2*nt,"Invalid wall history");
            for(Index b=0;b<2*nt;++b) for(int d=0;d<3;++d) {
                const auto vel=b<nt?4*(nf-nt+b):4*nf+3*(nf-nt)+3*(b-nt);
                require(std::abs(next.displacement[b][d]-displacement[rows.at(vel+d)])<1.e-12,
                        "Wall velocity and accepted displacement disagree");
            }
        }
        MPI_Allreduce(MPI_IN_PLACE,r.data(),static_cast<int>(n),MPI_DOUBLE,MPI_SUM,comm);
        for(PetscInt i=0;i<layout.owned;++i)
            require(std::abs(solve.raw_residual.at(i)-r[layout.begin+i])<2.e-9,"Raw arch reaction mismatch");
        for(Index i=0;i<arch.constraints.size();++i) {
            const auto row=arch.constraints[i];
            require(std::abs(x[row]-drive*arch.profile[i])<1.e-11,"Inlet or support constraint changed");
            r[row]=0.;
        }
        std::array<double,4> residual{};
        for(Index i=0;i<n;++i) {
            const std::string_view field=arch.fields[i];
            const auto b=field=="fluid"?0:field=="solid"?1:field=="pressure"?2:3;
            require(std::abs(r[i])<2.e-9,"Nonzero free residual in arch");
            residual[b]=std::max(residual[b],std::abs(r[i]));
        }
        // Core center (u,v,w)=(.5,0,.5) at (3,0,-2). At the crown
        // (.5,2,1) of sector 0, the double axial knot selects layer 4.
        // Rational angular interpolation gives the lumen point (0,0,4).
        constexpr double basis[]={.25,.5,.25};
        double pressure=0.,wall=0.,den=0.;
        for(Index u=0;u<3;++u) {
            for(Index w=0;w<3;++w)
                pressure+=basis[u]*basis[w]*x[arch.rows[0].at(4*(nt*w+u)+3)];
            const auto row=arch.rows[1].at(4*(nf-nt+3*4+u)+2);
            require(std::find(arch.constraints.begin(),arch.constraints.end(),row)==arch.constraints.end(),
                    "Crown displacement probe must be free");
            const double weighted=basis[u]*(u==1?std::sqrt(.5):1.);
            wall+=weighted*displacement[row];
            den+=weighted;
        }
        wall/=den;
        const auto matches=[](double actual,double ref) {
            return std::abs(actual-ref)<1.e-10+5.e-7*std::abs(ref);
        };
        require(matches(pressure,sample.pressure) && matches(wall,sample.dz),"Arch probe regression");
        if(rank==0) std::cout<<std::setprecision(10)<<"nurbs_aorta ranks="<<ranks<<" pc="<<(mg?"block_mg":"tensor_lu")
            <<" drive="<<drive<<" p_in_center="<<pressure<<" dz_crown="<<wall
            <<" r_inf(u,s,p,m)="<<residual[0]<<','<<residual[1]<<','<<residual[2]<<','<<residual[3]
            <<" linear_iterations="<<solve.linear_iterations<<" tensor_applies="<<step.tensor_pc_applications
            <<" levels(u,s,p,m)="<<step.fluid_levels<<','<<step.solid_levels<<','<<step.pressure_levels
            <<','<<step.mesh_levels<<" solve_seconds="<<elapsed<<'\n';
        states.insert(states.end(),x.begin(),x.end());
        initial=std::move(step.nonlinear.values);
        history=std::move(step.next);
    }
    return states;
}

void verify() {
    int rank=0,ranks=0;
    MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
    MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
    require(ranks==1 || ranks==2,"Use one or two ranks for the synthetic arch");
    option("-ksp_type","fgmres");
    option("-ksp_pc_side","right");
    option("-ksp_norm_type","unpreconditioned");
    option("-ksp_gmres_cgs_refinement_type","refine_always");
    option("-ksp_gmres_restart","250");
    option("-ksp_max_it","1000");
    option("-ksp_rtol","1e-9");
    option("-ksp_atol","1e-13");
    option("-nonlinear_true_residual","true");
    const aorta::Arch arch;
    option("-pc_type","lu");
    Vector reference(pulse.size()*arch.fields.size());
    if(rank==0) reference=run(PETSC_COMM_SELF,arch,FsiPreconditioner::tensor);
    MPI_Bcast(reference.data(),static_cast<int>(reference.size()),MPI_DOUBLE,0,PETSC_COMM_WORLD);
    option("-pc_type","none");
    const auto result=run(PETSC_COMM_WORLD,arch,FsiPreconditioner::block_mg);
    for(Index i=0;i<reference.size();++i)
        require(std::abs(result.at(i)-reference[i])<2.e-8*(1.+std::abs(reference[i])),
                "Arch state changed relative to serial tensor LU");
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    try {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        verify();
        EONSIM_PETSC(PetscPopErrorHandler());
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        MPI_Abort(PETSC_COMM_WORLD,1);
    }
    return PetscFinalize();
}
