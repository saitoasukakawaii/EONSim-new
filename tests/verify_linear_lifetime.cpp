/** 默认求解会话逐次释放，显式多步会话只复用成功且配置一致的求解器。 */
#include "eonsim/linear_system.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace eonsim;
namespace {
int created = 0, destroyed = 0;
bool fail_pc=false, touch_operator=false;
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
PetscErrorCode apply(PC pc, Vec x, Vec y) {
    PetscCall(VecCopy(x,y));int rank;
    PetscCallMPI(MPI_Comm_rank(PetscObjectComm(reinterpret_cast<PetscObject>(pc)),&rank));
    if(fail_pc&&rank==0)PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR));
    return PETSC_SUCCESS;
}
PetscErrorCode setup(PC pc) {
    if (touch_operator) {
        // Emulate a PC which rescales the matrix in place. Restoring the
        // original numbers keeps the independent solution check meaningful.
        Mat matrix=nullptr;
        PetscCall(PCGetOperators(pc,&matrix,nullptr));
        PetscCall(MatScale(matrix,2.));
        PetscCall(MatScale(matrix,.5));
    }
    return PETSC_SUCCESS;
}
PetscErrorCode destroy(PC) { ++destroyed; return PETSC_SUCCESS; }
PetscErrorCode create(PC pc) {
    PetscCall(PCSetType(pc, PCSHELL));
    PetscCall(PCShellSetApply(pc, apply));
    PetscCall(PCShellSetSetUp(pc, setup));
    PetscCall(PCShellSetDestroy(pc, destroy));
    ++created;
    return PETSC_SUCCESS;
}
void verify() {
    int rank, ranks;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    MPI_Comm_size(PETSC_COMM_WORLD, &ranks);
    require(ranks == 1 || ranks == 2, "Verification uses 1/2 ranks");
    EONSIM_PETSC(PCRegister("lifetime_test", create));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr, "-pc_type", "lifetime_test"));
    AlgebraLayout layout;
    layout.global = 2; layout.owned = 2/ranks; layout.begin = rank;
    for (PetscInt i = 0; i < layout.owned; ++i) layout.local_to_global.push_back(layout.begin+i);
    if (ranks == 2) layout.local_to_global.push_back(1-rank);
    layout.diagonal.assign(layout.owned, layout.owned);
    layout.off_diagonal.assign(layout.owned, 2-layout.owned);
    {
        LinearSystem system(PETSC_COMM_WORLD, layout);
        if (rank == 0) {
            const PetscInt dofs[] = {0, 1};
            const double matrix[] = {2, -1, -1, 2}, rhs[] = {0, 3};
            system.add(2, dofs, matrix, rhs);
        }
        system.constrain({}, {});
        SolverConfig config;
        for (int attempt = 0; attempt < 6; ++attempt) {
            // A failed solve between successful calls also exercises stack unwinding.
            const bool fail = attempt == 2 || attempt==4;
            if (attempt==2) EONSIM_PETSC(PetscOptionsSetValue(nullptr, "-ksp_max_it", "0"));
            fail_pc=attempt==4;
            if(fail_pc)EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_type","preonly"));
            bool rejected = false;
            try {
                const auto result = system.solve(config, attempt % 2 == 0);
                require(!fail, "Iteration exhaustion was accepted");
                for (std::size_t i = 0; i < result.values.size(); ++i)
                    require(std::abs(result.values[i] - (layout.local_to_global[i]+1)) < 1e-10,
                            "Repeated solve changed owned/ghost solution");
            } catch (const std::runtime_error& e) {
                if (!fail || std::string(e.what()).find("Linear solve did not converge") == std::string::npos) throw;
                rejected = true;
            }
            if (fail) EONSIM_PETSC(PetscOptionsClearValue(nullptr, "-ksp_max_it"));
            if(fail_pc)EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-ksp_type"));
            fail_pc=false;
            require(rejected == fail, "Unexpected solve failure state");
            require(created == attempt+1, "Expected a fresh configured PC per call");
            require(destroyed == created, "Solve retained its KSP/PC after return or failure");
        }
    }
    require(destroyed == created, "Unbalanced PC lifetime after system destruction");
    {
        LinearSystem system(PETSC_COMM_WORLD, layout);
        SolverConfig config;
        const auto trial = [&](LinearSystem::Assembly update, int boundary, double g,
                               double diagonal, bool hit, bool failure=false) {
            std::vector<PetscInt> fixed;
            std::vector<double> values;
            if (boundary >= layout.begin && boundary < layout.begin+layout.owned) {
                fixed.push_back(boundary);
                values.push_back(g);
            }
            require(system.begin_assembly(update,fixed)==hit,"Incorrect collective operator cache decision");
            if (rank==0) {
                const PetscInt dofs[]{0,1};
                const double matrix[]{diagonal,-1,-1,diagonal}, rhs[]{2,3};
                system.add(2,dofs,hit?nullptr:matrix,rhs);
            }
            system.constrain(fixed,values);
            try {
                const auto result=system.solve(config,true);
                require(!failure,"Failed cached KSP was accepted");
                for (std::size_t i=0;i<result.values.size();++i) {
                    const auto row=layout.local_to_global[i];
                    const double expected=row==boundary?g:(2+row+g)/diagonal;
                    require(std::abs(result.values[i]-expected)<1e-10,"Stale lifting, operator or RHS on cached solve");
                }
            } catch (const LinearSolveFailure&) {
                if (!failure) throw;
            }
        };
        using Mode=LinearSystem::Assembly;
        trial(Mode::save,0,1,2,false);
        const int first=created;
        trial(Mode::reuse,0,4,2,true);
        require(created==first && destroyed==first-1,"Same operator lost its PC");
        config.relative_tolerance*=.5;
        trial(Mode::reuse,0,-1,2,true);
        require(created==first+1,"Changed tolerances retained solver settings");
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_max_it","0"));
        trial(Mode::reuse,0,2,2,true,true);
        require(destroyed==created,"Failed session was retained");
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-ksp_max_it"));
        trial(Mode::reuse,0,2,2,false);
        trial(Mode::reuse,1,3,2,false);
        // A change on a single rank invalidates the cached operator everywhere.
        trial(rank==0?Mode::save:Mode::reuse,1,5,4,false);
        trial(Mode::reuse,1,-2,4,true);
        trial(Mode::refresh,1,1,3,false);
        trial(Mode::reuse,1,2,3,false);
        if (ranks==2) {
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_type",rank?"cg":"cr"));
            bool rejected=false;
            try { trial(Mode::reuse,1,2,3,true); }
            catch (const std::runtime_error& error) {
                rejected=std::string(error.what()).find("PETSc options differ across ranks")!=std::string::npos;
            }
            require(rejected,"Divergent cached solver options were not rejected collectively");
            EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-ksp_type"));
            trial(Mode::reuse,1,2,3,false);
        }
        touch_operator=true;
        trial(Mode::save,1,2,3,false);
        touch_operator=false;
        trial(Mode::reuse,1,3,3,false);
        trial(Mode::reuse,1,4,3,true);
    }
    require(destroyed == created, "Repeated assembly leaked a PC");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr, "-pc_type"));
    {
        // Changing from a one-shot Neumann problem to nonsingular systems
        // must remove both right and transpose nullspaces, including when
        // the second load has a nonzero projection onto the old constant.
        using Mode=LinearSystem::Assembly;
        LinearSystem system(PETSC_COMM_WORLD,layout);
        const PetscInt ids[]{0,1};
        const double neumann[]{1,-1,-1,1}, balanced[]{1,-1};
        const double matrix[]{2,-1,-1,2}, rhs[]{0,3};
        if (rank==0) system.add(2,ids,neumann,balanced);
        system.constrain({},{});
        system.constant_nullspace(1e-11);
        system.solve(SolverConfig{},true);
        const auto solve_spd=[&](bool hit) {
            require(system.begin_assembly(Mode::reuse,{})==hit,"Unexpected cache result after operator reset");
            if (rank==0) system.add(2,ids,hit?nullptr:matrix,rhs);
            system.constrain({},{});
            const auto result=system.solve(SolverConfig{},true);
            for (std::size_t i=0;i<result.values.size();++i)
                require(std::abs(result.values[i]-(layout.local_to_global[i]+1))<1e-10,
                        "Stale nullspace or abandoned contribution affected the new solve");
        };
        solve_spd(false);
        // Reject only on the first rank after off-owner additions. Exercise
        // both an unfinished RHS update and unfinished matrix assembly.
        for (const auto mode:{Mode::reuse,Mode::save}) {
            require(system.begin_assembly(mode,{})==(mode==Mode::reuse),"Incorrect pending assembly setup");
            if (rank==0) system.add(2,ids,mode==Mode::reuse?nullptr:neumann,balanced);
            std::vector<PetscInt> wrong;
            if (rank==0) wrong.push_back(0);
            bool rejected=false;
            try { system.constrain(wrong,{}); }
            catch (const std::runtime_error& e) { rejected=std::string(e.what())=="Invalid Dirichlet data"; }
            require(rejected,"An invalid rank-local constraint was not rejected collectively");
            solve_spd(false);
            solve_spd(true);
        }
        // PETSc's optional diagonal scaling writes both A and b. The true
        // residual is defined on the physical problem, and this write must
        // invalidate the operator even when the scaling is reversed.
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_diagonal_scale","true"));
        solve_spd(true);
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-ksp_diagonal_scale"));
        solve_spd(false);
        solve_spd(true);
    }
    if (rank == 0) std::cout << "linear lifetime: one-shot and cached PCs, lifting, failure and recovery passed on " << ranks << " ranks\n";
}
}
int main(int argc, char** argv) {
    PetscInitialize(&argc, &argv, nullptr, nullptr);
    try { verify(); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; MPI_Abort(PETSC_COMM_WORLD, 1); }
    return PetscFinalize();
}
