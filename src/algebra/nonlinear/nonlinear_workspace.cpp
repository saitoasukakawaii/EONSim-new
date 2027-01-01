#include "nonlinear_workspace.hpp"
#include "../linear/block_operator.hpp"
#include "../../core/collective_stage.hpp"
#include "eonsim/schur_solver.hpp"
#include "eonsim/rcr_port_pc.hpp"
#include "eonsim/interface_patch_pc.hpp"
#include "eonsim/monolithic_fsi_mg.hpp"
#include "eonsim/deflated_fgmres.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace eonsim::nonlinear_detail {
PetscOptionsSnapshot petsc_options_snapshot()
{
    char* text=nullptr;
    EONSIM_PETSC(PetscOptionsGetAll(nullptr,&text));
    // Two equal option strings can describe different policies after a caller
    // explicitly writes the same value as an injected GAMG coarse default.
    PetscOptionsSnapshot result{text?text:"",pc_plan_coarse_options_generation()};
    EONSIM_PETSC(PetscFree(text));
    return result;
}

bool requires_exact_multigrid_action(KSP solver) {
    PC pc=nullptr; EONSIM_PETSC(KSPGetPC(solver,&pc));
    MonolithicFsiMgStats stats;
    if(query_monolithic_fsi_mg_stats(pc,stats)) return stats.matrix_free_fine;
    if(KSP bulk=deflated_fgmres_bulk_solver(pc)) return requires_exact_multigrid_action(bulk);
    if(KSP bulk=interface_patch_bulk_solver(pc)) return requires_exact_multigrid_action(bulk);
    if(KSP bulk=rcr_port_bulk_solver(pc)) return requires_exact_multigrid_action(bulk);
    return false;
}

void bind_exact_multigrid_action(KSP solver,Mat exact) {
    PC pc=nullptr; EONSIM_PETSC(KSPGetPC(solver,&pc));
    if(set_monolithic_fsi_mg_fine_operator(pc,exact)) return;
    if(KSP bulk=deflated_fgmres_bulk_solver(pc)) bind_exact_multigrid_action(bulk,exact);
    else if(KSP bulk=interface_patch_bulk_solver(pc)) bind_exact_multigrid_action(bulk,exact);
    else if(KSP bulk=rcr_port_bulk_solver(pc)) {
        if(requires_exact_multigrid_action(bulk)) (void)rcr_port_bulk_exact_operator(pc,exact);
    }
}

bool same_solver_config(const SolverConfig& a,const SolverConfig& b)
{
    if(a.pc_recipe!=b.pc_recipe||a.relative_tolerance!=b.relative_tolerance||
       a.absolute_tolerance!=b.absolute_tolerance||a.maximum_iterations!=b.maximum_iterations||
       a.fields.size()!=b.fields.size()) return false;
    auto left=a.fields.begin(),right=b.fields.begin();
    for(;left!=a.fields.end();++left,++right) {
        const auto& x=left->second; const auto& y=right->second;
        if(left->first!=right->first||x.residual_scale!=y.residual_scale||
           x.absolute_tolerance!=y.absolute_tolerance||x.relative_tolerance!=y.relative_tolerance||
           x.constraint_scale!=y.constraint_scale||x.constraint_tolerance!=y.constraint_tolerance) return false;
    }
    return true;
}
}

namespace eonsim {
using namespace nonlinear_detail;

NonlinearSystem::Workspace::Workspace(MPI_Comm comm,const AlgebraLayout& layout,const SolverConfig& settings,
              const std::vector<PetscInt>& constraints)
        :config(settings),constraint_rows(constraints),acceptance(comm,layout,config,constraints) {
    config.progress=nullptr; // Never retain a caller's observer across solves.
}

void NonlinearSystem::Workspace::initialize(MPI_Comm comm,const AlgebraLayout& l,Vec r,Mat j,bool use_matrix_free,Storage storage) {
    const bool diagonal_pc=storage==Storage::vector_jacobi;
    const bool triples=storage==Storage::mixed_gamg;
    const bool mixed_gamg=triples||storage==Storage::mixed_gamg_scalar;
    const bool gamg=storage==Storage::gamg||mixed_gamg;
    matrix_free=use_matrix_free;
    gpu_options=gpu::options(comm);
    if(gpu_options.enabled&&matrix_free)
        throw std::runtime_error("-eon_gpu requires an assembled AIJ Jacobian");
    if(gpu_options.enabled||gpu_options.fsi_assembly)
        collective::local_stage(comm,"CUDA nonlinear Jacobian options",[&] {
            for(const char* name:{"-snes_mf","-snes_mf_operator","-snes_fd","-snes_fd_color"}) {
                PetscBool on=PETSC_FALSE;
                EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,name,&on,nullptr));
                if(on) throw std::runtime_error(std::string("CUDA requires the assembled application Jacobian, incompatible with ")+name);
            }
        });
    action_matrix=blocked::create(comm,l,matrix_free);
    EONSIM_PETSC(SNESCreate(comm,snes.put()));
    EONSIM_PETSC(SNESSetFunction(snes.get(),r,function,&callbacks));
    if(matrix_free) {
        EONSIM_PETSC(VecDuplicate(r,direction_ghost.put()));
        EONSIM_PETSC(MatCreateShell(comm,l.owned,l.owned,l.global,l.global,&callbacks,action_matrix.put()));
        EONSIM_PETSC(MatShellSetOperation(action_matrix.get(),MATOP_MULT,
            reinterpret_cast<void(*)(void)>(matrix_free_multiply)));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_matrix_free_pc_interval",&assembled_pc_interval,nullptr));
        PetscInt low=0,high=0;
        collective::check(comm,MPI_Allreduce(&assembled_pc_interval,&low,1,MPIU_INT,MPI_MIN,comm));
        collective::check(comm,MPI_Allreduce(&assembled_pc_interval,&high,1,MPIU_INT,MPI_MAX,comm));
        if(low!=high||low<1||high>1000) throw std::runtime_error("Matrix-free P interval must be identical and between 1 and 1000");
    }
    EONSIM_PETSC(SNESSetJacobian(snes.get(),action_matrix.get()?action_matrix.get():j,j,jacobian,&callbacks));
    EONSIM_PETSC(SNESSetTolerances(snes.get(),config.absolute_tolerance,config.relative_tolerance,0,config.maximum_iterations,10000));
    EONSIM_PETSC(SNESSetConvergenceTest(snes.get(),convergence,&callbacks,nullptr));
    KSP ksp; PC pc;
    EONSIM_PETSC(SNESGetKSP(snes.get(),&ksp)); EONSIM_PETSC(KSPGetPC(ksp,&pc));
    if(diagonal_pc) {
        EONSIM_PETSC(PCSetType(pc,PCJACOBI));
    } else if(mixed_gamg) {
        int bad=l.fields.size()!=2||!l.fields.count("displacement")||!l.fields.count("pressure")||
                (triples&&l.fields.at("displacement").size()%3!=0);
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("Mixed gamg needs a compatible displacement block and pressure rows");
        EONSIM_PETSC(PCSetType(pc,PCFIELDSPLIT));
        EONSIM_PETSC(PCFieldSplitSetType(pc,PC_COMPOSITE_ADDITIVE));
    } else if(gamg) {
        EONSIM_PETSC(PCSetType(pc,PCGAMG));
        EONSIM_PETSC(PCGAMGSetType(pc,PCGAMGAGG));
        // Keep the AIJ pattern stable across Newton updates but remove
        // stored zero couplings from the aggregation strength graph.
        PetscReal threshold=0.;
        EONSIM_PETSC(PCGAMGSetThreshold(pc,&threshold,1));
    } else {
        EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY)); EONSIM_PETSC(PCSetType(pc,PCLU));
        EONSIM_PETSC(PCFactorSetMatSolverType(pc,MATSOLVERSUPERLU_DIST));
    }
    if(matrix_free||gpu_options.enabled) {
        EONSIM_PETSC(KSPSetType(ksp,KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(ksp,1e-9,1e-13,PETSC_DEFAULT,500));
        if(gpu_options.enabled) {
            EONSIM_PETSC(PCSetType(pc,PCJACOBI));
            EONSIM_PETSC(KSPGMRESSetRestart(ksp,100));
        }
    }
    block=PETSC_FALSE; schur=PETSC_FALSE;
    PetscBool vector_schur=PETSC_FALSE,lu_reuse=PETSC_FALSE,local_ilu=PETSC_FALSE;
    PetscBool fsi_sweep=PETSC_FALSE;
    char recipe_option[32]{}; PetscBool recipe_set=PETSC_FALSE;
    collective::local_stage(comm,"Nonlinear PC options",[&] {
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_lu_reuse",&lu_reuse,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-schur_velocity_block3",&vector_schur,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-schur_pc",&schur,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-schur_local_ilu",&local_ilu,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-schur_fsi_sweep",&fsi_sweep,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-block_pc",&block,nullptr));
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_recipe",recipe_option,sizeof(recipe_option),&recipe_set));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-solver_report",&report,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-solver_rank_report",&rank_report,nullptr));
    });
    const std::string recipe=recipe_set?recipe_option:config.pc_recipe;
    semantic=!recipe.empty();
    // Library clients bypass the CLI. Check positive and negative votes in
    // one round before any rank creates a fieldsplit or report callback.
    const bool conflict=(block&&schur)||(semantic&&(block||schur));
    const int mode[]={conflict,semantic,!semantic,block,!block,schur,!schur,report,!report,rank_report,!rank_report,
                      vector_schur,!vector_schur,lu_reuse,!lu_reuse,matrix_free,local_ilu,!local_ilu,
                      fsi_sweep,!fsi_sweep};
    int flags[20]{};
    collective::check(comm,MPI_Allreduce(mode,flags,20,MPI_INT,MPI_MAX,comm));
    if(gamg&&(flags[1]||flags[3]||flags[5]))
        throw std::runtime_error("gamg cannot be combined with split PC recipes");
    if(diagonal_pc&&(flags[1]||flags[3]||flags[5]))
        throw std::runtime_error("Vector jacobi does not support assembled or split PC recipes");
    if(flags[18]&&(flags[19]||flags[17]||flags[6]))
        throw std::runtime_error("-schur_fsi_sweep requires -schur_pc -schur_local_ilu on all ranks");
    if(flags[16]&&(flags[17]||flags[6]||flags[11]))
        throw std::runtime_error("-schur_local_ilu requires -schur_pc on all ranks without -schur_velocity_block3");
    if(flags[13]&&(flags[14]||flags[15]||flags[1]||flags[3]||flags[5]))
        throw std::runtime_error("-nonlinear_lu_reuse requires the same assembled, unsplit LU policy on every rank");
    if(lu_reuse) {
        // Only P may lag. A right-preconditioned Krylov solve and the true
        // residual gate below always use the current constrained Jacobian.
        if(gpu_options.enabled) {
            EONSIM_PETSC(PCSetType(pc,PCLU));
            EONSIM_PETSC(PCFactorSetMatSolverType(pc,MATSOLVERSUPERLU_DIST));
        }
        EONSIM_PETSC(KSPSetType(ksp,KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(ksp,1e-11,1e-14,PETSC_DEFAULT,500));
    }
    if(flags[11]&&flags[12]) throw std::runtime_error("Schur velocity block3 option differs between ranks");
    if(flags[11]&&flags[6]) throw std::runtime_error("Schur velocity block3 requires -schur_pc");
    if(flags[0]) throw std::runtime_error("Choose only one PC recipe, block_pc or schur_pc");
    if(flags[1]&&flags[2]) throw std::runtime_error("PC recipe enablement differs between ranks");
    if((flags[3]&&flags[4])||(flags[5]&&flags[6]))
        throw std::runtime_error("Nonlinear block_pc or schur_pc differs between ranks");
    if(gpu_options.schur) {
        collective::local_stage(comm,"CUDA Schur recipe",[&] {
            const bool flow=l.fields.count("velocity")&&l.fields.count("pressure");
            const bool fsi=l.fields.size()==4&&l.fields.count("mesh")&&(l.fields.count("structure")||l.fields.count("rigid"));
            if(!flow||(!fsi&&l.fields.size()!=2)||!schur)
                throw std::runtime_error("-eon_gpu_schur requires monolithic fluid or FSI and -schur_pc");
            // configure_block() inserts these defaults into PETSc's shared
            // option database. Allow just those keys on a subsequent setup,
            // then check the actual child types and tolerances before use.
            std::istringstream opts(petsc_options_snapshot().text);
            for(std::string key;opts>>key;) {
                const auto ends=[&](const std::string& suffix) {
                    return key.size()>=suffix.size()&&key.compare(key.size()-suffix.size(),suffix.size(),suffix)==0;
                };
                const bool coarse=ends("_mg_coarse_ksp_type")||ends("_mg_coarse_pc_type")||
                    ends("_mg_coarse_ksp_rtol")||ends("_mg_coarse_ksp_max_it")||ends("_mg_coarse_ksp_norm_type");
                const bool leaf=key.rfind("-fieldsplit_",0)==0&&!coarse&&!ends("_sub_ksp_type")&&!ends("_sub_pc_type");
                if(leaf||key.rfind("-pc_fieldsplit_",0)==0)
                    throw std::runtime_error("-eon_gpu_schur does not support PC override "+key);
            }
        });
    }
    if((flags[7]&&flags[8])||(flags[9]&&flags[10]))
        throw std::runtime_error("Nonlinear solver reporting differs between ranks");
    PetscBool nodal_option=PETSC_FALSE,velocity_option=PETSC_FALSE,structure_option=PETSC_FALSE,
        coarse_option=PETSC_FALSE,aggregate_option=PETSC_FALSE,port_option=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-pc_plan_schur_approx",&nodal_option));
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-pc_plan_velocity_solver",&velocity_option));
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-pc_plan_structure_approx",&structure_option));
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-pc_plan_velocity_coarse_space",&coarse_option));
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-pc_plan_velocity_aggregate_nodes",&aggregate_option));
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-pc_plan_rcr_ports",&port_option));
    bool interface_option=false;
    for(const char* option:{"-pc_plan_fsi_near_nullspace","-pc_plan_interface_smoother","-pc_plan_patch_precision","-pc_plan_patch_overlap",
        "-pc_plan_patch_max_size","-pc_plan_patch_refinement_steps","-pc_plan_patch_refinement_tolerance","-pc_plan_patch_damping",
        "-pc_plan_pcd_robin","-pc_plan_pcd_velocity_mass","-pc_plan_pcd_velocity_mass_weight"}) {
        PetscBool found=PETSC_FALSE; EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,option,&found));
        interface_option=interface_option||found;
    }
    int unused=!semantic&&(nodal_option||velocity_option||structure_option||coarse_option||aggregate_option||port_option||interface_option),any_unused=0;
    collective::check(comm,MPI_Allreduce(&unused,&any_unused,1,MPI_INT,MPI_MAX,comm));
    if(any_unused) throw std::runtime_error("pc_plan Schur, velocity and structure options require -pc_recipe");
    if(semantic) plan=make_pc_plan(comm,l,recipe);
    if(block||schur||semantic) {
        EONSIM_PETSC(KSPSetType(ksp,KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(ksp,1e-9,1e-13,PETSC_DEFAULT,500));
        EONSIM_PETSC(PCSetType(pc,PCFIELDSPLIT));
        EONSIM_PETSC(PCFieldSplitSetType(pc,PC_COMPOSITE_MULTIPLICATIVE));
    }
    // Divergent outer methods may enter incompatible collectives during setup.
    {
        const char* keys[]={"-ksp_type","-ksp_pc_side","-ksp_norm_type","-ksp_rtol",
                            "-ksp_atol","-ksp_divtol","-ksp_max_it","-ksp_gmres_restart"};
        constexpr auto count=sizeof(keys)/sizeof(*keys);
        char local[count][128]{},root[count][128]{};
        int bad=0;
        for(size_t i=0;i<count;++i) {
            EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,keys[i],local[i],sizeof(local[i]),nullptr));
            bad|=std::strlen(local[i])==sizeof(local[i])-1;
        }
        std::memcpy(root,local,sizeof(root));
        collective::check(comm,MPI_Bcast(root,sizeof(root),MPI_CHAR,0,comm));
        bad|=std::memcmp(root,local,sizeof(root))!=0;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("Outer KSP options must be identical on all ranks");
    }
    EONSIM_PETSC(SNESSetFromOptions(snes.get()));
    if(semantic) validate_pc_plan_options(comm,ksp,plan);
    if(schur) validate_schur_solver_options(comm,ksp,l);
    // PETSc 优化构建默认可能不检查 Jacobian domain error；结果有效性检查在两种构建都启用。
    EONSIM_PETSC(SNESSetCheckJacobianDomainError(snes.get(),PETSC_TRUE));
    PCType type; EONSIM_PETSC(PCGetType(pc,&type));
    if(mixed_gamg) {
        int bad=!type||std::strcmp(type,PCFIELDSPLIT);
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("Mixed gamg requires -pc_type fieldsplit");
        EONSIM_PETSC(PCFieldSplitSetType(pc,PC_COMPOSITE_ADDITIVE));
        EONSIM_PETSC(PCFieldSplitSetDiagUseAmat(pc,PETSC_FALSE));
        EONSIM_PETSC(PCFieldSplitSetOffDiagUseAmat(pc,PETSC_FALSE));
    }
    if(!schur&&!semantic&&std::strcmp(type,PCFIELDSPLIT)==0) {
        auto fields=l.fields;
        if(fields.count("velocity")&&fields.count("pressure")) {
            fields["flow"]=fields.at("velocity");
            fields["flow"].insert(fields["flow"].end(),fields.at("pressure").begin(),fields.at("pressure").end());
            std::sort(fields["flow"].begin(),fields["flow"].end());
            fields.erase("velocity"); fields.erase("pressure");
        }
        for(const auto& field:fields) {
            PetscOwner<IS,ISDestroy> is;
            EONSIM_PETSC(ISCreateGeneral(comm,field.second.size(),field.second.data(),PETSC_COPY_VALUES,is.put()));
            if(triples&&field.first=="displacement") EONSIM_PETSC(ISSetBlockSize(is.get(),3));
            EONSIM_PETSC(PCFieldSplitSetIS(pc,field.first.c_str(),is.get()));
            if(block) {
                auto option_default=[&](const std::string& suffix,const char* value) {
                    const auto name="-fieldsplit_"+field.first+"_"+suffix;
                    PetscBool found=PETSC_FALSE;
                    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,name.c_str(),&found));
                    if(!found) EONSIM_PETSC(PetscOptionsSetValue(nullptr,name.c_str(),value));
                };
                option_default("ksp_type","preonly");
                // 本机 PETSc/SuperLU_DIST 多个同时存活的 LU 因子在析构时出现 communicator
                // use-after-free；分块基线采用 ASM + 局部 ILU，整体直接解仍单独可用。
                option_default("pc_type",field.first=="rigid"?"jacobi":"asm");
                if(field.first!="rigid") {
                    option_default("sub_ksp_type","preonly");
                    option_default("sub_pc_type","ilu");
                }
            }
        }
    }
    PetscBool linear_report=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-linear_report",&linear_report,nullptr));
    // Validate the hash collectively before changing reporting collectives.
    char hash[66]{},root_hash[66]{};
    char evidence_prefix[PETSC_MAX_PATH_LEN]{};
    PetscBool has_hash=PETSC_FALSE,has_evidence=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-linear_protocol_hash",hash,sizeof(hash),&has_hash));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-linear_capture_only",&diagnostics.capture_only,nullptr));
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-linear_evidence_prefix",evidence_prefix,
        sizeof(evidence_prefix),&has_evidence));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-linear_componentwise_error",&diagnostics.componentwise,nullptr));
    std::copy(std::begin(hash),std::end(hash),root_hash);
    if(MPI_Bcast(root_hash,sizeof(root_hash),MPI_CHAR,0,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Linear protocol broadcast failed");
    const bool malformed=has_hash&&(std::strlen(hash)!=64||std::strspn(hash,"0123456789abcdef")!=64);
    const auto capture_error=PetscOptionsGetInt(nullptr,nullptr,"-linear_operator_step",&diagnostics.operator_step,nullptr);
    const int protocol_bad[]={int(malformed||std::strcmp(root_hash,hash)!=0||
        ((diagnostics.componentwise||diagnostics.capture_only)&&!has_hash)),int(diagnostics.componentwise),int(!diagnostics.componentwise),
        int(has_evidence),int(!has_evidence||!*evidence_prefix),int(linear_report),int(!linear_report),
        int(capture_error||diagnostics.operator_step<0||(diagnostics.operator_step&&!has_evidence)),
        int(diagnostics.capture_only),int(!diagnostics.capture_only)};
    int protocol_flags[10]{};
    if(MPI_Allreduce(protocol_bad,protocol_flags,10,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Linear protocol check failed");
    if(protocol_flags[0]||(protocol_flags[1]&&protocol_flags[2])||(protocol_flags[5]&&protocol_flags[6])||
       (protocol_flags[8]&&protocol_flags[9]))
        throw std::runtime_error("Linear protocol requires a consistent lowercase SHA-256 and diagnostic options");
    if(protocol_flags[7]) throw std::runtime_error("Operator capture requires a positive step and -linear_evidence_prefix");
    if(protocol_flags[3]) {
        PetscInt root_step=diagnostics.operator_step;
        if(MPI_Bcast(&root_step,1,MPIU_INT,0,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Operator step broadcast failed");
        char root_prefix[PETSC_MAX_PATH_LEN]{};
        std::copy(std::begin(evidence_prefix),std::end(evidence_prefix),root_prefix);
        if(MPI_Bcast(root_prefix,sizeof(root_prefix),MPI_CHAR,0,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Linear evidence prefix broadcast failed");
        const int different=root_step!=diagnostics.operator_step||protocol_flags[4]||std::strcmp(root_prefix,evidence_prefix)!=0;
        int any_different=0;
        if(MPI_Allreduce(&different,&any_different,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any_different)
            throw std::runtime_error("Linear evidence requires the same nonempty path prefix on every rank");
        PetscBool diagonal_scale=PETSC_FALSE;
        EONSIM_PETSC(KSPGetDiagonalScale(ksp,&diagonal_scale));
        // KSPGuess and Knoll may replace the candidate after the pre-solve callback.
        PetscBool knoll=PETSC_FALSE,guess=PETSC_FALSE,fischer=PETSC_FALSE;
        if(root_step) {
            EONSIM_PETSC(KSPGetInitialGuessKnoll(ksp,&knoll));
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-ksp_guess_type",&guess));
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-ksp_fischer_guess",&fischer));
        }
        const int scaled=diagonal_scale||(root_step&&(matrix_free||knoll||guess||fischer));
        int any_scaled=0;
        if(MPI_Allreduce(&scaled,&any_scaled,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any_scaled)
            throw std::runtime_error("Linear evidence requires unscaled original equations and operator capture requires assembled matrices without external guesses");
        diagnostics.evidence_prefix=evidence_prefix;
        linear_report=PETSC_TRUE;
    }
    diagnostics.protocol_hash=hash;
    diagnostics.snes=snes.get();
    if(has_hash) linear_report=PETSC_TRUE;
    if(rank_report) report=PETSC_TRUE;
    if(linear_report) {
        report=PETSC_TRUE;
        diagnostics.fields.emplace(comm,l,config,constraint_rows);
        EONSIM_PETSC(VecDuplicate(r,diagnostics.residual.put()));
    }
    EONSIM_PETSC(KSPSetPostSolve(ksp,linear_complete,&diagnostics));
    if(report) {
        EONSIM_PETSC(KSPSetPreSolve(ksp,linear_begin,&diagnostics));
    }
    EONSIM_PETSC(SNESSetCountersReset(snes.get(),PETSC_TRUE));
    SNESType nonlinear_type=nullptr;
    PetscInt jacobian_lag=1,preconditioner_lag=1;
    PetscBool reuse_preconditioner=PETSC_FALSE,permutation=PETSC_FALSE,eisenstat_walker=PETSC_FALSE;
    EONSIM_PETSC(SNESGetType(snes.get(),&nonlinear_type));
    EONSIM_PETSC(SNESGetLagJacobian(snes.get(),&jacobian_lag));
    EONSIM_PETSC(SNESGetLagPreconditioner(snes.get(),&preconditioner_lag));
    EONSIM_PETSC(KSPGetReusePreconditioner(ksp,&reuse_preconditioner));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-verify_operator_permutation",&permutation,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-snes_ksp_ew",&eisenstat_walker,nullptr));
    options=petsc_options_snapshot();
    if(matrix_free) {
        PetscBool incompatible=PETSC_FALSE;
        for(const char* option:{"-snes_mf","-snes_mf_operator","-snes_fd","-snes_fd_color"}) {
            PetscBool found=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,option,&found));
            incompatible=static_cast<PetscBool>(incompatible||found);
        }
        if(diagonal_pc) {
            char variant[32]{};
            PetscBool specified=PETSC_FALSE,scale=PETSC_FALSE;
            EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scale));
            EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_jacobi_type",variant,sizeof(variant),&specified));
            int invalid=!type||std::strcmp(type,PCJACOBI)||(specified&&std::strcmp(variant,"diagonal"))||
                permutation||scale,any_invalid=0;
            collective::check(comm,MPI_Allreduce(&invalid,&any_invalid,1,MPI_INT,MPI_MAX,comm));
            if(any_invalid) throw std::runtime_error("Vector jacobi requires -pc_type jacobi without row sums, KSP scaling or matrix permutation");
        }
        int bad=incompatible||jacobian_lag!=1||preconditioner_lag!=1||reuse_preconditioner||eisenstat_walker,any=0;
        collective::check(comm,MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm));
        if(any) throw std::runtime_error("Exact matrix-free action requires fresh Newton linearizations and its own P interval, without SNES FD/MF, manual lag, PC reuse or EW overrides");
        KSPType method=nullptr; EONSIM_PETSC(KSPGetType(ksp,&method));
        bad=!method||(std::strcmp(method,KSPFGMRES)!=0&&std::strcmp(method,KSPPIPEFGMRES)!=0);
        collective::check(comm,MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm));
        if(any) throw std::runtime_error("Exact matrix-free operator requires fgmres or pipefgmres");
    }
    PetscInt deflation_capacity=0;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_deflation",&deflation_capacity,nullptr));
    PetscBool true_residual=gpu_options.enabled||lu_reuse||local_ilu||recipe=="monolithic_mg"||deflation_capacity>0?PETSC_TRUE:PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_true_residual",&true_residual,nullptr));
    PetscBool converge_at_limit=PETSC_FALSE,convergence_test_set=PETSC_FALSE;
    char convergence_test[32]{};
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-ksp_converged_maxits",&converge_at_limit,nullptr));
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-ksp_convergence_test",convergence_test,
        sizeof(convergence_test),&convergence_test_set));
    KSPType method=nullptr; KSPNormType norm_type;
    EONSIM_PETSC(KSPGetType(ksp,&method)); EONSIM_PETSC(KSPGetNormType(ksp,&norm_type));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-linear_lu_refinement_steps",
                                    &diagnostics.lu_refinement_steps,nullptr));
    if(has_hash) {
        PetscBool scaled;
        EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
        // Capture labels an ordinary direct solve. Never silently downgrade
        // a verified correction, or bind stale factors to the current Jacobian.
        const bool invalid_mode=diagnostics.capture_only
            ? true_residual||diagnostics.lu_refinement_steps||diagnostics.componentwise||
                !method||std::strcmp(method,KSPPREONLY)||!type||std::strcmp(type,PCLU)||
                preconditioner_lag!=1||jacobian_lag!=1||reuse_preconditioner
            : !true_residual&&!diagnostics.lu_refinement_steps;
        const int bad=scaled||matrix_free||eisenstat_walker||invalid_mode;
        int any=0;
        if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Linear protocol solver check failed");
        if(any) throw std::runtime_error(diagnostics.capture_only?
            "Capture-only identity requires fresh assembled unscaled PREONLY/LU without refinement or a residual gate":
            "Linear protocol requires assembled unscaled equations, explicit LU refinement or original-residual verification");
    }
    int invalid_refinement=0;
    if(diagnostics.lu_refinement_steps) {
        PetscBool diagonal_scale;
        EONSIM_PETSC(KSPGetDiagonalScale(ksp,&diagonal_scale));
        if(diagnostics.lu_refinement_steps<1||diagnostics.lu_refinement_steps>5||
           std::numeric_limits<long double>::digits<=std::numeric_limits<double>::digits||
           matrix_free||diagonal_scale||!nonlinear_type||std::strcmp(nonlinear_type,SNESNEWTONLS)!=0||
           !method||std::strcmp(method,KSPPREONLY)!=0||
           !type||std::strcmp(type,PCLU)!=0||preconditioner_lag!=1||jacobian_lag!=1||
           reuse_preconditioner||eisenstat_walker)
            invalid_refinement=1;
    }
    PetscBool post=PETSC_FALSE,scaled=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_verify_postsolve",&post,nullptr));
    EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
    PCSide side;
    EONSIM_PETSC(KSPGetPCSide(ksp,&side));
    const std::string name=method?method:"";
    const int variant=name=="gmres"?1:name=="lgmres"?2:name=="dgmres"?3:name=="hpddm"?4:0;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_postsolve_refine",&diagnostics.refine_krylov,nullptr));
    int vote=(post?variant+1:0)+8*int(diagnostics.refine_krylov),min_vote,max_vote;
    collective::check(comm,MPI_Allreduce(&vote,&min_vote,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&vote,&max_vote,1,MPI_INT,MPI_MAX,comm));
    if(min_vote!=max_vote) throw std::runtime_error("Inconsistent Krylov postsolve verification");
    if(gamg) {
        PCGAMGType aggregation=nullptr;
        if(type&&!std::strcmp(type,PCGAMG)) EONSIM_PETSC(PCGAMGGetType(pc,&aggregation));
        int bad=(!mixed_gamg&&(!aggregation||std::strcmp(aggregation,PCGAMGAGG)))||scaled||permutation||deflation_capacity;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("gamg requires aggregation without KSP scaling, permutation or deflation");
    }
    if(lu_reuse) {
        int bad=!true_residual||scaled||!method||std::strcmp(method,KSPFGMRES)||!type||
            std::strcmp(type,PCLU)||side!=PC_RIGHT||deflation_capacity||post;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("-nonlinear_lu_reuse requires unscaled FGMRES with right LU preconditioning and true residual verification");
    }
    const bool invalid_post=(diagnostics.refine_krylov&&(!post||variant!=4))||
        (post&&(!true_residual||!variant||matrix_free||scaled||side!=PC_RIGHT||
        deflation_capacity||eisenstat_walker||!diagnostics.protocol_hash.empty()));
    const int residual_policy[]={int(true_residual),int(!true_residual),
        invalid_post||(local_ilu&&scaled)||((deflation_capacity>0||local_ilu)&&!true_residual)||
        (true_residual&&(!method||(!post&&std::strcmp(method,KSPFGMRES)!=0&&std::strcmp(method,KSPPIPEFGMRES)!=0)||
                        norm_type!=KSP_NORM_UNPRECONDITIONED||converge_at_limit||
                        (convergence_test_set&&std::strcmp(convergence_test,"default")!=0))),
        invalid_refinement,invalid_refinement?0:int(diagnostics.lu_refinement_steps),
        invalid_refinement?0:-int(diagnostics.lu_refinement_steps)};
    int global_residual_policy[6]{};
    if(MPI_Allreduce(residual_policy,global_residual_policy,6,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Collective residual policy check failed");
    if(global_residual_policy[3]||global_residual_policy[4]!=-global_residual_policy[5])
        throw std::runtime_error("LU refinement requires collective 1..5 steps, extended arithmetic and fresh unscaled PREONLY/LU");
    if(diagnostics.lu_refinement_steps) {
        // PREONLY has no iterative stopping criterion; KSPGetTolerances may
        // return unused PETSc defaults. Require an explicit original-unit gate.
        PetscBool has_rel,has_abs;
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-linear_lu_refinement_rtol",&diagnostics.lu_rtol,&has_rel));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-linear_lu_refinement_atol",&diagnostics.lu_atol,&has_abs));
        PetscReal tolerances[]={diagnostics.lu_rtol,diagnostics.lu_atol};
        if(MPI_Bcast(tolerances,2,MPIU_REAL,0,comm)!=MPI_SUCCESS)
            throw std::runtime_error("LU refinement tolerance broadcast failed");
        int invalid=!has_rel||!has_abs||!std::isfinite(diagnostics.lu_rtol)||!std::isfinite(diagnostics.lu_atol)||
            diagnostics.lu_rtol!=tolerances[0]||diagnostics.lu_atol!=tolerances[1]||
            diagnostics.lu_rtol<0||diagnostics.lu_atol<0||(diagnostics.lu_rtol==0&&diagnostics.lu_atol==0);
        int any_invalid=0;
        if(MPI_Allreduce(&invalid,&any_invalid,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
            throw std::runtime_error("LU refinement tolerance check failed");
        if(any_invalid) throw std::runtime_error("LU refinement requires explicit, consistent original-equation rtol and atol");
        SNESLineSearch search;
        SNESLineSearchType search_type;
        EONSIM_PETSC(SNESGetLineSearch(snes.get(),&search));
        EONSIM_PETSC(SNESLineSearchGetType(search,&search_type));
        if(search_type&&std::strcmp(search_type,SNESLINESEARCHBT)&&std::strcmp(search_type,SNESLINESEARCHBASIC))
            throw std::runtime_error("LU refinement requires a basic or backtracking Newton line search");
        EONSIM_PETSC(SNESLineSearchGetPreCheck(search,&diagnostics.prior_precheck,&diagnostics.prior_precheck_data));
        EONSIM_PETSC(SNESLineSearchSetPreCheck(search,check_refined_step,&diagnostics));
    }
    if((global_residual_policy[0]&&global_residual_policy[1])||global_residual_policy[2])
        throw std::runtime_error("True residual verification requires consistent unpreconditioned FGMRES/PIPEFGMRES or an eligible right-preconditioned postsolve method, a residual-based convergence test and no converged_maxits. -schur_local_ilu also requires unscaled equations");
    diagnostics.postsolve_gate=post?&callbacks:nullptr;
    verify_true_residual=true_residual;
    // Retain fresh-solver semantics for history-carrying nonlinear algorithms
    // or explicit lagged PCs (including prefixed child PCs). The ordinary
    // Newton path reuses symbolic objects, never stale numerical factors.
    reusable=nonlinear_type&&std::strcmp(nonlinear_type,SNESNEWTONLS)==0&&
        jacobian_lag==1&&preconditioner_lag==1&&!reuse_preconditioner&&!eisenstat_walker&&!permutation&&
        options.text.find("_reuse_preconditioner")==std::string::npos;
    adaptive_pc.initialize(comm,j,reusable&&!matrix_free,ksp,lu_reuse);
    if(gpu_options.schur) {
        int lag=adaptive_pc.enabled||preconditioner_lag!=1||reuse_preconditioner||jacobian_lag!=1;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&lag,1,MPI_INT,MPI_MAX,comm));
        if(lag) throw std::runtime_error("-eon_gpu_schur requires a fresh Jacobian and PC without lag or adaptive reuse");
    }
    diagnostics.adaptive_pc=&adaptive_pc;
    linear_policy.initialize(comm,ksp,r,reusable,verify_true_residual&&!matrix_free,&l);
    diagnostics.policy=&linear_policy;
    diagnostics.active=&callbacks;
    PetscBool compact=PETSC_FALSE,packed=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_matnest",&nest.mode,nullptr));
    if(gpu_options.enabled) {
        PetscBool outer=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer",&outer,nullptr));
        int bad=outer||nest.mode||deflation_capacity||!verify_true_residual||post||
            !method||std::strcmp(method,KSPFGMRES);
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("-eon_gpu needs assembled FGMRES with true residual checks, without MatNest, -eon_outer, deflation or postsolve overrides");
    }
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_matnest_check",&nest.check,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_compact",&compact,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_outer_spmv",&packed,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_correction_report",&diagnostics.correction_report,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_matnest_report",&nest.report,nullptr));
    PetscReal pressure_scale=0.;
    PetscInt gmg_levels=0;
    PetscBool block_spmv=PETSC_FALSE,borrow=PETSC_FALSE,ale=PETSC_FALSE,velocity=PETSC_FALSE;
    PetscBool compact_index=PETSC_FALSE,coupling_halo=PETSC_FALSE;
    PetscBool fused_ilu=PETSC_FALSE,fused_ale=PETSC_FALSE;
    const bool valid_options=!PetscOptionsGetReal(nullptr,nullptr,"-eon_pressure_low_order",&pressure_scale,nullptr)
        &&!PetscOptionsGetInt(nullptr,nullptr,"-eon_pressure_gmg_levels",&gmg_levels,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_nest_block_spmv",&block_spmv,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_nest_borrow",&borrow,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_nest_compact",&compact_index,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_coupling_halo",&coupling_halo,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_velocity_fused_ilu",&fused_ilu,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_ale_fused_rhs",&fused_ale,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_ale_components",&ale,nullptr)
        &&!PetscOptionsGetBool(nullptr,nullptr,"-eon_velocity_block_ilu",&velocity,nullptr);
    const bool needs_m5=pressure_scale!=0.||gmg_levels||block_spmv||borrow||ale||velocity||
                        compact_index||coupling_halo||fused_ilu||fused_ale;
    const bool invalid_m5=!valid_options||(needs_m5&&nest.mode!=5);
    const bool invalid=invalid_m5||(nest.mode&&(!semantic||matrix_free||!compact||!verify_true_residual||
        (nest.mode==5&&(!plan.nodal_trace||permutation||diagnostics.operator_step||diagnostics.componentwise))||
        (nest.mode!=5&&nest.exact_nest()&&(packed||linear_policy.spmm_prediction))));
    int selected[]={int(nest.mode),int(nest.check)+2*int(nest.report),int(diagnostics.correction_report),int(invalid)},lo[4],hi[4];
    if(MPI_Allreduce(selected,lo,4,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS||
       MPI_Allreduce(selected,hi,4,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||
       lo[0]!=hi[0]||lo[1]!=hi[1]||lo[2]!=hi[2]||lo[0]<0||hi[0]>5||hi[3])
        throw std::runtime_error("Invalid FSI MatNest mode, PC recipe or AIJ-only product (native block products and velocity, ALE or pressure optimizations require M5)");
    if(linear_policy.active()) EONSIM_PETSC(KSPSetPreSolve(ksp,linear_begin,&diagnostics));
    if(reusable) {
        SNESLineSearch line_search;
        EONSIM_PETSC(SNESGetLineSearch(snes.get(),&line_search));
        EONSIM_PETSC(SNESLineSearchGetLambda(line_search,&initial_lambda));
    }
}

NonlinearSystem::~NonlinearSystem()=default;
}
