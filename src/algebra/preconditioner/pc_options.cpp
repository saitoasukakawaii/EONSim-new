#include "../../core/collective_stage.hpp"
#include "pc_internal.hpp"
#include "eonsim/coupled_velocity_pc.hpp"
#include "eonsim/schur_solver.hpp"
#include "eonsim/monolithic_fsi_mg.hpp"
#include <algorithm>
#include <sstream>

namespace eonsim {
namespace pc_detail {
namespace {
// Options select topology collectively, before creating any nested PETSc objects.
int velocity_solver_requested(MPI_Comm comm) {
    char value[32]{}; PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_velocity_solver",value,sizeof(value),&set));
    const std::string name=set?value:"split";
    int local=name=="split"?1:name=="coupled"?2:name=="twolevel"?3:name=="gamg"?4:name=="aggregate"?5:name=="boomeramg"?6:name=="field_amg"?7:0,lo=0,hi=0;
    collective::check(comm,MPI_Allreduce(&local,&lo,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&local,&hi,1,MPI_INT,MPI_MAX,comm));
    common_check(comm,lo==hi&&lo!=0,"velocity solver must be split, coupled, twolevel, gamg, aggregate, boomeramg or field_amg and identical on every rank");
    return local;
}
bool rigid_velocity_modes_requested(MPI_Comm comm,int velocity_solver) {
    char value[32]{}; PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_velocity_coarse_space",value,sizeof(value),&set));
    const std::string name=set?value:"constants";
    int local=name=="constants"?1:name=="rigid"?2:0,lo=0,hi=0;
    collective::check(comm,MPI_Allreduce(&local,&lo,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&local,&hi,1,MPI_INT,MPI_MAX,comm));
    common_check(comm,lo==hi&&lo!=0,"velocity coarse space must be constants or rigid and identical on every rank");
    common_check(comm,!set||velocity_solver==3||velocity_solver==4||velocity_solver==5||velocity_solver==6||velocity_solver==7,
                 "velocity coarse space requires the twolevel, gamg, aggregate or boomeramg velocity solver");
    common_check(comm,local!=2||velocity_solver==3||velocity_solver==5||velocity_solver==7,
                 "rigid velocity coarse space requires twolevel or aggregate; scalar GAMG supports constants only");
    return local==2;
}
int pressure_schur_requested(MPI_Comm comm) {
    char value[32]{}; PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_schur_approx",value,sizeof(value),&set));
    const std::string name=set?value:"diagonal";
    int local=name=="diagonal"?1:name=="nodal"?2:name=="lsc"?3:name=="bfbt"?4:name=="pcd"?5:name=="added_mass"?6:name=="nodal_local_velocity"?7:name=="nodal_upper"?8:name=="nodal_correction"?9:0,lo=0,hi=0;
    collective::check(comm,MPI_Allreduce(&local,&lo,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&local,&hi,1,MPI_INT,MPI_MAX,comm));
    common_check(comm,lo==hi&&lo!=0,"Schur approximation must be diagonal, nodal, lsc, bfbt, pcd, added_mass, nodal_correction, nodal_upper or nodal_local_velocity and identical on every rank");
    return local;
}
bool nodal_structure_requested(MPI_Comm comm,bool added_mass) {
    char value[32]{}; PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_structure_approx",value,sizeof(value),&set));
    const std::string name=set?value:"a11";
    int local=name=="a11"?1:name=="nodal"?2:0,lo=0,hi=0;
    collective::check(comm,MPI_Allreduce(&local,&lo,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&local,&hi,1,MPI_INT,MPI_MAX,comm));
    common_check(comm,lo==hi&&lo!=0,"structure approximation must be a11 or nodal and identical on every rank");
    common_check(comm,!set||added_mass,"structure approximation option requires the added_mass recipe");
    return local==2;
}

// Include parse errors in the vote before any rank enters a wrapper branch
// or calls PetscSynchronizedFlush.
bool uniform_switch(MPI_Comm comm,const char* name) {
    PetscBool value=PETSC_FALSE;
    const auto error=PetscOptionsGetBool(nullptr,nullptr,name,&value,nullptr);
    int local=error?4:(value?2:1),flags=0;
    if(MPI_Allreduce(&local,&flags,1,MPI_INT,MPI_BOR,comm)!=MPI_SUCCESS)
        throw std::runtime_error("PC switch communication failed");
    if(flags!=1&&flags!=2)
        throw std::runtime_error(std::string("PC plan: invalid or rank-inconsistent switch ")+name);
    return flags==2;
}
} // namespace

bool report_requested(MPI_Comm comm) { return uniform_switch(comm,"-pc_plan_report"); }

PlanOptions read_plan_options(MPI_Comm comm,const std::string& recipe) {
    int choice=recipe=="physics"?1:recipe=="quantity"?2:recipe=="hybrid"?3:recipe=="added_mass"?4:recipe=="monolithic_mg"?5:0;
    // Include the optional solid mode in the existing collective recipe vote.
    char mode[24]{};
    PetscBool set=PETSC_FALSE;
    const auto err=PetscOptionsGetString(nullptr,nullptr,"-pc_plan_solid_modes",mode,sizeof(mode),&set);
    const std::string name=set?mode:"off";
    const int solid=err?-1:name=="off"?0:name=="probe"?1:name=="rigid"?2:name=="aggregate"?3:name=="rigid_ras"?4:-1;
    if(solid<0||(solid&&choice!=1)) choice=0;
    else choice+=solid*10;
    int lo=0,hi=0;
    collective::check(comm,MPI_Allreduce(&choice,&lo,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&choice,&hi,1,MPI_INT,MPI_MAX,comm));
    common_check(comm,lo==hi&&lo!=0,"invalid or inconsistent recipe or solid mode (off, probe, rigid, aggregate, rigid_ras, physics only)");
    PlanOptions result;
    choice%=10;
    result.solid_modes=solid;
    result.choice=choice;
    result.ports=uniform_switch(comm,"-pc_plan_rcr_ports");
    if(choice==5) {
        bool unused=false;
        for(const char* option:{"-pc_plan_velocity_solver","-pc_plan_velocity_coarse_space","-pc_plan_velocity_aggregate_nodes",
            "-pc_plan_schur_approx","-pc_plan_structure_approx","-pc_plan_interface_smoother","-pc_plan_patch_precision",
            "-pc_plan_patch_overlap","-pc_plan_patch_max_size","-pc_plan_patch_refinement_steps",
            "-pc_plan_patch_refinement_tolerance","-pc_plan_patch_damping","-pc_plan_pcd_robin",
            "-pc_plan_pcd_velocity_mass","-pc_plan_pcd_velocity_mass_weight"}) {
            PetscBool found=PETSC_FALSE; EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,option,&found)); unused=unused||found;
        }
        common_check(comm,!unused,"monolithic_mg uses its own multilevel options; block recipe/patch options are not consumed");
        return result;
    }
    char smoother[32]{}; PetscBool smoother_set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_interface_smoother",smoother,sizeof(smoother),&smoother_set));
    const std::string smoother_name=smoother_set?smoother:"none";
    int patch=smoother_name=="none"?0:(smoother_name=="vanka"||smoother_name=="patch"?1:-1),patch_lo=0,patch_hi=0;
    collective::check(comm,MPI_Allreduce(&patch,&patch_lo,1,MPI_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&patch,&patch_hi,1,MPI_INT,MPI_MAX,comm));
    common_check(comm,patch_lo==patch_hi&&patch>=0,"interface smoother must be none, vanka or patch and identical on every rank");
    bool patch_parameters=false;
    for(const char* option:{"-pc_plan_patch_precision","-pc_plan_patch_overlap","-pc_plan_patch_max_size",
        "-pc_plan_patch_refinement_steps","-pc_plan_patch_refinement_tolerance","-pc_plan_patch_damping"}) {
        PetscBool found=PETSC_FALSE; EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,option,&found));
        patch_parameters=patch_parameters||found;
    }
    common_check(comm,!patch_parameters||patch==1,"patch parameters require an interface smoother");
    result.patch=patch!=0;
    if(result.solid_modes) common_check(comm,!result.ports&&!result.patch,
                                      "solid modes require unwrapped physics");
    if(result.patch) {
        auto& wrapper=result.interface;
        char precision[32]{}; PetscBool precision_set=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_patch_precision",precision,sizeof(precision),&precision_set));
        const std::string name=precision_set?precision:"double";
        common_check(comm,name=="double"||name=="single"||name=="fp32"||name=="fp64",
                     "patch precision must be double/fp64 or single/fp32");
        wrapper.single_precision=name=="single"||name=="fp32";
        bool good=true;
        good&=!PetscOptionsGetInt(nullptr,nullptr,"-pc_plan_patch_overlap",&wrapper.overlap,nullptr);
        good&=!PetscOptionsGetInt(nullptr,nullptr,"-pc_plan_patch_max_size",&wrapper.maximum_size,nullptr);
        good&=!PetscOptionsGetInt(nullptr,nullptr,"-pc_plan_patch_refinement_steps",&wrapper.refinement_steps,nullptr);
        good&=!PetscOptionsGetReal(nullptr,nullptr,"-pc_plan_patch_refinement_tolerance",&wrapper.refinement_tolerance,nullptr);
        good&=!PetscOptionsGetReal(nullptr,nullptr,"-pc_plan_patch_damping",&wrapper.damping,nullptr);
        common_check(comm,good,"invalid patch parameters");
    }
    const int velocity_solver=velocity_solver_requested(comm);
    const bool rigid_modes=rigid_velocity_modes_requested(comm,velocity_solver);
    const int requested_pressure=pressure_schur_requested(comm);
    const bool local_velocity=requested_pressure==7;
    result.nodal_upper=requested_pressure==8;
    result.nodal_correction=requested_pressure==9;
    const int pressure_approx=(local_velocity||result.nodal_upper||result.nodal_correction)?2:requested_pressure;
    bool pcd_option=false;
    for(const char* option:{"-pc_plan_pcd_robin","-pc_plan_pcd_velocity_mass","-pc_plan_pcd_velocity_mass_weight"}) {
        PetscBool found=PETSC_FALSE; EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,option,&found)); pcd_option=pcd_option||found;
    }
    common_check(comm,!pcd_option||pressure_approx==5,"PCD Robin/velocity mass options require -pc_plan_schur_approx pcd");
    const bool nodal_structure=nodal_structure_requested(comm,choice==4);
    PetscInt aggregate_nodes=16; PetscBool aggregate_set=PETSC_FALSE;
    const auto error=PetscOptionsGetInt(nullptr,nullptr,"-pc_plan_velocity_aggregate_nodes",&aggregate_nodes,&aggregate_set);
    PetscInt minimum=0,maximum=0;
    collective::check(comm,MPI_Allreduce(&aggregate_nodes,&minimum,1,MPIU_INT,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(&aggregate_nodes,&maximum,1,MPIU_INT,MPI_MAX,comm));
    common_check(comm,!error&&minimum==maximum&&aggregate_nodes>=2&&aggregate_nodes<=4096&&
                 (!aggregate_set||velocity_solver==5||velocity_solver==7),
                 "velocity aggregate nodes must be identical in [2,4096] and require aggregate solver");
    result.aggregate_nodes=(velocity_solver==5||velocity_solver==7)?aggregate_nodes:0;
    result.velocity_solver=velocity_solver;
    result.rigid_modes=rigid_modes;
    result.local_velocity=local_velocity;
    result.pressure_approx=pressure_approx;
    result.nodal_structure=nodal_structure;
    return result;
}
InterfacePatchOptions patch_options(const PcBlock& node) {
    InterfacePatchOptions options;
    options.single_precision=node.patch_single_precision;
    options.overlap=node.patch_overlap; options.maximum_size=node.patch_maximum_size;
    options.refinement_steps=node.patch_refinement_steps;
    options.refinement_tolerance=node.patch_refinement_tolerance;
    options.damping=node.patch_damping;
    return options;
}
void check_nodal_parent_scale(MPI_Comm comm,const std::string& prefix,PetscBool scaled) {
    common_check(comm,!scaled,"nodal_local_velocity requires an unscaled parent: -"+prefix+"ksp_diagonal_scale");
}
bool requires_flexible_outer(const PcBlock& node) {
    return node.solid_modes==4||node.nodal_correction||node.nodal_upper||node.coupled_velocity||node.monolithic_mg||node.rcr_ports||node.interface_patch||node.pressure_schur||node.field_amg_velocity||node.added_mass_schur||node.twolevel_velocity||node.gamg_velocity||node.boomeramg_velocity||
        std::any_of(node.children.begin(),node.children.end(),requires_flexible_outer);
}
} // namespace pc_detail
namespace {
using namespace pc_detail;
void validate_options(MPI_Comm comm,const PcBlock& node,const std::string& prefix,const std::vector<std::string>& tokens,
                      PetscOptions options,PetscBool scaled=PETSC_FALSE) {
    if(node.requires_unscaled_parent) {
        // Check even on a zero-Newton step, before fieldsplit creates child KSPs.
        // _fix controls restoration after a scaled solve; it does not enable scaling.
        // A rank-local parse failure cannot establish an unscaled parent.
        // Send it through the same collective rejection as explicit scaling.
        const auto error=PetscOptionsGetBool(options,prefix.c_str(),"-ksp_diagonal_scale",&scaled,nullptr);
        check_nodal_parent_scale(comm,prefix,error?PETSC_TRUE:scaled);
    }
    if(node.monolithic_mg) { validate_monolithic_fsi_mg_options(comm,prefix); return; }
    if(node.interface_patch) {
        validate_interface_patch_options(comm,prefix,patch_options(node));
        validate_options(comm,node.children.at(0),prefix+"interface_bulk_",tokens,options);
        return;
    }
    if(node.rcr_ports) {
        const std::string base="-"+prefix;
        char value[64]{}; PetscBool set=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,(base+"pc_type").c_str(),value,sizeof(value),&set));
        common_check(comm,!set||std::string(value)==PCSHELL,"RCR port correction requires a shell PC at "+prefix);
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,(base+"rcr_bulk_ksp_type").c_str(),value,sizeof(value),&set));
        common_check(comm,!set||std::string(value)==KSPPREONLY,"RCR bulk must use one PREONLY response at "+prefix);
        validate_options(comm,node.children.at(0),prefix+"rcr_bulk_",tokens,options);
        return;
    }
    if(node.children.empty()) {
        if(node.field_amg_velocity) validate_coupled_velocity_field_amg_options(comm,prefix);
        else if(node.twolevel_velocity) validate_coupled_velocity_twolevel_options(comm,prefix);
        else if(node.gamg_velocity) validate_coupled_velocity_gamg_options(comm,prefix);
        else if(node.boomeramg_velocity) validate_coupled_velocity_boomeramg_options(comm,prefix);
        return;
    }
    const auto base="-"+prefix;
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"pc_type","fieldsplit"},{"pc_fieldsplit_type",node.schur?"schur":"multiplicative"}}) {
        char value[128]{}; PetscBool set=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,(base+option.first).c_str(),value,sizeof(value),&set));
        common_check(comm,!set||value==option.second,"options changed recipe at "+prefix+option.first);
    }
    bool valid=true;
    if(node.nodal_schur||node.nodal_structure_schur||node.pressure_schur) {
        char value[32]{}; PetscBool set=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,(base+"pc_fieldsplit_schur_precondition").c_str(),value,sizeof(value),&set));
        common_check(comm,!set||std::string(value)=="user","nodal Schur conflicts with a different Schur preconditioner at "+prefix);
        for(const auto& token:tokens)
            if(token==base+"fieldsplit_"+node.children[1].name+"_mat_schur_complement_ainv_type")
                valid=false;
        common_check(comm,valid,"nodal Schur conflicts with PETSc native A-inverse approximation at "+prefix);
    }
    if(node.added_mass_schur&&!node.nodal_structure_schur) {
        char value[32]{}; PetscBool set=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,(base+"pc_fieldsplit_schur_precondition").c_str(),value,sizeof(value),&set));
        common_check(comm,!set||std::string(value)=="a11","added_mass uses the structural A11 preconditioner at "+prefix);
    }
    for(const auto& child:node.children) validate_options(comm,child,prefix+"fieldsplit_"+child.name+"_",tokens,options);
    if(node.pressure_schur) validate_pressure_schur_options(comm,prefix+"fieldsplit_pressure_");
    if(node.schur) {
        const auto auxiliary=validate_schur_auxiliary_options(comm,prefix,node.children.at(1).name);
        const auto second=prefix+"fieldsplit_"+node.children.at(1).name;
        if(node.nodal_correction) {
            char factor[32]{},method[32]{};
            PetscBool given=PETSC_FALSE,selected=PETSC_FALSE;
            const auto err=PetscOptionsGetString(options,prefix.c_str(),"-pc_fieldsplit_schur_fact_type",
                factor,sizeof(factor),&given);
            const auto kerr=PetscOptionsGetString(options,prefix.c_str(),"-ksp_type",method,sizeof(method),&selected);
            common_check(comm,!err&&!kerr&&!auxiliary.upper&&!auxiliary.inner&&node.nodal_schur&&
                (!given||std::string(factor)=="lower")&&(!selected||std::string(method)==KSPPREONLY),
                "nodal_correction requires PREONLY LOWER without auxiliary solvers at "+prefix);
        }
        if(node.nodal_upper) {
            common_check(comm,auxiliary.upper&&node.nodal_schur,
                         "nodal_upper requires an independent FULL upper solver at "+prefix);
            const std::string upper=second+"_upper_";
            PetscBool scale=PETSC_FALSE;
            const auto error=PetscOptionsGetBool(options,upper.c_str(),"-ksp_diagonal_scale",&scale,nullptr);
            common_check(comm,!error&&!scale,"nodal_upper rejects scaled upper solve at "+upper);
        }
        if(auxiliary.inner) validate_options(comm,node.children.at(0),second+"_inner_",tokens,options);
        if(auxiliary.upper) validate_options(comm,node.children.at(0),second+"_upper_",tokens,options);
    }
}
}
void validate_pc_plan_options(MPI_Comm comm,KSP solver,const PcBlock& plan) {
    char* text=nullptr; EONSIM_PETSC(PetscOptionsGetAll(nullptr,&text));
    std::istringstream stream(text?text:""); EONSIM_PETSC(PetscFree(text));
    std::vector<std::string> tokens; std::string token;
    while(stream>>token) tokens.push_back(token);
    const char* prefix=nullptr; EONSIM_PETSC(KSPGetOptionsPrefix(solver,&prefix));
    if(pc_detail::requires_flexible_outer(plan)) {
        char value[32]{}; PetscBool set=PETSC_FALSE;
        const std::string option="-"+std::string(prefix?prefix:"")+"ksp_type";
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,option.c_str(),value,sizeof(value),&set));
        KSPType actual=nullptr; EONSIM_PETSC(KSPGetType(solver,&actual));
        // Voting only on membership in the flexible family is insufficient.
        // PIPEFGMRES enters another collective check and later starts split
        // reductions around PCApply. Agree on both current and requested
        // methods before taking either branch, even on a zero-Newton step.
        const auto method=[](const char* type) {
            return !type?0:std::string(type)==KSPFGMRES?1:std::string(type)==KSPPIPEFGMRES?2:3;
        };
        const int requested=method(set?value:nullptr),configured=method(actual);
        const int local=(1<<requested)|(1<<(4+configured));
        int methods=0;
        if(MPI_Allreduce(&local,&methods,1,MPI_INT,MPI_BOR,comm)!=MPI_SUCCESS)
            throw std::runtime_error("PC plan: flexible method communication failed");
        if(methods!=local||requested==3||configured==3)
            throw std::runtime_error("PC plan: coupled_velocity, RCR ports, added_mass, twolevel and AMG require outer FGMRES or PIPEFGMRES for variable inner actions, identical on all ranks");
        if(requested==2||configured==2) {
            char side[32]{}; PetscBool side_set=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,("-"+std::string(prefix?prefix:"")+"ksp_pc_side").c_str(),side,sizeof(side),&side_set));
            pc_detail::common_check(comm,!side_set||std::string(side)=="right","PIPEFGMRES requires right preconditioning");
        }
    }
    PetscOptions options=nullptr;
    PetscBool scaled=PETSC_FALSE;
    if(plan.requires_unscaled_parent) {
        EONSIM_PETSC(PetscObjectGetOptions(reinterpret_cast<PetscObject>(solver),&options));
        EONSIM_PETSC(KSPGetDiagonalScale(solver,&scaled));
    }
    validate_options(comm,plan,prefix?prefix:"",tokens,options,scaled);
}
} // namespace eonsim
