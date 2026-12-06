// Replay a literal outer Newton equation with the production physics PC.
#include "eonsim/fsi_domains.hpp"
#include "eonsim/pc_plan.hpp"
#include "eonsim/reduced_layout.hpp"
#include <petsclog.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace {
using namespace eonsim;
using Path = std::filesystem::path;
using Viewer = PetscOwner<PetscViewer,PetscViewerDestroy>;
using Vector = PetscOwner<Vec,VecDestroy>;
const auto world = [] { return PETSC_COMM_WORLD; };

Viewer binary(const Path& path, PetscFileMode mode) {
    Viewer viewer;
    EONSIM_PETSC(PetscViewerBinaryOpen(world(),path.string().c_str(),mode,viewer.put()));
    return viewer;
}

void write_vector(const Path& path, Vec v) {
    auto out = binary(path,FILE_MODE_WRITE);
    EONSIM_PETSC(VecView(v,out.get()));
}

void require(bool ok, const char* detail) {
    if(!ok) throw std::runtime_error(detail);
}

std::ofstream output(const Path& file) {
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(file);
    out << std::setprecision(17);
    return out;
}

void export_rows(const Path& dir, const MeshPartition& mesh, const FsiDomains& domains,
                 const ReducedLayout& reduced, const PcBlock& plan) {
    const auto& layout = reduced.algebra;
    const auto suffix = "-" + std::to_string(mesh.rank) + ".csv";
    auto rows = output(dir/("rows" + suffix));
    rows << "root,block,subrow,entity,domain,quantity,kind,component,mode,space,interface\n";
    const auto& fluid = plan.children.at(0);
    for(const PcBlock* leaf : {&fluid.children.at(0), &fluid.children.at(1),
                               &plan.children.at(1), &plan.children.at(2)}) {
        PetscInt subrow = leaf->begin;
        for(auto root : leaf->root_rows) {
            auto i = root-layout.begin;
            const auto& k = layout.owned_semantics.at(i);
            rows << root << ',' << leaf->name << ',' << subrow++ << ',' << k.entity << ','
                 << int(k.domain) << ',' << int(k.quantity) << ',' << int(k.kind) << ','
                 << k.component << ',' << k.mode << ',' << k.space << ',' << int(layout.owned_interface.at(i)) << '\n';
        }
    }
    rows.close();
    auto slots = output(dir/("slots" + suffix));
    slots << "entity,slot,root,interface,fluid,solid,tags\n";
    for(std::size_t n=0; n<mesh.owned_nodes; ++n) {
        const bool f = node_in_region(mesh,n,domains.fluid_region);
        const bool s = node_in_region(mesh,n,domains.solid_region);
        std::string tags;
        for(const auto tag : mesh.node_boundary_tags.at(n)) {
            if(!tags.empty()) tags += '|';
            tags += std::to_string(tag);
        }
        for(int i=0; i<reduced.components; ++i)
            slots << mesh.nodes[n].global_id << ',' << i << ',' << reduced.global.at(n*reduced.components+i)
                  << ',' << reduced.interface_nodes[n] << ',' << f << ',' << s << ',' << tags << '\n';
    }
    slots.close();
}

struct Children {
    PetscInt count=0;
    KSP* solvers=nullptr;
    ~Children() { (void)PetscFree(solvers); }
};

// The default physics leaves have no pre-solve hook. Preserve their post-solve
// failure checks and count aliased main/inner/upper handles only once.
PetscErrorCode count_solve(KSP, Vec, Vec, void* context) {
    ++*static_cast<PetscInt*>(context);
    return PETSC_SUCCESS;
}

double maximum(double local) {
    double result=0;
    MPI_Allreduce(&local,&result,1,MPI_DOUBLE,MPI_MAX,world());
    return result;
}

void probe(const Path& out, const std::string& name, const AlgebraLayout& layout,
           const PcBlock& pressure, Mat S, Mat P, KSP inner) {
    Vector x,y;
    EONSIM_PETSC(MatCreateVecs(S,x.put(),y.put()));
    PetscInt begin,end;
    EONSIM_PETSC(VecGetOwnershipRange(x.get(),&begin,&end));
    require(begin==pressure.begin && end-begin==static_cast<PetscInt>(pressure.root_rows.size()),
            "pressure ownership mismatch");
    PetscScalar* values=nullptr;
    EONSIM_PETSC(VecGetArray(x.get(),&values));
    for(PetscInt i=begin; i<end; ++i) {
        auto offset = pressure.root_rows.at(i-begin)-layout.begin;
        // Each value is exactly representable and reproducible for this ordering.
        const double pattern = 1.+(static_cast<std::int64_t>(i)*17 % 37)/64.;
        if(name=="dense1") values[i-begin]=pattern;
        else if(name=="dense2") values[i-begin]=(i%2 ? -1. : 1.)*(1.+(i%23)/32.);
        else values[i-begin]=layout.owned_interface.at(offset) ? pattern : 0.;
    }
    EONSIM_PETSC(VecRestoreArray(x.get(),&values));
    PetscReal norm=0;
    EONSIM_PETSC(VecNorm(x.get(),NORM_2,&norm));
    require(norm>0 && std::isfinite(norm),"empty or invalid pressure probe");
    write_vector(out/(name+"-x.petsc"),x.get());
    EONSIM_PETSC(MatMult(S,x.get(),y.get()));
    write_vector(out/(name+"-Sx.petsc"),y.get());
    Vec z=nullptr;
    EONSIM_PETSC(KSPGetSolution(inner,&z));
    require(z!=nullptr,"missing actual interior velocity response");
    write_vector(out/(name+"-z.petsc"),z);
    EONSIM_PETSC(MatMult(P,x.get(),y.get()));
    write_vector(out/(name+"-Px.petsc"),y.get());
}

void replay(const Path& snap, const Path& case_path, const Path& partition, const Path& out) {
    int rank,size;
    MPI_Comm_rank(world(),&rank);
    MPI_Comm_size(world(),&size);
    int fresh=0;
    if(rank==0) {
        std::error_code error;
        fresh=std::filesystem::create_directory(out,error) && !error;
    }
    MPI_Bcast(&fresh,1,MPI_INT,0,world());
    require(fresh,"replay requires an unused output directory name");
    EONSIM_PETSC(PetscPrintf(world(),"frozen_inputs snapshot=%s case=%s partition=%s output=%s\n",
        snap.string().c_str(),case_path.string().c_str(),partition.string().c_str(),out.string().c_str()));
    const auto cfg=read_config(case_path);
    auto domains=cfg.fsi.domains;
    require(!domains.solid_mesh.empty() && domains.rcr_outlets.empty(),"expected a dual-domain pipe without RCR");
    if(cfg.fsi.inlet) {
        domains.fluid_constraints.push_back({cfg.fsi.inlet->tag,{0,1,2}});
        domains.mesh_constraints.push_back({cfg.fsi.inlet->tag,{0,1,2}});
    }
    const auto mesh=read_partition(partition,rank,size);
    const auto reduced=make_dual_fsi_layout(world(),mesh,domains,false,false,cfg.fsi.mesh_elasticity_poisson.has_value());
    const auto& layout=reduced.algebra;
    PetscOwner<Mat,MatDestroy> J;
    EONSIM_PETSC(MatCreate(world(),J.put()));
    EONSIM_PETSC(MatSetSizes(J.get(),layout.owned,layout.owned,layout.global,layout.global));
    EONSIM_PETSC(MatSetType(J.get(),MATAIJ));
    {
        auto in=binary(snap/"operator.petsc",FILE_MODE_READ);
        EONSIM_PETSC(MatLoad(J.get(),in.get()));
    }
    Vector x,b,res;
    EONSIM_PETSC(MatCreateVecs(J.get(),x.put(),b.put()));
    {
        auto in=binary(snap/"rhs.petsc",FILE_MODE_READ);
        EONSIM_PETSC(VecLoad(b.get(),in.get()));
    }
    EONSIM_PETSC(VecSet(x.get(),0.));
    EONSIM_PETSC(VecDuplicate(b.get(),res.put()));
    char approx[32]="diagonal";
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_schur_approx",approx,sizeof(approx),nullptr));
    require(std::string(approx)=="diagonal" || std::string(approx)=="nodal","unsupported pressure approximation");
    PetscBool measured=PETSC_FALSE,logging=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_plan_measured_coarse",&measured,nullptr));
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-log_view",&logging));
    require(!measured && logging,"requires -log_view and ordinary physics leaves");
    const auto plan=make_pc_plan(world(),layout,"physics");
    require(plan.children.size()==3 && plan.children.at(0).name=="fluid" &&
            plan.children[0].schur,"expected the physics fluid/solid/mesh topology");
    export_rows(out,mesh,domains,reduced,plan);

    std::array<PetscInt,3> calls{};
    PcSchurUpdates updates;
    PetscOwner<KSP,KSPDestroy> solver;
    EONSIM_PETSC(KSPCreate(world(),solver.put()));
    EONSIM_PETSC(KSPSetType(solver.get(),KSPFGMRES));
    EONSIM_PETSC(KSPSetFromOptions(solver.get()));
    MPI_Barrier(world());
    const double setup_start=MPI_Wtime();
    configure_pc_plan(world(),solver.get(),J.get(),plan,&updates);
    EONSIM_PETSC(KSPSetUp(solver.get()));
    EONSIM_PETSC(KSPSetUpOnBlocks(solver.get()));
    const double setup_seconds=maximum(MPI_Wtime()-setup_start);
    PC root=nullptr,fluid=nullptr;
    EONSIM_PETSC(KSPGetPC(solver.get(),&root));
    Children top,schur;
    EONSIM_PETSC(PCFieldSplitGetSubKSP(root,&top.count,&top.solvers));
    require(top.count==3,"expected three physics field splits");
    EONSIM_PETSC(KSPGetPC(top.solvers[0],&fluid));
    EONSIM_PETSC(PCFieldSplitSchurGetSubKSP(fluid,&schur.count,&schur.solvers));
    require(schur.count==2 || schur.count==3,"unexpected Schur solver count");
    Mat S=nullptr,P=nullptr;
    EONSIM_PETSC(KSPGetOperators(schur.solvers[1],&S,&P));
    PetscBool implicit=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(S),MATSCHURCOMPLEMENT,&implicit));
    require(implicit && S!=P,"pressure KSP requires an implicit S and explicit P");
    KSP inner=nullptr;
    EONSIM_PETSC(MatSchurComplementGetKSP(S,&inner));
    std::array<KSP,3> handles{schur.solvers[0],inner,schur.count==3 ? schur.solvers[2] : schur.solvers[0]};
    std::array<int,3> owner{};
    for(int i=0;i<3;++i) {
        owner[i]=static_cast<int>(std::find(handles.begin(),handles.begin()+i,handles[i])-handles.begin());
        if(owner[i]==i) EONSIM_PETSC(KSPSetPreSolve(handles[i],count_solve,&calls[i]));
    }
    {
        Viewer tree;
        EONSIM_PETSC(PetscViewerASCIIOpen(world(),(out/"tree.txt").string().c_str(),tree.put()));
        EONSIM_PETSC(KSPView(solver.get(),tree.get()));
        EONSIM_PETSC(PetscOptionsView(nullptr,tree.get()));
    }
    // Only the real outer solve contributes to this stage. The default log
    // handler counts the outermost PCApply event (nested PCApply is recursive).
    PetscLogStage stage;
    EONSIM_PETSC(PetscLogStageRegister("Frozen outer solve",&stage));
    EONSIM_PETSC(PetscLogStagePush(stage));
    const double solve_start=MPI_Wtime();
    EONSIM_PETSC(KSPSolve(solver.get(),b.get(),x.get()));
    const double solve_seconds=maximum(MPI_Wtime()-solve_start);
    EONSIM_PETSC(PetscLogStagePop());
    const auto outer_calls=calls;
    PetscLogEvent event;
    PetscEventPerfInfo info{};
    EONSIM_PETSC(PetscLogEventGetId("PCApply",&event));
    require(event>=0,"PCApply event unavailable");
    EONSIM_PETSC(PetscLogEventGetPerfInfo(stage,event,&info));
    const double apply_seconds=maximum(info.time);
    PetscReal rhs_norm,true_norm,rtol,atol;
    PetscInt iterations,max_it;
    KSPConvergedReason reason;
    EONSIM_PETSC(KSPGetIterationNumber(solver.get(),&iterations));
    EONSIM_PETSC(KSPGetConvergedReason(solver.get(),&reason));
    EONSIM_PETSC(KSPGetTolerances(solver.get(),&rtol,&atol,nullptr,&max_it));
    EONSIM_PETSC(MatMult(J.get(),x.get(),res.get()));
    EONSIM_PETSC(VecAXPY(res.get(),-1.,b.get()));
    EONSIM_PETSC(VecNorm(res.get(),NORM_2,&true_norm));
    EONSIM_PETSC(VecNorm(b.get(),NORM_2,&rhs_norm));
    write_vector(out/"outer-x.petsc",x.get());
    {
        auto dest=binary(out/"pressure-P.petsc",FILE_MODE_WRITE);
        EONSIM_PETSC(MatView(P,dest.get()));
    }
    for(const char* name : {"dense1","dense2","interface"})
        probe(out,name,layout,plan.children[0].children[1],S,P,inner);

    if(rank==0) {
        auto out_json=output(out/"metrics.json");
        out_json << "{\n  \"approx\":\"" << approx << "\", \"ranks\":" << size
                 << ", \"iterations\":" << iterations << ", \"reason\":" << int(reason)
                 << ", \"rtol\":" << rtol << ", \"atol\":" << atol << ", \"max_it\":" << max_it
                 << ", \"rhs_norm\":" << rhs_norm << ", \"true_norm\":";
        if(std::isfinite(true_norm)) out_json << true_norm;
        else out_json << "null";
        out_json << ",\n  \"setup_seconds\":" << setup_seconds << ", \"outer_seconds\":" << solve_seconds
                 << ", \"outer_pc_apply_seconds\":" << apply_seconds << ", \"outer_pc_apply_calls\":" << info.count
                 << ",\n  \"velocity_handle_ids\":[" << owner[0] << ',' << owner[1] << ',' << owner[2]
                 << "], \"outer_velocity_calls\":[" << outer_calls[0] << ',' << outer_calls[1] << ',' << outer_calls[2]
                 << "], \"probe_velocity_calls\":[" << calls[0]-outer_calls[0] << ','
                 << calls[1]-outer_calls[1] << ',' << calls[2]-outer_calls[2] << "]\n}\n";
        out_json.close();
    }
}
}

int main(int argc,char** argv) {
    if(argc<5 || PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    try {
        replay(argv[1],argv[2],argv[3],argv[4]);
    } catch(const std::exception& error) {
        std::cerr << "pipe3d_frozen_schur: " << error.what() << '\n';
        MPI_Abort(PETSC_COMM_WORLD,1);
    }
    return PetscFinalize();
}
