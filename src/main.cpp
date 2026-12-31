#include "eonsim/config.hpp"
#include "core/gpu_device.hpp"
#include "core/collective_stage.hpp"
#include "core/solve_log.hpp"
#include "eonsim/solve_progress.hpp"
#include <limits>
#include "eonsim/time_step.hpp"
#include "eonsim/poisson.hpp"
#include "eonsim/scalar2d.hpp"
#include "eonsim/stokes2d.hpp"
#include "eonsim/scalar3d.hpp"
#include "eonsim/heat_mass3d.hpp"
#include "eonsim/scalar_hex.hpp"
#include "eonsim/scalar_hex_space.hpp"
#include "eonsim_case_schema.hpp"
#include "eonsim/scalar_p2_space.hpp"
#include "eonsim/fluid.hpp"
#include "eonsim/solid.hpp"
#include "eonsim/topopt/optimizer.hpp"
#include "eonsim/thermoelastic.hpp"
#include "eonsim/ale.hpp"
#include "eonsim/motion.hpp"
#include "eonsim/fsi.hpp"
#include "eonsim/fsi_domains.hpp"
#include "eonsim/reference_interface.hpp"
#include "eonsim/vtu.hpp"

#include <array>
#include <charconv>
#include <chrono>
#include <cstdlib>
#include <cstdio>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif
#include <fstream>
#include <iomanip>
#include <locale>
#include <iostream>
#include <map>
#include <optional>
#include <stdexcept>
#include <sstream>
#include <string_view>

namespace {
using eonsim::PhysicsModel;
using eonsim::collective::local_stage;
using eonsim::collective::check;

void broadcast_input(MPI_Comm comm,int rank,std::string& value) {
    std::uint64_t length=value.size();
    check(comm,MPI_Bcast(&length,1,MPI_UINT64_T,0,comm));
    local_stage(comm,"Input buffer",[&] {
        if(length>std::numeric_limits<int>::max()) throw std::runtime_error("Input exceeds MPI count range");
        if(rank!=0) value.resize(static_cast<std::size_t>(length));
    });
    check(comm,MPI_Bcast(value.data(),static_cast<int>(length),MPI_CHAR,0,comm));
}

// Check before -schema, -prepare or a solver can take different collective
// paths. Compare the actual PETSc database including options-file expansion.
void agree_options(MPI_Comm comm,int rank,int argc,char* const argv[]) {
    std::string options,reference;
    local_stage(comm,"Read runtime options",[&] {
        char* text=nullptr;
        EONSIM_PETSC(PetscOptionsGetAll(nullptr,&text));
        try { if(text) options=text; }
        catch(...) { (void)PetscFree(text); throw; }
        EONSIM_PETSC(PetscFree(text));
        // GetAll flattens argument boundaries. For example a path ending
        // in " -schema" can impersonate an extra switch. Preserve argv and
        // the still-unconsumed expanded application options as separate
        // NUL-terminated fields, including valueless switches.
        options.push_back('\0');
        options.append(std::to_string(argc));
        options.push_back('\0');
        for(int i=1;i<argc;++i) {
            options.append(argv[i]);
            options.push_back('\0');
        }
        PetscInt count=0;
        char **keys=nullptr,**values=nullptr;
        EONSIM_PETSC(PetscOptionsLeftGet(nullptr,&count,&keys,&values));
        try {
            options.append(std::to_string(count));
            options.push_back('\0');
            for(PetscInt i=0;i<count;++i) {
                options.append(keys[i]);
                options.push_back('\0');
                options.push_back(values[i]?'1':'0');
                if(values[i]) options.append(values[i]);
                options.push_back('\0');
            }
        } catch(...) {
            (void)PetscOptionsLeftRestore(nullptr,&count,&keys,&values);
            throw;
        }
        EONSIM_PETSC(PetscOptionsLeftRestore(nullptr,&count,&keys,&values));
        if(rank==0) reference=options;
    });
    broadcast_input(comm,rank,reference);
    local_stage(comm,"Runtime options",[&] {
        if(reference!=options) throw std::runtime_error("PETSc options differ across ranks");
    });
}

// Only rank zero reads the YAML file. All ranks parse the same immutable bytes,
// keeping YAML and file-system details out of the MPI-free config module.
eonsim::Config read_case(MPI_Comm comm,int rank,int size,const std::string& path) {
    if(size==1) return eonsim::read_config(path);
    std::string yaml,origin;
    local_stage(comm,"Read case",[&] {
        if(rank!=0) return;
        origin=std::filesystem::absolute(path).string();
        yaml=eonsim::read_case_yaml(origin);
    });
    broadcast_input(comm,rank,origin);
    broadcast_input(comm,rank,yaml);
    eonsim::Config config;
    local_stage(comm,"Parse case",[&] { config=eonsim::parse_config(origin,yaml); });
    return config;
}

// Include the cell inventory in the existing owner-offset exchange.
void verify_partition(MPI_Comm comm,const eonsim::MeshPartition& mesh,int rank,int size,bool report_volumes) {
    using Count=std::uint64_t;
    const Count cells=mesh.topological_dimension==2?mesh.cells2.size():
                      (mesh.general3d?mesh.cells3.size():mesh.cells.size());
    std::array<Count,3+eonsim::volume_types.size()> local{mesh.owned_nodes,cells,mesh.fingerprint};
    std::array<Count,eonsim::volume_types.size()> totals{};
    const int width=report_volumes?static_cast<int>(local.size()):3;
    if(report_volumes) {
        const auto counts=eonsim::volume_counts(mesh);
        for(std::size_t k=0;k<counts.size();++k)local[3+k]=counts[k];
    }
    std::vector<Count> data(width*static_cast<std::size_t>(size));
    check(comm,MPI_Allgather(local.data(),width,MPI_UINT64_T,data.data(),width,MPI_UINT64_T,comm));
    local_stage(comm,"Partition coverage",[&] {
        std::vector<Count> offsets(size+1,0);
        Count total_cells=0;
        for(int r=0;r<size;++r) {
            const auto i=width*static_cast<std::size_t>(r);
            if(report_volumes)for(std::size_t k=0;k<totals.size();++k)totals[k]+=data[i+3+k];
            offsets[r+1]=offsets[r]+data[i];
            total_cells+=data[i+1];
            if(data[i+2]!=mesh.fingerprint) throw std::runtime_error("Inconsistent partition set");
        }
        if(total_cells!=static_cast<Count>(mesh.global_cells)) throw std::runtime_error("Incomplete cell partition");
        if(offsets[rank]!=static_cast<Count>(mesh.owned_begin)||offsets.back()!=static_cast<Count>(mesh.global_nodes))
            throw std::runtime_error("Inconsistent partition set");
        for(std::size_t n=0;n<mesh.nodes.size();++n) {
            const int owner=mesh.owners[n];
            if(owner<0||owner>=size) throw std::runtime_error("Ghost node has an invalid owner");
            const auto id=static_cast<Count>(mesh.algebra_ids[n]);
            if(id<offsets[owner]||id>=offsets[owner+1])
                throw std::runtime_error("Ghost ID does not belong to its declared owner");
        }
    });
    if(report_volumes&&rank==0) {
        std::cout<<"volume_cells";
        for(std::size_t k=0;k<totals.size();++k)if(totals[k])
            std::cout<<' '<<eonsim::volume_types[k].name<<'='<<totals[k];
        std::cout<<'\n';
    }
}

std::optional<std::string> option(const char* name)
{
    std::array<char, PETSC_MAX_PATH_LEN> text{};
    PetscBool found = PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr, nullptr, name, text.data(), text.size(), &found));
    if (found) return std::string(text.data());
    return std::nullopt;
}
std::map<int,int> partition_weights(std::string_view text)
{
    std::map<int,int> weights;
    const auto integer=[](std::string_view value) {
        int result=0;
        const auto [end,error]=std::from_chars(value.data(),value.data()+value.size(),result);
        if(value.empty() || error!=std::errc{} || end!=value.data()+value.size())
            throw std::runtime_error("-partition_cell_weights requires tag:positive_cost pairs separated by commas");
        return result;
    };
    do {
        const auto comma=text.find(',');
        const auto item=text.substr(0,comma);
        const auto colon=item.find(':');
        if(colon==std::string_view::npos || item.find(':',colon+1)!=std::string_view::npos)
            throw std::runtime_error("-partition_cell_weights requires tag:positive_cost pairs separated by commas");
        const int tag=integer(item.substr(0,colon)),cost=integer(item.substr(colon+1));
        if(cost<=0 || !weights.emplace(tag,cost).second)
            throw std::runtime_error("-partition_cell_weights requires positive costs and unique physical tags");
        if(comma==std::string_view::npos) break;
        text.remove_prefix(comma+1);
    } while(true);
    return weights;
}
// Check before PETSc initializes MPI. Open MPI can give even a single
// launched process a PTY when mpiexec itself is writing to a pipe.
bool direct_terminal() {
    if(std::getenv("OMPI_COMM_WORLD_RANK")||std::getenv("PMI_RANK")||
       std::getenv("PMIX_RANK")||std::getenv("SLURM_PROCID")) return false;
#ifdef _WIN32
    return _isatty(_fileno(stdout))!=0;
#else
    return isatty(fileno(stdout))!=0;
#endif
}

eonsim::ProgressOptions progress_options() {
    eonsim::ProgressOptions options;
    const auto flag=[](const char* key) {
        PetscBool value=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,key,&value,nullptr));
        return value==PETSC_TRUE;
    };
    options.phases=flag("-log_phases");
    options.convergence=flag("-log_convergence");
    options.physics=flag("-log_physics");
    if(auto path=option("-log_file")) {
        if(path->empty()) throw std::runtime_error("-log_file requires a new file path");
        options.path=*path;
    }
    if(auto period=option("-log_heartbeat")) {
        const char* end=period->data()+period->size();
        const auto parsed=std::from_chars(period->data(),end,options.heartbeat);
        if(parsed.ec!=std::errc{}||parsed.ptr!=end||!std::isfinite(options.heartbeat)||
           (options.heartbeat!=0&&options.heartbeat<.001)||options.heartbeat>86400)
            throw std::runtime_error("-log_heartbeat requires 0 (off) or 0.001 to 86400 seconds");
    } else if(options.phases) options.heartbeat=30;
    return options;
}

void check_log_destination(const std::string& filename,const std::filesystem::path& output) {
    namespace fs=std::filesystem;
    const auto canonical=[](const fs::path& p){return fs::weakly_canonical(fs::absolute(p));};
    const auto path=canonical(filename),out=canonical(output);
    // A new file may still be overwritten later by snapshot writers or a
    // PETSc viewer that only opens its destination during finalization.
    if(path.parent_path()==out.parent_path()) {
        const auto stem=out.stem().string(),other=path.stem().string();
        const auto ext=path.extension();
        if((other==stem||other.rfind(stem+"_",0)==0)&&
           (ext==".vtu"||ext==".pvtu"||ext==".pvd"||ext==".xdmf"||ext==".h5"||ext==".csv"))
            throw std::runtime_error("-log_file conflicts with field output or history");
    }
    if(auto viewer=option("-log_view")) {
        const auto start=viewer->find(':');
        if(start!=std::string::npos) {
            auto dest=viewer->substr(start+1);
            dest=dest.substr(0,dest.find(':'));
            if(!dest.empty()&&canonical(dest)==path)
                throw std::runtime_error("-log_file conflicts with -log_view");
        }
    }
}

int console_interval(bool interactive) {
    const char* raw=nullptr;
    PetscBool found=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsFindPair(nullptr,nullptr,"-log_format",&raw,&found));
    const std::string_view format=found?(raw?raw:""):"auto";
    if(format!="auto"&&format!="table"&&format!="kv")
        throw std::runtime_error("-log_format must be auto, table or kv");
    int interval=1;
    EONSIM_PETSC(PetscOptionsFindPair(nullptr,nullptr,"-log_interval",&raw,&found));
    if(found) {
        const std::string_view value=raw?raw:"";
        const auto [end,error]=std::from_chars(value.data(),value.data()+value.size(),interval);
        if(error!=std::errc{}||end!=value.data()+value.size()||interval<1)
            throw std::runtime_error("-log_interval must be a positive integer");
    }
    if(format=="kv") return 0;
    return (format=="table"||interactive)?interval:0;
}

std::string_view model_name(const eonsim::Config& config) {
    switch(config.model) {
    case PhysicsModel::poisson: return "Poisson";
    case PhysicsModel::fluid: return config.transient()?"Transient flow":"Steady flow";
    case PhysicsModel::solid: return config.transient()?"Transient solid":"Static solid";
    case PhysicsModel::thermoelastic: return config.transient()?"Transient thermoelasticity":"Steady thermoelasticity";
    case PhysicsModel::motion: return config.transient()?"ALE":"Rigid motion";
    case PhysicsModel::fsi: return config.fsi.elastic?"Elastic FSI":"Rigid FSI";
    case PhysicsModel::scalar2d: return "2D scalar";
    case PhysicsModel::stokes2d: return "2D Stokes";
    case PhysicsModel::scalar3d: return "3D scalar";
    case PhysicsModel::heat_mass3d: return "3D heat and mass transfer";
    case PhysicsModel::fixed_interface: return "Fixed interface";
    }
    throw std::logic_error("Unknown physics model");
}

void flow_summary(const eonsim::FluidResult& flow) {
    using eonsim::console::summary;
    if(flow.boundaries.empty()) {
        summary("Flow",{{"Inlet",flow.inlet_flow},{"Outlet",flow.outlet_flow},{"Pressure drop",flow.pressure_drop}});
        summary("L2",{{"Velocity vs steady",flow.velocity_error},{"Divergence",flow.divergence}});
    } else {
        double net=0;
        for(const auto& b:flow.boundaries) {
            net+=b.flow;
            summary("Tag "+std::to_string(b.tag),{{"Area",b.area},{"Flow out",b.flow},{"Mean p",b.pressure}});
        }
        summary("Flow",{{"Net outward",net},{"Divergence L2",flow.divergence}});
    }
    if(flow.heat) {
        const auto& b=*flow.heat;
        summary("Heat W",{{"Storage",b.storage},{"Advection",b.advection},{"Source",b.source}});
        summary("Heat W",{{"Natural in",b.natural},{"Fixed-T in",b.dirichlet},{"Balance error",b.defect()}});
    }
}

// Publish the ordered equilibrium curve after all steps and field pieces
// succeeded. No path data are gathered here: all diagnostics are reduced.
void write_solid_arc(const std::filesystem::path& output,const eonsim::SolidResult& solid) {
    const auto path=output.parent_path()/(output.stem().string()+"_arc.csv");
    const auto temporary=path.string()+".tmp";
    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.imbue(std::locale::classic());
    out.open(temporary);
    out<<std::setprecision(17)<<"step,load_factor,radius,displacement_rms,arc_error,strain_energy,residual,iterations,retries";
    if(solid.boundaries.empty()) out<<",tip_displacement,reaction_x";
    out<<'\n';
    std::size_t step=0;
    for(const auto& p:solid.arc_path) {
        out<<++step<<','<<p.load_factor<<','<<p.radius<<','<<p.displacement_rms<<','<<p.arc_error
           <<','<<p.strain_energy<<','<<p.residual<<','<<p.iterations<<','<<p.retries;
        if(solid.boundaries.empty()) out<<','<<p.tip_displacement<<','<<p.reaction_x;
        out<<'\n';
    }
    out.close();
    std::filesystem::rename(temporary,path);
}

void write_topology_history(const std::filesystem::path& output,
                            const std::vector<eonsim::topopt::Iteration>& history) {
    const auto path=output.parent_path()/(output.stem().string()+"_topopt.csv");
    const auto temporary=path.string()+".tmp";
    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.imbue(std::locale::classic());
    out.open(temporary);
    out<<std::setprecision(17)<<"iteration,compliance,volume_fraction,max_change,converged\n";
    for(const auto& row:history)
        out<<row.iteration<<','<<row.compliance<<','<<row.volume_fraction<<','
           <<row.max_change<<','<<int(row.converged)<<'\n';
    out.close();
    std::filesystem::rename(temporary,path);
}

void solid_summary(const eonsim::SolidResult& solid,const eonsim::SolidConfig& config) {
    using eonsim::console::summary;
    if(config.boundaries.empty()) {
        summary("Solid",{{"Tip displacement",solid.tip_displacement},{"Reaction x",solid.reaction_x}});
        if(!config.transient&&config.law==eonsim::SolidLaw::linear&&config.regions.empty())
            summary("Error",{{"Max displacement",solid.displacement_error}});
    } else {
        for(const auto& b:solid.boundaries) {
            const auto& d=b.mean_displacement;
            summary("Tag "+std::to_string(b.tag)+" mean displacement",{{"x",d[0]},{"y",d[1]},{"z",d[2]}});
        }
        const auto& f=solid.support_reaction;
        summary("Support reaction",{{"x",f[0]},{"y",f[1]},{"z",f[2]}});
    }
}

bool stdout_ok() {
    std::cout.flush();
    return std::cout.good()&&std::fflush(stdout)==0&&!std::ferror(stdout);
}

void default_threads(const char* name)
{
    if (std::getenv(name)) return;
#ifdef _WIN32
    if (_putenv_s(name, "1") != 0) throw std::runtime_error("Cannot set thread default");
#else
    if (setenv(name, "1", 0) != 0) throw std::runtime_error("Cannot set thread default");
#endif
}
} // namespace

int main(int argc, char* argv[])
{
    try {
#ifdef _OPENMP
        // libgomp can read the environment before main. Keep explicit user
        // settings and per-region thread counts (e.g. -fsi_threads) intact.
        if(!std::getenv("OMP_NUM_THREADS")) omp_set_num_threads(1);
#endif
        default_threads("OMP_NUM_THREADS");
        default_threads("OPENBLAS_NUM_THREADS");
        default_threads("MKL_NUM_THREADS");
    } catch (const std::exception& error) {
        std::cerr << "EONSim: " << error.what() << '\n';
        return 1;
    }
    const bool interactive=direct_terminal();
    if (PetscInitialize(&argc, &argv, nullptr,
        "EONSim: eonsim -case case.yaml [-mesh mesh.msh] [-output result.vtu] [-diagnostics basic|full] [-log_format auto|table|kv] [-log_interval N]\n"
        "        [-eon_matrix_format csr|bsr|vbr] [-eon_block_size N (bsr)] [-eon_matrix_report]\n")) return 1;
    int status = 0, rank = 0, size = 0;
    std::string completion;
    std::unique_ptr<eonsim::SolveProgress> progress;
    const auto close_log=[&](bool success,std::string_view reason={}) {
        if(!progress) return true;
        try { progress->close(success,reason); }
        catch(const std::exception& error) {
            std::cerr<<"EONSim rank "<<rank<<": "<<error.what()<<"\nstatus=failed\n";
            return false;
        }
        return true;
    };
    if (MPI_Comm_rank(PETSC_COMM_WORLD, &rank) != MPI_SUCCESS || MPI_Comm_size(PETSC_COMM_WORLD, &size) != MPI_SUCCESS) {
        MPI_Abort(PETSC_COMM_WORLD, 1);
        return 1;
    }
    try {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler, nullptr));
        if(size>1) agree_options(PETSC_COMM_WORLD,rank,argc,argv);
        // Consume log flags even on early exits so PETSc cannot append
        // unused-option warnings to the JSON schema on stdout.
        const int interval=console_interval(size==1&&interactive);
        auto log=progress_options();
        PetscBool schema=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-schema",&schema,nullptr));
        if(schema) {
            if(rank==0)std::cout << eonsim::case_schema;
            if(!stdout_ok()) throw std::runtime_error("Cannot write schema to stdout");
            EONSIM_PETSC(PetscPopErrorHandler());
            return PetscFinalize()?1:0;
        }
        const auto partition = option("-partition");
        const auto prepare = option("-prepare");
        if (size != 1 && (!partition || prepare))
            throw std::runtime_error("Multi-rank solve requires -partition; offline -prepare requires one rank");
        const auto case_file = option("-case");
        if (!case_file) {
            std::cout << "Usage: eonsim -schema\n"
                         "       eonsim -case case.yaml [-mesh mesh.msh] [-output result.vtu]\n"
                         "       [-partition directory] [-prepare directory -parts N]\n"
                         "       [-partition_cell_weights tag:cost,...] [-partition_trials N] [-partition_report]\n"
                         "       [-log_format auto|table|kv] [-log_interval N] (table only)\n"
                         "       [-log_phases] [-log_convergence] [-log_heartbeat seconds] [-log_file new.log] (fluid/FSI)\n"
                         "       [-log_physics] (FSI)\n"
                         "       [-diagnostics basic|full] [-block_pc] [-solver_report] [-fluid_coo|-fsi_coo]\n"
                         "       [-eon_gpu] [-fsi_gpu_assembly] [-eon_gpu_device N] [-eon_gpu_report] (CUDA)\n"
                         "       [-eon_gpu_schur [-eon_gpu_schur_check]] (with -eon_gpu -schur_pc [-schur_local_ilu])\n"
                         "       [-eon_gpu_sell [-eon_gpu_sell_c 32] [-eon_gpu_sell_sigma 256]\n"
                         "                      [-eon_gpu_sell_share_columns true|false]] (assembled AIJ)\n"
                         "       [-eon_threads_assembly N] [-eon_threads_write N] [-eon_threads_icc N]\n"
                         "       [-eon_threads_spmv N] [-eon_threads_halo N] [-eon_threads_arnoldi N] [-eon_cost_report]\n"
                         "       [-eon_matrix_format csr|bsr|vbr] [-eon_block_size N (bsr)] [-eon_matrix_report]\n"
                         "       [-fluid_threads N] [-fluid_matrix_cache_mb N] [-fluid_aij_slots] [-fluid_element_report]\n"
                         "       [-fluid_domain_report] [-fluid_boundary_history] (tagged flow)\n"
                         "       [-fsi_coo_runs true|false] [-nonlinear_krylov_predict [-nonlinear_krylov_history 1..6]]\n"
                         "       [-nonlinear_krylov_retain_on_refresh] (with adaptive PC and Krylov prediction)\n"
                         "       [-nonlinear_krylov_batched true|false] [-nonlinear_krylov_ordinals 1..4]\n"
                         "       [-nonlinear_krylov_spmm true|false] [-nonlinear_krylov_gram true|false]\n"
                         "       [-pc_trace_sparse true|false] (with compact nodal_trace) [-eon_icc_threads N]\n"
                         "       [-pc_trace_compact true|false] (with nodal_trace)\n"
                         "       [-fieldsplit_{solid,mesh}_frozen_ritz k] [-fieldsplit_{solid,mesh}_frozen_samples m]\n"
                         "       [-fieldsplit_{solid,mesh}_frozen_fused true] [-fieldsplit_{solid,mesh}_frozen_gcrodr true] [-pc_frozen_report true]\n"
                         "       [-schur_pc [-schur_local_ilu [-schur_fsi_sweep]]]\n"
                         "       [-solver_rank_report] [-nonlinear_initial_jacobian_reuse true|false]\n"
                         "       [-fsi_assembly_report] [-fsi_residual_coo true|false] [-fsi_threads N] [-fsi_overlap true|false]\n"
                         "       [-nonlinear_fused_reductions true|false] [-nonlinear_adaptive_pc true|false]\n"
                         "       [-nonlinear_lu_reuse true|false] [-nonlinear_pc_max_reuse N]\n"
                         "       [-vtu_format ascii|binary|hdf5] [-vtu_boundary true|false] [-vtu_compact_boundary true|false]\n"
                         "       [-checkpoint dir] [-restart dir] [-fsi_import_state dir] [-fsi_transfer_export] [-stop_after N] [-inspect|-dry_run] [PETSc options]\n";
        } else {
            using Clock = std::chrono::steady_clock;
            const auto begin = Clock::now();
            auto config = read_case(PETSC_COMM_WORLD,rank,size,*case_file);
            PetscBool inspect=PETSC_FALSE,dry_run=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-inspect",&inspect,nullptr));
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-dry_run",&dry_run,nullptr));
            config.inspect=inspect||dry_run;
            const auto gpu=eonsim::gpu::options(PETSC_COMM_WORLD);
            if((gpu.enabled||gpu.fsi_assembly)&&(config.inspect||prepare))
                throw std::runtime_error("GPU execution is incompatible with inspect or prepare");
            if(gpu.fsi_assembly&&(!config.is(PhysicsModel::fsi)||config.fixed_interface))
                throw std::runtime_error("-fsi_gpu_assembly requires monolithic FSI");
            if(gpu.schur&&!config.is(PhysicsModel::fluid)&&(!config.is(PhysicsModel::fsi)||config.fixed_interface))
                throw std::runtime_error("-eon_gpu_schur requires monolithic fluid or FSI");
            if(gpu.enabled) {
                if(config.is(PhysicsModel::motion)&&config.motion.mode==eonsim::MotionConfig::Mode::rigid)
                    throw std::runtime_error("-eon_gpu requires an assembled linear system");
                if(config.is(PhysicsModel::fluid)&&config.fluid.coupling!=eonsim::FluidConfig::Coupling::monolithic)
                    throw std::runtime_error("-eon_gpu requires monolithic fluid coupling");
            }
            if(config.inspect&&prepare)throw std::runtime_error("inspect/dry_run does not create partitions; run -prepare separately");
            if(config.inspect&&(config.is(PhysicsModel::solid)||config.is(PhysicsModel::motion)||config.is(PhysicsModel::thermoelastic)))
                throw std::runtime_error("Native inspect currently supports Poisson, fluid, scalar2d, stokes2d, scalar3d, heat_mass3d, fixed_interface and FSI");
            eonsim::VtuOptions vtu_options;
            const auto vtu_format=option("-vtu_format").value_or("ascii");
            if(vtu_format!="ascii" && vtu_format!="binary" && vtu_format!="hdf5")
                throw std::runtime_error("-vtu_format must be ascii, binary or hdf5");
            vtu_options.binary=vtu_format=="binary";
            vtu_options.hdf5=vtu_format=="hdf5";
            if(vtu_options.hdf5&&config.solid.topology_optimization)
                throw std::runtime_error("Topology optimization requires ASCII or binary VTU output");
            if(vtu_options.hdf5&&config.is(PhysicsModel::thermoelastic))
                throw std::runtime_error("Thermoelastic cell fields require ASCII or binary VTU output");
            if(vtu_options.hdf5&&config.is(PhysicsModel::solid)&&config.solid.cell_fields)
                throw std::runtime_error("solid.cell_fields requires ASCII or binary VTU output");
            if(vtu_options.hdf5&&config.is(PhysicsModel::scalar2d)&&config.scalar2d.degree!=1)
                throw std::runtime_error("Parallel HDF5 output currently requires a P1 scalar space");
            const bool general_transport=config.is(PhysicsModel::scalar3d)||config.is(PhysicsModel::heat_mass3d);
            if(vtu_options.hdf5&&(config.is(PhysicsModel::stokes2d)||general_transport||config.fixed_interface))
                throw std::runtime_error("stokes2d, scalar3d, heat_mass3d and fixed_interface sampled fields require ASCII or binary VTU output");
            PetscBool vtu_boundary=PETSC_TRUE,vtu_compact=PETSC_TRUE;
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-vtu_boundary",&vtu_boundary,nullptr));
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-vtu_compact_boundary",&vtu_compact,nullptr));
            vtu_options.boundary=vtu_boundary;
            vtu_options.compact_boundary=vtu_compact;
            eonsim::configure_vtu_output(vtu_options,PETSC_COMM_WORLD);
            const auto weight_text=option("-partition_cell_weights");
            PetscBool partition_report=PETSC_FALSE,partition_report_set=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-partition_report",&partition_report,&partition_report_set));
            // Read the full token before narrowing. Some PETSc builds
            // silently wrap out-of-range integers or treat a bare flag as absent.
            const char* trial_value=nullptr;
            int trials=1;
            PetscBool trials_set=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsFindPair(nullptr,nullptr,"-partition_trials",&trial_value,&trials_set));
            if(trials_set) {
                const std::string_view value=trial_value?trial_value:"";
                const auto [end,error]=std::from_chars(value.data(),value.data()+value.size(),trials);
                if(error!=std::errc{}||end!=value.data()+value.size()||trials<1)
                    throw std::runtime_error("Invalid -partition_trials");
            }
            if(!prepare && (weight_text || partition_report_set || trials_set))
                throw std::runtime_error("-partition_cell_weights, -partition_trials and -partition_report require offline -prepare");
            const auto weights=weight_text?partition_weights(*weight_text):std::map<int,int>{};
            config.solver.table_interval=(config.inspect||prepare)?0:interval;
            const bool table=config.solver.table_interval>0;
            if(rank==0&&!table)std::cout << "layout_policy semantic_order=" << config.semantic_order << " storage_order=" << config.storage_order << '\n';
            PetscBool fluid_coo=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fluid_coo",&fluid_coo,nullptr));
            if(fluid_coo&&!config.is(PhysicsModel::fluid))
                throw std::runtime_error("-fluid_coo requires the standalone fixed-mesh fluid problem");
            PetscBool fluid_threads=PETSC_FALSE,fluid_budget=PETSC_FALSE,fluid_slots=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-fluid_threads",&fluid_threads));
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-fluid_matrix_cache_mb",&fluid_budget));
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-fluid_aij_slots",&fluid_slots));
            if((fluid_threads||fluid_budget||fluid_slots)&&!config.is(PhysicsModel::fluid))
                throw std::runtime_error("Fluid assembly options require the standalone fixed-mesh fluid problem");
            PetscBool fsi_coo=PETSC_FALSE,fsi_assembly_report=PETSC_FALSE,fsi_runs_option=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-fsi_coo_runs",&fsi_runs_option));
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_coo",&fsi_coo,nullptr));
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_assembly_report",&fsi_assembly_report,nullptr));
            PetscBool fsi_residual_option=PETSC_FALSE,fsi_thread_option=PETSC_FALSE,fsi_overlap_option=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-fsi_residual_coo",&fsi_residual_option));
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-fsi_threads",&fsi_thread_option));
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-fsi_overlap",&fsi_overlap_option));
            if((fsi_coo||fsi_runs_option||fsi_assembly_report||fsi_residual_option||fsi_thread_option||fsi_overlap_option)&&!config.is(PhysicsModel::fsi))
                throw std::runtime_error("FSI assembly options require the monolithic FSI problem");
            if(auto path=option("-checkpoint")) config.checkpoint=std::filesystem::absolute(*path);
            if(auto path=option("-restart")) config.restart=std::filesystem::absolute(*path);
            if(auto path=option("-fsi_import_state")) config.fsi_import_state=std::filesystem::absolute(*path);
            PetscBool transfer_export=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-fsi_transfer_export",&transfer_export,nullptr));
            config.fsi_transfer_export=transfer_export;
            if(config.fsi_transfer_export||!config.fsi_import_state.empty()) {
                if(!config.is(PhysicsModel::fsi)||!config.fsi.elastic||config.fsi.domains.solid_mesh.empty()
                    ||config.fsi.domains.reference_projection
                    ||prepare||config.inspect)
                    throw std::runtime_error("FSI transfer requires a conforming dual elastic solve");
                if(!config.fsi_import_state.empty()&&!config.restart.empty())
                    throw std::runtime_error("FSI transfer import and native restart are mutually exclusive");
                if(config.fsi_transfer_export&&config.checkpoint.empty())
                    throw std::runtime_error("FSI transfer export requires -checkpoint");
            }
            PetscInt stop=0;
            EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-stop_after",&stop,nullptr));
            if(stop<0 || stop>1000000000) throw std::runtime_error("Invalid -stop_after");
            config.stop_after=static_cast<int>(stop);
            if(config.is(PhysicsModel::heat_mass3d)&&(!config.checkpoint.empty()||!config.restart.empty()||stop))
                throw std::runtime_error("heat_mass3d does not support checkpoint/restart/stop_after");
            if((!config.checkpoint.empty()||!config.restart.empty()||stop) &&
               (!config.transient()||config.is(PhysicsModel::thermoelastic)))
                throw std::runtime_error("Checkpoint/restart/stop_after require transient fluid/solid, ALE or FSI");
            if (auto mesh = option("-mesh")) config.mesh = std::filesystem::absolute(*mesh);
            if (auto output = option("-output")) config.output = std::filesystem::absolute(*output);
            if(log.enabled()&&!config.inspect&&!prepare) {
                const bool fsi=config.is(PhysicsModel::fsi)&&!config.fixed_interface;
                if(!fsi&&!config.is(PhysicsModel::fluid))
                    throw std::runtime_error("Detailed logging requires a fluid or FSI solve");
                if(log.physics&&!fsi) throw std::runtime_error("-log_physics requires FSI");
                log.table=table;
                log.block_iterations=eonsim::console::uses_block_iterations(config);
                if(!log.path.empty()) {
                    check_log_destination(log.path,config.output);
                    if(fsi) log.physics=true;
                }
                progress=std::make_unique<eonsim::SolveProgress>(PETSC_COMM_WORLD,std::move(log),fsi?"fsi":"fluid");
                config.solver.progress=progress.get();
            }
            if (config.output.extension() != ".vtu" &&
                !(vtu_options.hdf5&&(config.output.extension()==".h5"||config.output.extension()==".xdmf")))
                throw std::runtime_error("output must have a .vtu extension (also .h5/.xdmf with -vtu_format hdf5)");
            const auto diagnostics = option("-diagnostics").value_or("basic");
            if (diagnostics != "basic" && diagnostics != "full") throw std::runtime_error("diagnostics must be basic or full");
            const bool volume_problem=!config.fixed_interface &&
                (config.is(PhysicsModel::poisson)||config.is(PhysicsModel::fluid)||config.is(PhysicsModel::solid)||
                 config.is(PhysicsModel::motion)||config.is(PhysicsModel::thermoelastic)||config.is(PhysicsModel::fsi));
            const bool tagged_fluid=config.is(PhysicsModel::fluid)&&!config.fluid.boundaries.empty();
            const auto read_mesh=[&] {
                if(config.dimension()==2)return eonsim::read_gmsh2d(config.mesh);
                if(general_transport)return eonsim::read_gmsh3d(config.mesh);
                if(config.fixed_interface)return eonsim::read_fsi_domains(config.mesh,config.fixed_interface->domains);
                if(config.is(PhysicsModel::fsi)&&!config.fsi.domains.solid_mesh.empty())
                    return eonsim::read_fsi_domains(config.mesh,config.fsi.domains);
                if(volume_problem)return eonsim::read_mechanics_mesh(config.mesh,tagged_fluid,config.is(PhysicsModel::fluid));
                return eonsim::read_gmsh22(config.mesh);
            };
            if (prepare) {
                PetscInt parts = 1;
                EONSIM_PETSC(PetscOptionsGetInt(nullptr, nullptr, "-parts", &parts, nullptr));
                if (parts < 1 || parts > 1000000) throw std::runtime_error("Invalid -parts");
                eonsim::PartitionReport report;
                eonsim::prepare_partitions(read_mesh(), static_cast<int>(parts), *prepare,
                    config.partition_degree(),weights,partition_report?&report:nullptr,trials);
                if(partition_report) {
                    std::cout << std::setprecision(16) << "partition_report ranks=" << parts
                        << " weighted=" << report.weighted << " total_weighted_cost=" << report.total_weighted_cost
                        << " trials=" << report.trials << " selected_seed=" << report.selected_seed
                        << " peak_weight=" << report.peak_weight << " seed_zero_peak=" << report.seed_zero_peak
                        << " edge_cut=" << report.edge_cut
                        << " metis_index_max=" << report.metis_index_max
                        << " total_seconds=" << report.total_seconds << " metis_seconds=" << report.metis_seconds
                        << " layout_seconds=" << report.layout_seconds << " write_seconds=" << report.write_seconds << '\n';
                    for(const auto& local:report.ranks) {
                        std::cout << "partition_rank rank=" << local.rank << " cells=" << local.cells
                            << " nodes=" << local.nodes << " owned=" << local.owned_nodes << " ghost=" << local.ghost_nodes
                            << " faces=" << local.faces << " weighted_cost=" << local.weighted_cost << '\n';
                        for(const auto& [tag,cells]:local.cells_by_tag)
                            std::cout << "partition_tag rank=" << local.rank << " tag=" << tag << " cells=" << cells << '\n';
                    }
                }
                std::cout << "Prepared " << parts << " HDF5 partitions in " << *prepare << '\n';
            } else {
            if(table&&rank==0) {
                std::cout<<"EONSim  |  "<<model_name(config)<<"  |  MPI ranks "<<size;
#ifdef _OPENMP
                std::cout<<"  |  OMP default "<<omp_get_max_threads();
#endif
                std::cout<<"  |  "<<EONSIM_BUILD_TYPE<<"\nCase    |  "<<*case_file<<'\n';
                if(!config.solver.fields.empty())
                    std::cout<<"Checks  |  "<<config.solver.fields.size()<<" field tolerances  |  -solver_report for details\n";
                if(!config.restart.empty()) std::cout<<"Restart |  "<<config.restart<<'\n';
                std::cout<<std::flush;
            }
            eonsim::MeshPartition mesh;
            local_stage(PETSC_COMM_WORLD,"Mesh input",[&] {
                mesh=partition?eonsim::read_partition(*partition,rank,size):read_mesh();
                if(mesh.disjoint_volumes&&!tagged_fluid)
                    throw std::runtime_error("Disjoint volume partitions require tagged standalone fluid");
                if(mesh.topological_dimension!=config.dimension() ||
                   (!volume_problem && mesh.general3d!=general_transport))
                    throw std::runtime_error("Partition topology does not match selected physics");
                if(volume_problem && mesh.general3d && vtu_options.hdf5 && !config.is(PhysicsModel::fsi))
                    throw std::runtime_error("General 3D volume fields require ASCII or binary VTU output");
                if(mesh.general3d&&mesh.reference_projection)
                    throw std::runtime_error("Nonmatching interfaces currently require Tet4 domains");
                if(config.fixed_interface&&!mesh.reference_projection)throw std::runtime_error("fixed_interface requires a reference_projection partition");
                if(mesh.reference_projection&&!config.fixed_interface&&(!config.is(PhysicsModel::fsi)||!config.fsi.domains.reference_projection))
                    throw std::runtime_error("Projected partitions require fixed_interface or the reference_projection FSI model");
                if(config.is(PhysicsModel::fsi)&&mesh.reference_projection!=config.fsi.domains.reference_projection)
                    throw std::runtime_error("Partition interface method does not match the FSI configuration");
            });
            verify_partition(PETSC_COMM_WORLD,mesh,rank,size,
                !table&&!config.inspect&&(volume_problem||general_transport));
            const double input_seconds = std::chrono::duration<double>(Clock::now()-begin).count();
            if(progress) {
                progress->input_complete(input_seconds);
                if(auto* out=progress->file()) {
                    *out<<"case="<<std::quoted(*case_file)<<" nodes="<<mesh.global_nodes<<" cells="<<mesh.global_cells<<'\n'
                        <<"layout_policy semantic_order="<<config.semantic_order<<" storage_order="<<config.storage_order<<'\n';
                }
            }
            if(table&&rank==0)
                std::cout<<"Mesh    |  "<<mesh.global_nodes<<" nodes  |  "<<mesh.global_cells<<" cells"<<std::endl;
            if(config.fixed_interface) {
                eonsim::run_fixed_interface(PETSC_COMM_WORLD,mesh,config);
            } else if(config.is(PhysicsModel::stokes2d)) {
                const auto space=partition?eonsim::read_scalar_p2_space(*partition,mesh):eonsim::prepare_scalar_p2_space(mesh,std::vector<int>(mesh.cells2.size(),0),mesh);
                eonsim::solve_stokes2d(PETSC_COMM_WORLD,mesh,space,config);
            } else if(config.is(PhysicsModel::heat_mass3d)) {
                eonsim::solve_heat_mass3d(PETSC_COMM_WORLD,mesh,config.heat_mass3d,config.solver,config.output,config.inspect);
            } else if(config.is(PhysicsModel::scalar3d)) {
                if(config.scalar3d.degree>1) {
                    const auto space=partition?eonsim::read_scalar_hex_space(*partition,mesh,config.scalar3d.degree):
                        eonsim::prepare_scalar_hex_space(mesh,std::vector<int>(mesh.cells3.size(),0),mesh,config.scalar3d.degree);
                    // The Hex parser expects status on the same line as its metrics.
                    std::ostringstream receipt;
                    eonsim::solve_scalar_hex(PETSC_COMM_WORLD,mesh,space,config.scalar3d,config.solver,config.output,config.inspect,receipt);
                    completion=receipt.str();
                } else eonsim::solve_scalar3d(PETSC_COMM_WORLD,mesh,config.scalar3d,config.solver,config.output,config.inspect);
            } else if(config.is(PhysicsModel::scalar2d)) {
                if(config.scalar2d.degree==2) {
                    const auto space=partition?eonsim::read_scalar_p2_space(*partition,mesh):eonsim::prepare_scalar_p2_space(mesh,std::vector<int>(mesh.cells2.size(),0),mesh);
                    eonsim::solve_scalar_p2(PETSC_COMM_WORLD,mesh,space,config);
                } else eonsim::solve_scalar2d(PETSC_COMM_WORLD,mesh,config);
            } else if(config.is(PhysicsModel::fsi)) {
                const auto fsi=eonsim::solve_fsi(PETSC_COMM_WORLD,mesh,config);
                if(!config.inspect) {
                    if(progress) progress->stage("output");
                    eonsim::write_fsi_fields(PETSC_COMM_WORLD,config.output,fsi);
                    if(rank==0&&!fsi.solid_fields.empty()) {
                        const auto solid=config.output.parent_path()/(config.output.stem().string()+"_solid.vtu");
                        if(table) std::cout<<"Solid   |  "<<eonsim::output_dataset_path(solid,size).string()<<'\n';
                        if(progress&&progress->file()) *progress->file()<<"solid_output="<<eonsim::output_dataset_path(solid,size)<<'\n';
                    }
                }
            } else if(config.is(PhysicsModel::motion)) {
                if(config.motion.mode==eonsim::MotionConfig::Mode::rigid) {
                    const auto& m=config.motion;
                    eonsim::RigidState state;
                    eonsim::TimeStepper clock(m.dt,m.steps,config.time_control);
                    eonsim::console::StepTable progress(config,clock,rank);
                    while(clock.active()) {
                        const double dt=clock.dt();
                        state=eonsim::rigid_step({m.mass,m.damping,m.stiffness},state,dt,m.force); clock.accept();
                        const int step=clock.step;
                        if(progress.enabled()) progress.row(dt,{},
                            {{"Position",state.position},{"Velocity",state.velocity}});
                        else if(rank==0) std::cout << std::setprecision(16) << "rigid_step=" << step
                            << " time=" << clock.time << " position=" << state.position << " velocity=" << state.velocity << '\n';
                    }
                } else {
                    const auto ale=eonsim::solve_ale(PETSC_COMM_WORLD,mesh,config);
                    eonsim::write_fields(config.output,ale.current_mesh,ale.fields);
                    MPI_Barrier(PETSC_COMM_WORLD);
                    if(rank==0) eonsim::write_field_index(config.output,size,ale.fields);
                }
            } else if(config.is(PhysicsModel::thermoelastic)) {
                const auto result=eonsim::solve_thermoelastic(PETSC_COMM_WORLD,mesh,config);
                local_stage(PETSC_COMM_WORLD,"Thermoelastic VTU piece write",[&] {
                    eonsim::write_fields(config.output,mesh,result.fields,result.cell_fields);
                });
                local_stage(PETSC_COMM_WORLD,"Thermoelastic PVTU index publication",[&] {
                    if(rank==0) eonsim::write_field_index(config.output,size,result.fields,result.cell_fields);
                });
                if(rank==0&&table)
                    eonsim::console::summary("Thermoelastic",{{"T min (K)",result.min_temperature},{"T max (K)",result.max_temperature},
                                             {"Max |u| (m)",result.max_displacement}});
                else if(rank==0) {
                    const auto& c=config.thermoelastic;
                    std::cout<<std::setprecision(16)<<"thermoelastic_steps="<<c.steps<<" time="<<c.steps*c.dt
                             <<" temperature_min="<<result.min_temperature<<" temperature_max="<<result.max_temperature
                             <<" max_displacement="<<result.max_displacement<<'\n';
                }
            } else if(config.is(PhysicsModel::solid)) {
                eonsim::topopt::Result run;
                if(config.solid.topology_optimization)
                    run=eonsim::topopt::optimize(PETSC_COMM_WORLD,mesh,config);
                else run.solid=eonsim::solve_solid(PETSC_COMM_WORLD,mesh,config);
                const auto& solid=run.solid;
                if(vtu_options.hdf5) eonsim::write_fields(config.output,mesh,solid.fields);
                else {
                    local_stage(PETSC_COMM_WORLD,"Solid VTU piece write",[&] {
                        eonsim::write_fields(config.output,mesh,solid.fields,solid.cell_fields);
                    });
                    local_stage(PETSC_COMM_WORLD,"Solid PVTU index publication",[&] {
                        if(rank==0) eonsim::write_field_index(config.output,size,solid.fields,solid.cell_fields);
                    });
                }
                if(config.solid.topology_optimization) local_stage(PETSC_COMM_WORLD,"Topology history",[&] {
                    if(rank==0) {
                        write_topology_history(config.output,run.history);
                        std::cout<<"topopt_stop="<<(run.history.back().converged?"change_tolerance":"iteration_limit")<<'\n';
                    }
                });
                if(config.solid.arc_length) local_stage(PETSC_COMM_WORLD,"Solid arc-length history",[&] {
                    if(rank==0) write_solid_arc(config.output,solid);
                });
                if(rank==0&&table) solid_summary(solid,config.solid);
                else if(rank==0) {
                    std::cout << std::setprecision(16);
                    if(config.solid.boundaries.empty()) {
                        std::cout << "tip_displacement=" << solid.tip_displacement << " reaction_x=" << solid.reaction_x;
                        if(!config.solid.transient && config.solid.law==eonsim::SolidLaw::linear && config.solid.regions.empty())
                            std::cout << " displacement_max_error=" << solid.displacement_error;
                        std::cout << '\n';
                    } else {
                        constexpr char axes[]="xyz";
                        for(const auto& b:solid.boundaries) {
                            std::cout << "solid_boundary_tag=" << b.tag << " reference_area=" << b.reference_area;
                            for(int c=0;c<eonsim::Space3::dimension;++c)
                                std::cout << " mean_displacement_" << axes[c] << '=' << b.mean_displacement[c]
                                    << " mean_velocity_" << axes[c] << '=' << b.mean_velocity[c];
                            for(int c=0;c<eonsim::Space3::dimension;++c) if(b.constrained[c])
                                std::cout << " reaction_" << axes[c] << '=' << b.reaction[c];
                            std::cout << '\n';
                        }
                        for(int c=0;c<eonsim::Space3::dimension;++c)
                            std::cout << (c?" ":"") << "support_reaction_" << axes[c] << '=' << solid.support_reaction[c];
                        std::cout << '\n';
                    }
                }
            } else if(config.is(PhysicsModel::fluid)) {
                const auto fluid=eonsim::solve_fluid(PETSC_COMM_WORLD,mesh,config);
                if(!config.inspect) {
                    if(progress) progress->stage("output");
                    if(vtu_options.hdf5||size==1) eonsim::write_fields(config.output,mesh,fluid.fields);
                    else try {
                        eonsim::write_parallel_vtu(PETSC_COMM_WORLD,config.output,mesh,fluid.fields);
                    } catch(const std::exception& error) {
                        // All ranks have completed rollback. Let rank zero flush
                        // the failure record before another rank aborts the job.
                        close_log(false,error.what());
                        check(PETSC_COMM_WORLD,MPI_Barrier(PETSC_COMM_WORLD));
                        throw;
                    }
                    if(rank==0&&table) {
                        flow_summary(fluid);
                        eonsim::write_fluid_domain_report(std::cout,fluid.domains);
                    }
                    const auto write_flow=[&](std::ostream& out) {
                        out << std::setprecision(16);
                        if(config.fluid.boundaries.empty()) {
                            out << "inlet_flow=" << fluid.inlet_flow
                                << " outlet_flow=" << fluid.outlet_flow << " pressure_drop=" << fluid.pressure_drop
                                << " velocity_l2_error=" << fluid.velocity_error << " divergence_l2=" << fluid.divergence
                                << '\n';
                        } else {
                            double net=0;
                            for(const auto& b:fluid.boundaries) {
                                net+=b.flow;
                                out << "boundary_tag=" << b.tag << " area=" << b.area << " outward_flow=" << b.flow
                                    << " mean_pressure=" << b.pressure << '\n';
                            }
                            out << "net_outward_flow=" << net << " divergence_l2=" << fluid.divergence << '\n';
                            eonsim::write_fluid_domain_report(out,fluid.domains);
                        }
                    };
                    if(rank==0&&!table) write_flow(std::cout);
                    if(progress&&progress->file()) write_flow(*progress->file());
                }
            } else {
            const auto result = eonsim::solve_poisson(PETSC_COMM_WORLD, mesh, config, diagnostics == "full");
            if(!config.inspect) {
            const auto output_begin = Clock::now();
            eonsim::write_vtu(config.output, mesh, result.linear.values, result.exact_values);
            MPI_Barrier(PETSC_COMM_WORLD);
            if (rank == 0) eonsim::write_pvtu(config.output, size);
            const double output_seconds = std::chrono::duration<double>(Clock::now()-output_begin).count();
            char version[256]{};
            std::array<char, MPI_MAX_LIBRARY_VERSION_STRING> mpi_version{};
            eonsim::GlobalId total_faces=0;
            if(!table) {
                EONSIM_PETSC(PetscGetVersion(version, sizeof(version)));
                int mpi_length=0;
                check(PETSC_COMM_WORLD,MPI_Get_library_version(mpi_version.data(),&mpi_length));
                EONSIM_PETSC(PetscSynchronizedPrintf(PETSC_COMM_WORLD, "rank=%d local_nodes=%zu local_cells=%zu owned=%zu ghost=%zu\n",
                    rank, mesh.nodes.size(), mesh.general3d?mesh.cells3.size():mesh.cells.size(), mesh.owned_nodes, mesh.nodes.size()-mesh.owned_nodes));
                EONSIM_PETSC(PetscSynchronizedFlush(PETSC_COMM_WORLD, PETSC_STDOUT));
                const eonsim::GlobalId faces=mesh.general3d?mesh.faces3.size():mesh.boundary.size();
                check(PETSC_COMM_WORLD,MPI_Allreduce(&faces,&total_faces,1,MPI_INT64_T,MPI_SUM,PETSC_COMM_WORLD));
            }
            double local_times[] = {input_seconds, result.prepare_seconds, result.assembly_seconds, result.solve_seconds, result.error_seconds, output_seconds};
            double max_times[6]{};
            MPI_Allreduce(local_times, max_times, 6, MPI_DOUBLE, MPI_MAX, PETSC_COMM_WORLD);
            if(rank==0&&table) {
                using eonsim::console::summary;
                eonsim::console::linear(mesh.global_nodes,result.linear.iterations,result.linear.true_residual);
                std::cout<<"Solver  |  "<<result.linear.ksp_type<<" + "<<result.linear.pc_type
                         <<"  |  "<<result.linear.reason<<'\n';
                summary("Error",{{"L2",result.l2_error},{"H1 seminorm",result.h1_seminorm_error},{"Boundary max",result.boundary_max_error}});
                summary("Max rank (s)",{{"Assembly",max_times[2]},{"Solve",max_times[3]},{"Output",max_times[5]}});
            } else if (rank == 0) std::cout << std::setprecision(16)
                << "EONSim P1 | build=" << EONSIM_BUILD_TYPE << " MHPC_DEBUG=" << MHPC_DEBUG << " ranks=" << size << '\n'
                << version << '\n' << mpi_version.data() << '\n'
                << "PETSc scalar=real-double index_bits=" << 8*sizeof(PetscInt)
                << " mesh_id_bits=" << 8*sizeof(eonsim::GlobalId) << '\n'
                << "thread_limits OMP=" << std::getenv("OMP_NUM_THREADS")
                << " OPENBLAS=" << std::getenv("OPENBLAS_NUM_THREADS") << " MKL=" << std::getenv("MKL_NUM_THREADS") << '\n'
                << "case=" << std::filesystem::absolute(*case_file) << " mesh=" << config.mesh << '\n'
                << "nodes=" << mesh.global_nodes << " cells=" << mesh.global_cells << " boundary_faces=" << total_faces
                << " owned=" << mesh.global_nodes << " constrained=" << result.constrained_dofs
                << " nnz=" << result.linear.nonzeros << '\n'
                << "ksp=" << result.linear.ksp_type << " pc=" << result.linear.pc_type
                << " reason=" << result.linear.reason << " iterations=" << result.linear.iterations << '\n'
                << "rtol=" << result.linear.relative_tolerance << " atol=" << result.linear.absolute_tolerance
                << " true_residual=" << result.linear.true_residual << " rhs_norm=" << result.linear.rhs_norm << '\n'
                << "volume=" << result.volume << " solution_integral=" << result.solution_integral
                << " l2_error=" << result.l2_error << " h1_seminorm_error=" << result.h1_seminorm_error
                << " boundary_max_error=" << result.boundary_max_error << '\n'
                << "seconds(max_rank) input=" << max_times[0] << " prepare=" << max_times[1]
                << " assembly=" << max_times[2] << " solve=" << max_times[3]
                << " error=" << max_times[4] << " output=" << max_times[5] << '\n'
                << "output=" << config.output << '\n';
            }
            }
            if(progress) {
                if(auto* out=progress->file()) *out<<"output="<<eonsim::output_dataset_path(config.output,size)<<'\n';
                progress->finish(PETSC_COMM_WORLD,std::chrono::duration<double>(Clock::now()-begin).count());
            }
            if(!config.inspect&&!table) {
                PetscBool costs=PETSC_FALSE;
                EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_cost_report",&costs,nullptr));
                if(costs) {
                    double elapsed=std::chrono::duration<double>(Clock::now()-begin).count(),maximum=0;
                    check(PETSC_COMM_WORLD,MPI_Reduce(&elapsed,&maximum,1,MPI_DOUBLE,MPI_MAX,0,PETSC_COMM_WORLD));
                    if(rank==0) std::cout<<"run_cost wall_s="<<std::setprecision(17)<<maximum<<'\n';
                }
            }
            if(table&&rank==0) {
                if(!config.is(PhysicsModel::scalar2d)&&
                   (!config.is(PhysicsModel::motion)||config.motion.mode!=eonsim::MotionConfig::Mode::rigid))
                    std::cout<<(config.is(PhysicsModel::fsi)?"Fluid   |  ":"Output  |  ")<<eonsim::output_dataset_path(config.output,size).string()<<'\n';
                const double elapsed=std::chrono::duration<double>(Clock::now()-begin).count();
                std::ostringstream done;
                done<<(config.stop_after?"[OK] Elapsed ":"[OK] Completed in ")
                    <<std::fixed<<std::setprecision(3)<<elapsed<<" s\n";
                completion=done.str();
            }
            }
            if(rank==0&&!config.inspect&&!table&&completion.empty()) completion="status=success\n";
        }
        if(!stdout_ok()) throw std::runtime_error("Cannot write solver log to stdout");
    } catch (const std::exception& error) {
        close_log(false,error.what());
        std::cerr << "EONSim rank "+std::to_string(rank)+": "+error.what()+"\nstatus=failed\n";
        status = 1;
        if (size > 1) MPI_Abort(PETSC_COMM_WORLD, status);
    }
    // Successful ranks finalize together; unrecoverable distributed failures abort the job.
    // PETSc may fail while closing viewers. Never promise success before that.
    const auto finalize_error=PetscFinalize();
    if(!status&&finalize_error) {
        close_log(false,"PetscFinalize failed");
        std::cerr<<"EONSim rank "<<rank<<": PetscFinalize failed (code "<<finalize_error<<")\nstatus=failed\n";
        return 1;
    }
    if(!status&&!completion.empty()) {
        if(!stdout_ok()) {
            close_log(false,"Cannot write final log to stdout");
            std::cerr<<"EONSim rank "<<rank<<": Cannot write final log to stdout\nstatus=failed\n";
            return 1;
        }
        if(!close_log(true)) return 1;
        std::cout<<completion;
        if(!stdout_ok()) {
            std::cerr<<"EONSim rank "<<rank<<": Cannot write final log to stdout\nstatus=failed\n";
            return 1;
        }
    }
    return status;
}
