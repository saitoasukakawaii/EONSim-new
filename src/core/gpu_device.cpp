#include "gpu_device.hpp"
#include "collective_stage.hpp"
#include "eonsim/linear_system.hpp"
#include <charconv>
#include <cstdlib>
#include <cstring>
#include <string_view>
#ifdef EONSIM_HAVE_CUDA
#include "gpu_memory.hpp"
#endif

namespace eonsim::gpu {
Options options(MPI_Comm comm) {
    PetscBool enabled=PETSC_FALSE,report=PETSC_FALSE,has_device=PETSC_FALSE,assembly=PETSC_FALSE;
    PetscBool schur=PETSC_FALSE,verify=PETSC_FALSE,sell=PETSC_FALSE;
    PetscBool has_c=PETSC_FALSE,has_sigma=PETSC_FALSE,share=PETSC_TRUE,has_share=PETSC_FALSE;
    const char *height=nullptr,*scope=nullptr;
    int device=-1;
    const char* text=nullptr;
    const bool invalid=PetscOptionsGetBool(nullptr,nullptr,"-eon_gpu",&enabled,nullptr)||
        PetscOptionsGetBool(nullptr,nullptr,"-eon_gpu_report",&report,nullptr)||
        PetscOptionsGetBool(nullptr,nullptr,"-fsi_gpu_assembly",&assembly,nullptr)||
        PetscOptionsGetBool(nullptr,nullptr,"-eon_gpu_schur",&schur,nullptr)||
        PetscOptionsGetBool(nullptr,nullptr,"-eon_gpu_schur_check",&verify,nullptr)||
        PetscOptionsGetBool(nullptr,nullptr,"-eon_gpu_sell",&sell,nullptr)||
        PetscOptionsGetBool(nullptr,nullptr,"-eon_gpu_sell_share_columns",&share,&has_share)||
        PetscOptionsFindPair(nullptr,nullptr,"-eon_gpu_sell_c",&height,&has_c)||
        PetscOptionsFindPair(nullptr,nullptr,"-eon_gpu_sell_sigma",&scope,&has_sigma)||
        PetscOptionsFindPair(nullptr,nullptr,"-eon_gpu_device",&text,&has_device);
    const auto number=[](const char* input) {
        const std::string_view value=input?input:"";
        int result=0;
        const auto parsed=std::from_chars(value.data(),value.data()+value.size(),result);
        return parsed.ec==std::errc{}&&parsed.ptr==value.data()+value.size()&&result>=0?result:-2;
    };
    if(has_device) device=number(text);
    const SellOptions layout{has_c?number(height):sell?32:0,has_sigma?number(scope):sell?256:1,sell&&share};
    // Library clients can bypass main's agreement on the option database.
    // A device index can differ by rank. The execution and printing modes
    // must agree before any rank enters a GPU-specific collective.
    enum { solve_on,solve_off,report_on,report_off,assembly_on,assembly_off,schur_on,schur_off,
           verify_on,verify_off,bad_index,device_set,bad_option,sell_on,sell_off,bad_sell,
           share_on,share_off,c_max,c_min,sigma_max,sigma_min,count };
    int votes[count]={enabled,!enabled,report,!report,assembly,!assembly,schur,!schur,verify,!verify,
                      device==-2,has_device,invalid,sell,!sell,
                      !layout.valid()||(sell?!layout.height:has_c||has_sigma||has_share),
                      layout.share,!layout.share,layout.height,~layout.height,layout.sigma,~layout.sigma};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,votes,count,MPI_INT,MPI_MAX,comm));
    if(votes[bad_option]) throw std::runtime_error("Invalid GPU option (-eon_gpu, -eon_gpu_report, -eon_gpu_schur, -eon_gpu_schur_check, -eon_gpu_sell or -fsi_gpu_assembly)");
    if(votes[bad_sell])
        throw std::runtime_error("SELL parameters require -eon_gpu_sell, -eon_gpu_sell_c 1..256, -eon_gpu_sell_sigma >= 1 and -eon_gpu_sell_share_columns true|false");
    if((votes[solve_on]&&votes[solve_off])||(votes[report_on]&&votes[report_off])||
       (votes[assembly_on]&&votes[assembly_off])||(votes[schur_on]&&votes[schur_off])||
       (votes[verify_on]&&votes[verify_off])||(votes[sell_on]&&votes[sell_off])||
       (votes[share_on]&&votes[share_off])||
       votes[c_max]!=~votes[c_min]||votes[sigma_max]!=~votes[sigma_min])
        throw std::runtime_error("Inconsistent GPU options across ranks");
    if(verify&&!schur) throw std::runtime_error("-eon_gpu_schur_check requires -eon_gpu_schur");
    if(schur&&!enabled) throw std::runtime_error("-eon_gpu_schur requires -eon_gpu");
    if(sell&&!enabled) throw std::runtime_error("-eon_gpu_sell requires -eon_gpu");
    if(votes[bad_index]) throw std::runtime_error("-eon_gpu_device expects a nonnegative visible CUDA device index");
    if(!enabled&&!assembly&&(report||votes[device_set]))
        throw std::runtime_error("-eon_gpu_device and -eon_gpu_report require -eon_gpu or -fsi_gpu_assembly");
#ifndef EONSIM_HAVE_CUDA
    if(enabled||assembly) throw std::runtime_error("GPU execution requires a CUDA build (-DEONSIM_ENABLE_CUDA=ON)");
#endif
    return {bool(enabled),bool(report),device,bool(assembly),bool(schur),bool(verify),layout};
}

int select_device(MPI_Comm comm,const Options& opt,const char* role) {
#ifdef EONSIM_HAVE_CUDA
    MPI_Comm node=MPI_COMM_NULL;
    int rank,local;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_split_type(comm,MPI_COMM_TYPE_SHARED,rank,MPI_INFO_NULL,&node));
    collective::check(comm,MPI_Comm_rank(node,&local));
    collective::check(comm,MPI_Comm_free(&node));
    int device=opt.device;
    cudaDeviceProp prop{};
    collective::local_stage(comm,"CUDA device selection",[&] {
        // An explicitly empty mask means no device. Some WSL drivers abort
        // inside cuInit instead of returning cudaErrorNoDevice for these masks.
        const char* visible=std::getenv("CUDA_VISIBLE_DEVICES");
        if(visible&&(!*visible||!std::strcmp(visible,"-1")))
            throw std::runtime_error("No visible CUDA device for GPU execution (CUDA_VISIBLE_DEVICES)");
        int count=0;
        check(cudaGetDeviceCount(&count),"cudaGetDeviceCount");
        if(!count) throw std::runtime_error("No visible CUDA device for GPU execution");
        if(device<0) device=local%count;
        if(device>=count) throw std::runtime_error("-eon_gpu_device exceeds the number of visible CUDA devices");
        DeviceScope selected(device);
        check(cudaGetDeviceProperties(&prop,device),"cudaGetDeviceProperties");
    });
    if(opt.report) {
        EONSIM_PETSC(PetscSynchronizedPrintf(comm,
            "gpu_device rank=%d local_rank=%d device=%d name=\"%s\" sm=%d%d backend=cuda precision=fp64 role=%s\n",
            rank,local,device,prop.name,prop.major,prop.minor,role));
        EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    }
    return device;
#else
    (void)comm; (void)opt; (void)role;
    throw std::runtime_error("GPU execution requires a CUDA build (-DEONSIM_ENABLE_CUDA=ON)");
#endif
}
} // namespace eonsim::gpu
