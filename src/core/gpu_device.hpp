#pragma once
#include <mpi.h>

namespace eonsim::gpu {
struct SellOptions {
    int height=0; // zero keeps the CSR representation
    int sigma=1;
    bool share=false;
    bool valid() const { return height>=0&&height<=256&&sigma>0&&(height||(sigma==1&&!share)); }
};

struct Options {
    bool enabled=false,report=false;
    int device=-1; // -1 selects by node-local rank within the visible set.
    bool fsi_assembly=false;
    bool schur=false,check_schur=false;
    SellOptions sell;
};

/// Collective. Explicit GPU requests fail if the build has no CUDA support.
Options options(MPI_Comm comm);

/// Select and validate on every rank before starting any solver or assembly work.
int select_device(MPI_Comm comm,const Options& options,const char* role);
} // namespace eonsim::gpu
