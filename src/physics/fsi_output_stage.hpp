#pragma once
#include <mpi.h>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>

namespace eonsim::fsi_output_detail {
// Each phase contains only local work; propagate its first failure before peers
// enter another collective or publish an index. I/O is fatal, never StepRejected.
template<class Work> void output_stage(MPI_Comm comm,const char* phase,const Work& work) {
    int rank; MPI_Comm_rank(comm,&rank); std::string error;
    try {work();} catch(const std::exception& e) {error=e.what();}
    int failed=error.empty()?std::numeric_limits<int>::max():rank,first;
    MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm);
    if(first==std::numeric_limits<int>::max()) return;
    int length=static_cast<int>(error.size()); MPI_Bcast(&length,1,MPI_INT,first,comm);
    error.resize(length); MPI_Bcast(error.data(),length,MPI_CHAR,first,comm);
    throw std::runtime_error(std::string("FSI ")+phase+" failed on rank "+std::to_string(first)+": "+error);
}
} // namespace eonsim::fsi_output_detail
