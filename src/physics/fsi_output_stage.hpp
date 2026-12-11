#pragma once
#include "../core/collective_stage.hpp"

namespace eonsim::fsi_output_detail {
// Each phase contains only local work; propagate its first failure before peers
// enter another collective or publish an index. I/O is fatal, never StepRejected.
template<class Work> void output_stage(MPI_Comm comm,const char* phase,const Work& work) {
    collective::local_stage(comm,std::string("FSI ")+phase,work);
}
} // namespace eonsim::fsi_output_detail
