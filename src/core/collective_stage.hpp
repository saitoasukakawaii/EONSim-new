#pragma once
#include <mpi.h>

#include <array>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>

namespace eonsim::collective {

/// MPI errors need job-level handling. Further agreement on this communicator
/// may itself hang when only a subset has returned from the failed call.
inline void check(MPI_Comm comm,int result) {
    if(result==MPI_SUCCESS) return;
    MPI_Abort(comm,result);
    throw std::runtime_error("MPI operation failed");
}

/// Work must be local (no collectives). Share one bounded failure description
/// before peers enter the next phase. This is for fatal errors, not step retry.
template<class Work>
void local_stage(MPI_Comm comm,const std::string& phase,Work&& work) {
    constexpr int success=std::numeric_limits<int>::max();
    int failed=success,first=success;
    std::array<char,4097> reason;
    try {
        work();
    } catch(...) {
        check(comm,MPI_Comm_rank(comm,&failed));
        // A failing allocator must not prevent agreement on the first rank.
        reason.fill(0);
        try { throw; }
        catch(const std::exception& e) { std::snprintf(reason.data(),reason.size(),"%s",e.what()); }
        catch(...) { std::snprintf(reason.data(),reason.size(),"unknown exception"); }
    }
    check(comm,MPI_Allreduce(&failed,&first,1,MPI_INT,MPI_MIN,comm));
    if(first==success) return;
    check(comm,MPI_Bcast(reason.data(),static_cast<int>(reason.size()),MPI_CHAR,first,comm));
    throw std::runtime_error(phase+" failed on rank "+std::to_string(first)+": "+reason.data());
}

// Only rank-local work belongs here. A fatal error on any rank takes
// precedence over retry, even if another rank rejected its trial.
template<class Retry,class Work>
void trial_stage(MPI_Comm comm,const std::string& phase,Work&& work) {
    int rejected=0,any=0;
    collective::local_stage(comm,phase,[&] {
        try { work(); }
        catch(const Retry&) { rejected=1; }
    });
    collective::check(comm,MPI_Allreduce(&rejected,&any,1,MPI_INT,MPI_MAX,comm));
    if(any) throw Retry(phase+" rejected on at least one rank");
}

} // namespace eonsim::collective
