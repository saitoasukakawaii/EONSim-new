#pragma once
/** @file Run-local diagnostics shared by the fluid and monolithic FSI drivers. */
#include <mpi.h>
#include <memory>
#include <ostream>
#include <string>
#include <string_view>

namespace eonsim {
struct ProgressOptions {
    bool table=false,phases=false,convergence=false,physics=false;
    double heartbeat=0;
    std::string path;
    bool block_iterations=false;
    bool enabled() const { return phases||convergence||physics||heartbeat>0||!path.empty(); }
};

class SolveProgress {
    struct Impl;
    std::unique_ptr<Impl> state_;
public:
    SolveProgress(MPI_Comm comm,ProgressOptions options,const char* model);
    ~SolveProgress();
    bool profiling() const noexcept;
    bool physics() const noexcept;
    std::ostream* file() noexcept;
    void input_complete(double seconds) noexcept;

    // No MPI or PETSc operations in monitor callbacks. Stage names are literals.
    void stage(const char* name) noexcept;
    void iteration(long long iteration,double norm) noexcept;
    void elements(double kernels,double insert,double batch=0) noexcept;
    void nonlinear(double wall,double assembly,double callback,double ghost,double finalize_assembly,
                   double constraints,double linear,double jacobian,double residual) noexcept;

    void begin(int step,double dt);
    void reject(std::string_view reason);
    void accepted(MPI_Comm comm,double time,long long iterations,long long ksp,double residual,bool sampled);
    void finish(MPI_Comm comm,double elapsed);
    void close(bool success,std::string_view error={});
};
} // namespace eonsim
