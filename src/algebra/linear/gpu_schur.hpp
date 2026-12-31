#pragma once
#include "gpu_operator.hpp"
#include <memory>

namespace eonsim::gpu {
class Aij;
/// One instance per right-preconditioned FGMRES. PETSc owns setup of the
/// FULL/SELFP tree. Every apply consumes and writes owned device entries.
class Schur {
    struct Plan;
    std::unique_ptr<Plan> plan;
public:
    Schur(const Team&,Stream&,Aij&,bool report);
    ~Schur();
    void prepare(PC);
    void apply(const double* rhs,double* result);
    double check_fields(Vec reference,Vec difference);
    void report(double check_error);
    SparseStorage storage() const;
    std::size_t bytes() const;
    std::size_t halo_bytes() const;
};
} // namespace eonsim::gpu
