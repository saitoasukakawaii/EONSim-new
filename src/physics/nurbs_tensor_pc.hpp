#pragma once
#include "nurbs_block_pc.hpp"
#include "nurbs_impedance.hpp"

namespace eonsim::iga::detail {

// A persistent scatter maps the owner vector to consecutive patch slots,
// including repeated trace entries. Only the Q1 matrix is registered for COO.
class TensorPc {
public:
    TensorPc(MPI_Comm comm,const AlgebraLayout& layout,const std::vector<LocalFsiPatch>& pairs,
             const std::vector<std::vector<PetscInt>>& rows,bool blocks);
    void begin_step(double dt,const std::vector<PetscInt>& constraints,const std::vector<double>& prescribed,
                    const std::vector<int>& tags,std::vector<FixedOutlet>& outlets);
    void install(KSP ksp);
    void report(FsiStepResult& result) const;
private:
    struct Shell;
    std::unique_ptr<Q1BlockPc> blocks_;
    ImpedancePc impedance_;
    std::vector<PetscInt> rigid_seams_;
    void transfer(Vec in,Vec out,bool dual);
    void assemble(Vec dest);
    static PetscErrorCode apply(PC shell,Vec in,Vec out);
    MPI_Comm comm_;
    PetscInt begin_,owned_,calls_=0;
    double dt_=0.;
    std::vector<GrevilleInverse> transforms_;
    std::vector<std::size_t> sizes_;
    std::vector<double> patch_,multiplicity_;
    std::vector<unsigned char> constrained_;
    PetscOwner<Vec,VecDestroy> local_,work_,rhs_,solution_;
    PetscOwner<VecScatter,VecScatterDestroy> scatter_;
};
} // namespace eonsim::iga::detail
