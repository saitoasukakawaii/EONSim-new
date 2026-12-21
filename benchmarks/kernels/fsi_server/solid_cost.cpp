// Offline cost experiment on a saved real structural block. The MATIS is a
// surrogate: subdomain matrices cannot be recovered from assembled S alone.
// mpicxx -O3 -std=c++17 solid_cost.cpp $(pkg-config --cflags --libs PETSc) -o solid_cost
// OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 mpiexec -n 64 ./solid_cost -matrix S.bin -repeats 12
// Optional -ownership counts.txt restores the original contiguous row partition
// (one nonnegative row count per MPI rank, including ranks with no solid rows).
#include <petscksp.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#if !defined(PETSC_HAVE_MUMPS) || defined(PETSC_USE_COMPLEX) || !defined(PETSC_USE_REAL_DOUBLE)
#error "solid_cost needs real double PETSc with MUMPS"
#endif

namespace {
PetscInt read_counts(const char *path, std::vector<PetscInt>& counts)
{
    std::ifstream input(path);
    std::string line;
    PetscInt total=0;
    for (auto& count : counts) {
        if (!std::getline(input,line)) return -1;
        std::istringstream row(line);
        char extra;
        if (!(row>>count) || count<0 || (row>>extra) ||
            count>std::numeric_limits<PetscInt>::max()-total) return -1;
        total+=count;
    }
    if (std::getline(input,line) || input.bad()) return -1;
    return total;
}

// Use a complete symmetric-indefinite factorization with pivot counting.
// Never tell MUMPS the matrix is positive definite before this check.
PetscErrorCode inertia(Mat a, PetscBool *positive)
{
    PetscFunctionBeginUser;
    Mat f;
    MatFactorInfo info;
    MatFactorError error;
    PetscInt n, neg = -1, zero = -1, pos = -1;
    PetscCall(MatGetSize(a, &n, nullptr));
    PetscCall(MatFactorInfoInitialize(&info));
    PetscCall(MatGetFactor(a, MATSOLVERMUMPS, MAT_FACTOR_CHOLESKY, &f));
    PetscCall(MatMumpsSetIcntl(f, 13, 1)); // reliable inertia on the root
    PetscCall(MatMumpsSetIcntl(f, 24, 1)); // detect null pivots
    PetscCall(MatCholeskyFactorSymbolic(f, a, nullptr, &info));
    PetscCall(MatCholeskyFactorNumeric(f, a, &info));
    PetscCall(MatFactorGetError(f, &error));
    if (error == MAT_FACTOR_NOERROR) PetscCall(MatGetInertia(f, &neg, &zero, &pos));
    *positive = PetscBool(neg == 0 && zero == 0 && pos == n);
    PetscCall(MatDestroy(&f));
    PetscFunctionReturn(PETSC_SUCCESS);
}

// If factorization did not certify SPD, increase only the necessary diagonal
// entries. Re-read the matrix and check the strict Gershgorin bound.
PetscErrorCode stabilize(Mat a, PetscBool *positive, PetscReal *max_delta)
{
    PetscFunctionBeginUser;
    Vec shift;
    PetscInt n;
    PetscReal scale;
    PetscCall(MatGetSize(a, &n, nullptr));
    PetscCall(MatNorm(a, NORM_INFINITY, &scale));
    PetscCall(MatCreateVecs(a, &shift, nullptr));
    for (int pass=0; pass<2; ++pass) {
        PetscScalar *d;
        PetscCall(VecGetArray(shift, &d));
        *positive = PETSC_TRUE;
        for (PetscInt i=0; i<n; ++i) {
            PetscInt count;
            const PetscInt *cols;
            const PetscScalar *vals;
            PetscCall(MatGetRow(a, i, &count, &cols, &vals));
            double diag=0, off=0;
            for (PetscInt k=0; k<count; ++k) {
                if (cols[k]==i) diag=vals[k];
                else off+=std::abs(vals[k]);
            }
            PetscCall(MatRestoreRow(a, i, &count, &cols, &vals));
            if (!(diag>off && std::isfinite(diag))) *positive=PETSC_FALSE;
            d[i]=std::max(0., off+1.e-7*scale-diag);
            *max_delta=std::max(*max_delta, d[i]);
        }
        PetscCall(VecRestoreArray(shift, &d));
        if (*positive || pass) break;
        PetscCall(MatSetOption(a, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
        PetscCall(MatDiagonalSet(a, shift, ADD_VALUES));
    }
    PetscCall(VecDestroy(&shift));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode surrogate(Mat s, PetscReal norm, Mat *bddc, Mat *assembled)
{
    PetscFunctionBeginUser;
    MPI_Comm comm=PetscObjectComm((PetscObject)s);
    Mat h, *parts;
    IS is;
    PetscInt begin, end, n, m;
    PetscCall(MatGetOwnershipRange(s, &begin, &end));
    PetscCall(MatGetSize(s, &n, nullptr));
    PetscCall(MatTranspose(s, MAT_INITIAL_MATRIX, &h));
    PetscCall(MatAXPY(h, 1., s, DIFFERENT_NONZERO_PATTERN));
    PetscCall(MatScale(h, .5));
    PetscCall(ISCreateStride(PETSC_COMM_SELF, end-begin, begin, 1, &is));
    PetscCall(MatIncreaseOverlap(h, 1, &is, 1));
    PetscCall(ISSortRemoveDups(is));
    PetscCall(ISGetLocalSize(is, &m));
    PetscCall(MatCreateSubMatrices(h, 1, &is, &is, MAT_INITIAL_MATRIX, &parts));

    // For restrictions R_i, sum_i R_i^T D_i^2 R_i = I. Congruence by D_i
    // preserves SPD, and summing contributions preserves the diagonal before
    // stabilization. Overlap generally changes off-diagonals; measure this.
    Mat a=parts[0];
    Vec counts, d;
    VecScatter scatter;
    PetscCall(MatCreateVecs(h, &counts, nullptr));
    PetscCall(MatDestroy(&h));
    PetscCall(MatCreateVecs(a, &d, nullptr));
    PetscCall(VecScatterCreate(counts, is, d, nullptr, &scatter));
    PetscCall(VecSet(counts, 0));
    PetscCall(VecSet(d, 1));
    PetscCall(VecScatterBegin(scatter, d, counts, ADD_VALUES, SCATTER_REVERSE));
    PetscCall(VecScatterEnd(scatter, d, counts, ADD_VALUES, SCATTER_REVERSE));
    PetscCall(VecScatterBegin(scatter, counts, d, INSERT_VALUES, SCATTER_FORWARD));
    PetscCall(VecScatterEnd(scatter, counts, d, INSERT_VALUES, SCATTER_FORWARD));
    PetscCall(VecScatterDestroy(&scatter));
    PetscCall(VecDestroy(&counts));
    PetscInt shared=0;
    const PetscScalar *mult;
    PetscCall(VecGetArrayRead(d, &mult));
    for (PetscInt i=0; i<m; ++i) shared+=mult[i]>1.;
    PetscCall(VecRestoreArrayRead(d, &mult));
    PetscCall(VecSqrtAbs(d));
    PetscCall(VecReciprocal(d));
    PetscCall(MatDiagonalScale(a, d, d));
    PetscCall(VecDestroy(&d));
    // Symmetrize floating-point roundoff from left/right diagonal scaling.
    Mat at;
    PetscCall(MatTranspose(a, MAT_INITIAL_MATRIX, &at));
    PetscCall(MatAXPY(a, 1., at, SAME_NONZERO_PATTERN));
    PetscCall(MatScale(a, .5));
    PetscCall(MatDestroy(&at));

    // An empty rank contributes the zero-dimensional form and has no pivots.
    PetscBool sym=PETSC_TRUE, positive=PetscBool(m==0);
    PetscReal delta=0;
    if (m>0) PetscCall(MatIsSymmetric(a, 0., &sym));
    if (sym && m>0) PetscCall(inertia(a, &positive));
    PetscInt stats[]={m,shared}, maxima[2], failed=!positive, failures;
    if (sym && !positive) PetscCall(stabilize(a, &positive, &delta));
    PetscInt invalid=!positive || !sym, total;
    PetscReal max_delta;
    PetscCallMPI(MPI_Allreduce(stats, maxima, 2, MPIU_INT, MPI_MAX, comm));
    PetscCallMPI(MPI_Allreduce(&failed, &failures, 1, MPIU_INT, MPI_SUM, comm));
    PetscCallMPI(MPI_Allreduce(&invalid, &total, 1, MPIU_INT, MPI_SUM, comm));
    PetscCallMPI(MPI_Allreduce(&delta, &max_delta, 1, MPIU_REAL, MPI_MAX, comm));
    PetscCall(PetscPrintf(comm,"solid_spd max_local=%" PetscInt_FMT " max_shared=%" PetscInt_FMT
                         " inertia_fallbacks=%" PetscInt_FMT " max_diag_shift=%.12g uncertified=%" PetscInt_FMT "\n",
                         maxima[0], maxima[1], failures, max_delta, total));
    PetscCheck(!total, comm, PETSC_ERR_ARG_WRONG, "Cannot certify SPD on all subdomains, refusing BDDC");
    PetscCall(MatSetOption(a, MAT_SPD, PETSC_TRUE));
    const PetscInt *ids;
    ISLocalToGlobalMapping map;
    PetscCall(ISGetIndices(is, &ids));
    PetscCall(ISLocalToGlobalMappingCreate(comm, 1, m, ids, PETSC_COPY_VALUES, &map));
    PetscCall(ISRestoreIndices(is, &ids));
    PetscCall(ISDestroy(&is));
    PetscCall(MatCreateIS(comm, 1, end-begin, end-begin, n, n, map, map, bddc));
    PetscCall(ISLocalToGlobalMappingDestroy(&map));
    PetscCall(MatISSetLocalMat(*bddc, a));
    PetscCall(MatDestroySubMatrices(1, &parts));
    PetscCall(MatAssemblyBegin(*bddc, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(*bddc, MAT_FINAL_ASSEMBLY));
    // Every global row occurs at least once, so the sum of these SPD forms
    // is itself SPD. ASM and BDDC now share the same surrogate.
    PetscCall(MatSetOption(*bddc, MAT_SPD, PETSC_TRUE));
    PetscCall(MatConvert(*bddc, MATAIJ, MAT_INITIAL_MATRIX, assembled));
    Mat diff;
    PetscReal err;
    PetscCall(MatDuplicate(*assembled, MAT_COPY_VALUES, &diff));
    PetscCall(MatAXPY(diff, -1., s, DIFFERENT_NONZERO_PATTERN));
    PetscCall(MatNorm(diff, NORM_FROBENIUS, &err));
    PetscCall(MatDestroy(&diff));
    PetscCall(PetscPrintf(comm,"solid_surrogate relative_frobenius=%.12g\n",err/norm));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode residual(Mat a, Vec b, Vec x, Vec work, PetscReal *norm)
{
    PetscFunctionBeginUser;
    PetscCall(MatMult(a, x, work));
    PetscCall(VecAXPY(work, -1., b));
    PetscCall(VecNorm(work, NORM_2, norm)); // b has unit 2-norm
    PetscCheck(std::isfinite(*norm), PetscObjectComm((PetscObject)a), PETSC_ERR_FP, "Non-finite residual");
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode measure(const char *label, Mat s, Mat p, Mat op, Vec b, PetscInt repeats, bool adaptive)
{
    PetscFunctionBeginUser;
    MPI_Comm comm=PetscObjectComm((PetscObject)s);
    PC pc;
    Vec x, work;
    PetscCall(VecDuplicate(b, &x));
    PetscCall(VecDuplicate(b, &work));
    PetscCallMPI(MPI_Barrier(comm));
    double start=MPI_Wtime();
    PetscCall(PCCreate(comm, &pc));
    PetscCall(PCSetType(pc, adaptive ? PCBDDC : PCASM));
    PetscCall(PCSetOperators(pc, op, op));
    PetscCall(PCSetErrorIfFailure(pc, PETSC_TRUE));
    PetscCall(PCSetFromOptions(pc));
    PetscCall(PCSetUp(pc));
    PetscCall(PCSetUpOnBlocks(pc));
    double setup=MPI_Wtime()-start;
    PetscCall(PCViewFromOptions(pc, nullptr, "-show_pc"));
    PetscCall(PCApply(pc, b, x)); // one untimed warm-up
    PetscCallMPI(MPI_Barrier(comm));
    start=MPI_Wtime();
    for (PetscInt k=0; k<repeats; ++k) PetscCall(PCApply(pc, b, x));
    double times[]={setup, MPI_Wtime()-start}, worst[2];
    PetscCallMPI(MPI_Allreduce(times, worst, 2, MPI_DOUBLE, MPI_MAX, comm));
    PetscReal rs, rp;
    PetscCall(residual(s,b,x,work,&rs));
    PetscCall(residual(p,b,x,work,&rp));
    PetscCall(PetscPrintf(comm,"solid_cost method=%s setup_s=%.9g repeats=%" PetscInt_FMT
                         " apply_total_s=%.9g apply_mean_s=%.9g residual_S=%.12g residual_P=%.12g\n",
                         label, worst[0], repeats, worst[1], worst[1]/repeats, rs, rp));
    PetscCall(PCDestroy(&pc));
    PetscCall(VecDestroy(&work));
    PetscCall(VecDestroy(&x));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode run()
{
    PetscFunctionBeginUser;
    MPI_Comm comm=PETSC_COMM_WORLD;
    PetscMPIInt size;
    PetscCallMPI(MPI_Comm_size(comm,&size));
    char path[PETSC_MAX_PATH_LEN]={}, ownership[PETSC_MAX_PATH_LEN]={};
    PetscBool restore;
    PetscInt repeats=12;
    PetscCall(PetscOptionsGetString(nullptr,nullptr,"-matrix",path,sizeof(path),nullptr));
    PetscCall(PetscOptionsGetString(nullptr,nullptr,"-ownership",ownership,sizeof(ownership),&restore));
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-repeats",&repeats,nullptr));
    PetscCheck(path[0] && repeats>0 && size>=2, comm, PETSC_ERR_USER_INPUT,
               "Run with at least two MPI ranks, -matrix <PETSc binary> and -repeats <positive>");
    PetscViewer viewer;
    Mat s, bddc, p;
    PetscCall(PetscViewerBinaryOpen(comm, path, FILE_MODE_READ, &viewer));
    PetscCall(PetscViewerBinarySetSkipInfo(viewer, PETSC_TRUE));
    PetscCall(MatCreate(comm, &s));
    std::vector<PetscInt> counts;
    PetscInt total=0;
    if (restore) {
        PetscMPIInt rank;
        PetscCallMPI(MPI_Comm_rank(comm,&rank));
        counts.resize(size);
        if (rank==0) total=read_counts(ownership,counts);
        PetscCallMPI(MPI_Bcast(&total,1,MPIU_INT,0,comm));
        PetscCheck(total>0,comm,PETSC_ERR_USER_INPUT,
                   "Cannot read %s as %d nonnegative row counts (one per line) with a positive total",ownership,size);
        PetscCallMPI(MPI_Bcast(counts.data(),size,MPIU_INT,0,comm));
        PetscCall(MatSetSizes(s,counts[rank],counts[rank],total,total));
    }
    PetscCall(MatSetType(s, MATAIJ));
    PetscCall(MatLoad(s, viewer));
    PetscCall(PetscViewerDestroy(&viewer));
    PetscInt n, cols, begin, end;
    PetscReal norm;
    PetscCall(MatGetSize(s, &n, &cols));
    if (restore) {
        const PetscInt *ranges;
        PetscCheck(total==n && total==cols,comm,PETSC_ERR_ARG_SIZ,"Ownership sum differs from matrix dimensions");
        PetscCall(MatGetOwnershipRanges(s,&ranges));
        for (PetscMPIInt r=0; r<size; ++r)
            PetscCheck(ranges[r+1]-ranges[r]==counts[r],comm,PETSC_ERR_ARG_SIZ,"Wrong row partition at rank %d",r);
        PetscCall(PetscPrintf(comm,"solid_ownership min=%" PetscInt_FMT " max=%" PetscInt_FMT " empty=%d\n",
                              *std::min_element(counts.begin(),counts.end()),*std::max_element(counts.begin(),counts.end()),
                              static_cast<int>(std::count(counts.begin(),counts.end(),0))));
    }
    PetscCall(MatNorm(s, NORM_FROBENIUS, &norm));
    PetscCheck(n==cols && (restore || n>=size) && std::isfinite(norm) && norm>0, comm, PETSC_ERR_ARG_WRONG,
               "Require a nonzero finite square matrix and enough rows for the default partition");
    PetscCall(PetscPrintf(comm,"solid_input rows=%" PetscInt_FMT " ranks=%d frobenius=%.12g\n",n,size,norm));
    PetscCallMPI(MPI_Barrier(comm));
    double start=MPI_Wtime();
    PetscCall(surrogate(s, norm, &bddc, &p));
    double elapsed=MPI_Wtime()-start, worst;
    PetscCallMPI(MPI_Allreduce(&elapsed,&worst,1,MPI_DOUBLE,MPI_MAX,comm));
    Vec b, t, u;
    PetscCall(MatCreateVecs(s,&b,&t));
    PetscCall(VecDuplicate(b,&u));
    PetscCall(VecGetOwnershipRange(b,&begin,&end));
    PetscScalar *data;
    PetscCall(VecGetArray(b,&data));
    for (PetscInt i=begin; i<end; ++i) data[i-begin]=std::sin(.137*(i+1))+.5*std::cos(1.731*(i+1));
    PetscCall(VecRestoreArray(b,&data));
    PetscCall(VecNormalize(b,nullptr));
    PetscCall(MatMult(bddc,b,t));
    PetscCall(MatMult(p,b,u));
    PetscReal diff, scale;
    PetscCall(VecNorm(t,NORM_2,&scale));
    PetscCall(VecAXPY(u,-1.,t));
    PetscCall(VecNorm(u,NORM_2,&diff));
    PetscCall(VecDestroy(&u));
    PetscCall(VecDestroy(&t));
    PetscCall(PetscPrintf(comm,"solid_build construction_and_checks_s=%.9g matis_aij_relative=%.12g\n",worst,diff/scale));
    PetscCheck(scale>0 && diff/scale<1.e-10,comm,PETSC_ERR_PLIB,"MATIS and assembled AIJ actions disagree");
    PetscCall(PetscOptionsInsertString(nullptr,
        "-pc_asm_overlap 1 -sub_ksp_type preonly -sub_pc_type icc -sub_pc_factor_mat_solver_type petsc "
        "-sub_pc_factor_mat_ordering_type rcm -sub_pc_factor_levels 3 "
        "-pc_bddc_use_deluxe_scaling true -pc_bddc_adaptive_threshold 10 -pc_bddc_schur_layers 1 "
        "-sub_schurs_mat_solver_type mumps -pc_bddc_adaptive_nmin 1 -pc_bddc_deluxe_zerorows true "
        "-pc_bddc_dirichlet_pc_type cholesky -pc_bddc_dirichlet_pc_factor_mat_solver_type mumps "
        "-pc_bddc_neumann_pc_type cholesky -pc_bddc_neumann_pc_factor_mat_solver_type mumps "
        "-pc_bddc_coarse_pc_type cholesky -pc_bddc_coarse_pc_factor_mat_solver_type mumps"));
    PetscCall(measure("asm_icc3_S", s, p, s, b, repeats, false));
    PetscCall(measure("asm_icc3_P", s, p, p, b, repeats, false));
    // A partition with only one nonempty rank has no interface constraints
    // and would ask the MUMPS coarse solver to factor a 0-by-0 matrix.
    if (restore && std::count(counts.begin(),counts.end(),0)==size-1) {
        PetscCall(PetscPrintf(comm,"solid_skip method=adaptive_bddc_P reason=single_nonempty_rank\n"));
    } else {
        PetscCall(measure("adaptive_bddc_P", s, p, bddc, b, repeats, true));
    }
    PetscCall(VecDestroy(&b));
    PetscCall(MatDestroy(&bddc));
    PetscCall(MatDestroy(&p));
    PetscCall(MatDestroy(&s));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace

int main(int argc, char **argv)
{
    PetscCallAbort(PETSC_COMM_WORLD, PetscInitialize(&argc, &argv, nullptr, nullptr));
    PetscCallAbort(PETSC_COMM_WORLD, run());
    PetscCallAbort(PETSC_COMM_WORLD, PetscFinalize());
    return 0;
}
