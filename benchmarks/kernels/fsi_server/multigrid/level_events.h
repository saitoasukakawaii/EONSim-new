/* Companion of native_cycle.py, for a separately linked, CPU-only diagnostic.
 * hypre 2.32.0, standard scalar CSR V-cycles, single-threaded MPI processes.
 * Instrumentation never reads or writes the solver's numerical vectors.
 */
#include <stdio.h>
#include <stdlib.h>
#include <mpi.h>
#if !defined(HYPRE_RELEASE_NUMBER) || HYPRE_RELEASE_NUMBER != 23200 || defined(HYPRE_USING_GPU)
#error "Expected hypre 2.32.0 CPU"
#endif

enum event { PRE, POST, COARSE, RESIDUAL, RESTRICT, INTERPOLATE, NEVENTS };
static const char *names[NEVENTS] = {"pre","post","coarse","residual","restrict","interpolate"};

struct level_event {
    long long rows, nnz, matrix_bytes, p_nnz, p_bytes, r_nnz, r_bytes;
    int down, up, smoother;
    double total[NEVENTS], waits;
    long long count[NEVENTS], wait_calls;
};

struct hierarchy {
    struct hierarchy *next;
    const void *solver;
    int rank, np, id, levels, functions;
    long long global_rows, cycles;
    double setup, wall;
    struct level_event l[];
};

static struct hierarchy *head;
static struct level_event *active;
static double started;

static void write_events(void)
{
    while (head) {
        struct hierarchy *h = head;
        for (int i = 0; i < h->levels; ++i) {
            const struct level_event *l = &h->l[i];
            fprintf(stderr,"eon_amg rank=%d np=%d generation=%d functions=%d global_rows=%lld levels=%d "
                    "level=%d rows=%lld nnz=%lld matrix_bytes=%lld p_nnz=%lld p_bytes=%lld r_nnz=%lld r_bytes=%lld "
                    "down=%d up=%d smoother=%d setup_s=%.12g cycle_s=%.12g cycles=%lld waitall_s=%.12g waitalls=%lld",
                    h->rank,h->np,h->id,h->functions,h->global_rows,h->levels,i,l->rows,l->nnz,l->matrix_bytes,
                    l->p_nnz,l->p_bytes,l->r_nnz,l->r_bytes,l->down,l->up,l->smoother,h->setup,h->wall,h->cycles,
                    l->waits,l->wait_calls);
            for (int j = 0; j < NEVENTS; ++j)
                fprintf(stderr," %s_s=%.12g %s_calls=%lld",names[j],l->total[j],names[j],l->count[j]);
            fputc('\n',stderr);
        }
        head = h->next;
        free(h);
    }
}

static long long csr_bytes(hypre_ParCSRMatrix *a, long long *nz)
{
    if (!a) return 0;
    hypre_CSRMatrix *d = hypre_ParCSRMatrixDiag(a), *o = hypre_ParCSRMatrixOffd(a);
    long long rows = hypre_CSRMatrixNumRows(d);
    *nz = (long long)hypre_CSRMatrixNumNonzeros(d) + hypre_CSRMatrixNumNonzeros(o);
    /* Core ParCSR payload, excluding allocators, vector and communication workspace. */
    return *nz * (sizeof(HYPRE_Int) + sizeof(HYPRE_Complex))
         + 2 * (rows + 1) * sizeof(HYPRE_Int)
         + hypre_CSRMatrixNumCols(o) * sizeof(HYPRE_BigInt);
}

static void new_hierarchy(hypre_ParAMGData *a, double setup)
{
    if (hypre_ParAMGDataBlockMode(a)) return;
    int n = hypre_ParAMGDataNumLevels(a);
    hypre_ParCSRMatrix **A = hypre_ParAMGDataAArray(a);
    hypre_ParCSRMatrix **P = hypre_ParAMGDataPArray(a);
    hypre_ParCSRMatrix **R = hypre_ParAMGDataRArray(a);
    if (!A || n < 1 || !A[0]) return;
    struct hierarchy *h = calloc(1,sizeof(*h)+sizeof(*h->l)*n);
    if (!h) abort();
    if (!head && atexit(write_events)) abort();
    h->next = head;
    h->id = head ? head->id+1 : 1;
    h->solver = a;
    head = h;
    MPI_Comm_rank(hypre_ParCSRMatrixComm(A[0]),&h->rank);
    MPI_Comm_size(hypre_ParCSRMatrixComm(A[0]),&h->np);
    h->levels = n;
    h->setup = setup;
    h->functions = hypre_ParAMGDataNumFunctions(a);
    h->global_rows = hypre_ParCSRMatrixGlobalNumRows(A[0]);
    for (int i = 0; i < n; ++i) {
        struct level_event *l = &h->l[i];
        if (A[i]) {
            l->rows = hypre_ParCSRMatrixNumRows(A[i]);
            l->matrix_bytes = csr_bytes(A[i],&l->nnz);
        }
        if (i < n-1 && P) {
            l->p_bytes = csr_bytes(P[i],&l->p_nnz);
            if (R && R[i] != P[i]) l->r_bytes = csr_bytes(R[i],&l->r_nnz);
        }
        l->smoother = i < hypre_ParAMGDataSmoothNumLevels(a) ? hypre_ParAMGDataSmoothType(a) : -1;
        HYPRE_Int *relax = hypre_ParAMGDataGridRelaxType(a);
        if (relax) {
            l->down = relax[i == n-1 ? 3 : 1];
            l->up = relax[i == n-1 ? 3 : 2];
        }
    }
}

/* Keep the public setup's argument check and call the unchanged native setup. */
HYPRE_Int HYPRE_BoomerAMGSetup(HYPRE_Solver s,HYPRE_ParCSRMatrix a,HYPRE_ParVector b,HYPRE_ParVector x)
{
    if (!a) {
        hypre_error_in_arg(2);
        return hypre_error_flag;
    }
    double t = MPI_Wtime();
    HYPRE_Int rc = hypre_BoomerAMGSetup((void*)s,(hypre_ParCSRMatrix*)a,
                                         (hypre_ParVector*)b,(hypre_ParVector*)x);
    if (!rc) new_hierarchy((hypre_ParAMGData*)s,MPI_Wtime()-t);
    return rc;
}

static struct hierarchy *find_hierarchy(const hypre_ParAMGData *a)
{
    for (struct hierarchy *h=head; h; h=h->next)
        if (h->solver == a && h->levels == hypre_ParAMGDataNumLevels(a)) return h;
    return NULL;
}

static void begin_level(struct hierarchy *h, int level)
{
    active = h && level >= 0 && level < h->levels ? &h->l[level] : NULL;
    started = MPI_Wtime();
}

static void end_level(enum event j)
{
    if (active) {
        active->total[j] += MPI_Wtime()-started;
        active->count[j]++;
        active = NULL;
    }
}

/* Waitall is nested in level times. Do not count it again in the total. */
int MPI_Waitall(int n,MPI_Request req[],MPI_Status status[])
{
    if (!active) return PMPI_Waitall(n,req,status);
    double t = MPI_Wtime();
    int rc = PMPI_Waitall(n,req,status);
    active->waits += MPI_Wtime()-t;
    ++active->wait_calls;
    return rc;
}
