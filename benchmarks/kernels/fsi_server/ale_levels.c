/* Optional link-time profiler for the Linux, real-double, single-threaded
 * hypre 2.32.0 benchmark. Link this object only into the diagnostic binary.
 * Calls the existing V-cycle without editing hypre or changing its options.
 * The two FSI profiles have one three-function BoomerAMG block (ALE).
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <_hypre_parcsr_ls.h>
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if HYPRE_RELEASE_NUMBER != 23200 || defined(HYPRE_COMPLEX) || defined(HYPRE_USING_OPENMP)
#error "ale_levels requires the benchmark's serial CPU hypre 2.32.0 per rank"
#endif

enum { DOWN, UP, RESIDUAL, RESTRICT, INTERPOLATE, COARSE, NPHASE, MAX_LEVELS=64 };
typedef struct {
    long long calls[NPHASE], waits, gathers;
    double seconds[NPHASE], wait, gather;
    HYPRE_BigInt low, high;
} Level;
static Level stats[MAX_LEVELS];
static hypre_ParAMGData *hierarchy;
static Level *current;
static long long cycles;
static double cycle_seconds;
static int deepest;

static void report(void)
{
    fprintf(stderr,"ale_cycles count=%lld seconds=%.12g levels=%d\n",cycles,cycle_seconds,deepest);
    for (int i=0; i<deepest; ++i) {
        Level *l=stats+i;
        const char *keys[]={"down","up","residual","restriction","interpolation","coarse"};
        fprintf(stderr,"ale_level index=%d min_rows=%lld max_rows=%lld",i,(long long)l->low,(long long)l->high);
        for (int k=0;k<NPHASE;++k)
            fprintf(stderr," %s=%.12g %s_calls=%lld",keys[k],l->seconds[k],keys[k],l->calls[k]);
        fprintf(stderr," waitall=%.12g wait_calls=%lld allgatherv=%.12g gather_calls=%lld\n",
                l->wait,l->waits,l->gather,l->gathers);
    }
}

/* Resolve only the corresponding implementation in the linked shared library.
 * The application is launched with one solver thread per process. */
#define ORIGINAL(symbol) \
    static __typeof__(&symbol) original; \
    if (!original) { \
        void *address=dlsym(RTLD_NEXT,#symbol); \
        _Static_assert(sizeof(address)==sizeof(original),"incompatible function pointer"); \
        memcpy(&original,&address,sizeof(original)); \
        if (!original) { fprintf(stderr,"missing hypre routine %s\n",#symbol); abort(); } \
    }

HYPRE_Int hypre_BoomerAMGCycle(void *data,hypre_ParVector **f,hypre_ParVector **u)
{
    ORIGINAL(hypre_BoomerAMGCycle)
    hypre_ParAMGData *a=data;
    /* One block per diagnostic. Scalar BoomerAMG is pressure in these
     * profiles. The other solve is either ICC or three-function ALE. */
    const char *field=getenv("EONSIM_MG_FIELD");
    int functions=field && !strcmp(field,"pressure") ? 1 : 3;
    if (hierarchy || hypre_ParAMGDataNumFunctions(a)!=functions) return original(data,f,u);
    int levels=hypre_ParAMGDataNumLevels(a);
    if (levels<=0 || levels>MAX_LEVELS) { fprintf(stderr,"unsupported hypre depth %d\n",levels); abort(); }
    if (!cycles) atexit(report);
    ++cycles;
    for (int i=0;i<levels;++i) {
        HYPRE_BigInt n=hypre_ParCSRMatrixGlobalNumRows(hypre_ParAMGDataAArray(a)[i]);
        if (i>=deepest || n<stats[i].low) stats[i].low=n;
        if (n>stats[i].high) stats[i].high=n;
    }
    if (levels>deepest) deepest=levels;
    hierarchy=a;
    double start=PMPI_Wtime();
    HYPRE_Int rc=original(data,f,u);
    cycle_seconds+=PMPI_Wtime()-start;
    hierarchy=NULL;
    return rc;
}

static Level *level_of(hypre_ParCSRMatrix *a,int phase)
{
    if (!hierarchy || current) return NULL;  /* nested work belongs to the enclosing operation */
    int n=hypre_ParAMGDataNumLevels(hierarchy);
    int transfer=phase==INTERPOLATE || phase==RESTRICT;
    hypre_ParCSRMatrix **ops=transfer ? hypre_ParAMGDataPArray(hierarchy) : hypre_ParAMGDataAArray(hierarchy);
    for (int i=0;i<n-transfer;++i) if (a==ops[i]) return stats+i;
    return NULL;
}
#define MEASURE(level_ptr,phase_id,args) do { \
    Level *selected=(level_ptr); \
    if (!selected) return original args; \
    current=selected; \
    double start=PMPI_Wtime(); \
    HYPRE_Int rc=original args; \
    selected->seconds[phase_id]+=PMPI_Wtime()-start; \
    ++selected->calls[phase_id]; \
    current=NULL; return rc; \
} while (0)

HYPRE_Int hypre_BoomerAMGRelaxIF(hypre_ParCSRMatrix *a,hypre_ParVector *f,HYPRE_Int *markers,
    HYPRE_Int type,HYPRE_Int order,HYPRE_Int cycle,HYPRE_Real weight,HYPRE_Real omega,
    HYPRE_Real *l1,hypre_ParVector *x,hypre_ParVector *v,hypre_ParVector *z)
{
    ORIGINAL(hypre_BoomerAMGRelaxIF)
    int phase=cycle==1 ? DOWN : (cycle==2 ? UP : COARSE);
    MEASURE(level_of(a,phase),phase,(a,f,markers,type,order,cycle,weight,omega,l1,x,v,z));
}
HYPRE_Int hypre_GaussElimSolve(hypre_ParAMGData *a,HYPRE_Int i,HYPRE_Int type)
{
    ORIGINAL(hypre_GaussElimSolve)
    MEASURE(a==hierarchy && !current && i>=0 && i<deepest ? stats+i : NULL,COARSE,(a,i,type));
}
HYPRE_Int hypre_ParCSRMatrixMatvecOutOfPlace(HYPRE_Complex alpha,hypre_ParCSRMatrix *a,
    hypre_ParVector *x,HYPRE_Complex beta,hypre_ParVector *b,hypre_ParVector *y)
{
    ORIGINAL(hypre_ParCSRMatrixMatvecOutOfPlace)
    MEASURE(level_of(a,RESIDUAL),RESIDUAL,(alpha,a,x,beta,b,y));
}
HYPRE_Int hypre_ParCSRMatrixMatvecT(HYPRE_Complex alpha,hypre_ParCSRMatrix *a,
    hypre_ParVector *x,HYPRE_Complex beta,hypre_ParVector *y)
{
    ORIGINAL(hypre_ParCSRMatrixMatvecT)
    MEASURE(level_of(a,RESTRICT),RESTRICT,(alpha,a,x,beta,y));
}
HYPRE_Int hypre_ParCSRMatrixMatvec(HYPRE_Complex alpha,hypre_ParCSRMatrix *a,
    hypre_ParVector *x,HYPRE_Complex beta,hypre_ParVector *y)
{
    ORIGINAL(hypre_ParCSRMatrixMatvec)
    MEASURE(level_of(a,INTERPOLATE),INTERPOLATE,(alpha,a,x,beta,y));
}
HYPRE_Int hypre_MPI_Waitall(HYPRE_Int n,hypre_MPI_Request *requests,hypre_MPI_Status *status)
{
    ORIGINAL(hypre_MPI_Waitall)
    if (!current || !n) return original(n,requests,status);
    double start=PMPI_Wtime();
    HYPRE_Int rc=original(n,requests,status);
    current->wait+=PMPI_Wtime()-start;
    ++current->waits;
    return rc;
}
HYPRE_Int hypre_MPI_Allgatherv(void *x,HYPRE_Int n,hypre_MPI_Datatype tx,void *y,HYPRE_Int *counts,
    HYPRE_Int *offsets,hypre_MPI_Datatype ty,hypre_MPI_Comm comm)
{
    ORIGINAL(hypre_MPI_Allgatherv)
    if (!current) return original(x,n,tx,y,counts,offsets,ty,comm);
    double start=PMPI_Wtime();
    HYPRE_Int rc=original(x,n,tx,y,counts,offsets,ty,comm);
    current->gather+=PMPI_Wtime()-start;
    ++current->gathers;
    return rc;
}
