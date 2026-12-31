#include "gpu_schur.hpp"
#include "gpu_aij.hpp"
#include <petsc/private/pcmgimpl.h>
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

namespace eonsim::gpu {
namespace {
using Exchange=nonlinear_detail::FixedExchange;
using Matrix=PetscOwner<Mat,MatDestroy>;
using Vector=PetscOwner<Vec,VecDestroy>;

void require(bool ok,const char* why) {
    if(!ok) throw std::runtime_error(std::string("CUDA Schur: ")+why);
}

template<class T>
void upload(Stream& s,Buffer<T>& b,const std::vector<T>& v) {
    b.reserve(v.size());
    s.upload(b.data(),v.data(),v.size());
    s.wait();
}

template<class T>
bool is(T a,const char* type) {
    PetscBool yes=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(a),type,&yes));
    return yes;
}

PC child(KSP solver,const char* ksp_type,const char* pc_type=nullptr) {
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(solver,&pc));
    PCFailedReason reason=PC_NOERROR;
    EONSIM_PETSC(PCGetFailedReason(pc,&reason));
    require(reason==PC_NOERROR,"failed host factor or multigrid setup");
    require(is(solver,ksp_type)&&(!pc_type||is(pc,pc_type)),"unexpected child solver or preconditioner");
    return pc;
}

std::vector<PetscInt> indices(IS set) {
    PetscInt n;
    EONSIM_PETSC(ISGetLocalSize(set,&n));
    require(n>=0&&n<=INT_MAX,"index set too large");
    std::vector<PetscInt> v(n);
    const PetscInt* a=nullptr;
    EONSIM_PETSC(ISGetIndices(set,&a));
    if(n) std::copy_n(a,n,v.begin());
    EONSIM_PETSC(ISRestoreIndices(set,&a));
    return v;
}

// PETSc's native SeqAIJ ILU(0) stores L in row order, then U in reverse
// row order, with a reciprocal pivot at the end of each row. Validate that
// layout before converting to one conventional CSR shared by both solves.
struct FactorData {
    std::vector<int> row,col;
    std::vector<double> value;
    void read(Mat f,int n) {
        MatFactorError error;
        MatSolverType package=nullptr;
        EONSIM_PETSC(MatFactorGetError(f,&error));
        EONSIM_PETSC(MatFactorGetSolverType(f,&package));
        require(error==MAT_FACTOR_NOERROR&&is(f,MATSEQAIJ)&&package&&!std::strcmp(package,MATSOLVERPETSC),
                "expected a valid PETSc SeqAIJ ILU factor");
        MatInfo info{};
        EONSIM_PETSC(MatGetInfo(f,MAT_LOCAL,&info));
        require(info.nz_used>=n&&info.nz_used<=INT_MAX,"invalid local factor size");
        const auto nnz=static_cast<int>(info.nz_used);
        row.resize(std::size_t(n)+1);
        col.resize(nnz);
        value.resize(nnz);
        const PetscInt *i=nullptr,*j=nullptr;
        const double* a=nullptr;
        PetscBool done=PETSC_FALSE;
        PetscInt count=0;
        EONSIM_PETSC(MatGetRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&count,&i,&j,&done));
        require(done,"factor storage is unavailable");
        try {
            EONSIM_PETSC(MatSeqAIJGetArrayRead(f,&a));
            require(count==n&&i&&j&&a&&!i[0]&&i[n]>=0&&i[n]<=nnz-n,"invalid ILU offsets");
            // Scan U in storage order. A pivot of the next row is also
            // a legal column of this one, so a backwards scan is ambiguous.
            int start=int(i[n]);
            row[n]=nnz;
            for(int r=n-1;r>=0;--r) {
                require(i[r]>=0&&i[r]<=i[r+1]&&i[r+1]<=i[n],"invalid ILU row");
                int pivot=start;
                while(pivot<nnz&&j[pivot]>r) ++pivot;
                require(pivot<nnz&&j[pivot]==r&&a[pivot]!=0.&&std::isfinite(a[pivot])&&std::isfinite(1./a[pivot]),
                        "invalid reciprocal ILU pivot");
                row[r]=row[r+1]-(pivot-start+1)-int(i[r+1]-i[r]);
                require(row[r]>=0,"invalid ILU fill");
                int dst=row[r];
                for(int k=i[r];k<i[r+1];++k) {
                    require(j[k]>=0&&j[k]<r&&(k==i[r]||j[k-1]<j[k])&&std::isfinite(a[k]),
                            "invalid or unordered lower factor");
                    col[dst]=int(j[k]); value[dst++]=a[k];
                }
                col[dst]=r; value[dst++]=1./a[pivot];
                for(int k=start;k<pivot;++k) {
                    require(j[k]<n&&(k==start||j[k-1]<j[k])&&std::isfinite(a[k]),
                            "invalid or unordered upper factor");
                    col[dst]=int(j[k]); value[dst++]=a[k];
                }
                start=pivot+1;
            }
            require(start==nnz&&!row[0],"unexpected ILU fill or padding");
        } catch(...) {
            if(a) (void)MatSeqAIJRestoreArrayRead(f,&a);
            (void)MatRestoreRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&count,&i,&j,&done);
            throw;
        }
        const auto rc=MatSeqAIJRestoreArrayRead(f,&a);
        EONSIM_PETSC(MatRestoreRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&count,&i,&j,&done));
        EONSIM_PETSC(rc);
    }
};

struct Triangle {
    Buffer<unsigned char> workspace;
    Handle<cusparseSpMatDescr_t,cusparseDestroySpMat> matrix;
    Handle<cusparseDnVecDescr_t,cusparseDestroyDnVec> x,y;
    Handle<cusparseSpSVDescr_t,cusparseSpSV_destroyDescr> desc;
    static constexpr auto alg=CUSPARSE_SPSV_ALG_DEFAULT;
    void analyze(cusparseHandle_t handle,bool lower,int n,int nnz,int* row,int* col,double* value,double* b,double* out) {
        check(cusparseCreateCsr(&matrix.value,n,n,nnz,row,col,value,CUSPARSE_INDEX_32I,CUSPARSE_INDEX_32I,
            CUSPARSE_INDEX_BASE_ZERO,CUDA_R_64F),"ILU CSR");
        auto fill=lower?CUSPARSE_FILL_MODE_LOWER:CUSPARSE_FILL_MODE_UPPER;
        auto diag=lower?CUSPARSE_DIAG_TYPE_UNIT:CUSPARSE_DIAG_TYPE_NON_UNIT;
        check(cusparseSpMatSetAttribute(matrix,CUSPARSE_SPMAT_FILL_MODE,&fill,sizeof(fill)),"ILU triangle");
        check(cusparseSpMatSetAttribute(matrix,CUSPARSE_SPMAT_DIAG_TYPE,&diag,sizeof(diag)),"ILU diagonal");
        check(cusparseCreateDnVec(&x.value,n,b,CUDA_R_64F),"ILU input");
        check(cusparseCreateDnVec(&y.value,n,out,CUDA_R_64F),"ILU output");
        check(cusparseSpSV_createDescr(&desc.value),"ILU solve descriptor");
        const double one=1.;
        std::size_t bytes=0;
        check(cusparseSpSV_bufferSize(handle,CUSPARSE_OPERATION_NON_TRANSPOSE,&one,matrix,x,y,CUDA_R_64F,
                                     alg,desc,&bytes),"ILU buffer size");
        workspace.reserve(std::max<std::size_t>(1,bytes));
        check(cusparseSpSV_analysis(handle,CUSPARSE_OPERATION_NON_TRANSPOSE,&one,matrix,x,y,CUDA_R_64F,
                                   alg,desc,workspace.data()),"ILU analysis");
    }
    void solve(cusparseHandle_t handle) const {
        const double one=1.;
        check(cusparseSpSV_solve(handle,CUSPARSE_OPERATION_NON_TRANSPOSE,&one,matrix,x,y,CUDA_R_64F,alg,desc),
              "ILU triangular solve");
    }
};

struct Schedule {
    Buffer<Triple> triples;
    Buffer<int> offset;
    int count=0,blocks=0;
    Levels device() const { return {count,blocks,offset.data(),triples.data()}; }
    std::size_t bytes() const { return triples.bytes()+offset.bytes(); }
    void build(Stream& s,const std::vector<int>& col,const std::vector<Triple>& nodes,bool lower,int sms) {
        const int n=int(nodes.size());
        std::vector<int> depth(n);
        for(int k=0;k<n;++k) {
            const int i=lower?k:n-1-k;
            auto q=nodes[i];
            const int begin=lower?q.begin:q.diagonal+3,end=lower?q.diagonal:q.begin+q.stride;
            for(int j=begin;j<end;++j) depth[i]=std::max(depth[i],1+depth[col[j]/3]);
        }
        count=*std::max_element(depth.begin(),depth.end())+1;
        std::vector<int> offsets(count+1);
        for(int l:depth) ++offsets[l+1];
        const int width=*std::max_element(offsets.begin(),offsets.end());
        // At most one 128-thread CTA per SM. This is within cooperative
        // residency for the small register footprint of substitute().
        blocks=std::min(sms,(width+3)/4);
        for(int i=1;i<=count;++i) offsets[i]+=offsets[i-1];
        auto next=offsets;
        std::vector<Triple> order(n);
        for(int i=0;i<n;++i) order[next[depth[i]]++]=nodes[i];
        upload(s,triples,order);
        upload(s,offset,offsets);
    }
};

struct SweepPair {
    Schedule forward,backward;
    bool build(Stream& s,const FactorData& data,int n) {
        if(n%3) return false;
        int device,coop,sms;
        check(cudaGetDevice(&device),"ILU device");
        check(cudaDeviceGetAttribute(&coop,cudaDevAttrCooperativeLaunch,device),"ILU cooperative launch");
        if(!coop) return false;
        check(cudaDeviceGetAttribute(&sms,cudaDevAttrMultiProcessorCount,device),"ILU SM count");
        // Arbitrary constraints can break a triple. Check every row and
        // diagonal block before choosing this layout over generic SpSV.
        std::vector<Triple> nodes;
        nodes.reserve(n/3);
        const auto& row=data.row;
        const auto& col=data.col;
        for(int r=0;r<n;r+=3) {
            const int a=row[r],b=row[r+1],w=b-a;
            if(w<3||row[r+2]-b!=w||row[r+3]-row[r+2]!=w||
               !std::equal(col.begin()+a,col.begin()+row[r+2],col.begin()+b)) return false;
            int diag=a;
            while(diag<b&&col[diag]<r) ++diag;
            if(b-diag<3||col[diag]!=r||col[diag+1]!=r+1||col[diag+2]!=r+2) return false;
            nodes.push_back({r,a,w,diag});
        }
        forward.build(s,col,nodes,true,sms);
        backward.build(s,col,nodes,false,sms);
        return true;
    }
};

struct LocalIlu {
    Buffer<double> input,output,intermediate,values;
    Buffer<int> row,col;
    std::vector<int> last_row,last_col;
    std::unique_ptr<Triangle> lower,upper;
    std::unique_ptr<SweepPair> sweep;
    cudaStream_t queue=nullptr;
    int n=0;
    bool analyzed=false;

    void prepare(Stream& s,cusparseHandle_t handle,KSP solver,int rows) {
        auto pc=child(solver,KSPPREONLY,PCILU);
        PetscInt fill=0;
        EONSIM_PETSC(PCFactorGetLevels(pc,&fill));
        require(fill==0,"expected ILU(0)");
        n=rows;
        analyzed=false;
        if(!n) return;
        Mat factor=nullptr;
        EONSIM_PETSC(PCFactorGetMatrix(pc,&factor));
        FactorData data;
        data.read(factor,n);
        upload(s,values,data.value);
        const bool same=last_row==data.row&&last_col==data.col;
        if(same&&sweep) return;
#if CUDART_VERSION >= 12060
        if(same&&lower&&upper) {
            for(auto* t:{lower.get(),upper.get()})
                check(cusparseSpSV_updateMatrix(handle,t->desc,values.data(),CUSPARSE_SPSV_UPDATE_GENERAL),
                      "ILU numeric refresh");
            return;
        }
#endif
        lower.reset(); upper.reset();
        queue=s.queue;
        input.reserve(n); output.reserve(n); intermediate.reserve(n);
        upload(s,col,data.col);
        sweep=std::make_unique<SweepPair>();
        if(!sweep->build(s,data,n)) sweep.reset();
        last_row=std::move(data.row); last_col=std::move(data.col);
        analyzed=true;
        if(sweep) return;
        lower=std::make_unique<Triangle>();
        upper=std::make_unique<Triangle>();
        upload(s,row,last_row);
        const int nnz=static_cast<int>(last_col.size());
        lower->analyze(handle,true,n,nnz,row.data(),col.data(),values.data(),input.data(),intermediate.data());
        upper->analyze(handle,false,n,nnz,row.data(),col.data(),values.data(),intermediate.data(),output.data());
    }
    void apply(cusparseHandle_t handle) const {
        if(!n) return;
        if(sweep) {
            check(triangular_solve(queue,sweep->forward.device(),true,col.data(),values.data(),input.data(),intermediate.data()),
                  "ILU forward sweep");
            check(triangular_solve(queue,sweep->backward.device(),false,col.data(),values.data(),intermediate.data(),output.data()),
                  "ILU backward sweep");
        } else { lower->solve(handle); upper->solve(handle); }
    }
    int depth() const { return sweep?sweep->forward.count:0; }
    std::size_t bytes() const {
        return input.bytes()+output.bytes()+intermediate.bytes()+values.bytes()+row.bytes()+col.bytes()+
               (lower?lower->workspace.bytes()+upper->workspace.bytes():0)+
               (sweep?sweep->forward.bytes()+sweep->backward.bytes():0);
    }
};


// The structural sweep uses restricted additive Schwarz. Only the right
// hand side is extended. The result is injected on owned entries once.
struct Overlap {
    Exchange halo;
    Buffer<int> from,to,source;
    Buffer<double> send,recv,rhs,answer;
    int n=0;
    std::size_t moved=0;

    void prepare(const Team& team,Stream& s,PC pc,int owned) {
        std::vector<PetscSFNode> nodes;
        std::vector<int> extend,restrict_to;
        team.local("CUDA ASM subdomain",[&] {
            PCASMType type;
            PetscInt blocks=0;
            IS* sets=nullptr;
            EONSIM_PETSC(PCASMGetType(pc,&type));
            EONSIM_PETSC(PCASMGetLocalSubdomains(pc,&blocks,&sets,nullptr));
            require(type==PC_ASM_RESTRICT&&blocks==1&&sets&&sets[0],"expected one restricted ASM subdomain");
            Mat a=nullptr;
            PetscLayout layout=nullptr;
            PetscInt lo,hi;
            EONSIM_PETSC(PCGetOperators(pc,nullptr,&a));
            EONSIM_PETSC(MatGetLayouts(a,&layout,nullptr));
            EONSIM_PETSC(MatGetOwnershipRange(a,&lo,&hi));
            const auto ids=indices(sets[0]);
            n=static_cast<int>(ids.size());
            require(owned==hi-lo,"ASM ownership mismatch");
            extend.resize(n);
            restrict_to.assign(owned,-1);
            for(int i=0;i<n;++i) {
                if(ids[i]>=lo&&ids[i]<hi) {
                    const int j=int(ids[i]-lo);
                    require(restrict_to[j]<0,"duplicate ASM entry");
                    restrict_to[j]=i;
                    extend[i]=j;
                } else {
                    PetscSFNode node;
                    EONSIM_PETSC(PetscLayoutFindOwnerIndex(layout,ids[i],&node.rank,&node.index));
                    extend[i]=~int(nodes.size());
                    nodes.push_back(node);
                }
            }
            require(std::find(restrict_to.begin(),restrict_to.end(),-1)==restrict_to.end(),"incomplete ASM restriction");
        });
        auto order=halo.build(team.comm,nodes);
        team.local("CUDA ASM storage",[&] {
            for(auto& j:extend) if(j<0) j=~int(order[~j]);
            require(halo.source.size()<=INT_MAX,"large ASM send");
            const std::vector<int> pack(halo.source.begin(),halo.source.end());
            upload(s,source,pack); upload(s,from,extend); upload(s,to,restrict_to);
            rhs.reserve(owned); answer.reserve(owned);
            send.reserve(pack.size()); recv.reserve(order.size());
        });
    }
    void apply(const Team& team,Stream& s,cusparseHandle_t handle,LocalIlu& f,int owned) {
        team.local("CUDA ASM gather",[&] {
            check(gather(s.queue,int(halo.send.size()),source.data(),rhs.data(),send.data()),"ASM gather");
            s.download(halo.send.data(),send.data(),halo.send.size());
            s.wait();
        });
        halo.start_packed();
        halo.finish();
        team.local("CUDA ASM local solve",[&] {
            s.upload(recv.data(),halo.recv.data(),halo.recv.size());
            moved+=sizeof(double)*(halo.send.size()+halo.recv.size());
            check(split_extend(s.queue,n,from.data(),rhs.data(),recv.data(),f.input.data()),"ASM extension");
            f.apply(handle);
            check(gather(s.queue,owned,to.data(),f.output.data(),answer.data()),"ASM restriction");
        });
    }
    std::size_t bytes() const {
        return from.bytes()+to.bytes()+source.bytes()+send.bytes()+recv.bytes()+rhs.bytes()+answer.bytes();
    }
};

// GAMG normally concentrates its coarsest operator on one rank. If a
// small grid is still partitioned, stage only that bounded vector to the
// first active owner. Never gather a fine grid or an unbounded operator.
struct Coarse {
    int n=0,owner=0,rank=0;
    bool distributed=false;
    std::vector<int> count,offset;
    std::vector<double> packed,local;
    Buffer<double> matrix,d,full_rhs,full_x;
    std::size_t moved=0;
    void prepare(const Team& team,Stream& s,KSP solver,int rows) {
        std::vector<double> a;
        team.local("CUDA coarse grid layout",[&] {
            auto pc=child(solver,KSPGMRES,PCJACOBI);
            PetscInt m,restart,limit;
            PetscReal rtol,atol,dtol;
            PCSide side;
            KSPNormType norm;
            EONSIM_PETSC(KSPGetTolerances(solver,&rtol,&atol,&dtol,&limit));
            EONSIM_PETSC(KSPGMRESGetRestart(solver,&restart));
            EONSIM_PETSC(KSPGetPCSide(solver,&side));
            EONSIM_PETSC(KSPGetNormType(solver,&norm));
            require(rtol==1.e-10&&atol==1.e-50&&dtol==1.e4&&limit==200&&restart==30&&
                    side==PC_RIGHT&&norm==KSP_NORM_UNPRECONDITIONED,"unexpected coarse GMRES settings");
            Mat op=nullptr;
            EONSIM_PETSC(PCGetOperators(pc,nullptr,&op));
            const PetscInt* ranges=nullptr;
            EONSIM_PETSC(MatGetSize(op,&m,nullptr));
            require(m>0&&m<=coarse_limit,"GAMG coarse grid must have 1..128 rows");
            n=int(m);
            EONSIM_PETSC(MatGetOwnershipRanges(op,&ranges));
            collective::check(team.comm,MPI_Comm_rank(team.comm,&rank));
            count.resize(team.size); offset.resize(team.size);
            for(int i=0;i<team.size;++i) {
                offset[i]=int(ranges[i]);
                count[i]=int(ranges[i+1]-ranges[i]);
                if(!offset[i]&&count[i]) owner=i;
            }
            require(count[rank]==rows,"coarse layout mismatch");
            distributed=count[owner]!=n;
            if(distributed||rank==owner) a.assign(n*n,0.);
            for(int r=offset[rank];r<offset[rank]+rows;++r) {
                PetscInt nz;
                const PetscInt* cols;
                const double* v;
                EONSIM_PETSC(MatGetRow(op,r,&nz,&cols,&v));
                for(PetscInt k=0;k<nz;++k) a[cols[k]*n+r]=v[k];
                EONSIM_PETSC(MatRestoreRow(op,r,&nz,&cols,&v));
            }
            if(distributed) { packed.resize(n); local.resize(rows); }
        });
        if(distributed)
            collective::check(team.comm,MPI_Reduce(rank==owner?MPI_IN_PLACE:a.data(),a.data(),n*n,MPI_DOUBLE,MPI_SUM,owner,team.comm));
        team.local("CUDA coarse grid upload",[&] {
            if(rank!=owner) return;
            std::vector<double> diag(n);
            for(int i=0;i<n;++i) {
                diag[i]=1./a[i*(n+1)];
                require(std::isfinite(diag[i]),"invalid GAMG coarse diagonal");
            }
            upload(s,matrix,a); upload(s,d,diag);
            if(distributed) { full_rhs.reserve(n); full_x.reserve(n); }
        });
        moved=0;
    }
    void apply(const Team& team,Stream& s,double* b,double* x) {
        if(distributed) {
            team.local("CUDA coarse gather",[&] {
                s.download(local.data(),b,local.size());
                s.wait();
            });
            collective::check(team.comm,MPI_Gatherv(local.data(),int(local.size()),MPI_DOUBLE,packed.data(),
                              count.data(),offset.data(),MPI_DOUBLE,owner,team.comm));
        }
        team.local("CUDA GAMG coarse GMRES",[&] {
            if(rank!=owner) return;
            if(distributed) s.upload(full_rhs.data(),packed.data(),n);
            check(coarse_solve(s.queue,n,matrix.data(),d.data(),distributed?full_rhs.data():b,
                               distributed?full_x.data():x),"CUDA GAMG coarse GMRES");
            if(distributed) { s.download(packed.data(),full_x.data(),n); s.wait(); }
        });
        if(distributed) {
            collective::check(team.comm,MPI_Scatterv(packed.data(),count.data(),offset.data(),MPI_DOUBLE,local.data(),
                              int(local.size()),MPI_DOUBLE,owner,team.comm));
            team.local("CUDA coarse result",[&] { s.upload(x,local.data(),local.size()); });
            moved+=2*sizeof(double)*(local.size()+(rank==owner?n:0));
        }
    }
    std::size_t bytes() const { return matrix.bytes()+d.bytes()+full_rhs.bytes()+full_x.bytes(); }
};

struct Level {
    Buffer<double> b,x,w,t,d;
    std::unique_ptr<Aij> a,prolong,restrict_op;
    int n=0;
    double alpha=0.,omega=0.;
    void prepare(const Team& team,Stream& s,KSP solver,Mat interpolation,double lambda) {
        Mat op=nullptr;
        team.local("CUDA GAMG level",[&] {
            EONSIM_PETSC(KSPGetOperators(solver,nullptr,&op));
            PetscInt rows,cols;
            EONSIM_PETSC(MatGetLocalSize(op,&rows,&cols));
            require(rows==cols&&rows<=INT_MAX,"invalid GAMG local size");
            n=int(rows);
            b.reserve(n); x.reserve(n);
            if(!interpolation) return;
            child(solver,KSPCHEBYSHEV,PCJACOBI);
            KSPChebyshevKind kind;
            PetscInt its;
            EONSIM_PETSC(KSPChebyshevGetKind(solver,&kind));
            // On the first setup GAMG supplies the spectral bound. If it
            // reuses P on a new Jacobian, the Chebyshev smoother can run a
            // fresh GMRES estimator while PC_MG retains its original bound.
            // Recover the Ritz values from that already-completed estimate.
            KSP estimator=nullptr;
            EONSIM_PETSC(KSPChebyshevEstEigGetKSP(solver,&estimator));
            PetscInt iterations=0;
            if(estimator) EONSIM_PETSC(KSPGetIterationNumber(estimator,&iterations));
            if(iterations>0) {
                std::array<PetscReal,31> re{},im{};
                PetscInt count=0;
                require(iterations<=30&&is(estimator,KSPGMRES),"unexpected Chebyshev estimator");
                EONSIM_PETSC(KSPComputeEigenvalues(estimator,31,re.data(),im.data(),&count));
                require(count>0&&count<=iterations,"missing Chebyshev estimate");
                lambda=*std::max_element(re.begin(),re.begin()+count);
            }
            EONSIM_PETSC(KSPGetTolerances(solver,nullptr,nullptr,nullptr,&its));
            require(kind==KSP_CHEBYSHEV_FIRST&&its==2&&std::isfinite(lambda)&&lambda>0.,
                    "expected degree-two Chebyshev-Jacobi with GAMG eigenvalue bounds");
            // PETSc GAMG's default spectral interval is [0.1,1.1] * lambda.
            alpha=1./(.6*lambda);
            omega=1./(1.-.5*(.5/.6)*(.5/.6));
            w.reserve(n); t.reserve(n);
            if(!a) {
                a=std::make_unique<Aij>(team,s);
                prolong=std::make_unique<Aij>(team,s);
                restrict_op=std::make_unique<Aij>(team,s);
            }
        });
        if(!interpolation) return;
        Vector diag;
        EONSIM_PETSC(MatCreateVecs(op,nullptr,diag.put()));
        EONSIM_PETSC(MatGetDiagonal(op,diag.get()));
        team.local("CUDA GAMG diagonal",[&] {
            std::vector<double> inv(n);
            const double* z=nullptr;
            EONSIM_PETSC(VecGetArrayRead(diag.get(),&z));
            for(int i=0;i<n;++i) inv[i]=z[i]==0.?1.:1./z[i];
            EONSIM_PETSC(VecRestoreArrayRead(diag.get(),&z));
            for(double v:inv) require(std::isfinite(v),"nonfinite GAMG Jacobi");
            upload(s,d,inv);
        });
        a->prepare(op);
        prolong->prepare(interpolation);
        // Materialize P^T once during setup, avoiding global atomics and
        // reverse halo reductions on each restriction.
        Matrix transpose;
        EONSIM_PETSC(MatTranspose(interpolation,MAT_INITIAL_MATRIX,transpose.put()));
        restrict_op->prepare(transpose.get());
    }
    void smooth(const Team& team,Stream& s,bool down) {
        if(!down) a->apply(x.data(),w.data());
        team.local("CUDA Chebyshev predictor",[&] {
            if(down) s.zero(x.data(),n);
            check(smooth_start(s.queue,n,d.data(),b.data(),down?nullptr:w.data(),x.data(),t.data(),alpha),"Chebyshev predictor");
        });
        a->apply(t.data(),w.data());
        team.local("CUDA Chebyshev correction",[&] {
            check(smooth_finish(s.queue,n,d.data(),b.data(),w.data(),t.data(),x.data(),alpha,omega),"Chebyshev correction");
        });
    }
    std::size_t bytes() const {
        return b.bytes()+x.bytes()+w.bytes()+t.bytes()+d.bytes()+(a?a->bytes()+prolong->bytes()+restrict_op->bytes():0);
    }
    std::size_t halo() const { return a?a->halo_bytes+prolong->halo_bytes+restrict_op->halo_bytes:0; }
};

struct Multigrid {
    const Team& team;
    Stream& s;
    std::vector<std::unique_ptr<Level>> levels;
    Coarse coarse;
    Multigrid(const Team& t,Stream& stream):team(t),s(stream) {}
    Level& fine() const { return *levels.back(); }

    void prepare(KSP solver,int owned) {
        EONSIM_PETSC(KSPSetUp(solver));
        PC pc=nullptr;
        PC_MG* mg=nullptr;
        int count=0;
        team.local("CUDA GAMG hierarchy",[&] {
            pc=child(solver,KSPPREONLY,PCGAMG);
            mg=static_cast<PC_MG*>(pc->data);
            require(mg&&mg->levels&&mg->am==PC_MG_MULTIPLICATIVE&&mg->cyclesperpcapply==1&&
                    mg->nlevels>0&&mg->nlevels<=PETSC_MG_MAXLEVELS,"unexpected GAMG hierarchy");
            count=int(mg->nlevels);
            levels.resize(count);
            for(auto& level:levels) if(!level) level=std::make_unique<Level>();
        });
        for(int i=0;i<count;++i) {
            auto* level=mg->levels[i];
            team.local("CUDA GAMG V-cycle",[&] {
                require(level&&level->smoothd&&(!i||(level->cycles==1&&level->smoothu==level->smoothd&&
                        level->interpolate&&level->restrct==level->interpolate)),"unexpected GAMG transfer or smoother");
            });
            EONSIM_PETSC(KSPSetUp(level->smoothd));
            // The MG level numbers start at the coarse grid. The spectral
            // estimates in PC_MG are indexed in construction order (fine first).
            levels[i]->prepare(team,s,level->smoothd,i?level->interpolate:nullptr,i?mg->max_eigen_DinvA[count-1-i]:0.);
            if(!i) coarse.prepare(team,s,level->smoothd,levels[i]->n);
            else team.local("CUDA GAMG transfer sizes",[&] {
                auto& l=*levels[i];
                require(l.prolong->rows()==l.n&&l.prolong->columns()==levels[i-1]->n&&
                        l.restrict_op->rows()==levels[i-1]->n&&l.restrict_op->columns()==l.n,"GAMG transfer dimensions");
            });
        }
        team.local("CUDA GAMG field size",[&] {
            require(fine().n==owned,"GAMG field size");
        });
    }

    void apply() {
        for(int i=int(levels.size())-1;i>0;--i) {
            auto& l=*levels[i];
            l.smooth(team,s,true);
            l.a->apply(l.x.data(),l.w.data());
            team.local("CUDA GAMG residual",[&] {
                check(split_difference(s.queue,l.n,l.b.data(),l.w.data()),"GAMG residual");
            });
            l.restrict_op->apply(l.w.data(),levels[i-1]->b.data());
        }
        coarse.apply(team,s,levels[0]->b.data(),levels[0]->x.data());
        for(std::size_t i=1;i<levels.size();++i) {
            auto& l=*levels[i];
            l.prolong->apply(levels[i-1]->x.data(),l.w.data());
            team.local("CUDA coarse correction",[&] {
                check(split_add(s.queue,l.n,l.w.data(),l.x.data()),"coarse correction");
            });
            l.smooth(team,s,false);
        }
    }
    std::size_t bytes() const {
        std::size_t sum=coarse.bytes();
        for(const auto& l:levels) sum+=l->bytes();
        return sum;
    }
    std::size_t halo() const {
        std::size_t sum=coarse.moved;
        for(const auto& l:levels) sum+=l->halo();
        return sum;
    }
};


// The rigid FSI coordinate is owned by one rank. Its diagonal is a single
// entry of the already constrained scalar block, not a material stiffness.
struct RigidBlock {
    Buffer<double> input,output,inverse;
    void prepare(Stream& s,KSP solver,int n) {
        auto pc=child(solver,KSPPREONLY,PCJACOBI);
        Mat op=nullptr;
        PetscInt rows,cols,local;
        EONSIM_PETSC(PCGetOperators(pc,nullptr,&op));
        EONSIM_PETSC(MatGetSize(op,&rows,&cols));
        EONSIM_PETSC(MatGetLocalSize(op,&local,nullptr));
        require(rows==1&&cols==1&&local==n,"expected one global rigid coordinate");
        if(!n) return;
        const PetscInt index=0;
        double a=0.;
        EONSIM_PETSC(MatGetValues(op,1,&index,1,&index,&a));
        require(std::isfinite(a)&&a!=0.&&std::isfinite(1./a),"invalid rigid diagonal");
        input.reserve(n); output.reserve(n);
        upload(s,inverse,std::vector<double>{1./a});
    }
    std::size_t bytes() const { return input.bytes()+output.bytes()+inverse.bytes(); }
};

struct VectorBlock {
    LocalIlu ilu;
    std::unique_ptr<Multigrid> mg;
    std::unique_ptr<Overlap> overlap;
    std::unique_ptr<RigidBlock> rigid;
    Buffer<int> index;
    int n=0;
    double* rhs() const {
        if(rigid) return rigid->input.data();
        if(mg) return mg->fine().b.data();
        return overlap?overlap->rhs.data():ilu.input.data();
    }
    double* result() const {
        if(rigid) return rigid->output.data();
        if(mg) return mg->fine().x.data();
        return overlap?overlap->answer.data():ilu.output.data();
    }
    void prepare(const Team& team,Stream& s,cusparseHandle_t handle,KSP solver,
                 const std::vector<int>& ids,bool local_ilu,bool sweep,bool scalar=false) {
        team.local("CUDA vector field",[&] {
            n=int(ids.size());
            upload(s,index,ids);
            if(scalar&&!rigid) rigid=std::make_unique<RigidBlock>();
            if(!scalar&&!local_ilu&&!mg) mg=std::make_unique<Multigrid>(team,s);
            require(!local_ilu||!mg,"vector block changed PC type during reuse");
        });
        if(mg) { mg->prepare(solver,n); return; }
        EONSIM_PETSC(KSPSetUp(solver));
        if(rigid) {
            team.local("CUDA rigid diagonal",[&] { rigid->prepare(s,solver,n); });
            return;
        }
        PC pc=nullptr;
        team.local("CUDA ILU block",[&] {
            pc=child(solver,KSPPREONLY,team.size==1?PCILU:sweep?PCASM:PCBJACOBI);
        });
        KSP local=solver;
        if(team.size>1) {
            EONSIM_PETSC(PCSetUpOnBlocks(pc));
            team.local("CUDA local ILU setup",[&] {
                PetscInt count=0;
                KSP* solvers=nullptr;
                if(sweep) EONSIM_PETSC(PCASMGetSubKSP(pc,&count,nullptr,&solvers));
                else EONSIM_PETSC(PCBJacobiGetSubKSP(pc,&count,nullptr,&solvers));
                require(count==1&&solvers,"expected one local ILU block per rank");
                local=solvers[0];
                EONSIM_PETSC(KSPSetUp(local));
                if(sweep) overlap=std::make_unique<Overlap>();
            });
            if(sweep) overlap->prepare(team,s,pc,n);
        }
        team.local("CUDA ILU setup",[&] { ilu.prepare(s,handle,local,overlap?overlap->n:n); });
    }
    void apply(const Team& team,Stream& s,cusparseHandle_t handle) {
        if(rigid) team.local("CUDA rigid solve",[&] {
            if(n) check(diagonal(s.queue,n,rigid->inverse.data(),rhs(),result()),"rigid Jacobi");
        });
        else if(mg) mg->apply();
        else if(overlap) overlap->apply(team,s,handle,ilu,n);
        else team.local("CUDA ILU solve",[&] { ilu.apply(handle); });
    }
    int mg_levels() const { return mg?int(mg->levels.size()):0; }
    std::size_t halo() const { return mg?mg->halo():overlap?overlap->moved:0; }
    void insert(Stream& s,double* out) const {
        check(split_scatter(s.queue,n,index.data(),result(),out),"CUDA vector field insertion");
    }
    std::size_t bytes() const {
        return index.bytes()+ilu.bytes()+(overlap?overlap->bytes():0)+(mg?mg->bytes():0)+(rigid?rigid->bytes():0);
    }
};


// PCFieldSplitGetSubKSP returns an allocated array of borrowed solvers.
struct Children {
    KSP* ksp=nullptr;
    PetscInt n=0;
    ~Children() { PetscFree(ksp); }
};

std::vector<int> field(PC pc,const char* name,PetscInt base,int size,const std::vector<int>* parent=nullptr) {
    IS set=nullptr;
    EONSIM_PETSC(PCFieldSplitGetIS(pc,name,&set));
    require(set,"missing field index set");
    const auto v=indices(set);
    std::vector<int> out(v.size());
    for(std::size_t i=0;i<v.size();++i) {
        require(v[i]>=base&&v[i]-base<size,"field outside owned range");
        const int j=int(v[i]-base);
        out[i]=parent?(*parent)[j]:j;
    }
    return out;
}

struct Clock {
    Handle<cudaEvent_t,cudaEventDestroy> start,end;
    bool pending=false;
    double seconds=0.;
    void prepare() {
        seconds=0.;
        if(!start.value) {
            check(cudaEventCreate(&start.value),"CUDA PC timer");
            check(cudaEventCreate(&end.value),"CUDA PC timer");
        }
    }
    void finish() {
        if(!pending) return;
        // The preceding Arnoldi norm has already synchronized the stream.
        float elapsed=0.;
        check(cudaEventSynchronize(end),"CUDA PC timer completion");
        check(cudaEventElapsedTime(&elapsed,start,end),"CUDA PC elapsed time");
        seconds+=1.e-3*elapsed;
        pending=false;
    }
};

// On one rank the entire PC is a fixed sequence of device operations.
// Capture after the first application, when all sparse descriptors have
// their work buffers. The graph cannot outlive this numeric setup.
struct Replay {
    Handle<cudaGraphExec_t,cudaGraphExecDestroy> executable;
    template<class F> void record(Stream& s,F&& f) {
        Handle<cudaGraph_t,cudaGraphDestroy> graph;
        check(cudaStreamBeginCapture(s.queue,cudaStreamCaptureModeThreadLocal),"begin Schur capture");
        try { f(); }
        catch(...) {
            (void)cudaStreamEndCapture(s.queue,&graph.value);
            throw;
        }
        check(cudaStreamEndCapture(s.queue,&graph.value),"end Schur capture");
#if CUDART_VERSION >= 12000
        check(cudaGraphInstantiate(&executable.value,graph,0),"instantiate Schur graph");
#else
        check(cudaGraphInstantiate(&executable.value,graph,nullptr,nullptr,0),"instantiate Schur graph");
#endif
    }
};
} // namespace

struct Schur::Plan {
    const Team& team;
    Stream& s;
    Aij& root;
    bool timing,fsi=false,rigid=false;
    Handle<cusparseHandle_t,cusparseDestroy> handle;
    Aij gradient,divergence;
    VectorBlock velocity,mesh,body;
    Multigrid pressure;
    Buffer<int> pressure_index;
    Clock timer;
    Buffer<double> graph_in,graph_out;
    std::unique_ptr<Replay> replay;
    std::size_t split_halo=0,uploads=0,apply_h2d=0,apply_d2h=0;
    double setup=0.;
    int calls=0;
    Plan(const Team& t,Stream& stream,Aij& a,bool report):team(t),s(stream),root(a),timing(report),
        gradient(t,s),divergence(t,s),pressure(t,s) {
        check(cusparseCreate(&handle.value),"CUDA ILU handle");
        check(cusparseSetStream(handle,s.queue),"CUDA ILU stream");
    }
    void prepare(PC pc) {
        const double begin=MPI_Wtime();
        const auto bytes=s.h2d;
        replay.reset();
        calls=0;
        split_halo=apply_h2d=apply_d2h=0;
        PC flow=pc;
        Children outer,inner;
        PetscInt lo=0,hi=0,flo=0,fhi=0;
        Mat b=nullptr,c=nullptr;
        std::vector<int> f,m,w,u,p;
        PCCompositeType type;
        PetscBool sweep=PETSC_FALSE,local_ilu=PETSC_FALSE;
        team.local("CUDA Schur parent",[&] {
            if(timing) timer.prepare();
            if(team.size==1) {
                graph_in.reserve(root.rows());
                graph_out.reserve(root.rows());
            }
            require(is(pc,PCFIELDSPLIT),"expected FieldSplit");
            EONSIM_PETSC(PCFieldSplitGetType(pc,&type));
            fsi=type==PC_COMPOSITE_MULTIPLICATIVE;
            require(fsi||type==PC_COMPOSITE_SCHUR,"unsupported split type");
            Mat a=nullptr;
            EONSIM_PETSC(PCGetOperators(pc,nullptr,&a));
            EONSIM_PETSC(MatGetOwnershipRange(a,&lo,&hi));
            require(hi-lo==root.rows(),"different operator and preconditioner ownership");
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-schur_fsi_sweep",&sweep,nullptr));
            EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-schur_local_ilu",&local_ilu,nullptr));
        });
        if(fsi) {
            EONSIM_PETSC(PCFieldSplitGetSubKSP(pc,&outer.n,&outer.ksp));
            team.local("CUDA FSI fields",[&] {
                require(outer.n==3&&outer.ksp,"expected flow, mesh and a body");
                rigid=is(child(outer.ksp[2],KSPPREONLY),PCJACOBI);
                require(!rigid||!sweep,"a structure sweep requires an elastic body");
                f=field(pc,"flow",lo,root.rows());
                m=field(pc,"mesh",lo,root.rows());
                w=field(pc,rigid?"rigid":"structure",lo,root.rows());
            });
            EONSIM_PETSC(KSPSetUp(outer.ksp[0]));
            team.local("CUDA flow subsolver",[&] { flow=child(outer.ksp[0],KSPPREONLY,PCFIELDSPLIT); });
        }
        EONSIM_PETSC(PCFieldSplitSchurGetSubKSP(flow,&inner.n,&inner.ksp));
        team.local("CUDA flow Schur layout",[&] {
            PCFieldSplitSchurPreType approx;
            EONSIM_PETSC(PCFieldSplitGetType(flow,&type));
            EONSIM_PETSC(PCFieldSplitGetSchurPre(flow,&approx,nullptr));
            require(type==PC_COMPOSITE_SCHUR&&approx==PC_FIELDSPLIT_SCHUR_PRE_SELFP&&inner.n==2&&inner.ksp,
                    "expected a two-child SELFP solver");
            Mat flow_matrix=nullptr;
            EONSIM_PETSC(PCGetOperators(flow,nullptr,&flow_matrix));
            EONSIM_PETSC(MatGetOwnershipRange(flow_matrix,&flo,&fhi));
            require(fhi-flo==(fsi?int(f.size()):root.rows()),"flow size mismatch");
            u=field(flow,"velocity",flo,int(fhi-flo),fsi?&f:nullptr);
            p=field(flow,"pressure",flo,int(fhi-flo),fsi?&f:nullptr);
            std::vector<char> seen(root.rows());
            for(auto list:{&u,&p,&m,&w}) for(int i:*list) require(!seen[i]++,"overlapping split rows");
            require(std::find(seen.begin(),seen.end(),0)==seen.end(),"incomplete split rows");
            EONSIM_PETSC(PCFieldSplitGetSchurBlocks(flow,nullptr,&b,&c,nullptr));
            require(b&&c,"missing off-diagonal flow blocks");
        });
        velocity.prepare(team,s,handle,inner.ksp[0],u,local_ilu,false);
        team.local("CUDA pressure indices",[&] { upload(s,pressure_index,p); });
        pressure.prepare(inner.ksp[1],int(p.size()));
        gradient.prepare(b);
        divergence.prepare(c);
        team.local("CUDA Schur dimensions",[&] {
            require(gradient.rows()==velocity.n&&gradient.columns()==pressure.fine().n&&
                    divergence.rows()==pressure.fine().n&&divergence.columns()==velocity.n,
                    "incompatible velocity and pressure layouts");
        });
        if(fsi) {
            mesh.prepare(team,s,handle,outer.ksp[1],m,local_ilu,false);
            body.prepare(team,s,handle,outer.ksp[2],w,local_ilu,sweep,rigid);
        }
        team.local("CUDA Schur setup completion",[&] { s.wait(); });
        uploads=s.h2d-bytes;
        setup=MPI_Wtime()-begin;
    }

    void sweep(const double* rhs,double* result) {
        auto& p=pressure.fine();
        team.local("CUDA velocity RHS",[&] {
            check(gather(s.queue,velocity.n,velocity.index.data(),rhs,velocity.rhs()),"CUDA velocity RHS");
        });
        // FULL factorization. Both A00 applications use the same block
        // solver. The pressure operator is the actual SELFP hierarchy.
        velocity.apply(team,s,handle);
        divergence.apply(velocity.result(),p.b.data());
        team.local("CUDA pressure RHS",[&] {
            check(split_difference(s.queue,p.n,rhs,p.b.data(),pressure_index.data()),"CUDA Schur pressure RHS");
        });
        pressure.apply();
        gradient.apply(p.x.data(),velocity.rhs());
        team.local("CUDA velocity correction",[&] {
            check(split_difference(s.queue,velocity.n,rhs,velocity.rhs(),velocity.index.data()),"CUDA corrected velocity RHS");
        });
        velocity.apply(team,s,handle);
        team.local("CUDA flow result",[&] {
            if(fsi) s.zero(result,root.rows());
            velocity.insert(s,result);
            check(split_scatter(s.queue,p.n,pressure_index.data(),p.x.data(),result),"CUDA pressure insertion");
        });
        if(fsi) for(auto block:{&mesh,&body}) {
            root.residual(block->n,block->index.data(),rhs,result,block->rhs());
            block->apply(team,s,handle);
            team.local("CUDA FSI result",[&] { block->insert(s,result); });
        }
    }
    void apply(const double* rhs,double* result) {
        const auto h2d=s.h2d,d2h=s.d2h,halo=root.halo_bytes;
        if(timing) team.local("CUDA Schur timer",[&] {
            timer.finish();
            check(cudaEventRecord(timer.start,s.queue),"CUDA Schur start");
        });
        if(team.size==1&&calls) {
            if(!replay) {
                replay=std::make_unique<Replay>();
                replay->record(s,[&] { sweep(graph_in.data(),graph_out.data()); });
            }
            s.copy(graph_in.data(),rhs,root.rows());
            check(cudaGraphLaunch(replay->executable,s.queue),"launch Schur graph");
            s.copy(result,graph_out.data(),root.rows());
        } else sweep(rhs,result);
        if(timing) team.local("CUDA Schur timer",[&] {
            check(cudaEventRecord(timer.end,s.queue),"CUDA Schur end");
            timer.pending=true;
        });
        // Count the parent's two selected-row residuals here, but not
        // the Arnoldi products that share the same matrix between calls.
        split_halo+=root.halo_bytes-halo;
        apply_h2d+=s.h2d-h2d;
        apply_d2h+=s.d2h-d2h;
        ++calls;
    }
};

Schur::Schur(const Team& t,Stream& s,Aij& a,bool report):plan(std::make_unique<Plan>(t,s,a,report)) {}
Schur::~Schur()=default;
void Schur::prepare(PC pc) { plan->prepare(pc); }
void Schur::apply(const double* rhs,double* result) { plan->apply(rhs,result); }
double Schur::check_fields(Vec reference,Vec difference) {
    // A large ALE response can hide a wrong pressure or velocity correction
    // in a norm over the whole vector. Probe each split independently.
    auto& z=*plan;
    double norms[8]{};
    z.team.local("CUDA Schur field check",[&] {
        const Buffer<int>* maps[]={&z.velocity.index,&z.pressure_index,&z.mesh.index,&z.body.index};
        const int sizes[]={z.velocity.n,z.pressure.fine().n,z.mesh.n,z.body.n};
        std::vector<int> ids(z.root.rows());
        int start=0;
        for(int k=0;k<4;++k) {
            if(sizes[k]) z.s.download(ids.data()+start,maps[k]->data(),sizes[k]);
            start+=sizes[k];
        }
        z.s.wait();
        int i=0;
        for(auto v:{reference,difference}) {
            const double* a=nullptr;
            EONSIM_PETSC(VecGetArrayRead(v,&a));
            auto index=ids.begin();
            for(int size:sizes) {
                for(int j=0;j<size;++j) {
                    const double t=std::abs(a[*index++]);
                    norms[i]=std::isfinite(t)?std::max(norms[i],t):std::numeric_limits<double>::infinity();
                }
                ++i;
            }
            EONSIM_PETSC(VecRestoreArrayRead(v,&a));
        }
    });
    collective::check(z.team.comm,MPI_Allreduce(MPI_IN_PLACE,norms,8,MPI_DOUBLE,MPI_MAX,z.team.comm));
    for(int i=0;i<4;++i) {
        require(std::isfinite(norms[i])&&std::isfinite(norms[4+i]),"nonfinite field in PC check");
        if(norms[i]) norms[4+i]/=norms[i];
    }
    EONSIM_PETSC(PetscPrintf(z.team.comm,
        "gpu_schur_field_check velocity=%.14g pressure=%.14g mesh=%.14g structure=%.14g rigid=%.14g\n",
        norms[4],norms[5],norms[6],z.rigid?0.:norms[7],z.rigid?norms[7]:0.));
    return *std::max_element(norms+4,norms+8);
}
std::size_t Schur::bytes() const {
    const auto& z=*plan;
    return z.graph_in.bytes()+z.graph_out.bytes()+z.gradient.bytes()+z.divergence.bytes()+z.pressure.bytes()+
           z.pressure_index.bytes()+z.velocity.bytes()+z.mesh.bytes()+z.body.bytes();
}
std::size_t Schur::halo_bytes() const {
    const auto& z=*plan;
    return z.gradient.halo_bytes+z.divergence.halo_bytes+z.pressure.halo()+
           z.velocity.halo()+z.mesh.halo()+z.body.halo();
}
SparseStorage Schur::storage() const {
    const auto& z=*plan;
    auto stat=z.gradient.storage();
    stat+=z.divergence.storage();
    const Multigrid* hierarchy[]={&z.pressure,z.velocity.mg.get(),z.mesh.mg.get(),z.body.mg.get()};
    for(const auto* mg:hierarchy) {
        if(!mg) continue;
        for(const auto& level:mg->levels) if(level->a) {
            stat+=level->a->storage();
            stat+=level->prolong->storage();
            stat+=level->restrict_op->storage();
        }
    }
    return stat;
}
void Schur::report(double error) {
    auto& z=*plan;
    const auto halo=halo_bytes()+z.split_halo;
    z.team.local("CUDA Schur timing",[&] {
        z.timer.finish();
        require(z.apply_h2d+z.apply_d2h==halo,"unexpected host transfer in Schur application");
    });
    int rank=0;
    collective::check(z.team.comm,MPI_Comm_rank(z.team.comm,&rank));
    EONSIM_PETSC(PetscSynchronizedPrintf(z.team.comm,
        "gpu_schur rank=%d flow=full pressure=selfp_gamg levels=%d coarse_rows=%d "
        "velocity_rows=%d pressure_rows=%d mesh_rows=%d structure_rows=%d rigid_rows=%d overlap_rows=%d "
        "velocity_levels=%d mesh_levels=%d structure_levels=%d "
        "vector_pc=%s velocity_mg_levels=%d mesh_mg_levels=%d structure_mg_levels=%d "
        "factor_analyses=%d calls=%d graph_replays=%d check_relative=%.12g buffer_bytes=%llu setup_h2d_bytes=%llu "
        "apply_h2d_bytes=%llu apply_d2h_bytes=%llu "
        "halo_bytes=%llu setup_s=%.9g apply_s=%.9g\n",
        rank,int(z.pressure.levels.size()),z.pressure.coarse.n,z.velocity.n,z.pressure.fine().n,z.mesh.n,
        z.rigid?0:z.body.n,z.rigid?z.body.n:0,z.body.overlap?z.body.overlap->n-z.body.n:0,
        z.velocity.ilu.depth(),z.mesh.ilu.depth(),z.body.ilu.depth(),
        z.velocity.mg?"gamg":"local_ilu",z.velocity.mg_levels(),z.mesh.mg_levels(),z.body.mg_levels(),
        int(z.velocity.ilu.analyzed)+int(z.mesh.ilu.analyzed)+int(z.body.ilu.analyzed),
        z.calls,z.replay?z.calls-1:0,error,static_cast<unsigned long long>(bytes()),static_cast<unsigned long long>(z.uploads),
        static_cast<unsigned long long>(z.apply_h2d),static_cast<unsigned long long>(z.apply_d2h),
        static_cast<unsigned long long>(halo),z.setup,z.timer.seconds));
    EONSIM_PETSC(PetscSynchronizedFlush(z.team.comm,PETSC_STDOUT));
}
} // namespace eonsim::gpu
