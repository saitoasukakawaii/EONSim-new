#pragma once
#include "gpu_kernels.hpp"
#include "gpu_schur_kernels.hpp"
#include "gpu_sell.hpp"
#include "gpu_operator.hpp"
#include "fsi_kernels.hpp"
#include <cusparse.h>
#include <algorithm>
#include <array>
#include <climits>
#include <memory>

namespace eonsim::gpu {
inline void check(cusparseStatus_t status,const char* operation) {
    if(status!=CUSPARSE_STATUS_SUCCESS)
        throw std::runtime_error(std::string(operation)+": "+cusparseGetErrorString(status));
}

struct MatrixStamp {
    PetscObjectId id=0;
    PetscObjectState pattern=0,values=0;
    void read(Mat a) {
        EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(a),&id));
        EONSIM_PETSC(MatGetNonzeroState(a,&pattern));
        EONSIM_PETSC(MatGetState(a,&values));
    }
    bool same_graph(const MatrixStamp& other) const {
        return id==other.id&&pattern==other.pattern;
    }
};

// One numeric representation per local block. PETSc's SeqAIJ remains the
// host source. Remote column indices always address the packed receive halo.
class SparseBlock {
    Buffer<int> row,col,row_ids;
    Buffer<double> a;
    std::unique_ptr<SellLayout> sell;
    Buffer<int> inverse,length;
    Buffer<SellRange> ranges;
    Buffer<SellGroup> groups;
    Buffer<std::uint8_t> lane;
    Buffer<std::uint16_t> narrow;
    std::size_t permuted=0;
    Buffer<unsigned char> scratch;
    Handle<cusparseSpMatDescr_t,cusparseDestroySpMat> matrix;
    Handle<cusparseDnVecDescr_t,cusparseDestroyDnVec> x,y;
    int rows=0,width=0,entries=0;
    bool sized=false;
    static constexpr auto algorithm=CUSPARSE_SPMV_CSR_ALG2;
    void sliced_graph(Stream& stream,const PetscInt* ia,const PetscInt* ja,SellOptions format,
                      const std::vector<PetscInt>* permutation) {
        sell=std::make_unique<SellLayout>(rows,ia,format.height,format.sigma);
        const SellColumns indices(*sell,sell->pack(-1,[&](int j) {
            if(ja[j]<0||ja[j]>=width) throw std::runtime_error("CUDA SELL column outside local block");
            return static_cast<int>(permutation?(*permutation)[ja[j]]:ja[j]);
        }),format.share);
        std::vector<int> back(rows),nnz(rows);
        for(int i=0;i<rows;++i) {
            const int r=sell->order[i];
            back[r]=i;
            nnz[i]=sell->length(r);
            permuted+=i!=r;
        }
        const auto offsets=indices.groups.empty()?sell->offset.size():0;
        row.reserve(offsets);
        col.reserve(indices.wide.size());
        narrow.reserve(indices.narrow.size());
        ranges.reserve(indices.ranges.size());
        groups.reserve(indices.groups.size());
        lane.reserve(indices.lane.size());
        a.reserve(sell->slots());
        row_ids.reserve(rows); inverse.reserve(rows); length.reserve(rows);
        stream.upload(row.data(),sell->offset.data(),offsets);
        stream.upload(col.data(),indices.wide.data(),indices.wide.size());
        stream.upload(narrow.data(),indices.narrow.data(),indices.narrow.size());
        stream.upload(ranges.data(),indices.ranges.data(),indices.ranges.size());
        stream.upload(groups.data(),indices.groups.data(),indices.groups.size());
        stream.upload(lane.data(),indices.lane.data(),indices.lane.size());
        stream.upload(row_ids.data(),sell->order.data(),rows);
        stream.upload(inverse.data(),back.data(),rows);
        stream.upload(length.data(),nnz.data(),rows);
        stream.wait();
    }
public:
    CsrView view() const { return {row.data(),col.data(),a.data()}; }
    SellView sliced() const {
        return {row.data(),row_ids.data(),inverse.data(),length.data(),col.data(),a.data(),
                ranges.data(),narrow.data(),groups.data(),lane.data()};
    }
    std::size_t column_bytes() const {
        return col.bytes()+ranges.bytes()+narrow.bytes()+groups.bytes()+lane.bytes();
    }
    SparseStorage storage() const {
        const auto small=narrow.bytes()/sizeof(std::uint16_t);
        return {std::size_t(entries),std::size_t(sell?sell->slots():entries),permuted,std::size_t(entries!=0),
                small,column_bytes(),small+col.bytes()/sizeof(int),std::size_t(groups.bytes()!=0)};
    }
    std::size_t bytes() const {
        return row.bytes()+column_bytes()+row_ids.bytes()+inverse.bytes()+length.bytes()+a.bytes()+scratch.bytes();
    }
    void graph(Stream& stream,Mat block,int n,int columns,SellOptions format,const std::vector<PetscInt>* permutation=nullptr) {
        PetscInt count=0;
        const PetscInt *ia=nullptr,*ja=nullptr;
        PetscBool done=PETSC_FALSE;
        EONSIM_PETSC(MatGetRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&count,&ia,&ja,&done));
        if(!done) throw std::runtime_error("CUDA requires readable AIJ row offsets");
        try {
            if(count!=n||!ia||ia[0]!=0||ia[n]<0||ia[n]>INT_MAX)
                throw std::runtime_error("CUDA local CSR exceeds the 32-bit row or nonzero range");
            rows=n;
            width=columns;
            entries=static_cast<int>(ia[n]);
            if(entries&&format.height) {
                sliced_graph(stream,ia,ja,format,permutation);
            } else if(entries) {
                std::vector<int> offsets(ia,ia+std::size_t(n)+1),indices(entries);
                for(int i=0;i<entries;++i) {
                    if(ja[i]<0||ja[i]>=columns) throw std::runtime_error("CUDA AIJ column outside local block");
                    indices[i]=static_cast<int>(permutation?(*permutation)[ja[i]]:ja[i]);
                }
                row.reserve(offsets.size());
                col.reserve(entries);
                a.reserve(entries);
                stream.upload(row.data(),offsets.data(),offsets.size());
                stream.upload(col.data(),indices.data(),entries);
                stream.wait();
                if(permutation) {
                    // Only boundary rows need an addition. CUDA 12.9 CSR
                    // ALG2 with beta=1 overwrote y on a one-entry final row.
                    std::vector<int> boundary;
                    for(int i=0;i<n;++i) if(ia[i]!=ia[i+1]) boundary.push_back(i);
                    row_ids.reserve(boundary.size());
                    stream.upload(row_ids.data(),boundary.data(),boundary.size());
                    stream.wait();
                } else {
                    check(cusparseCreateCsr(&matrix.value,n,columns,entries,row.data(),col.data(),a.data(),
                        CUSPARSE_INDEX_32I,CUSPARSE_INDEX_32I,CUSPARSE_INDEX_BASE_ZERO,CUDA_R_64F),"cusparseCreateCsr");
                }
            }
        } catch(...) {
            (void)MatRestoreRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&count,&ia,&ja,&done);
            throw;
        }
        EONSIM_PETSC(MatRestoreRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&count,&ia,&ja,&done));
    }
    void refresh(Stream& stream,Mat block) {
        if(!entries) return;
        const double* values=nullptr;
        EONSIM_PETSC(MatSeqAIJGetArrayRead(block,&values));
        try {
            std::vector<double> packed;
            if(sell) {
                packed=sell->pack(0.,[&](int k) { return values[k]; });
                stream.upload(a.data(),packed.data(),packed.size());
            } else stream.upload(a.data(),values,entries);
            stream.wait();
        } catch(...) {
            (void)MatSeqAIJRestoreArrayRead(block,&values);
            throw;
        }
        EONSIM_PETSC(MatSeqAIJRestoreArrayRead(block,&values));
    }
    void accumulate(Stream& stream,const double* input,double* output) const {
        if(!entries) return;
        if(sell)
            check(sell_product(stream.queue,rows,sell->height,sliced(),input,output,true),"CUDA remote SELL addition");
        else
            check(add_halo(stream.queue,static_cast<int>(row_ids.bytes()/sizeof(int)),row_ids.data(),row.data(),
                col.data(),a.data(),input,output),"CUDA remote AIJ addition");
    }
    void apply(Stream& stream,cusparseHandle_t handle,double* input,double* output) {
        if(!entries) { stream.zero(output,rows); return; }
        if(sell) {
            check(sell_product(stream.queue,rows,sell->height,sliced(),input,output,false),"CUDA SELL product");
            return;
        }
        const double alpha=1.,beta=0.;
        if(!sized) {
            check(cusparseCreateDnVec(&x.value,width,input,CUDA_R_64F),"cusparseCreateDnVec(x)");
            check(cusparseCreateDnVec(&y.value,rows,output,CUDA_R_64F),"cusparseCreateDnVec(y)");
            std::size_t bytes=0;
            check(cusparseSpMV_bufferSize(handle,CUSPARSE_OPERATION_NON_TRANSPOSE,&alpha,matrix,x,&beta,y,
                CUDA_R_64F,algorithm,&bytes),"cusparseSpMV_bufferSize");
            scratch.reserve(bytes);
            sized=true;
        } else {
            check(cusparseDnVecSetValues(x,input),"cusparseDnVecSetValues(x)");
            check(cusparseDnVecSetValues(y,output),"cusparseDnVecSetValues(y)");
        }
        check(cusparseSpMV(handle,CUSPARSE_OPERATION_NON_TRANSPOSE,&alpha,matrix,x,&beta,y,
            CUDA_R_64F,algorithm,scratch.data()),"cusparseSpMV");
    }
};

class Aij final:public DeviceOperator {
    Handle<cusparseHandle_t,cusparseDestroy> handle;
    std::unique_ptr<SparseBlock> owned,remote;
    std::unique_ptr<nonlinear_detail::FixedExchange> halo;
    std::vector<PetscInt> ghosts;
    Buffer<int> source;
    Buffer<double> send,recv;
    std::array<MatrixStamp,3> stamp{};
    int n=0,width=0;
public:
    Aij(const Team& t,Stream& s):DeviceOperator(t,s) {
        if(t.sell.height) return;
        check(cusparseCreate(&handle.value),"cusparseCreate");
        check(cusparseSetStream(handle,stream.queue),"cusparseSetStream");
    }
    const char* name() const override { return "aij"; }
    std::size_t bytes() const override {
        return owned->bytes()+(remote?remote->bytes():0)+source.bytes()+send.bytes()+recv.bytes();
    }
    int rows() const { return n; }
    int columns() const { return width; }
    SparseStorage storage() const {
        auto result=owned->storage();
        if(remote) result+=remote->storage();
        return result;
    }
    // A Krylov operator must match both vector layouts. Rectangular Schur
    // blocks and MG transfers use the matrix's own row and column layouts.
    void prepare(Mat a,Vec prototype=nullptr) override {
        PetscBool seq=PETSC_FALSE,mpi=PETSC_FALSE,assembled=PETSC_FALSE;
        Mat diag=a,off=nullptr;
        const PetscInt* g=nullptr;
        PetscInt ng=0;
        std::array<MatrixStamp,3> now{};
        team.local("CUDA matrix layout",[&] {
            const auto obj=reinterpret_cast<PetscObject>(a);
            EONSIM_PETSC(PetscObjectTypeCompare(obj,MATSEQAIJ,&seq));
            EONSIM_PETSC(PetscObjectTypeCompare(obj,MATMPIAIJ,&mpi));
            EONSIM_PETSC(MatAssembled(a,&assembled));
            PetscInt lo,hi,i,j,k,l;
            EONSIM_PETSC(MatGetOwnershipRange(a,&i,&j));
            EONSIM_PETSC(MatGetOwnershipRangeColumn(a,&k,&l));
            if(!assembled||(!seq&&!mpi)||j-i>INT_MAX||l-k>INT_MAX)
                throw std::runtime_error("-eon_gpu needs assembled AIJ with 32-bit local indices");
            if(prototype) {
                EONSIM_PETSC(VecGetOwnershipRange(prototype,&lo,&hi));
                if(lo!=i||hi!=j||lo!=k||hi!=l)
                    throw std::runtime_error("-eon_gpu needs assembled square AIJ with identical owned row and column ranges");
            }
            n=static_cast<int>(j-i);
            width=static_cast<int>(l-k);
            now[0].read(a);
            if(mpi) {
                EONSIM_PETSC(MatMPIAIJGetSeqAIJ(a,&diag,&off,&g));
                EONSIM_PETSC(MatGetLocalSize(off,nullptr,&ng));
                if(ng>INT_MAX||(ng&&!g)) throw std::runtime_error("Invalid CUDA MPIAIJ ghost map");
                now[1].read(diag);
                now[2].read(off);
            }
        });
        int flags[2]={!owned||ghosts.size()!=static_cast<std::size_t>(ng)||
            (ng&&!std::equal(ghosts.begin(),ghosts.end(),g)),0};
        for(std::size_t i=0;i<stamp.size();++i) {
            flags[0]|=!now[i].same_graph(stamp[i]);
            flags[1]|=now[i].values!=stamp[i].values;
        }
        if(team.size>1) collective::check(team.comm,MPI_Allreduce(MPI_IN_PLACE,flags,2,MPI_INT,MPI_MAX,team.comm));
        rebuilt=flags[0];
        refreshed=rebuilt||flags[1];
        products=0;
        halo_bytes=0;
        if(!refreshed) return;
        if(rebuilt) {
            halo.reset();
            std::vector<PetscSFNode> nodes;
            team.local("CUDA AIJ graph",[&] {
                owned=std::make_unique<SparseBlock>();
                owned->graph(stream,diag,n,width,team.sell);
                remote.reset();
                ghosts.resize(ng);
                if(mpi) {
                    halo=std::make_unique<nonlinear_detail::FixedExchange>();
                    PetscLayout layout=nullptr;
                    EONSIM_PETSC(MatGetLayouts(a,nullptr,&layout));
                    nodes.resize(ng);
                    for(PetscInt i=0;i<ng;++i) {
                        ghosts[i]=g[i];
                        EONSIM_PETSC(PetscLayoutFindOwnerIndex(layout,g[i],&nodes[i].rank,&nodes[i].index));
                    }
                }
            });
            if(mpi) {
                const auto order=halo->build(team.comm,nodes);
                team.local("CUDA halo setup",[&] {
                    if(halo->source.size()>INT_MAX) throw std::runtime_error("CUDA halo exceeds MPI count range");
                    std::vector<int> index(halo->source.begin(),halo->source.end());
                    send.reserve(index.size());
                    source.reserve(index.size());
                    recv.reserve(ng);
                    stream.upload(source.data(),index.data(),index.size());
                    stream.wait();
                    remote=std::make_unique<SparseBlock>();
                    remote->graph(stream,off,n,static_cast<int>(ng),team.sell,&order);
                });
            }
        }
        team.local("CUDA AIJ values",[&] {
            owned->refresh(stream,diag);
            if(remote) remote->refresh(stream,off);
        });
        stamp=now;
    }
private:
    void pack(const double* x) {
        team.local("CUDA halo pack",[&] {
            const auto count=halo->send.size();
            check(gather(stream.queue,static_cast<int>(count),source.data(),x,send.data()),"CUDA halo gather");
            stream.download(halo->send.data(),send.data(),count);
            stream.wait();
        });
        halo->start_packed();
    }
    void unpack() {
        halo->finish();
        stream.upload(recv.data(),halo->recv.data(),halo->recv.size());
        halo_bytes+=(halo->send.size()+halo->recv.size())*sizeof(double);
    }
public:
    void apply(double* x,double* y) override {
        ++products;
        if(!halo) {
            owned->apply(stream,handle,x,y);
            return;
        }
        pack(x);
        // Complete every started exchange, even on a synchronous library failure.
        team.local("CUDA distributed product",[&] {
            try { owned->apply(stream,handle,x,y); }
            catch(...) { halo->finish(); throw; }
            unpack();
            remote->accumulate(stream,recv.data(),y);
        });
    }
    // Multiplicative FieldSplit consumes only these rows of r-Jx.
    void residual(int count,const int* index,const double* r,const double* x,double* result) {
        if(halo) pack(x);
        team.local("CUDA split residual",[&] {
            if(halo) unpack();
            if(team.sell.height)
                check(sell_residual(stream.queue,count,team.sell.height,index,r,owned->sliced(),x,
                      remote?remote->sliced():SellView{},recv.data(),result),"CUDA SELL split residual");
            else
                check(split_residual(stream.queue,count,index,r,owned->view(),x,remote?remote->view():CsrView{},
                    recv.data(),result),"CUDA split residual");
        });
    }
};
} // namespace eonsim::gpu
