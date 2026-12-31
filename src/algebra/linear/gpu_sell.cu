#include "gpu_sell.hpp"
#include <cuda_runtime.h>

namespace eonsim::gpu {
namespace {
constexpr int threads=128;

// Consecutive lanes read consecutive slots at the same position in the
// slice. Use the true length, so no padded column or dummy x[0] is read.
template<class Index>
__device__ double accumulate(const Index* col,const double* value,const double* x,
                             int base,int count,unsigned stride) {
    double sum=0.;
    #pragma unroll 4
    for(int k=0;k<count;++k) {
        const auto j=k*stride;
        sum+=value[j]*x[base+col[j]];
    }
    return sum;
}

template<int C,int workers=1>
__device__ double dot(SellView a,const double* x,int packed,int height,int worker=0) {
    const int length=a.length[packed];
    if(length<=worker) return 0.;
    const int count=1+(length-1-worker)/workers;
    const unsigned c=C?C:height;
    const unsigned s=packed/c,lane=packed%c+worker*c,first=a.offset[s]+lane;
    const SellRange range=a.ranges?a.ranges[s]:SellRange{a.offset[s],-1};
    const unsigned start=range.first+lane;
    if(range.base>=0)
        return accumulate(a.narrow+start,a.value+first,x,range.base,count,c*workers);
    return accumulate(a.col+start,a.value+first,x,0,count,c*workers);
}

// FP64 values keep stride C, while a column list may serve several rows.
// The input vector is immutable for the duration of this kernel.
template<int workers,class Index>
__device__ double shared_sum(const Index* col,const double* value,const double* x,
                             int base,int length,int pitch,int c,int worker) {
    double sum=0.;
    #pragma unroll 8
    for(int k=worker;k<length;k+=workers)
        sum+=value[k*c]*__ldg(x+(base+col[k*pitch]));
    return sum;
}

template<int C,int workers=1>
__device__ double shared_dot(SellView a,const double* x,int packed,int height,int worker=0) {
    const int length=a.length[packed];
    if(!length) return 0.;
    const int c=C?C:height;
    const SellGroup d=a.groups[packed/c];
    const int start=d.first+a.lane[packed];
    const double* values=a.value+d.offset+packed%c;
    if(d.base>=0)
        return shared_sum<workers>(a.narrow+start,values,x,d.base,length,d.pitch,c,worker);
    return shared_sum<workers>(a.col+start,values,x,0,length,d.pitch,c,worker);
}

template<int C,bool shared=false>
__global__ void product(int n,int height,SellView a,const double* x,double* y,bool add) {
    // Two half-warps can process alternate entries of the same 16 rows.
    // All lanes must reach the shuffle, including a partial last slice.
    constexpr int workers=C==16||(shared&&C==32)?2:1;
    const int worker=workers==2?threadIdx.x%32/16:0;
    const int packed=blockIdx.x*threads+(workers==2?threadIdx.x/32*16+threadIdx.x%16:threadIdx.x);
    const bool active=packed<n&&(!add||a.length[packed]);
    double value=0.;
    if(active) {
        if constexpr(shared) value=shared_dot<C,workers>(a,x,packed,height,worker);
        else value=dot<C,workers>(a,x,packed,height,worker);
    }
    if constexpr(workers==2) value+=__shfl_down_sync(0xffffffffu,value,16);
    if(!active||worker) return;
    const int row=a.order[packed];
    if(add) y[row]+=value;
    else y[row]=value;
}

// FieldSplit consumes only selected rows. The owned and remote blocks can
// have different permutations, even for the same physical row.
template<int C>
__device__ double selected(SellView a,const double* x,int row,int height) {
    if(a.groups) return shared_dot<C>(a,x,a.inverse[row],height);
    return a.offset?dot<C>(a,x,a.inverse[row],height):0.;
}

template<int C>
__global__ void residual(int count,int height,const int* index,const double* rhs,
                         SellView a,const double* x,SellView b,const double* halo,double* y) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i>=count) return;
    const int row=index[i];
    const double local=selected<C>(a,x,row,height);
    const double remote=selected<C>(b,halo,row,height);
    y[i]=rhs[row]-(local+remote);
}
} // namespace

cudaError_t sell_product(cudaStream_t q,int n,int c,SellView a,const double* x,double* y,bool add) {
    if(n) {
        const int blocks=1+(n-1)/threads;
        if(a.groups) {
            if(c==32) product<32,true><<<blocks,threads*2,0,q>>>(n,c,a,x,y,add);
            else if(c==16) product<16,true><<<blocks,threads*2,0,q>>>(n,c,a,x,y,add);
            else product<0,true><<<blocks,threads,0,q>>>(n,c,a,x,y,add);
        }
        else if(c==32) product<32><<<blocks,threads,0,q>>>(n,c,a,x,y,add);
        else if(c==16) product<16><<<blocks,threads*2,0,q>>>(n,c,a,x,y,add);
        else if(c==8) product<8><<<blocks,threads,0,q>>>(n,c,a,x,y,add);
        else product<0><<<blocks,threads,0,q>>>(n,c,a,x,y,add);
    }
    return cudaGetLastError();
}

cudaError_t sell_residual(cudaStream_t q,int n,int c,const int* index,const double* rhs,
                          SellView a,const double* x,SellView b,const double* halo,double* out) {
    if(n) {
        const int blocks=1+(n-1)/threads;
        if(c==32) residual<32><<<blocks,threads,0,q>>>(n,c,index,rhs,a,x,b,halo,out);
        else if(c==16) residual<16><<<blocks,threads,0,q>>>(n,c,index,rhs,a,x,b,halo,out);
        else residual<0><<<blocks,threads,0,q>>>(n,c,index,rhs,a,x,b,halo,out);
    }
    return cudaGetLastError();
}
} // namespace eonsim::gpu
