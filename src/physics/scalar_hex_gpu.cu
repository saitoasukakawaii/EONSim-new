#include <cuda_runtime.h>
#include "scalar_hex_gpu_kernels.hpp"

namespace eonsim::hex_detail {
namespace {
__device__ double read(const DeviceBatch& batch,int item) {
    const int node=batch.nodes[item];
    if(node<0) return 0.;
    return node<batch.owned?batch.input[node]:batch.ghost[node-batch.owned];
}

// Padded 4x4x4 lanes also cover Q2. Each direction differentiates on one
// axis and interpolates on the others. Transpose uses the same basis table.
template<int N,int Axis,bool Transpose>
__device__ void contract(const HexBasis& basis,const double src[3][64],double dst[3][64]) {
    const int q=threadIdx.x;
    constexpr int stride=1<<(2*Axis);
    const int row=(q/stride)%4,base=q-row*stride;
    #pragma unroll
    for(int d=0;d<3;++d) {
        double sum=0.;
        if(!Transpose||row<N) {
            #pragma unroll
            for(int i=0;i<(Transpose?4:N);++i) {
                const int entry=Transpose?i*N+row:row*N+i;
                sum+=(Axis==d?basis.derivative[entry]:basis.value[entry])*src[d][base+i*stride];
            }
        }
        dst[d][q]=sum;
    }
    __syncthreads();
}

template<int N>
__global__ void diffuse(HexBasis basis,DeviceBatch batch) {
    __shared__ double a[3][64],b[3][64];
    const int q=threadIdx.x,i=q%4,j=q/4%4,k=q/16;
    const bool active=i<N&&j<N&&k<N;
    const int item=blockIdx.x*N*N*N+i+N*(j+N*k);
    const double u=active?read(batch,item):0.;
    a[0][q]=a[1][q]=a[2][q]=u;
    __syncthreads();
    contract<N,0,false>(basis,a,b);
    contract<N,1,false>(basis,b,a);
    contract<N,2,false>(basis,a,b);
    const double x=b[0][q],y=b[1][q],z=b[2][q];
    const auto* g=batch.metric+static_cast<std::size_t>(blockIdx.x)*384+q;
    b[0][q]=g[0]*x+g[192]*y+g[256]*z;
    b[1][q]=g[192]*x+g[64]*y+g[320]*z;
    b[2][q]=g[256]*x+g[320]*y+g[128]*z;
    __syncthreads();
    contract<N,0,true>(basis,b,a);
    contract<N,1,true>(basis,a,b);
    contract<N,2,true>(basis,b,a);
    if(active) batch.contributions[item]=a[0][q]+a[1][q]+a[2][q];
}

template<int N,int Stride,bool Transpose>
__device__ void trace_contract(const HexBasis& basis,const double* src,double* dst) {
    const int q=threadIdx.x,row=(q/Stride)%4,base=q-row*Stride;
    double sum=0.;
    if(!Transpose||row<N) {
        #pragma unroll
        for(int i=0;i<(Transpose?4:N);++i)
            sum+=basis.value[Transpose?i*N+row:row*N+i]*src[base+i*Stride];
    }
    dst[q]=sum;
    __syncthreads();
}

template<int N>
__global__ void surface(HexBasis basis,DeviceBatch batch,int start) {
    __shared__ double a[16],b[16];
    const int q=threadIdx.x,i=q%4,j=q/4;
    const bool active=i<N&&j<N;
    const int item=start+blockIdx.x*N*N+i+N*j;
    a[q]=active?read(batch,item):0.;
    __syncthreads();
    trace_contract<N,1,false>(basis,a,b);
    trace_contract<N,4,false>(basis,b,a);
    a[q]*=batch.robin[blockIdx.x*16+q];
    __syncthreads();
    trace_contract<N,1,true>(basis,a,b);
    trace_contract<N,4,true>(basis,b,a);
    if(active) batch.contributions[item]=a[q];
}

__global__ void sum_rows(int count,const int* offsets,const int* sources,
                         const double* values,double* rows,const unsigned char* fixed,const double* x) {
    const int row=blockIdx.x*blockDim.x+threadIdx.x;
    if(row>=count) return;
    double total=0.;
    for(int i=offsets[row];i<offsets[row+1];++i) total+=values[sources[i]];
    rows[row]=fixed&&fixed[row]?x[row]:total;
}

template<int N> cudaError_t dispatch(cudaStream_t stream,HexBasis basis,int cells,int traces,DeviceBatch batch) {
    if(cells) {
        diffuse<N><<<cells,64,0,stream>>>(basis,batch);
        const auto result=cudaGetLastError();
        if(result!=cudaSuccess) return result;
    }
    if(traces) surface<N><<<traces,16,0,stream>>>(basis,batch,cells*N*N*N);
    return cudaGetLastError();
}
} // namespace

cudaError_t apply_hex(cudaStream_t stream,const HexBasis& basis,int cells,int traces,DeviceBatch batch) {
    return basis.nodes==3?dispatch<3>(stream,basis,cells,traces,batch):
                          dispatch<4>(stream,basis,cells,traces,batch);
}

cudaError_t reduce_hex(cudaStream_t stream,int count,const int* offsets,const int* sources,
    const double* contributions,double* rows,const unsigned char* fixed,const double* x) {
    if(count) sum_rows<<<1+(count-1)/256,256,0,stream>>>(count,offsets,sources,contributions,rows,fixed,x);
    return cudaGetLastError();
}
} // namespace eonsim::hex_detail
