#include "gpu_schur_kernels.hpp"
#include <cuda_runtime.h>
#include <cooperative_groups.h>

namespace eonsim::gpu {
namespace {
constexpr int threads=256;
int grid(int n) { return 1+(n-1)/threads; }

__device__ double warp_sum(double v) {
    for(int d=16;d;d>>=1) v+=__shfl_down_sync(0xffffffffu,v,d);
    return v;
}

__device__ double partial_row(CsrView a,int i,const double* x,int lane) {
    double t=0.;
    if(a.row) {
        const int end=a.row[i+1];
        for(unsigned j=unsigned(a.row[i])+lane;j<unsigned(end);j+=32)
            t+=a.value[j]*x[a.col[j]];
    }
    return t;
}

__global__ void residual(int n,const int* index,const double* rhs,CsrView a,const double* x,
                         CsrView b,const double* halo,double* out) {
    const int i=blockIdx.x*(threads/32)+threadIdx.x/32;
    if(i>=n) return;
    const int row=index[i],lane=threadIdx.x%32;
    const double sum=warp_sum(partial_row(a,row,x,lane)+partial_row(b,row,halo,lane));
    if(!lane) out[i]=rhs[row]-sum;
}

__global__ void scatter(int n,const int* index,const double* x,double* y) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<n) y[index[i]]=x[i];
}

__global__ void difference(int n,const double* x,double* y,const int* index) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<n) y[i]=x[index?index[i]:i]-y[i];
}

__global__ void add(int n,const double* x,double* y) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<n) y[i]+=x[i];
}

__global__ void extend(int n,const int* index,const double* x,const double* halo,double* y) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<n) {
        const int j=index[i];
        y[i]=j<0?halo[~j]:x[j];
    }
}

// Degree-two first-kind Chebyshev, with possibly nonzero post-smoothing
// initial guess x. The down sweep starts at zero and omits A*0.
__global__ void first(int n,const double* d,const double* b,const double* ax,const double* x,
                      double* t,double alpha) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<n) t[i]=ax?x[i]+alpha*d[i]*(b[i]-ax[i]):alpha*d[i]*b[i];
}

__global__ void second(int n,const double* d,const double* b,const double* at,const double* t,
                       double* x,double alpha,double omega) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<n) x[i]+=omega*((t[i]-x[i])+alpha*d[i]*(b[i]-at[i]));
}

constexpr int restart=30,warps=coarse_limit/32;
__device__ double block_norm(double v,double* partial) {
    const int lane=threadIdx.x%32,w=threadIdx.x/32;
    const double sum=warp_sum(v*v);
    if(!lane) partial[w]=sum;
    __syncthreads();
    double square=0.;
    for(int j=0;j<warps;++j) square+=partial[j];
    __syncthreads();
    return sqrt(square);
}

__device__ double row_dot(const double* a,const double* x,int n,int row) {
    double sum=0.;
    if(row<n) for(int j=0;j<n;++j) sum+=a[j*n+row]*x[j];
    return sum;
}

// One active coarse grid, at most 128 rows. Match the Schur recipe's
// GMRES(30), right Jacobi, one CGS pass, rtol=1e-10 and 200-step budget.
// A bounded ITS iterate is admissible inside MG. A breakdown is not.
__global__ void gmres(int n,const double* a,const double* d,const double* b,double* solution) {
    __shared__ double v[restart+1][coarse_limit],h[restart][restart+1],g[restart+1];
    __shared__ double cosine[restart],sine[restart],work[coarse_limit],partial[warps];
    __shared__ int state;
    const int i=threadIdx.x,lane=i%32,warp=i/32;
    const double rhs=i<n?b[i]:0.,jac=i<n?d[i]:0.;
    double x=0.,tol=0.,divergence=0.;
    int its=0;
    while(its<200) {
        work[i]=x;
        __syncthreads();
        const double r=rhs-(its?row_dot(a,work,n,i):0.);
        const double beta=block_norm(r,partial);
        if(!its) {
            tol=fmax(1.e-50,1.e-10*beta);
            divergence=1.e4*beta;
        }
        if(!isfinite(beta)) { x=NAN; break; }
        if(beta<=tol) break;
        v[0][i]=r/beta;
        if(!i) { g[0]=beta; state=0; }
        __syncthreads();
        int k=0;
        do {
            work[i]=jac*v[k][i];
            __syncthreads();
            double y=row_dot(a,work,n,i);
            __syncthreads();
            work[i]=y;
            __syncthreads();
            for(int col=warp;col<=k;col+=warps) {
                double sum=0.;
                for(int p=lane;p<n;p+=32) sum+=work[p]*v[col][p];
                const double t=warp_sum(sum);
                if(!lane) h[k][col]=t;
            }
            __syncthreads();
            for(int j=0;j<=k;++j) y-=h[k][j]*v[j][i];
            const double norm=block_norm(y,partial);
            v[k+1][i]=norm>0.?y/norm:0.;
            ++its;
            if(!i) {
                double* col=h[k];
                for(int j=0;j<k;++j) {
                    const double u=col[j],w=col[j+1];
                    col[j]=cosine[j]*u+sine[j]*w;
                    col[j+1]=-sine[j]*u+cosine[j]*w;
                }
                const double rho=hypot(col[k],norm);
                if(!(rho>0.)||!isfinite(rho)) state=-1;
                else {
                    cosine[k]=col[k]/rho;
                    sine[k]=norm/rho;
                    col[k]=rho;
                    g[k+1]=-sine[k]*g[k];
                    g[k]*=cosine[k];
                    if(fabs(g[k+1])<=tol) state=1;
                    else if(fabs(g[k+1])>=divergence) state=-1;
                }
            }
            __syncthreads();
            ++k;
        } while(!state&&k<restart&&its<200);
        if(state<0) { x=NAN; break; }
        if(!i) for(int j=k-1;j>=0;--j) {
            double t=g[j];
            for(int l=j+1;l<k;++l) t-=h[l][j]*g[l];
            g[j]=t/h[j][j];
        }
        __syncthreads();
        double update=0.;
        for(int j=0;j<k;++j) update+=v[j][i]*g[j];
        x+=jac*update;
        if(state) break;
    }
    if(i<n) solution[i]=x;
}
// The factors are unchanged. Each warp evaluates the three row sums
// together, then solves the tiny triangular diagonal in dependency order.
// One cooperative launch handles all levels, even on long slender grids.
template<bool lower>
__global__ void substitute(Levels levels,const int* col,const double* a,const double* b,double* x) {
    auto grid=cooperative_groups::this_grid();
    const int warp=(blockIdx.x*blockDim.x+threadIdx.x)/32,lane=threadIdx.x%32;
    for(int l=0;l<levels.count;++l) {
        const int last=levels.offset[l+1];
        for(int k=levels.offset[l]+warp;k<last;k+=gridDim.x*(blockDim.x/32)) {
            const auto q=levels.triples[k];
            const int stride=q.stride,diag=q.diagonal;
            double s0=0.,s1=0.,s2=0.;
            const int begin=lower?q.begin:diag+3,end=lower?diag:q.begin+stride;
            for(unsigned j=unsigned(begin)+lane;j<unsigned(end);j+=32) {
                const double v=x[col[j]];
                s0+=a[j]*v; s1+=a[j+stride]*v; s2+=a[j+2*stride]*v;
            }
            s0=warp_sum(s0); s1=warp_sum(s1); s2=warp_sum(s2);
            if(!lane) {
                const int r=q.row;
                double u0=b[r]-s0,u1=b[r+1]-s1,u2=b[r+2]-s2;
                if(lower) {
                    u1-=a[diag+stride]*u0;
                    u2-=a[diag+2*stride]*u0+a[diag+2*stride+1]*u1;
                } else {
                    u2/=a[diag+2*stride+2];
                    u1=(u1-a[diag+stride+2]*u2)/a[diag+stride+1];
                    u0=(u0-a[diag+1]*u1-a[diag+2]*u2)/a[diag];
                }
                x[r]=u0; x[r+1]=u1; x[r+2]=u2;
            }
        }
        if(l+1<levels.count) grid.sync();
    }
}
} // namespace

cudaError_t triangular_solve(cudaStream_t q,Levels levels,bool lower,const int* col,const double* a,
                             const double* b,double* x) {
    auto kernel=lower?substitute<true>:substitute<false>;
    void* args[]={&levels,&col,&a,&b,&x};
    return cudaLaunchCooperativeKernel(reinterpret_cast<const void*>(kernel),dim3(levels.blocks),dim3(128),args,0,q);
}

cudaError_t split_residual(cudaStream_t q,int n,const int* index,const double* rhs,CsrView a,const double* x,
                           CsrView b,const double* halo,double* out) {
    if(n) residual<<<1+(n-1)/(threads/32),threads,0,q>>>(n,index,rhs,a,x,b,halo,out);
    return cudaGetLastError();
}
cudaError_t split_scatter(cudaStream_t q,int n,const int* index,const double* x,double* y) {
    if(n) scatter<<<grid(n),threads,0,q>>>(n,index,x,y);
    return cudaGetLastError();
}
cudaError_t split_difference(cudaStream_t q,int n,const double* x,double* y,const int* index) {
    if(n) difference<<<grid(n),threads,0,q>>>(n,x,y,index);
    return cudaGetLastError();
}
cudaError_t split_add(cudaStream_t q,int n,const double* x,double* y) {
    if(n) add<<<grid(n),threads,0,q>>>(n,x,y);
    return cudaGetLastError();
}
cudaError_t split_extend(cudaStream_t q,int n,const int* index,const double* x,const double* halo,double* y) {
    if(n) extend<<<grid(n),threads,0,q>>>(n,index,x,halo,y);
    return cudaGetLastError();
}
cudaError_t smooth_start(cudaStream_t q,int n,const double* d,const double* b,const double* ax,const double* x,
                         double* t,double alpha) {
    if(n) first<<<grid(n),threads,0,q>>>(n,d,b,ax,x,t,alpha);
    return cudaGetLastError();
}
cudaError_t smooth_finish(cudaStream_t q,int n,const double* d,const double* b,const double* at,const double* t,
                          double* x,double alpha,double omega) {
    if(n) second<<<grid(n),threads,0,q>>>(n,d,b,at,t,x,alpha,omega);
    return cudaGetLastError();
}
cudaError_t coarse_solve(cudaStream_t q,int n,const double* a,const double* d,const double* b,double* x) {
    if(n) gmres<<<1,coarse_limit,0,q>>>(n,a,d,b,x);
    return cudaGetLastError();
}
} // namespace eonsim::gpu
