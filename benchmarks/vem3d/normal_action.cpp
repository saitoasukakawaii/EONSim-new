// Distributed T^t J T on a regular n^3 grid. Only the element kernel and
// geometry are shared with the solver. This is a Jv benchmark, not a KSP run.
#include "eonsim/vem3d_element.hpp"
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#if defined(__linux__)
#include <sys/resource.h>
#endif

using namespace eonsim;
using namespace eonsim::vem3d;

namespace {
constexpr int ring[6][4]={{0,2,6,4},{1,3,7,5},{0,1,5,4},{2,3,7,6},{0,1,3,2},{4,5,7,6}};
constexpr double p=.3, young=3.;
constexpr std::array<double,9> shear{0.,.6,0.,0.,0.,.35,0.,0.,0.}; // Grad u, not F

// Identical translated geometries share projection data. Only internal faces
// are enriched. The base state F is a double shear with determinant one.
// Omitting the translation of each cell leaves its gradient unchanged.
struct Shape {
    Projection g;
    std::vector<Vec3> u,v;
    double oracle_error=-1.;
    explicit Shape(int mask) {
        std::vector<Vec3> x;
        std::vector<Face> faces;
        for(int a=0;a<8;++a) x.push_back({double(a&1),double(a>>1&1),double(a>>2)});
        for(int f=0;f<6;++f) {
            const auto& r=ring[f];
            if(mask&(1<<f)) {
                Vec3 center{.5,.5,.5};
                center[f/2]=f%2;
                int id=static_cast<int>(x.size());
                x.push_back(center);
                for(int j=0;j<4;++j) faces.push_back({r[j],r[(j+1)%4],id});
            } else faces.emplace_back(r,r+4);
        }
        g=project(x,faces,Formulation::sfvem_adaptive,6,true);
        for(auto a:x) u.push_back({.6*a[1],.35*a[2],0.});
        v.resize(u.size());
    }

    // Compare every component, including the volume row, before restriction.
    // One unabridged quadrature evaluation per local fan pattern in warm-up.
    void compare(const std::vector<double>& r,double dp,SolidLaw law) {
        const auto full=apply_incompressible_tangent(g,u,p,v,dp,young,law);
        if(full.size()!=r.size()) throw std::runtime_error("Different Jv dimensions");
        oracle_error=0.;
        for(std::size_t a=0;a<r.size();++a) {
            const double error=std::abs(r[a]-full[a])/std::max(1.,std::abs(full[a]));
            if(!(error<1.e-10)) throw std::runtime_error("Affine Jv disagrees with quadrature");
            oracle_error=std::max(oracle_error,error);
        }
    }
};

struct Grid {
    int n,rank,ranks,lo,hi,prev,next;
    // Each z slab begins with vertex triples and z-normal scalars, followed
    // by x/y-normal scalars and cell pressures. Exterior z scalars are padding.
    std::size_t vertices,plane,side,stride,owned;
    std::vector<double> x,y,incoming;
    std::map<int,Shape> shapes;
    long double local_work=0;
    Grid(int size,int id,int count):n(size),rank(id),ranks(count) {
        lo=n*rank/ranks;
        hi=n*(rank+1)/ranks;
        prev=rank?rank-1:MPI_PROC_NULL;
        next=rank+1<ranks?rank+1:MPI_PROC_NULL;
        vertices=3*(n+1)*(n+1);
        plane=vertices+n*n;
        side=n*(n-1);
        stride=plane+2*side+n*n;
        owned=(hi-lo)*stride+(hi==n?vertices:0);
        x.resize((hi-lo)*stride+plane);
        y.resize(x.size());
        incoming.resize(plane);
        for(std::size_t i=0;i<owned;++i) x[i]=std::sin(.137*(1+lo*stride+i));
        if(lo==0) std::fill(x.begin()+vertices,x.begin()+plane,0.);
        for(int i:{0,1,n-1}) for(int j:{0,1,n-1}) for(int k:{lo,lo+1,hi-1})
            if(k<hi) shapes.try_emplace(mask(i,j,k),mask(i,j,k));
    }

    int mask(int i,int j,int k) const {
        return (i>0)+2*(i+1<n)+4*(j>0)+8*(j+1<n)+16*(k>0)+32*(k+1<n);
    }

    void cell(int i,int j,int k,SolidLaw law,bool affine,bool check) {
        const int pattern=mask(i,j,k);
        auto& shape=shapes.at(pattern);
        auto& v=shape.v;
        const std::size_t z=(k-lo)*stride;
        const std::size_t a=z+plane;
        const std::size_t pos=i+n*j;
        const std::size_t ix=a+j*(n-1)+i,iy=a+side+j*n+i;
        const std::size_t q[6]={ix-1,ix,iy-n,iy,z+vertices+pos,z+stride+vertices+pos};
        const std::size_t pressure=a+2*side+pos;
        std::size_t indices[8];
        for(int b=0;b<8;++b) {
            indices[b]=z+(b>>2)*stride+3*(i+(b&1)+(n+1)*(j+(b>>1&1)));
            std::copy_n(&x[indices[b]],3,v[b].begin());
        }
        // T: use the positive coordinate normal on both adjacent cells.
        int id=8;
        for(int f=0;f<6;++f) if(pattern&(1<<f)) {
            Vec3 u{};
            for(int b:ring[f]) for(int d=0;d<3;++d) u[d]+=.25*v[b][d];
            u[f/2]+=x[q[f]];
            v[id++]=u;
        }
        auto r=affine?apply_affine_incompressible_tangent(shape.g,shear,p,v,x[pressure],young,law)
                     :apply_incompressible_tangent(shape.g,shape.u,p,v,x[pressure],young,law);
        if(check) {
            if(affine&&shape.oracle_error<0.) shape.compare(r,x[pressure],law);
            local_work+=r.back()*x[pressure];
            for(std::size_t b=0;b<v.size();++b) for(int d=0;d<3;++d)
                local_work+=r[3*b+d]*v[b][d];
        }
        // T^t: retain the normal and distribute the full nodal contribution.
        y[pressure]=r.back();
        id=8;
        for(int f=0;f<6;++f) if(pattern&(1<<f)) {
            for(int b:ring[f]) for(int d=0;d<3;++d) r[3*b+d]+=.25*r[3*id+d];
            y[q[f]]+=r[3*id+f/2];
            ++id;
        }
        for(int b=0;b<8;++b) for(int d=0;d<3;++d) y[indices[b]+d]+=r[3*b+d];
    }

    double action(SolidLaw law,bool affine,bool check) {
        std::fill(y.begin(),y.end(),0.);
        const auto halo=(hi-lo)*stride;
        double start=MPI_Wtime();
        MPI_Sendrecv(x.data(),plane,MPI_DOUBLE,prev,1,x.data()+halo,plane,MPI_DOUBLE,next,1,
                     MPI_COMM_WORLD,MPI_STATUS_IGNORE);
        double elapsed=MPI_Wtime()-start;
        local_work=0;
        for(int k=lo;k<hi;++k) for(int j=0;j<n;++j) for(int i=0;i<n;++i) cell(i,j,k,law,affine,check);
        start=MPI_Wtime();
        MPI_Sendrecv(y.data()+halo,plane,MPI_DOUBLE,next,2,incoming.data(),plane,MPI_DOUBLE,prev,2,
                     MPI_COMM_WORLD,MPI_STATUS_IGNORE);
        if(lo) for(std::size_t i=0;i<plane;++i) y[i]+=incoming[i];
        return elapsed+(MPI_Wtime()-start);
    }

    std::array<double,3> verify() const {
        double local[3]={0,0,static_cast<double>(local_work)},total[3];
        for(std::size_t i=0;i<owned;++i) {
            local[0]+=x[i]*y[i];
            local[1]+=y[i]*y[i];
        }
        MPI_Allreduce(local,total,3,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        const double error=std::abs(total[0]-total[2])/std::max(1.,std::abs(total[2]));
        if(!(error<1.e-10&&total[1]>0&&std::isfinite(total[1])))
            throw std::runtime_error("Inconsistent virtual work after halo reduction");
        return {total[0],std::sqrt(total[1]),error};
    }
};

void run(int n,int repeats,const std::string& mode,int rank,int ranks) {
    const bool affine=mode=="nhk_affine";
    if(n<3||n<ranks||n>2048||repeats<1||(mode!="linear"&&mode!="nhk"&&!affine))
        throw std::runtime_error("Expected 3 <= n <= 2048, n >= ranks, repeats >= 1, linear, nhk or nhk_affine");
    const auto law=mode=="linear"?SolidLaw::linear:SolidLaw::nhk_quad;
    Grid grid(n,rank,ranks);
    grid.action(law,affine,true);
    auto reference=grid.verify();
    double error=0.;
    int checked=0;
    if(affine) {
        std::array<double,64> errors;
        errors.fill(-1.);
        for(const auto& [mask,shape]:grid.shapes) errors[mask]=shape.oracle_error;
        MPI_Allreduce(MPI_IN_PLACE,errors.data(),64,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
        for(double e:errors) if(e>=0.) {
            error=std::max(error,e);
            ++checked;
        }
        // On each axis a cell touches the lower boundary, neither, or the upper.
        if(checked!=27) throw std::runtime_error("Incomplete comparison of affine fan patterns");
    }
    std::vector<double> times,communication;
    for(int i=0;i<repeats;++i) {
        MPI_Barrier(MPI_COMM_WORLD);
        double start=MPI_Wtime();
        double halo=grid.action(law,affine,false);
        double data[2]={MPI_Wtime()-start,halo},peak[2];
        MPI_Allreduce(data,peak,2,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
        times.push_back(peak[0]);
        communication.push_back(peak[1]);
    }
    double rss=0,maxrss;
#if defined(__linux__)
    rusage usage{};
    if(!getrusage(RUSAGE_SELF,&usage)) rss=usage.ru_maxrss/1024.;
#endif
    MPI_Reduce(&rss,&maxrss,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
    if(rank) return;
    auto median=[](auto& v) {
        std::sort(v.begin(),v.end());
        return .5*(v[(v.size()-1)/2]+v[v.size()/2]);
    };
    const auto cells=1LL*n*n*n,faces=3LL*(n-1)*n*n,dofs=3LL*(n+1)*(n+1)*(n+1)+faces+cells;
    std::cout<<std::setprecision(16)<<"SFVEM_JV {\"law\":\""<<mode<<"\",\"n\":"<<n
             <<",\"ranks\":"<<ranks<<",\"cells\":"<<cells<<",\"internal_faces\":"<<faces
             <<",\"dofs\":"<<dofs<<",\"repeats\":"<<repeats<<",\"median_s\":"<<median(times)
             <<",\"min_s\":"<<times.front()<<",\"max_s\":"<<times.back()
             <<",\"halo_median_s\":"<<median(communication)<<",\"rank_peak_MiB\":"<<maxrss
             <<",\"work\":"<<reference[0]<<",\"norm\":"<<reference[1]
             <<",\"checked_masks\":"<<checked<<",\"quadrature_error\":"<<error
             <<",\"work_relative_error\":"<<reference[2]<<"}\n";
}
}

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,ranks;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    try {
        if(argc!=4) throw std::runtime_error("Usage: normal_action n repeats linear|nhk|nhk_affine");
        run(std::stoi(argv[1]),std::stoi(argv[2]),argv[3],rank,ranks);
    } catch(const std::exception& error) {
        std::cerr<<"rank "<<rank<<": "<<error.what()<<std::endl;
        MPI_Abort(MPI_COMM_WORLD,1);
        return 1;
    }
    MPI_Finalize();
}
