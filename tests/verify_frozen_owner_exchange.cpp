// Frozen pressure RAS diagnostic. The standalone input files are either
// historical PETSc records or a synthetic CTest fixture, never an online solve.
#include <mpi.h>
#include <petscblaslapack.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>
using V=std::vector<double>;
using I=std::vector<int>;
static int rank_id,ranks;
void require(bool ok,const char* message="invalid exchange") {
    if(!ok) {
        std::cerr<<"rank "<<rank_id<<": "<<message<<std::endl;
        MPI_Abort(MPI_COMM_WORLD,2);
    }
}
struct Exchange {
    I count,offset,in,at;
    std::vector<I> sends,receives;
    Exchange():count(ranks),offset(ranks),in(ranks),at(ranks),sends(ranks),receives(ranks) {}
    void add(int src,int dst,int from,int to) {
        if(src==rank_id) sends[dst].push_back(from);
        if(dst==rank_id) receives[src].push_back(to);
    }
    void execute(const V& x,V& y) {
        V b;
        for(int i=0;i<ranks;++i) {
            count[i]=sends[i].size(); in[i]=receives[i].size();
            offset[i]=b.size(); if(i) at[i]=at[i-1]+in[i-1];
            for(int j:sends[i]) {require(std::isfinite(x.at(j)));b.push_back(x.at(j));}
        }
        V c(at.back()+in.back());
        require(MPI_Alltoallv(b.data(),count.data(),offset.data(),MPI_DOUBLE,
                              c.data(),in.data(),at.data(),MPI_DOUBLE,MPI_COMM_WORLD)==MPI_SUCCESS);
        for(int i=0;i<ranks;++i) {
            int k=at[i];
            for(int j:receives[i]) y.at(j)=c.at(k++);
        }
    }
};
int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD,&rank_id);
    MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    require(ranks==1||ranks==2||ranks==4);
    std::ifstream config("map"+std::to_string(ranks));
    constexpr int n=154;
    I owner(n);
    for(int& i:owner) require((config>>i)&&i>=0&&i<ranks,"invalid owner");
    I coverage(n);
    Exchange gather,scatter;
    I outer[4],offsets;
    int extent=0,remote=0,returned=0;
    for(int k=0;k<4;++k) {
        int m,l;
        require((config>>m>>l)&&m>0&&m<=n&&l>0&&l<=m,"invalid patch size");
        offsets.push_back(extent);
        int host=k*ranks/4;
        outer[k].resize(m);
        I position(n,-1);
        for(int& i:outer[k]) {
            require((config>>i)&&i>=0&&i<n&&position[i]==-1,"invalid outer row");
            position[i]=extent++;
            gather.add(owner[i],host,i,position[i]);
            remote+=owner.at(i)!=host;
        }
        for(int j=0;j<l;++j) {
            int i;
            require((config>>i)&&i>=0&&i<n&&position[i]>=0&&coverage[i]==0,"invalid inner row");
            coverage[i]=1;
            scatter.add(host,owner[i],position[i],i);
            returned+=host!=owner.at(i);
        }
    }
    config>>std::ws;
    require(config.eof()&&std::all_of(coverage.begin(),coverage.end(),[](int v){return v==1;}),
            "incomplete map or trailing map data");
    std::ifstream input("frozen",std::ios::binary);
    for(int step=0;step<8;++step) {
        auto read=[&](int size) {
            V a(size);
            input.read(reinterpret_cast<char*>(a.data()),sizeof(double)*size);
            require(input.good(),"truncated frozen data");
            require(std::all_of(a.begin(),a.end(),[](double x){return std::isfinite(x);}),
                    "nonfinite frozen data");
            return a;
        };
        V mat=read(n*n),rhs=read(n),target=read(n);
        for(int i=0;i<n;++i) if(owner[i]!=rank_id) rhs[i]=NAN;
        V buf(extent,NAN),sol(n,NAN);
        gather.execute(rhs,buf);
        for(int k=0;k<4;++k) if(k*ranks/4==rank_id) {
            auto& ids=outer[k];
            PetscBLASInt m=static_cast<PetscBLASInt>(ids.size()),one=1,info=0;
            V block(m*m);
            std::vector<PetscBLASInt> piv(m);
            for(int j=0;j<m;++j) for(int i=0;i<m;++i)
                block[i+m*j]=mat[ids[i]*n+ids[j]];
            LAPACKgesv_(&m,&one,block.data(),&m,piv.data(),buf.data()+offsets[k],&m,&info);
            require(info==0,"patch solve failed");
        }
        scatter.execute(buf,sol);
        double local[2]={},global[2]={};
        for(int i=0;i<n;++i) if(owner[i]==rank_id) {
            local[0]+=std::pow(sol[i]-target[i],2);
            local[1]+=target[i]*target[i];
        }
        require(MPI_Allreduce(local,global,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD)==MPI_SUCCESS);
        require(global[1]>0&&std::isfinite(global[1]),"invalid target norm");
        double gap=std::sqrt(global[0]/global[1]);
        require(gap<1.e-11,"target mismatch");
        if(!rank_id) std::cout<<ranks<<","<<step+1<<","<<remote<<","<<returned<<","<<std::setprecision(17)<<gap<<"\n";
    }
    require(input.peek()==std::ifstream::traits_type::eof()&&!input.bad(),"trailing frozen data");
    MPI_Finalize();
}
