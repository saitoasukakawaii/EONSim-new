// Frozen pressure RAS diagnostic. Inputs are prepared from authenticated
// PETSc records by the companion Slurm driver, never from the online solve.
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
extern "C" void dgesv_(int*,int*,double*,int*,int*,double*,int*,int*);
using V=std::vector<double>;
using I=std::vector<int>;
static int rank_id,ranks;
void require(bool ok) { if(!ok) MPI_Abort(MPI_COMM_WORLD,2); }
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
        MPI_Alltoallv(b.data(),count.data(),offset.data(),MPI_DOUBLE,
                      c.data(),in.data(),at.data(),MPI_DOUBLE,MPI_COMM_WORLD);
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
    for(int& i:owner) config>>i;
    Exchange gather,scatter;
    I outer[4],offsets;
    int extent=0,remote=0,returned=0;
    for(int k=0;k<4;++k) {
        int m,l;config>>m>>l;
        require(config.good()&&m>0&&m<=n&&l>0&&l<=m);
        offsets.push_back(extent);
        int host=k*ranks/4;
        outer[k].resize(m);
        for(int& i:outer[k]) {
            config>>i;
            gather.add(owner.at(i),host,i,extent++);
            remote+=owner.at(i)!=host;
        }
        for(int j=0;j<l;++j) {
            int i;config>>i;
            auto pos=std::find(outer[k].begin(),outer[k].end(),i);
            require(pos!=outer[k].end());
            scatter.add(host,owner.at(i),offsets[k]+(pos-outer[k].begin()),i);
            returned+=host!=owner.at(i);
        }
    }
    std::ifstream input("frozen",std::ios::binary);
    for(int step=0;step<8;++step) {
        auto read=[&](int size) {
            V a(size);
            input.read(reinterpret_cast<char*>(a.data()),sizeof(double)*size);
            require(input.good());
            return a;
        };
        V mat=read(n*n),rhs=read(n),target=read(n);
        for(int i=0;i<n;++i) if(owner[i]!=rank_id) rhs[i]=NAN;
        V buf(extent,NAN),sol(n,NAN);
        gather.execute(rhs,buf);
        for(int k=0;k<4;++k) if(k*ranks/4==rank_id) {
            auto& ids=outer[k];int m=ids.size(),one=1,info=0;
            V block(m*m);I piv(m);
            for(int j=0;j<m;++j) for(int i=0;i<m;++i)
                block[i+m*j]=mat[ids[i]*n+ids[j]];
            dgesv_(&m,&one,block.data(),&m,piv.data(),buf.data()+offsets[k],&m,&info);
            require(info==0);
        }
        scatter.execute(buf,sol);
        double local[2]={},global[2]={};
        for(int i=0;i<n;++i) if(owner[i]==rank_id) {
            local[0]+=std::pow(sol[i]-target[i],2);
            local[1]+=target[i]*target[i];
        }
        MPI_Allreduce(local,global,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        double gap=std::sqrt(global[0]/global[1]);
        require(gap<1.e-11);
        if(!rank_id) std::cout<<ranks<<","<<step+1<<","<<remote<<","<<returned<<","<<gap<<"\n";
    }
    MPI_Finalize();
}

