#include "eonsim/vem_flow3d_mpi.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void expect(bool local,const char* what) {
    int bad=!local,any=0;
    MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(any) throw std::runtime_error(what);
}

void verify(int rank,int size) {
    const auto comm=MPI_COMM_WORLD;
    std::vector<Entry> matrix;
    std::vector<Term> rhs;
    // A rank may have neither elements nor owned rows. Duplicate equations
    // are assembled before taking the norm. Return repeated, remote IDs.
    if(rank==size-1) {
        matrix={{0,0,3},{0,1,-1},{1,0,-1}};
        rhs={{0,1},{1,-2}};
    }
    if(rank==0) {
        matrix.push_back({0,0,1});
        rhs.push_back({0,4});
    }
    const double norm=assembled_norm(comm,2,rhs);
    expect(std::abs(norm-std::sqrt(29.))<1e-12,"assembled RHS norm");
    const auto small=distributed_solve(comm,2,matrix,rhs,{1,0,1},1e-12);
    expect(small.values.size()==3&&std::abs(small.values[0]-3)<1e-12&&
           std::abs(small.values[1]-2)<1e-12&&small.values[2]==small.values[0]&&
           small.residual<=1e-12,"off-process saddle solve");
    const auto zero=distributed_solve(comm,2,matrix,{}, {},1e-12);
    expect(zero.values.empty()&&!zero.iterations&&zero.residual==0,"empty RHS or requested set");
    bool rejected=false;
    if(rank==size-1) rhs.push_back({2,0});
    try { assembled_norm(comm,2,rhs); } catch(const std::runtime_error&) {rejected=true;}
    expect(rejected,"collective invalid-row rejection");

    // One velocity per link, one pressure per junction except the gauge,
    // plus a stiff coupled degree of freedom. Matrix is nonsymmetric.
    constexpr int m=68,n=2*m;
    const auto exact=[](int i) {return std::cos(.17*i);};
    matrix.clear();
    rhs.clear();
    std::vector<int> ids;
    auto add=[&](int i,int j,double a) {
        matrix.push_back({i,j,a});
        rhs.push_back({i,a*exact(j)});
    };
    for(int i=rank;i<m;i+=size) {
        add(i,i,2);
        if(i+1<m) {
            add(i,i+1,-.3); add(i+1,i,-.8); add(i+1,i+1,.5);
            add(m+i,i,-1); add(m+i,i+1,1);
            add(i,m+i,-1); add(i+1,m+i,1);
        } else {
            add(i,n-1,.5); add(n-1,i,-.125); add(n-1,n-1,1e4);
        }
        ids.push_back(i);
        ids.push_back(m+i);
    }
    const auto x=distributed_solve(comm,n,matrix,rhs,ids,1e-10);
    double error=0;
    for(std::size_t k=0;k<ids.size();++k) error=std::max(error,std::abs(x.values.at(k)-exact(ids[k])));
    expect(error<1e-7&&x.residual<=1e-10&&x.iterations>0,"mixed nonsymmetric solve");
    if(!rank) std::cout<<"ranks="<<size<<" n="<<n<<" iterations="<<x.iterations
                       <<" true_residual="<<x.residual<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,size,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&size);
    try { verify(rank,size); }
    catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
