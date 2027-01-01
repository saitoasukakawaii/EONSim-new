#include "eonsim/vem_flow3d_mpi.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void expect(bool local,const char* what) {
    int bad=!local,any=0;
    MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(any) throw std::runtime_error(what);
}

void matrix_free(int rank,int size) {
    const auto comm=MPI_COMM_WORLD;
    const int last=size-1;
    std::vector<int> ids;
    std::vector<Term> rhs,scale;
    if(rank==last) {
        ids={1,0,1};
        rhs={{0,2},{1,8}};
        scale={{0,1},{1,32}};
    }
    if(rank==0) scale.insert(scale.end(),{{0,3},{1,32}});
    // All rows have the same normalized diagonal after combining duplicate
    // scale entries across ranks. Even a rank with no rows may own the cell.
    const Action diagonal=[&](const std::vector<double>& x) {
        if(x.size()!=ids.size()) throw std::runtime_error("Wrong support size");
        std::vector<Term> terms;
        if(rank==last) {
            if(x[0]!=x[2]) throw std::runtime_error("Duplicate input differs");
            terms={{0,4*x[1]},{1,16*x[0]},{1,48*x[2]}};
        }
        return terms;
    };
    for(bool scaled:{false,true}) {
        const auto result=matrix_free_solve(comm,2,diagonal,rhs,ids,
                                            scaled?scale:std::vector<Term>{},1e-12);
        bool ok=result.values.size()==ids.size()&&result.residual<=1e-12&&
                result.iterations==(scaled?1:2);
        if(ok&&rank==last) {
            const auto& x=result.values;
            const double residual=std::hypot(4*x[1]-2,64*x[0]-8);
            ok=x[0]==x[2]&&residual<=1e-12&&std::abs(residual-result.residual)<1e-14;
        }
        expect(ok,"Matrix-free scaling, true residual or duplicate gather");
    }
    const auto zero=matrix_free_solve(comm,2,diagonal,{},ids,scale,1e-12);
    expect(!zero.iterations&&zero.residual==0&&zero.values==std::vector<double>(ids.size()),
           "Matrix-free empty RHS");

    // Each fault is injected by just one rank, including on partitions with
    // no input. All ranks must leave the solve through the same failure path.
    auto reject=[&](const Action& action,const std::vector<Term>& d,const char* what) {
        bool failed=false;
        try { matrix_free_solve(comm,2,action,rhs,ids,d,1e-12); }
        catch(const std::runtime_error&) { failed=true; }
        expect(failed,what);
    };
    reject([&](const auto& x) {
        if(!rank) throw std::logic_error("Bad local cell");
        return diagonal(x);
    },scale,"Matrix-free callback exception was not collective");
    reject([&](const auto& x) {
        auto y=diagonal(x);
        if(!rank) y.push_back({2,0});
        return y;
    },scale,"Matrix-free invalid output ID");
    reject([&](const auto& x) {
        auto y=diagonal(x);
        if(!rank) y.push_back({0,std::numeric_limits<double>::infinity()});
        return y;
    },scale,"Matrix-free nonfinite output");
    reject(rank==last?Action{}:diagonal,scale,"Missing matrix-free callback");
    reject(diagonal,rank==last?std::vector<Term>{{0,1}}:std::vector<Term>{},
           "Matrix-free incomplete scaling");
    if(rank==last) scale.push_back({0,-.25});
    reject(diagonal,scale,"Matrix-free negative partial scale");
    if(rank==last) ids.push_back(2);
    reject(diagonal,{},"Matrix-free invalid request");
}

void verify(int rank,int size) {
    const auto comm=MPI_COMM_WORLD;
    matrix_free(rank,size);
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

    // Supply local cell products without constructing distributed rows.
    // Deliberately retain repeated column IDs in the callback support.
    std::vector<int> support;
    std::vector<Term> scale;
    for(auto a:matrix) {
        support.push_back(a.col);
        scale.push_back({a.row,std::abs(a.value)});
    }
    const auto action=[&](const std::vector<double>& input) {
        std::vector<Term> terms;
        terms.reserve(matrix.size());
        for(std::size_t i=0;i<matrix.size();++i)
            terms.push_back({matrix[i].row,matrix[i].value*input[i]});
        return terms;
    };
    const auto mf=matrix_free_solve(comm,n,action,rhs,support,scale,1e-10);
    double mf_error=0;
    for(std::size_t i=0;i<support.size();++i)
        mf_error=std::max(mf_error,std::abs(mf.values.at(i)-exact(support[i])));
    expect(mf_error<1e-7&&mf.residual<=1e-10&&mf.iterations>120,
           "Restarted matrix-free saddle solve");
    if(!rank) std::cout<<"ranks="<<size<<" n="<<n<<" iterations="<<x.iterations
                       <<" true_residual="<<x.residual<<" mf_iterations="<<mf.iterations
                       <<" mf_residual="<<mf.residual<<'\n';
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
