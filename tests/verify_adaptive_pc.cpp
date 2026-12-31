#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include "../src/algebra/linear/linear_policy.hpp"
#include "verify_bipn_history.hpp"
#include "../src/algebra/preconditioner/adaptive_pc.hpp"
#include "../src/algebra/linear/outer_fgmres.hpp"
#include "../src/algebra/linear/arnoldi_panel.hpp"
#include "../src/algebra/linear/outer_spmv.hpp"
#include "../src/algebra/linear/nest_product.hpp"
namespace eonsim::pc_detail {
#include "../src/algebra/preconditioner/split_products.hpp"
}
#include "../src/algebra/preconditioner/trace_load.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

using namespace eonsim;
namespace {
void verify_arnoldi_panel(MPI_Comm comm) {
    eonsim::nonlinear_detail::ArnoldiPanel panel;
    int bad=0;
    for(int n:{0,1,7,8,13,895,896,897,1819,91}) {
        const int capacity=n==1819?91:11;
        panel.resize(n,capacity);
        std::vector<double> basis(n*capacity),coeff(capacity),out(capacity+2);
        std::vector<double> seed(n+2,9.);
        for(int i=0;i<n;++i) seed[i+1]=std::cos(.022*(i+1));
        for(int j=0;j<capacity;++j) {
            coeff[j]=std::sin(.437*(j+1));
            for(int i=0;i<n;++i) basis[n*j+i]=std::sin(.123*(i+1)*(j+1));
            panel.store(j,n?basis.data()+n*j:nullptr);
        }
        // Include an unaligned x, a zero column count, partial tiles, a full
        // restart and overwriting one column while retaining the others.
        for(int count:{0,1,2,3,4,5,7,8,9,capacity,capacity}) {
            auto y=seed;
            std::fill(out.begin(),out.end(),-7.);
            panel.dots(count,n?y.data()+1:nullptr,out.data()+1);
            panel.add(count,coeff.data(),n?y.data()+1:nullptr);
            if(out.front()!=-7.||out[count+1]!=-7.||y.front()!=9.||y.back()!=9.) bad=1;
            for(int j=0;j<count;++j) {
                long double dot=0,scale=0;
                for(int i=0;i<n;++i) {
                    const long double product=static_cast<long double>(basis[n*j+i])*seed[i+1];
                    dot+=product;
                    scale+=std::abs(product);
                }
                if(!(std::abs(out[j+1]-dot)<=1.e-14L*(1+scale))) bad=1;
            }
            for(int i=0;i<n;++i) {
                long double sum=seed[i+1],scale=1;
                for(int j=0;j<count;++j) {
                    const long double product=static_cast<long double>(basis[n*j+i])*coeff[j];
                    sum+=product;
                    scale+=std::abs(product);
                }
                if(!(std::abs(y[i+1]-sum)<=1.e-14L*scale)) bad=1;
            }
            if(count==capacity) {
                for(int i=0;i<n;++i) basis[n+i]*=-2.;
                panel.store(1,n?basis.data()+n:nullptr);
            }
        }
    }
    int any=0;
    if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any)
        throw std::runtime_error("Arnoldi panel product or update disagrees with scalar reference");
}

void verify_lower_order(MPI_Comm comm) {
    int rank=0,size=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    if(size<3) return;
    // Discover the higher owner first. Ordering by owner swaps both slots.
    const int a=(rank+1)%size,b=(rank+2)%size;
    PetscSFNode nodes[2]={{std::max(a,b),0},{std::min(a,b),1}};
    nonlinear_detail::NestProduct graph;
    EONSIM_PETSC(PetscSFCreate(comm,graph.halo.put()));
    EONSIM_PETSC(PetscSFSetGraph(graph.halo.get(),3,2,nullptr,PETSC_COPY_VALUES,nodes,PETSC_COPY_VALUES));
    PetscOwner<Mat,MatDestroy> matrices[2];
    Mat retained[16]{};
    for(int j=0;j<2;++j) {
        EONSIM_PETSC(MatCreateAIJ(comm,1,1,size,size,0,nullptr,1,nullptr,matrices[j].put()));
        Mat m=retained[8+j]=matrices[j].get(),diag,off;
        EONSIM_PETSC(MatSetValue(m,rank,nodes[j].rank,j?3.:2.,INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(m,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(m,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatMPIAIJGetSeqAIJ(m,&diag,&off,nullptr));
        const std::vector<PetscInt> ids{j};
        graph.panels[24+j].build(off,2,0,&ids);
    }
    pc_detail::LowerRow lower;
    lower.build(comm,2,graph,retained);
    PetscOwner<Vec,VecDestroy> rhs;
    EONSIM_PETSC(VecCreateMPI(comm,1,size,rhs.put()));
    for(int pass=0;pass<2;++pass) {
        if(pass) {
            EONSIM_PETSC(MatScale(retained[8],2.));
            lower.refresh(1u<<8);
        }
        const PetscScalar x[]={10.*rank,10.*rank+1.,0.};
        PetscScalar work[3]{};
        EONSIM_PETSC(VecSet(rhs.get(),11.));
        EONSIM_PETSC(lower.subtract(x,work,{2},rhs.get()));
        const PetscInt id=rank;
        PetscScalar result;
        EONSIM_PETSC(VecGetValues(rhs.get(),1,&id,&result));
        if(result!=11.-(pass?4.:2.)*(10.*nodes[0].rank)-3.*(10.*nodes[1].rank+1.))
            throw std::runtime_error("Fused lower row exchanged the wrong ghost columns");
    }
}

#if defined(__AVX2__)
void verify_coupled_spmv(MPI_Comm comm) {
    using namespace eonsim;
    int rank=0,size=1;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    const int active=size==4?3:size;
    constexpr PetscInt stride=21;
    const PetscInt n=rank<active?stride:0,N=active*stride;
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,N,N,n,nullptr,N-n,nullptr,matrix.put()));
    Mat a=matrix.get();
    EONSIM_PETSC(MatSetOption(a,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
    PetscOwner<Vec,VecDestroy> x,y,ref;
    EONSIM_PETSC(MatCreateVecs(a,x.put(),y.put()));
    EONSIM_PETSC(VecDuplicate(y.get(),ref.put()));
    nonlinear_detail::OuterSpMV base,tiled;
    const bool ghosts=!rank&&active>1;
    for(int pass=0;pass<3;++pass) {
        // A dense ALE tile, a shifted tile (uniform then nonuniform),
        // and an almost matching tile whose first ALE column differs.
        for(PetscInt i=0;i<n;++i) {
            const int group=i/7,lane=i%7;
            const int count=lane<4?14+(pass==2&&!group):group==1?2:6;
            for(int j=0;j<count;++j) {
                const int c=lane<4?j:group==1?7*j+lane:7*(j/3)+4+j%3-(group==2&&j<3);
                const PetscInt row=rank*stride+i;
                const auto row_factor=group==1&&lane>=4&&!pass?4:lane;
                const double value=.019*(1+pass+row_factor-2*j);
                EONSIM_PETSC(MatSetValue(a,row,rank*stride+c,value,INSERT_VALUES));
                if(ghosts) EONSIM_PETSC(MatSetValue(a,row,stride+c,-.375*value,INSERT_VALUES));
            }
        }
        EONSIM_PETSC(MatAssemblyBegin(a,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a,MAT_FINAL_ASSEMBLY));
        double* xx=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(x.get(),&xx));
        for(PetscInt i=0;i<n;++i) xx[i]=std::sin((rank*stride+i+1)*.71*(pass+1));
        EONSIM_PETSC(VecRestoreArrayWrite(x.get(),&xx));
        const auto pin=size>1;
        const int expected=n?(pass==2?1:2)*(ghosts?2:1):0;
        if(!base.prepare(a,x.get(),false,true,true,pin)||
           !tiled.prepare(a,x.get(),false,true,true,pin,true)||tiled.cache_hit()||
           tiled.tile_count()!=expected||
           !tiled.prepare(a,x.get(),false,true,true,pin,true)||!tiled.cache_hit())
            throw std::runtime_error("Coupled SpMV tiled graph or cache mismatch");
        base.apply(a,x.get(),ref.get());
        EONSIM_PETSC(VecSet(y.get(),-123.));
        tiled.apply(a,x.get(),y.get());
        PetscBool same=PETSC_FALSE;
        EONSIM_PETSC(VecEqual(y.get(),ref.get(),&same));
        if(!same) throw std::runtime_error("Coupled SpMV changed streamed AIJ results");
    }
    if(!tiled.prepare(a,x.get(),false,true,true,size>1)||tiled.cache_hit()||tiled.tile_count())
        throw std::runtime_error("Disabling coupled SpMV retained a tiled graph");
}
#endif

void verify_outer_spmv(MPI_Comm comm) {
    using namespace eonsim;
    int rank=0,size=1;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    // Include an empty rank, a sender without ghosts and a receiver. Cover
    // both contiguous component lanes and irregular scalar/empty rows.
    const PetscInt active=size>2?size-1:size;
    constexpr PetscInt stride=19;
    const PetscInt n=rank<active?stride:0,N=stride*active;
    nonlinear_detail::OuterSpMV product;
    PetscOwner<Vec,VecDestroy> x,y,ref;
    EONSIM_PETSC(VecCreate(comm,x.put()));
    EONSIM_PETSC(VecSetSizes(x.get(),n,N));
    EONSIM_PETSC(VecSetType(x.get(),size>1?VECMPI:VECSEQ));
    EONSIM_PETSC(VecDuplicate(x.get(),y.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),ref.put()));
#ifdef _OPENMP
    PetscOwner<Vec,VecDestroy> threaded;
    EONSIM_PETSC(VecDuplicate(x.get(),threaded.put()));
#endif
    const auto compare=[&](Mat a,bool skip,bool stream=false,bool pin=false) {
        if(!product.prepare(a,x.get(),skip,true,stream,pin)||product.cache_hit()||product.persistent()!=pin)
            throw std::runtime_error("Packed SpMV reused a changed matrix or packing mode");
        if(!product.prepare(a,x.get(),skip,true,stream,pin)||!product.cache_hit())
            throw std::runtime_error("Packed SpMV missed an unchanged matrix");
        for(int k=0;k<3;++k) {
            double* data=nullptr;
            EONSIM_PETSC(VecGetArrayWrite(x.get(),&data));
            for(PetscInt j=0;j<n;++j) data[j]=std::sin((rank*stride+j+1)*.71*(k+1));
            EONSIM_PETSC(VecRestoreArrayWrite(x.get(),&data));
            EONSIM_PETSC(VecSet(y.get(),123.));
            product.apply(a,x.get(),y.get());
#ifdef _OPENMP
            EONSIM_PETSC(VecSet(threaded.get(),-456.));
            product.apply_completed<true>(x.get(),threaded.get(),[](PetscInt,const double*) noexcept {});
            PetscBool identical=PETSC_FALSE;
            EONSIM_PETSC(VecEqual(y.get(),threaded.get(),&identical));
            if(!identical) throw std::runtime_error("Threaded packed SpMV changed a row sum");
#endif
            EONSIM_PETSC(MatMult(a,x.get(),ref.get()));
            EONSIM_PETSC(VecAXPY(y.get(),-1.,ref.get()));
            double norm=0;
            EONSIM_PETSC(VecNorm(y.get(),NORM_INFINITY,&norm));
            if(!(norm<1.e-13)) throw std::runtime_error("Packed SpMV differs from AIJ");
        }
    };
    for(PetscInt pass=0;pass<2;++pass) {
        PetscOwner<Mat,MatDestroy> matrix;
        EONSIM_PETSC(MatCreateAIJ(comm,n,n,N,N,n,nullptr,N-n,nullptr,matrix.put()));
        Mat a=matrix.get();
        EONSIM_PETSC(MatSetOption(a,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
        EONSIM_PETSC(MatSetOption(a,MAT_IGNORE_ZERO_ENTRIES,PETSC_FALSE));
        for(PetscInt refresh=0;refresh<5;++refresh) {
            if(refresh) EONSIM_PETSC(MatZeroEntries(a));
            for(PetscInt i=0;i<n-1;++i) {
                const PetscInt shift=i<7?0:i<10?i-7:i<14?i-10:0;
                const PetscInt count=i<4?7:i<7?4:i<10?3:i<14?2:1+i%3;
                for(PetscInt j=0;j<count;++j) {
                    const auto col=(i<7?2*j:5*j)+shift;
                    // Exercise 0 -> nonzero -> 0 at a fixed graph. Only the
                    // final lane is live in each shared/shifted panel at j=0.
                    const bool last=i==3||i==6||i==9||i==13||i>=14;
                    double value=(i+2*j-5)*.032*(refresh?2.1:1.);
                    if(j==0) value=refresh==1&&last ? .34 : -0.;
                    if(refresh==3) value=0.;
                    EONSIM_PETSC(MatSetValue(a,rank*stride+i,rank*stride+col,value,INSERT_VALUES));
                    if(rank==0&&active>1)
                        EONSIM_PETSC(MatSetValue(a,i,stride+pass+col,-value,INSERT_VALUES));
                }
            }
            if(refresh==4&&rank==0)
                EONSIM_PETSC(MatSetValue(a,1,N-1,1.,INSERT_VALUES));
            EONSIM_PETSC(MatAssemblyBegin(a,MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(a,MAT_FINAL_ASSEMBLY));
            compare(a,pass!=0);
            if(size>1) compare(a,pass!=0,false,true);
        }
        compare(a,pass==0); // Toggle packing without changing matrix identity.
        if(size>1) {
            // Mutate the local block on just one rank without touching the
            // parent AIJ state. All ranks must participate in invalidation.
            Mat diagonal=nullptr,off=nullptr;
            const PetscInt* ghosts=nullptr;
            EONSIM_PETSC(MatMPIAIJGetSeqAIJ(a,&diagonal,&off,&ghosts));
            if(!rank) EONSIM_PETSC(MatScale(off,2.));
            compare(a,pass==0);
        }
        if(!product.prepare(a,x.get(),pass==0)||product.cache_hit())
            throw std::runtime_error("Packed SpMV reused values with reuse disabled");
    }
    // Two complete 4 x 7 and 3 x 3 runs. The last groups have the right
    // length but a gap inside a run. Shifted coefficients agree only at
    // even refreshes, so the packed offset of every later group changes.
    PetscOwner<Mat,MatDestroy> tiles;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,N,N,n,nullptr,N-n,nullptr,tiles.put()));
    for(int refresh=0;refresh<3;++refresh) {
        Mat a=tiles.get();
        for(PetscInt i=0;i<n-1;++i) {
            const PetscInt count=i<4?14:i<7?6:i<10?4:i<14?7:i<17?6:1;
            for(PetscInt j=0;j<count;++j) {
                const PetscInt col=i<4?j+5*(j/7):i<7?j+4*(j/3):i<10?4*j+i-7:2*j;
                const auto row=i>=7&&i<10&&refresh!=1?7:i;
                const double value=.019*(row-2*j+refresh);
                EONSIM_PETSC(MatSetValue(a,rank*stride+i,rank*stride+col,value,INSERT_VALUES));
                if(rank==0&&active>1)
                    EONSIM_PETSC(MatSetValue(a,i,stride+col,-value,INSERT_VALUES));
            }
        }
        EONSIM_PETSC(MatAssemblyBegin(a,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a,MAT_FINAL_ASSEMBLY));
        compare(a,false,true);
        if(size>1) compare(a,false,true,true);
    }
    compare(tiles.get(),false);
    compare(tiles.get(),false,true);
    if(product.prepare(tiles.get(),x.get(),true,true,true))
        throw std::runtime_error("Packed SpMV combined incompatible streaming and trimming plans");
    PetscOwner<Mat,MatDestroy> unsupported;
    EONSIM_PETSC(MatCreateShell(comm,n,n,N,N,nullptr,unsupported.put()));
    if(product.prepare(unsupported.get(),x.get()))
        throw std::runtime_error("Packed SpMV accepted a matrix shell");
#ifdef _OPENMP
    if(size>1) {
        // A full remote block exceeds the serial halo cutoff. Its panels
        // are wider than the local diagonal, so the two cuts are unrelated.
        constexpr PetscInt m=96;
        PetscOwner<Mat,MatDestroy> dense;
        EONSIM_PETSC(MatCreateAIJ(comm,m,m,m*size,m*size,1,nullptr,m,nullptr,dense.put()));
        PetscInt columns[m];
        PetscScalar values[m];
        for(PetscInt j=0;j<m;++j) columns[j]=((rank+1)%size)*m+j;
        for(PetscInt i=0;i<m;++i) {
            const PetscInt row=rank*m+i;
            for(PetscInt j=0;j<m;++j) values[j]=.001*(i-j+1);
            EONSIM_PETSC(MatSetValue(dense.get(),row,row,1.,INSERT_VALUES));
            EONSIM_PETSC(MatSetValues(dense.get(),1,&row,m,columns,values,INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(dense.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(dense.get(),MAT_FINAL_ASSEMBLY));
        PetscOwner<Vec,VecDestroy> in,out,other;
        EONSIM_PETSC(MatCreateVecs(dense.get(),in.put(),out.put()));
        EONSIM_PETSC(VecDuplicate(out.get(),other.put()));
        EONSIM_PETSC(VecSet(in.get(),.75+rank));
        if(!product.prepare(dense.get(),in.get(),false,true,true,true))
            throw std::runtime_error("Failed to pack large MPIAIJ halo");
        product.apply(dense.get(),in.get(),out.get());
        product.apply_completed<true>(in.get(),other.get(),[](PetscInt,const double*) noexcept {});
        PetscBool identical=PETSC_FALSE;
        EONSIM_PETSC(VecEqual(out.get(),other.get(),&identical));
        if(!identical) throw std::runtime_error("Threaded halo changed a row sum");
    }
#endif
}

void verify_compact_transfer(MPI_Comm comm) {
    int rank=0,size=1;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    // Interleaved owned fields, rectangular products, off-rank columns
    // and an empty partition. The child solves are identical in all cases.
    const PetscInt active=size>2?size-1:size;
    const PetscInt n=rank<active?10:0,N=10*active;
    PcBlock root;
    root.begin=std::min<PetscInt>(rank,active)*10;
    root.children.resize(3);
    root.children[0].name="fluid";
    root.children[1].name="solid";
    root.children[2].name="mesh";
    for(PetscInt i=0;i<n;++i) root.children[i%3].root_rows.push_back(root.begin+i);
    PetscOwner<Mat,MatDestroy> a;
    PetscOwner<Vec,VecDestroy> rhs,x,ref;
    PetscOwner<PC,PCDestroy> shell;
    PetscOwner<KSP,KSPDestroy> children[3];
    KSP solvers[3]{};
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,N,N,n,nullptr,N-n,nullptr,a.put()));
    EONSIM_PETSC(MatSetOption(a.get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_FALSE));
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),ref.put()));
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    for(int i=0;i<3;++i) {
        EONSIM_PETSC(KSPCreate(comm,children[i].put()));
        solvers[i]=children[i].get();
        EONSIM_PETSC(KSPSetType(solvers[i],KSPPREONLY));
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(solvers[i],&pc));
        EONSIM_PETSC(PCSetType(pc,PCNONE));
    }
    pc_detail::trace_load::CompactSweep sweeps[3];
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_trace_sparse","true"));
    for(int k=0;k<3;++k) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_trace_direct",k?"true":"false"));
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_trace_pack",k==2?"true":"false"));
        sweeps[k].prepare(comm,root,solvers);
    }
    for(auto name:{"-pc_trace_sparse","-pc_trace_direct","-pc_trace_pack"})
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,name));
    for(int step=0;step<3;++step) {
        if(step) EONSIM_PETSC(MatZeroEntries(a.get()));
        const PetscInt next=10*((rank+1)%active);
        for(PetscInt i=0;i<n;++i) {
            const auto row=root.begin+i;
            EONSIM_PETSC(MatSetValue(a.get(),row,row,1.,INSERT_VALUES));
            if(i%3==1) EONSIM_PETSC(MatSetValue(a.get(),row,next+i-1,.15*(1+step),INSERT_VALUES));
            if(i%3==2) {
                EONSIM_PETSC(MatSetValue(a.get(),row,next+i-1,-.2*(1+step),INSERT_VALUES));
                EONSIM_PETSC(MatSetValue(a.get(),row,next+i-2,step==1&&!rank?.35:0.,INSERT_VALUES));
            }
        }
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
        if(!step) for(int i=0;i<3;++i) {
            PetscOwner<Mat,MatDestroy> diag;
            IS is=sweeps[0].rows[i].get();
            EONSIM_PETSC(MatCreateSubMatrix(a.get(),is,is,MAT_INITIAL_MATRIX,diag.put()));
            EONSIM_PETSC(KSPSetOperators(solvers[i],diag.get(),diag.get()));
        }
        PetscScalar* data=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(rhs.get(),&data));
        for(PetscInt i=0;i<n;++i) data[i]=std::sin(.17*(root.begin+i+step+1));
        EONSIM_PETSC(VecRestoreArrayWrite(rhs.get(),&data));
        for(int k=0;k<3;++k) {
            auto& sweep=sweeps[k];
            EONSIM_PETSC(sweep.refresh(a.get()));
            if(sweep.solid_only!=(step!=1)||(k==2&&(!sweep.use_sf||!sweep.use_ale)))
                throw std::runtime_error("Compact sweep missed a coupling or numeric refresh");
            EONSIM_PETSC(VecSet(x.get(),123.));
            EONSIM_PETSC(sweep.apply(shell.get(),rhs.get(),x.get()));
            if(!k) EONSIM_PETSC(VecCopy(x.get(),ref.get()));
            else {
                EONSIM_PETSC(VecAXPY(x.get(),-1.,ref.get()));
                PetscReal error=0;
                EONSIM_PETSC(VecNorm(x.get(),NORM_INFINITY,&error));
                if(!(error<1.e-13)) throw std::runtime_error("Direct compact transfer differs from VecISCopy");
            }
        }
    }
}

void verify_outer_fgmres(MPI_Comm comm) {
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX) && __has_include(<petsc/private/kspimpl.h>)
    using namespace eonsim;
    PetscOwner<Mat,MatDestroy> a;
    PetscOwner<Vec,VecDestroy> rhs,x,r;
    const PetscInt n=113;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,n,n,3,nullptr,3,nullptr,a.put()));
    PetscInt lo,hi;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&lo,&hi));
    for(PetscInt i=lo;i<hi;++i) {
        const PetscInt idx[]={i,(i+n-1)%n,(i+1)%n};
        const double val[]={2.5+i*.01,-.85,-.4};
        EONSIM_PETSC(MatSetValues(a.get(),1,&i,3,idx,val,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),r.put()));
    EONSIM_PETSC(VecSet(rhs.get(),1.));
    auto set=[](const char* name,const char* value){ EONSIM_PETSC(PetscOptionsSetValue(nullptr,name,value)); };
    set("-eon_outer","true");
    for(int choice:{1,2,4,-2,-4,3}) {
        const int q=std::abs(choice);
        set("-eon_outer_batch",std::to_string(q).c_str());
        set("-eon_outer_adaptive","true");
        set("-eon_outer_single",q==1?"true":"false");
        set("-eon_outer_block_qr",choice<0?"true":"false");
        set("-eon_outer_trim",choice<0?"true":"false");
        set("-eon_outer_spmv","true");
        set("-eon_outer_reuse",choice==2?"false":"true");
        set("-eon_outer_stream",choice==4?"true":"false");
#ifdef _OPENMP
        set("-eon_outer_spmv_threads",choice==4?"2":"1");
#endif
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        KSP k=solver.get();
        EONSIM_PETSC(KSPSetType(k,KSPFGMRES));
        EONSIM_PETSC(KSPSetPCSide(k,PC_RIGHT));
        EONSIM_PETSC(KSPGMRESSetRestart(k,9));
        EONSIM_PETSC(KSPSetOperators(k,a.get(),a.get()));
        PC pc;
        EONSIM_PETSC(KSPGetPC(k,&pc));
        EONSIM_PETSC(PCSetType(pc,PCJACOBI));
        if(choice==4) {
            set("-eon_outer_trim","true");
            bool rejected=false;
            try { nonlinear_detail::configure_outer_fgmres(k,true); }
            catch(const std::runtime_error&) { rejected=true; }
            if(!rejected) throw std::runtime_error("Packed SpMV accepted both stream and trim");
            set("-eon_outer_trim","false");
        }
        if(q==3) {
            bool rejected=false;
            try { nonlinear_detail::configure_outer_fgmres(k,true); }
            catch(const std::runtime_error&) { rejected=true; }
            if(!rejected) throw std::runtime_error("Unsupported Arnoldi batch accepted");
            continue;
        }
        EONSIM_PETSC(KSPSetDiagonalScale(k,PETSC_TRUE));
        bool refused=false;
        try { nonlinear_detail::configure_outer_fgmres(k,true); }
        catch(const std::runtime_error&) { refused=true; }
        if(!refused) throw std::runtime_error("Outer FGMRES accepted scaled equations");
        EONSIM_PETSC(KSPSetDiagonalScale(k,PETSC_FALSE));
        nonlinear_detail::configure_outer_fgmres(k,true);
        for(int trial=0;trial<3;++trial) {
            EONSIM_PETSC(KSPSetTolerances(k,1.e-10,1.e-13,1.e6,trial==2?3:90));
            EONSIM_PETSC(VecSet(x.get(),.1*trial));
            EONSIM_PETSC(KSPSetInitialGuessNonzero(k,trial?PETSC_TRUE:PETSC_FALSE));
            EONSIM_PETSC(KSPSolve(k,rhs.get(),x.get()));
            EONSIM_PETSC(MatMult(a.get(),x.get(),r.get()));
            EONSIM_PETSC(VecAXPY(r.get(),-1.,rhs.get()));
            PetscReal residual;
            EONSIM_PETSC(VecNorm(r.get(),NORM_2,&residual));
            KSPConvergedReason reason;
            PetscInt its=0;
            EONSIM_PETSC(KSPGetConvergedReason(k,&reason));
            EONSIM_PETSC(KSPGetIterationNumber(k,&its));
            if(trial==2?(reason!=KSP_DIVERGED_ITS||its!=3):(reason<=0||!(residual<1.1e-9)||its<=9))
                throw std::runtime_error("Outer FGMRES residual, restart or budget error");
        }
        PetscOwner<Mat,MatDestroy> eye;
        EONSIM_PETSC(MatDuplicate(a.get(),MAT_DO_NOT_COPY_VALUES,eye.put()));
        EONSIM_PETSC(MatZeroEntries(eye.get()));
        EONSIM_PETSC(MatShift(eye.get(),1.));
        EONSIM_PETSC(KSPSetOperators(k,eye.get(),eye.get()));
        EONSIM_PETSC(KSPSetTolerances(k,1.e-10,1.e-13,1.e6,9));
        EONSIM_PETSC(KSPSetInitialGuessNonzero(k,PETSC_FALSE));
        EONSIM_PETSC(KSPSolve(k,rhs.get(),x.get()));
        PetscInt cost=0;
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetIterationNumber(k,&cost));
        EONSIM_PETSC(KSPGetConvergedReason(k,&reason));
        EONSIM_PETSC(VecAXPY(x.get(),-1.,rhs.get()));
        PetscReal err;
        EONSIM_PETSC(VecNorm(x.get(),NORM_2,&err));
        if(reason<=0||cost!=q||!(err<1.e-12))
            throw std::runtime_error("Dependent Arnoldi panel lost a valid prefix or exceeded its budget");
    }
    for(const auto* name:{"-eon_outer","-eon_outer_batch","-eon_outer_spmv","-eon_outer_single",
                          "-eon_outer_adaptive","-eon_outer_block_qr","-eon_outer_trim","-eon_outer_reuse","-eon_outer_stream",
                          "-eon_outer_spmv_threads"})
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,name));
#endif
}

int setups=0;
struct CachedDiagonal { Vec inverse=nullptr; };
PetscErrorCode setup(PC pc) {
    CachedDiagonal* state=nullptr; Mat matrix=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    PetscCall(PCGetOperators(pc,&matrix,nullptr));
    if(!state->inverse) PetscCall(MatCreateVecs(matrix,&state->inverse,nullptr));
    PetscCall(MatGetDiagonal(matrix,state->inverse));
    PetscCall(VecReciprocal(state->inverse));
    ++setups;
    return PETSC_SUCCESS;
}
PetscErrorCode apply(PC pc,Vec x,Vec y) {
    CachedDiagonal* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    PetscCall(VecPointwiseMult(y,state->inverse,x));
    return PETSC_SUCCESS;
}
PetscErrorCode destroy(PC pc) {
    CachedDiagonal* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    PetscCall(VecDestroy(&state->inverse)); delete state;
    return PETSC_SUCCESS;
}
PetscErrorCode create(PC pc) {
    PetscCall(PCSetType(pc,PCSHELL));
    PetscCall(PCShellSetContext(pc,new CachedDiagonal));
    PetscCall(PCShellSetSetUp(pc,setup));
    PetscCall(PCShellSetApply(pc,apply));
    PetscCall(PCShellSetDestroy(pc,destroy));
    return PETSC_SUCCESS;
}
void check(MPI_Comm comm,bool good,const char* message) {
    int bad=!good,any=0; MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
    if(any) throw std::runtime_error(message);
}
void option(const char* name,const char* value) { EONSIM_PETSC(PetscOptionsSetValue(nullptr,name,value)); }

void verify_aij_probes(MPI_Comm comm,const AlgebraLayout& layout,int rank,int size) {
    PetscOwner<Mat,MatDestroy> matrix;
    PetscOwner<KSP,KSPDestroy> ksp;
    const auto n=layout.owned,total=layout.global;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,total,total,n,nullptr,total-n,nullptr,matrix.put()));
    EONSIM_PETSC(MatSetOption(matrix.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetType(ksp.get(),KSPFGMRES));
    nonlinear_detail::AdaptivePcState fast,reference;
    option("-nonlinear_pc_aij_probe","true");
    fast.initialize(comm,matrix.get(),true,ksp.get());
    // On four ranks the last rank has no rows. It must still take part in
    // selecting the collective fallback, just as it does in the refresh vote.
    if(rank==size-1) option("-nonlinear_pc_aij_probe","false");
    reference.initialize(comm,matrix.get(),true,ksp.get());
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_pc_aij_probe"));
    check(comm,fast.cpu_aij&&!reference.cpu_aij,"Adaptive PC probe backend disagreement");
    nonlinear_detail::HistoryProduct packed;
    constexpr int width=nonlinear_detail::HistoryProduct::width;
    PetscOwner<Vec,VecDestroy> input[width],output[width],expected;
    Vec d[width]{},ad[width]{};
    for(int k=0;k<width;++k) {
        EONSIM_PETSC(MatCreateVecs(matrix.get(),input[k].put(),output[k].put()));
        d[k]=input[k].get();
        ad[k]=output[k].get();
        PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(d[k],&values));
        for(PetscInt i=0;i<n;++i) values[i]=((layout.begin+i+3)*(k+1)%13)-6.;
        EONSIM_PETSC(VecRestoreArrayWrite(d[k],&values));
    }
    EONSIM_PETSC(VecDuplicate(ad[0],expected.put()));
    const auto sample=[&](bool rebuild) {
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        check(comm,packed.apply(matrix.get(),d,ad),"CPU AIJ missed the H4 product");
        for(int k=0;k<width;++k) {
            EONSIM_PETSC(MatMult(matrix.get(),d[k],expected.get()));
            EONSIM_PETSC(VecAXPY(expected.get(),-1.,ad[k]));
            PetscReal error=0;
            EONSIM_PETSC(VecNorm(expected.get(),NORM_INFINITY,&error));
            check(comm,error<1e-13,"Packed H4 column differs from MatMult");
        }
        const bool a=fast.decide(matrix.get());
        const bool b=reference.decide(matrix.get());
        check(comm,a==rebuild&&a==b&&fast.reference_diagonal==reference.reference_diagonal&&
              fast.reference_row_sum==reference.reference_row_sum&&fast.drift_rebuilds==reference.drift_rebuilds,
              "AIJ probe samples or drift decision differ from PETSc");
        // Here we exercise sampling directly. Solver-level setup, completion
        // and rejection are exercised by the nonlinear test below.
        fast.ready=reference.ready=true;
    };
    // Row zero is empty, row one lacks its diagonal. The last column of row
    // one is off-process in the MPI cases and changes without a diagonal edit.
    for(PetscInt i=0;i<n;++i) {
        const auto row=layout.begin+i;
        if(row>=2) EONSIM_PETSC(MatSetValue(matrix.get(),row,row,1.+row,INSERT_VALUES));
        if(row==1) EONSIM_PETSC(MatSetValue(matrix.get(),row,total-1,-.25,INSERT_VALUES));
        if(row>=3) EONSIM_PETSC(MatSetValue(matrix.get(),row,0,-.125*row,INSERT_VALUES));
    }
    sample(true);
    if(!rank) EONSIM_PETSC(MatSetValue(matrix.get(),1,total-1,-.251,INSERT_VALUES));
    sample(false);
    if(!rank) EONSIM_PETSC(MatSetValue(matrix.get(),1,total-1,-1.,INSERT_VALUES));
    sample(true);
    // A new entry shifts the cached diagonal slots of all following rows.
    if(!rank) EONSIM_PETSC(MatSetValue(matrix.get(),0,0,3.,INSERT_VALUES));
    sample(true);
    // Only rank zero acquires another halo column. Empty ranks must also
    // rebuild the communication graph and agree on unsupported operators.
    if(!rank) EONSIM_PETSC(MatSetValue(matrix.get(),0,total-2,5.,INSERT_VALUES));
    EONSIM_PETSC(VecScale(d[1],-2.));
    sample(true);
    PetscOwner<Mat,MatDestroy> shell;
    EONSIM_PETSC(MatCreateShell(comm,n,n,total,total,nullptr,shell.put()));
    check(comm,!packed.apply(shell.get(),d,ad),"Non-AIJ operator used the H4 product");
    if(size>1) {
        PetscOwner<Vec,VecDestroy> incompatible;
        if(!rank) {
            EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,n,incompatible.put()));
            d[0]=incompatible.get();
        }
        check(comm,!packed.apply(matrix.get(),d,ad),"Rank-local layout mismatch escaped collective fallback");
    }
}

void verify(MPI_Comm comm) {
    int rank=0,size=0; MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    check(comm,size==1||size==2||size==4,"Expected 1/2/4 ranks");
    EONSIM_PETSC(PCRegister("adaptive_diagonal_test",create));
    option("-pc_type","adaptive_diagonal_test"); option("-ksp_type","fgmres");
    option("-ksp_rtol","1e-12"); option("-ksp_atol","1e-14");
    option("-nonlinear_adaptive_pc","true"); option("-nonlinear_pc_max_reuse","2");
    option("-nonlinear_pc_change_tolerance","0.05"); option("-nonlinear_pc_iteration_growth","100");
    AlgebraLayout layout; layout.global=12;
    const int active=size==4?3:size;
    layout.owned=rank<active?12/active:0; layout.begin=std::min(rank,active)*(12/active);
    for(PetscInt i=0;i<layout.owned;++i) {
        layout.local_to_global.push_back(layout.begin+i);
        layout.fields["state"].push_back(layout.begin+i);
    }
    layout.fields["state"]; layout.diagonal.assign(layout.owned,1); layout.off_diagonal.assign(layout.owned,0);
    verify_aij_probes(comm,layout,rank,size);
    NonlinearSystem system(comm,layout);
    SolverConfig config; config.absolute_tolerance=1e-11; config.relative_tolerance=1e-11;
    NonlinearAssemblyPhases phases; phases.preconditioner_context={.1,.1};
    const std::vector<double> initial(layout.owned,0);
    double multiplier=1,spread=0; bool reject=false;
    const auto assembly=[&](const std::vector<double>& x,Vec r,Mat j) {
        if(reject&&rank==0) throw StepRejected("adaptive rollback probe");
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto row=layout.begin+i;
            const double diagonal=2*multiplier*(1+spread*(row+1));
            EONSIM_PETSC(VecSetValue(r,row,diagonal*(x[i]-(row+1)),ADD_VALUES));
            if(j) EONSIM_PETSC(MatSetValue(j,row,row,diagonal,ADD_VALUES));
        }
    };
    const auto solve=[&]() {
        auto result=system.solve(config,initial,{}, {},assembly,phases);
        bool exact=result.residual_norm<1e-8;
        for(PetscInt i=0;i<layout.owned;++i)
            exact=exact&&std::abs(result.values[i]-(layout.begin+i+1))<1e-9;
        check(comm,exact,"Adaptive PC changed the equation solution or final residual");
        return result;
    };
    const auto first=solve();
    check(comm,setups==1&&first.pc_refreshes==1&&first.pc_reuses==0,"First adaptive PC did not perform one real setup");
    spread=.0001; const auto reused1=solve();
    spread=.0002; const auto reused2=solve();
    check(comm,setups==1&&reused1.pc_reuses==1&&reused2.pc_reuses==1&&
          reused1.jacobian_assemblies==1&&reused2.jacobian_assemblies==1,
          "Fresh Jacobians did not reuse the actual cached numerical PC");
    const auto aged=solve();
    check(comm,setups==2&&aged.pc_age_refreshes==1&&aged.pc_refreshes==1,"Adaptive age bound did not rebuild PC");
    phases.preconditioner_context={.2,.2}; const auto timestep=solve();
    check(comm,setups==3&&timestep.pc_context_refreshes==1,"Time coefficients did not invalidate numerical PC");
    multiplier=2; const auto changed=solve();
    check(comm,setups==4&&changed.pc_drift_refreshes==1,"Matrix drift did not invalidate numerical PC");
    const auto generation=changed.solver_generation;
    reject=true; bool failed=false;
    try {solve();} catch(const StepRejected&) {failed=true;}
    reject=false;
    check(comm,failed,"Expected rejected state was accepted");
    const auto restored=solve();
    check(comm,setups==5&&restored.pc_refreshes==1&&restored.pc_reuses==0&&restored.solver_generation>generation,
          "Rejected nonlinear call retained stale numerical PC state");
    // A deliberately permissive drift threshold isolates the independent
    // iteration-growth trigger using twelve distinct diagonal eigenvalues.
    option("-nonlinear_pc_max_reuse","100"); option("-nonlinear_pc_change_tolerance","1");
    option("-nonlinear_pc_iteration_growth","1");
    multiplier=1; spread=0; const auto baseline=solve(); const int before=setups;
    spread=.2; const auto expensive=solve();
    check(comm,setups==before&&expensive.pc_reuses==1&&expensive.linear_iterations>baseline.linear_iterations+2,
          "Iteration-growth probe failed to use an old PC on the new operator");
    const auto refreshed=solve();
    check(comm,setups==before+1&&refreshed.pc_iteration_refreshes==1&&refreshed.linear_iterations<expensive.linear_iterations,
          "Iteration deterioration did not force the next numerical PC rebuild");
    // Empty context deliberately disallows reuse across unrelated callers.
    phases.preconditioner_context.clear(); const auto untagged=solve();
    check(comm,untagged.pc_refreshes==1&&untagged.pc_context_refreshes==1,"Missing time context reused an unrelated PC");
    // A reused factorization that exhausts its unchanged KSP budget gets one
    // rebuild attempt at the same accepted Newton state. This is an actual
    // Krylov failure, not a manufactured counter or a relaxed stopping gate.
    option("-ksp_max_it","2"); option("-nonlinear_pc_iteration_growth","100");
    phases.preconditioner_context={.1,.1}; spread=0; solve(); const int retry_setups=setups;
    spread=.2; const auto retried=solve();
    check(comm,retried.pc_rebuild_retries==1&&retried.pc_reuses==1&&retried.pc_refreshes==1&&
          setups==retry_setups+1,"Old-PC iteration exhaustion did not perform one bounded rebuild retry");
    // Probe on every third opportunity. A changed diagonal is detected on that
    // exact boundary; every intermediate correction still uses the fresh J.
    option("-nonlinear_pc_probe_interval","3"); option("-nonlinear_pc_change_tolerance","0.01");
    option("-ksp_max_it","100");
    spread=0; multiplier=1;
    const auto scheduled_first=solve();
    multiplier=1.2;
    const auto deferred1=solve(),deferred2=solve(),sampled=solve();
    check(comm,scheduled_first.pc_matrix_probes==1&&deferred1.pc_matrix_probes==0&&deferred1.pc_deferred_probes==1&&
          deferred2.pc_matrix_probes==0&&deferred2.pc_deferred_probes==1&&sampled.pc_matrix_probes==1&&
          sampled.pc_drift_refreshes==1,"Scheduled matrix probe failed to detect drift at its bounded interval");
    // Rank-local context invalidation must interrupt deferral on every rank.
    if(rank==size-1) phases.preconditioner_context={.1,.3};
    const auto mandatory=solve();
    check(comm,mandatory.pc_matrix_probes==1&&mandatory.pc_refreshes==1&&mandatory.pc_deferred_probes==0,
          "A rank-local context invalidation missed its mandatory PC refresh");
    // A spectral change on an unsampled step exhausts the unchanged budget.
    // The retry samples and rebuilds once at the same state.
    option("-ksp_max_it","2");
    spread=0; solve();
    spread=.2; const auto deferred_retry=solve();
    check(comm,deferred_retry.pc_deferred_probes==1&&deferred_retry.pc_matrix_probes==1&&
          deferred_retry.pc_rebuild_retries==1,"Deferred drift probe bypassed the same-state fresh-PC retry");
    option("-nonlinear_pc_probe_interval","1");
    option("-nonlinear_pc_change_tolerance","1");
    option("-snes_lag_jacobian","2"); bool incompatible=false;
    try {solve();} catch(const std::runtime_error& failure) {
        incompatible=std::string(failure.what()).find("Adaptive PC requires")!=std::string::npos;
    }
    check(comm,incompatible,"Adaptive PC silently accepted a stale-Jacobian user policy");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-snes_lag_jacobian"));

    // The first Newton correction of this C1 separable problem has J=I and
    // takes every unknown from zero to one. Thereafter F_i=d_i*(x_i^2-2):
    // stale I needs more than two Krylov iterations, while the rebuilt diagonal
    // is exact up to a common scale throughout the remaining Newton trajectory.
    // Five accepted steps are needed at this tolerance. Failing at the second
    // correction therefore distinguishes a total budget of four from a reset
    // budget of four after one already accepted step.
    option("-nonlinear_pc_max_reuse","100"); option("-nonlinear_pc_change_tolerance","1");
    option("-nonlinear_pc_iteration_growth","100"); option("-snes_linesearch_type","basic");
    option("-snes_max_funcs","10");
    NonlinearSystem budget_system(comm,layout);
    SolverConfig budget_config; budget_config.absolute_tolerance=1e-9;
    budget_config.relative_tolerance=0; budget_config.maximum_iterations=4;
    NonlinearAssemblyPhases budget_phases; budget_phases.preconditioner_context={1};
    std::vector<double> tangent_states;
    const auto nonlinear=[&](const std::vector<double>& x,Vec r,Mat j) {
        if(j) tangent_states.push_back(x.empty()?0.:x.front());
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto row=layout.begin+i;
            const double d=row+1,value=x[i],shift=value-1;
            double residual=d*(value*value-2),diagonal=2*d*value;
            if(value<1) {
                const double a=6*d-2,b=4*d-1;
                residual+=a*shift*shift+b*shift*shift*shift;
                diagonal+=2*a*shift+3*b*shift*shift;
            }
            EONSIM_PETSC(VecSetValue(r,row,residual,ADD_VALUES));
            if(j) EONSIM_PETSC(MatSetValue(j,row,row,diagonal,ADD_VALUES));
        }
    };
    const auto late_retry=[&]() {
        return tangent_states.size()>=3&&(layout.owned==0||
            (std::abs(tangent_states[0])<1e-12&&std::abs(tangent_states[1]-1)<1e-12&&
             std::abs(tangent_states[2]-1)<1e-12));
    };
    const auto limited_solve=[&]() {
        tangent_states.clear();
        return budget_system.solve(budget_config,initial,{}, {},nonlinear,budget_phases);
    };
    bool iteration_limited=false;
    try {limited_solve();} catch(const StepRejected& error) {
        iteration_limited=std::string(error.what()).find(
            "reason="+std::to_string(static_cast<int>(SNES_DIVERGED_MAX_IT)))!=std::string::npos;
    }
    check(comm,iteration_limited&&late_retry(),"Fresh-PC retry reset the caller's total Newton iteration budget");
    option("-snes_max_it","10"); option("-snes_max_funcs","4");
    bool function_limited=false;
    try {limited_solve();} catch(const StepRejected& error) {
        function_limited=std::string(error.what()).find(
            "reason="+std::to_string(static_cast<int>(SNES_DIVERGED_FUNCTION_COUNT)))!=std::string::npos;
    }
    check(comm,function_limited&&late_retry(),"Fresh-PC retry reset the caller's function evaluation budget");
    // These PETSc options override budget_config.maximum_iterations=4. Restore
    // both effective limits after the retry so the retained solver can complete
    // the same five-step problem at the next physical context.
    option("-snes_max_it","5"); option("-snes_max_funcs","5");
    const auto within_budget=limited_solve();
    check(comm,within_budget.pc_rebuild_retries==1&&within_budget.iterations==5&&late_retry(),
          "Retry did not honor the effective PETSc budget or failed before an accepted Newton step");
    budget_phases.preconditioner_context={2};
    const auto next_budget=limited_solve();
    check(comm,next_budget.solver_reused&&next_budget.solver_generation==within_budget.solver_generation&&
          next_budget.pc_rebuild_retries==1&&next_budget.iterations==5&&late_retry(),
          "Retained adaptive session kept the retry's reduced Newton/function budgets");
    // The retry restarts SNES numbering at one. Neither that correction nor
    // a later ordinal in the same physical step may publish a predictor.
    option("-nonlinear_true_residual","true");
    option("-nonlinear_step_predict_newton","3");
    budget_phases.step=1;
    budget_phases.prediction_context=std::array<double,5>{};
    const auto prediction_retry=limited_solve();
    check(comm,prediction_retry.pc_rebuild_retries==1&&prediction_retry.recycle_vector_creations==0&&
          prediction_retry.recycle_projections==0&&late_retry(),"Rebuilt PC published a step prediction");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_step_predict_newton"));
    // On the second correction the larger RHS drives eta to its upper bound.
    // The same RHS is retried with a fresh PC. Its first eta must restart.
    option("-nonlinear_inexact_newton","true"); option("-nonlinear_true_residual","true");
    option("-nonlinear_forcing_initial","1e-4"); option("-nonlinear_forcing_max","1e-3");
    const std::string protocol(64,'c');
    option("-linear_protocol_hash",protocol.c_str()); option("-linear_report","true");
    budget_phases.step=1;
    const auto forcing_solve=[&]() {
        NonlinearSystem fresh(comm,layout);
        tangent_states.clear();
        return fresh.solve(budget_config,initial,{}, {},nonlinear,budget_phases);
    };
    option("-snes_max_it","4"); iteration_limited=false;
    try {forcing_solve();} catch(const StepRejected& error) {
        iteration_limited=std::string(error.what()).find(
            "reason="+std::to_string(static_cast<int>(SNES_DIVERGED_MAX_IT)))!=std::string::npos;
    }
    check(comm,iteration_limited&&late_retry(),"Inexact retry lost the original Newton budget");
    option("-snes_max_it","5");
    std::ostringstream receipt;
    auto* output=std::cout.rdbuf(receipt.rdbuf());
    NonlinearResult forced;
    try {forced=forcing_solve();} catch(...) {std::cout.rdbuf(output); throw;}
    std::cout.rdbuf(output);
    check(comm,forced.pc_rebuild_retries==1&&forced.iterations==5&&late_retry(),
          "Inexact fixture missed the bounded retry at the accepted state");
    bool exhausted=false,restarted=false;
    if(rank==0) {
        std::istringstream events(receipt.str());
        std::string line;
        double failed_rhs=0;
        while(std::getline(events,line)) {
            if(line.find("linear_iteration_limit_residual solve=2 ")!=0&&
               line.find("linear_residual solve=3 ")!=0) continue;
            auto value=[&](const std::string& key) {
                const auto pos=line.find(" "+key+"=");
                const auto invalid=std::numeric_limits<double>::quiet_NaN();
                if(pos==std::string::npos) return invalid;
                const auto begin=pos+key.size()+2;
                const auto end=line.find(' ',begin);
                const char* last=line.data()+(end==std::string::npos?line.size():end);
                double number=0;
                const auto parsed=std::from_chars(line.data()+begin,last,number);
                return parsed.ec==std::errc{}&&parsed.ptr==last&&std::isfinite(number)?number:invalid;
            };
            const double eta=value("requested_rtol"),rhs=value("rhs_norm"),limit=value("limit");
            const bool valid=line.find("protocol_hash="+protocol+" ")!=std::string::npos&&
                value("step")==1&&value("attempt")==1&&value("forcing")==1&&value("base_rtol")==1e-12&&
                value("requested_atol")==1e-14&&limit==std::max(1e-14,eta*rhs);
            if(line.find("linear_iteration_limit_residual")==0) {
                failed_rhs=rhs;
                exhausted=valid&&value("pc_attempt")==1&&value("newton")==2&&eta==1e-3&&
                    value("ksp_reason")==KSP_DIVERGED_ITS&&value("ksp_iterations")==2&&value("norm")>limit;
            } else {
                restarted=valid&&exhausted&&rhs==failed_rhs&&value("pc_attempt")==2&&value("newton")==1&&
                    eta==1e-4&&value("ksp_reason")>0&&value("ksp_reason")!=KSP_CONVERGED_ITS&&
                    value("ksp_iterations")>0&&value("ksp_iterations")<=2&&value("norm")<=limit;
            }
            std::cout<<line<<'\n';
        }
    }
    check(comm,rank!=0||(exhausted&&restarted),"Failed KSP gate or first retry forcing disagrees with its receipt");
    if(rank==0) std::cout<<"adaptive_pc verified real setup counts, fresh operators, age/drift/time/iteration invalidation and rollback on "<<size<<" ranks\n";
}

// Use the two-row public review reproducer and the caller's private options DB.
void verify_prediction_jacobian(MPI_Comm comm,const AlgebraLayout& layout,const SolverConfig& config) {
    NonlinearSystem system(comm,layout);
    NonlinearAssemblyPhases phases;
    phases.preconditioner_context={1.};
    phases.prediction_context=std::array<double,5>{};
    const std::vector<double> initial(layout.owned,0.);
    int evaluations=0,analytic=0;
    const auto assemble=[&](const std::vector<double>& x,Vec r,Mat j) {
        ++evaluations;
        if(j) ++analytic;
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto row=layout.begin+i;
            EONSIM_PETSC(VecSetValue(r,row,(row+1)*(x[i]-1.),ADD_VALUES));
            if(j) EONSIM_PETSC(MatSetValue(j,row,row,row+1,ADD_VALUES));
        }
    };
    const auto solve=[&](PetscInt step) {
        phases.step=step;
        return system.solve(config,initial,{},{},assemble,phases);
    };
    const auto trajectory=[&](bool predict) {
        for(PetscInt step=1;step<=2;++step) {
            analytic=0;
            const auto result=solve(step);
            bool valid=(predict?analytic>0:analytic==0)&&result.residual_norm<1e-10&&
                result.recycle_projections==(predict&&step==2);
            for(double value:result.values) valid=valid&&std::abs(value-1.)<1e-10;
            check(comm,valid,"Two-step analytic/FD trajectory, callback count or prediction changed");
        }
    };
    const auto expect_rejection=[&]() {
        evaluations=0;
        bool rejected=false;
        try { (void)solve(1); } catch(const std::runtime_error& e) {
            rejected=std::string(e.what()).find("requires the registered analytic Jacobian")!=std::string::npos;
        }
        // Every production solve assembles its initial residual before it can enter KSP.
        check(comm,rejected&&evaluations==0,"Jacobian replacement reached assembly or escaped prediction preflight");
    };

    option("-nonlinear_step_predict_newton","1");
    trajectory(true);
    for(const char* key:{"-snes_fd","-snes_fd_color","-snes_mf_operator","-snes_mf"}) {
        option(key,"true");
        expect_rejection();
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,key));
    }
    int rank=0,size=0;
    MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    if(size>1) {
        // MF is deferred until setup; only the last rank (empty for size 4) requests it.
        if(rank==size-1) option("-snes_mf_operator","true");
        expect_rejection();
        if(rank==size-1) EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-snes_mf_operator"));
    }
    // A left nonlinear PC installs an MFFD operator during SNESSetUp.
    option("-npc_snes_type","newtonls");
    option("-snes_npc_side","left");
    expect_rejection();
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-npc_snes_type"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-snes_npc_side"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_step_predict_newton"));
    option("-snes_fd","true");
    trajectory(false);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-snes_fd"));
    if(!rank) std::cout<<"prediction Jacobian provenance and ordinary FD passed on "<<size<<" ranks\n";
}

void verify_step_prediction(MPI_Comm comm) {
    // Start from an empty default database. Unwind solver objects, then pop,
    // then destroy the private database, including when the fixture throws.
    PetscOwner<PetscOptions,PetscOptionsDestroy> options;
    EONSIM_PETSC(PetscOptionsCreate(options.put()));
    EONSIM_PETSC(PetscOptionsPush(options.get()));
    struct PopOptions {
        ~PopOptions() { (void)PetscOptionsPop(); }
    } pop_options;

    int rank=0,size=0;
    MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    AlgebraLayout layout;
    layout.global=2; layout.owned=size==1?2:(rank<2?1:0); layout.begin=size==1?0:std::min(rank,2);
    for(PetscInt i=0;i<layout.owned;++i) layout.local_to_global.push_back(layout.begin+i);
    layout.fields["state"]=layout.local_to_global;
    layout.diagonal.assign(layout.owned,1); layout.off_diagonal.assign(layout.owned,0);
    NonlinearSystem system(comm,layout);
    SolverConfig config;
    config.absolute_tolerance=1e-10; config.relative_tolerance=0;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_type","fgmres"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-pc_type","none"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_rtol","1e-12"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-ksp_atol","1e-14"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_true_residual","true"));
    verify_prediction_jacobian(comm,layout,config);
    NonlinearAssemblyPhases phases;
    phases.preconditioner_context={.125};
    phases.prediction_context=std::array<double,5>{};
    std::vector<double> initial(layout.owned,0.),prescribed;
    std::vector<PetscInt> rows;
    double target[]={1.,1.},diag[]={1.,1.};
    double curvature=0.;
    const auto assemble=[&](const std::vector<double>& x,Vec f,Mat j) {
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto row=layout.begin+i;
            const double value=diag[row]*(x[i]-target[row])*(1.+curvature*(x[i]+target[row]));
            EONSIM_PETSC(VecSetValue(f,row,value,ADD_VALUES));
            if(j) EONSIM_PETSC(MatSetValue(j,row,row,diag[row]*(1.+2.*curvature*x[i]),ADD_VALUES));
        }
    };
    const auto solve=[&](PetscInt step,int hits) {
        phases.step=step;
        const auto result=system.solve(config,initial,rows,prescribed,assemble,phases);
        bool valid=result.recycle_projections==hits&&result.residual_norm<1e-10;
        for(PetscInt i=0;i<layout.owned;++i) {
            const double expected=!rows.empty()&&rows[0]==layout.begin+i?prescribed[0]:target[layout.begin+i];
            valid=valid&&std::abs(result.values[i]-expected)<1e-10;
        }
        check(comm,valid,"Unexpected projection count, endpoint or original residual");
        return result;
    };
    const auto cold=solve(1,0);
    check(comm,cold.recycle_vector_creations==0,"Default allocated a predictor");
    // Parallel Newton corrections allow the second correction of the very
    // first physical step to converge without applying the preconditioner.
    curvature=.1;
    const auto plain=solve(1,0);
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_predict","true"));
    for(auto name:{"-nonlinear_inexact_newton","-nonlinear_forcing_guard","-nonlinear_forcing_staged"})
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,name,"true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_history","4"));
    solve(1,1);
    const auto combined=solve(2,2);
    check(comm,combined.inexact_linear_solves==combined.iterations&&combined.iterations>1,
          "H4 skipped a forcing update");
    for(auto name:{"-nonlinear_inexact_newton","-nonlinear_forcing_guard","-nonlinear_forcing_staged","-nonlinear_krylov_history"})
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,name));
    const auto first=solve(1,1);
    check(comm,first.recycle_vectors==2&&first.iterations==plain.iterations&&first.linear_iterations<plain.linear_iterations&&
          first.true_residual_checks>=first.iterations,"First-step Krylov prediction failed");
    const auto both=solve(2,2);
    check(comm,both.recycle_vectors==4&&both.linear_iterations<first.linear_iterations&&both.true_residual_checks>=both.iterations,
          "Krylov prediction lost the matching Newton correction");
    curvature=0.;
    diag[0]=2.; diag[1]=4.; target[0]=target[1]=3.;
    check(comm,solve(3,1).linear_iterations==0,"Prediction ignored a change in the current Jacobian");
    target[0]=4.; target[1]=-1.;
    check(comm,solve(4,0).linear_iterations>0,"Orthogonal predictor was not discarded");
    diag[0]=3.; diag[1]=7.; target[0]=2.; target[1]=4.;
    check(comm,solve(5,1).linear_iterations==0,"Two Krylov images did not span the new RHS");
    phases.attempt=2;
    check(comm,solve(5,0).linear_iterations>0,"Retry retained a rejected correction");
    phases.attempt=1;
    check(comm,solve(7,0).linear_iterations>0,"Skipped step retained an old correction");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_history","4"));
    target[0]=1.; target[1]=0.; solve(1,0);
    target[0]=0.; target[1]=1.; solve(2,0);
    // The last two corrections are collinear. Step four needs the oldest
    // direction to obtain a zero-iteration solve with the new diagonal.
    target[0]=0.; target[1]=2.; solve(3,1);
    diag[0]=7.; diag[1]=2.; target[0]=3.; target[1]=4.;
    const auto fourth=solve(4,1);
    check(comm,fourth.linear_iterations==0&&fourth.recycle_vectors==4,
          "Dependent longer history did not retain its span under the new Jacobian");
    solve(5,1);
    const auto sixth=solve(6,1);
    check(comm,sixth.linear_iterations==0&&sixth.recycle_vectors==4&&sixth.recycle_vector_creations==0,
          "Bounded correction history did not reuse storage");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_batched","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_ordinals","3"));
    // With D = [2e2, e2, e1] the middle image is dependent. R must
    // compact the surviving columns and use the new diagonal.
    target[0]=1.; target[1]=0.; solve(1,0);
    target[0]=0.; target[1]=1.; solve(2,0);
    target[1]=2.; solve(3,1);
    diag[0]=2.; diag[1]=7.; target[0]=3.; target[1]=4.;
    const auto compact=solve(4,1);
    solve(5,1);
    const auto steady=solve(6,1);
    check(comm,compact.linear_iterations==0&&compact.true_residual_checks>0&&
          steady.linear_iterations==0&&steady.recycle_vector_creations==0,
          "Batched predictor failed dependent-column compaction or scratch reuse");
    // Four directions span only two dimensions. A singular projected Gram
    // matrix must still leave the current images available for the QR path.
    option("-nonlinear_krylov_spmm","true");
    option("-nonlinear_krylov_gram","true");
    if(size>1) {
        // Configure independent local KSPs so the negative test itself does
        // not violate the collective KSPSetType contract.
        PetscOwner<KSP,KSPDestroy> local;
        PetscOwner<Vec,VecDestroy> prototype;
        EONSIM_PETSC(KSPCreate(PETSC_COMM_SELF,local.put()));
        EONSIM_PETSC(KSPSetType(local.get(),rank?KSPPIPEFGMRES:KSPFGMRES));
        EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,1,prototype.put()));
        nonlinear_detail::LinearPolicy policy;
        bool rejected=false;
        try { policy.initialize(comm,local.get(),prototype.get(),true,true); }
        catch(const std::runtime_error& e) {
            rejected=std::string(e.what()).find("-nonlinear_krylov_predict requires")!=std::string::npos;
        }
        check(comm,rejected,"Mixed FGMRES and PIPEFGMRES predictors were accepted");
    }
    std::vector<const char*> methods={KSPFGMRES,KSPPIPEFGMRES};
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX) && __has_include(<petsc/private/kspimpl.h>)
    methods.push_back(nullptr);
#endif
    for(const auto* method:methods) {
        option("-ksp_type",method?method:KSPFGMRES);
        if(!method) {
            option("-eon_outer","true");
            option("-eon_outer_single","true");
            option("-eon_outer_spmv","true");
        }
        diag[0]=diag[1]=1.;
        target[0]=1.; target[1]=0.; solve(1,0);
        target[0]=0.; target[1]=1.; solve(2,0);
        target[1]=2.;
        const auto independent=solve(3,1);
        check(comm,independent.linear_iterations==0&&independent.recycle_dot_batches==1,
              "Independent history did not use a single Gram reduction");
        target[1]=3.; solve(4,1);
        diag[0]=2.; diag[1]=7.; target[0]=3.; target[1]=4.;
        const auto fused=solve(5,1);
        check(comm,fused.linear_iterations==0&&fused.true_residual_checks>0&&fused.recycle_dot_batches>1,
              "Fused rank-deficient H4 lost the oldest independent direction or residual guard");
        if(!method)
            for(const auto* flag:{"-eon_outer","-eon_outer_single","-eon_outer_spmv"})
                EONSIM_PETSC(PetscOptionsClearValue(nullptr,flag));
    }
    option("-ksp_type","fgmres");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_gram"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_spmm"));
    diag[0]=diag[1]=target[0]=target[1]=1.;
    curvature=.1;
    solve(1,1);
    const auto third=solve(2,3);
    check(comm,third.recycle_vectors==6&&third.true_residual_checks>=third.iterations&&
          third.linear_iterations<both.linear_iterations,"Third Newton history was not used");
    // An intervening one-correction step must retire the third history.
    curvature=0.; solve(3,1);
    curvature=.1; solve(4,2);
    curvature=0.;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_ordinals",size==1?"5":rank?"3":"2"));
    bool bad_ordinals=false;
    try { solve(5,0); } catch(const std::runtime_error& e) {
        bad_ordinals=std::string(e.what()).find("-nonlinear_krylov_ordinals requires")!=std::string::npos;
    }
    check(comm,bad_ordinals,"Invalid or inconsistent Newton history count was accepted");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_ordinals"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_batched"));
    for(const auto* name:{"-nonlinear_krylov_spmm","-nonlinear_krylov_gram"}) {
        option(name,rank?"false":"true");
        bool rejected=false;
        try { solve(6,0); } catch(const std::runtime_error& e) {
            rejected=std::string(e.what()).find(std::string(name)+" requires")!=std::string::npos;
        }
        check(comm,rejected,"Unbatched or inconsistent H4 acceleration was accepted");
        EONSIM_PETSC(PetscOptionsClearValue(nullptr,name));
    }
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_history",size==1?"7":rank?"4":"3"));
    bool bad_depth=false;
    try { solve(7,0); } catch(const std::runtime_error& e) {
        bad_depth=std::string(e.what()).find("-nonlinear_krylov_history requires")!=std::string::npos;
    }
    check(comm,bad_depth,"Invalid or inconsistent history depth was accepted");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_history"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_adaptive_pc","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_retain_on_refresh",rank?"true":"invalid"));
    bool malformed=false;
    EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
    try { solve(1,0); } catch(const std::runtime_error& e) {
        malformed=std::string(e.what()).find("Adaptive PC options")!=std::string::npos;
    }
    EONSIM_PETSC(PetscPopErrorHandler());
    check(comm,malformed,"Malformed retention flag did not fail collectively");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_retain_on_refresh","true"));
    target[0]=1.; target[1]=1.;
    solve(1,0);
    diag[0]*=3.;
    const auto refreshed=solve(2,1);
    check(comm,refreshed.pc_drift_refreshes>0&&refreshed.linear_iterations==0,
          "Numeric PC refresh lost the verified current-J projection");
    if(rank==size-1) phases.preconditioner_context={.25};
    const auto changed_context=solve(3,0);
    check(comm,changed_context.linear_iterations>0&&changed_context.pc_context_refreshes>0,
          "Changed context retained a correction or did not report a refresh");
    phases.preconditioner_context={.125};
    solve(4,0);
    phases.attempt=2; solve(4,0); phases.attempt=1;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_history","4"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_pc_max_reuse","1"));
    solve(1,0); solve(2,1);
    const auto aged=solve(3,1);
    check(comm,aged.pc_age_refreshes==1&&aged.recycle_vectors==3&&aged.linear_iterations==0,
          "Scheduled refresh discarded verified history");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_pc_max_reuse"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_history"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_adaptive_pc"));
    bool incompatible=false;
    try { solve(5,0); } catch(const std::runtime_error& e) {
        incompatible=std::string(e.what()).find("-nonlinear_krylov_retain_on_refresh requires")!=std::string::npos;
    }
    check(comm,incompatible,"Retaining history without adaptive PC was accepted");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_retain_on_refresh"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_true_residual","false"));
    bool blocked=false;
    try { solve(5,0); } catch(const std::runtime_error& e) {
        blocked=std::string(e.what()).find("-nonlinear_krylov_predict requires")!=std::string::npos;
    }
    check(comm,blocked,"Krylov prediction accepted a disabled true-residual guard");
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_true_residual","true"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_predict"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_batched",rank?"false":"true"));
    bool bad_batch=false;
    try { solve(1,0); } catch(const std::runtime_error& e) {
        bad_batch=std::string(e.what()).find("-nonlinear_krylov_batched requires")!=std::string::npos;
    }
    check(comm,bad_batch,"Batched projection was accepted without consistent Krylov prediction");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_batched"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_krylov_history","2"));
    bad_depth=false;
    try { solve(1,0); } catch(const std::runtime_error& e) {
        bad_depth=std::string(e.what()).find("-nonlinear_krylov_history requires")!=std::string::npos;
    }
    check(comm,bad_depth,"Explicit default Krylov history was accepted without a predictor");
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_krylov_history"));
    target[0]=target[1]=diag[0]=diag[1]=1.;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_step_predict_newton","1"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_step_predict_history","2"));
    target[0]=1.; target[1]=0.; solve(1,0);
    target[0]=0.; target[1]=1.; solve(2,0);
    diag[0]=3.; diag[1]=7.; target[0]=2.; target[1]=4.;
    check(comm,solve(3,1).linear_iterations==0,"Two independent current-J images did not span the RHS");
    solve(4,1);
    check(comm,solve(5,1).linear_iterations==0,"Dependent history broke the one-direction fallback");
    phases.attempt=2; solve(5,0);
    phases.attempt=1; target[0]=0.; target[1]=1.; solve(6,0);
    target[0]=1.; target[1]=0.; solve(7,0);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-nonlinear_step_predict_history"));
    target[0]=target[1]=diag[0]=diag[1]=1.;
    solve(2,0);
    diag[0]=2.; diag[1]=4.; target[0]=target[1]=3.;
    const auto warm=solve(3,1);
    check(comm,warm.linear_iterations==0,"Current-J projection did not solve a parallel correction");
    // The new RHS (8,-4) is orthogonal to current J*(1,1)=(2,4).
    target[0]=4.; target[1]=-1.;
    const auto rejected=solve(4,0);
    check(comm,rejected.linear_iterations>0,"Orthogonal direction escaped the strict gate");
    if(rank==0) phases.preconditioner_context[0]*=2.;
    solve(5,0); solve(6,1);
    if(rank==0) (*phases.prediction_context)[4]=3.;
    solve(7,0); solve(8,1);
    phases.attempt=2;
    solve(8,0);
    phases.attempt=1;
    solve(9,0); solve(10,1);
    solve(12,0);
    if(rank==0) { rows={0}; prescribed={1.}; }
    solve(13,0); solve(14,1);
    if(rank==0) prescribed={2.};
    solve(15,0); solve(16,1);
    config.absolute_tolerance=2e-10;
    solve(17,0);
    target[1]=0.; // The constrained row starts at its prescribed value.
    check(comm,solve(18,0).linear_iterations==0,"Zero-Newton seed fixture was active");
    target[1]=1.; solve(19,0);
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_step_predict_newton","2"));
    solve(20,0); solve(21,0); // Both trajectories have only one correction.
    curvature=.1;
    const auto two_cold=solve(22,0),two_warm=solve(23,1);
    check(comm,two_cold.iterations>=2&&two_warm.linear_iterations<two_cold.linear_iterations,
          "Matching second Newton ordinal did not save a Krylov iteration");
    curvature=0.;
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_step_predict_newton","1"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_adaptive_pc","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_pc_max_reuse","100"));
    solve(24,0); solve(25,0); solve(26,1);
    diag[1]*=4.;
    check(comm,solve(27,0).pc_drift_refreshes>0,"Fixture missed a real adaptive PC rebuild");
    solve(28,0); solve(29,1);
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-nonlinear_true_residual","false"));
    bool failed=false;
    try { solve(30,0); } catch(const std::runtime_error& e) {
        failed=std::string(e.what()).find("Step prediction requires")!=std::string::npos;
    }
    check(comm,failed,"Prediction accepted a disabled original-residual guard");
    if(rank==0) std::cout<<"step_prediction passed on "<<size<<" ranks\n";
}

}
int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int result=0;
    try {
        nonlinear_detail::verify_bipn_history(PETSC_COMM_WORLD);
        verify_arnoldi_panel(PETSC_COMM_WORLD);
        verify_lower_order(PETSC_COMM_WORLD);
        verify_outer_spmv(PETSC_COMM_WORLD);
#if defined(__AVX2__)
        verify_coupled_spmv(PETSC_COMM_WORLD);
#endif
        verify_compact_transfer(PETSC_COMM_WORLD);
        verify_outer_fgmres(PETSC_COMM_WORLD);
        verify(PETSC_COMM_WORLD);
        verify_step_prediction(PETSC_COMM_WORLD);
    }
    catch(const std::exception& error) {std::cerr<<error.what()<<'\n'; result=1;}
    PetscFinalize(); return result;
}
