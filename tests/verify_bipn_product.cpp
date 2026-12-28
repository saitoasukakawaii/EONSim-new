#include "../src/algebra/linear/bipn_product.hpp"
#include <iostream>
#include "../src/algebra/linear/outer_spmv.hpp"
#include "../src/algebra/linear/outer_fgmres.hpp"

namespace {
using namespace eonsim;
using Matrix=PetscOwner<Mat,MatDestroy>;
using Vector=PetscOwner<Vec,VecDestroy>;

// Rank zero receives from all nonempty peers. Other owners are send-only.
// The fourth rank owns no rows. Each owner uses its own interleaved field
// numbering, so the first remote column need not be a velocity.
void verify(MPI_Comm comm) {
    int size=0,rank=0;
    collective::check(comm,MPI_Comm_size(comm,&size));
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    const PetscInt local=rank==3?0:4*(rank+4);
    PetscInt total=0;
    collective::check(comm,MPI_Allreduce(&local,&total,1,MPIU_INT,MPI_SUM,comm));
    Matrix a;
    EONSIM_PETSC(MatCreateAIJ(comm,local,local,total,total,local,nullptr,
                               rank?0:total-local,nullptr,a.put()));
    PetscInt lo,hi;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&lo,&hi));
    std::array<std::vector<PetscInt>,4> ids;
    std::vector<int> two(local),three(local);
    for(PetscInt i=lo;i<hi;++i) {
        const auto field=(i+rank+1)%4;
        ids[field].push_back(i);
        two[i-lo]=field==1;
        three[i-lo]=field<2?int(field):2;
        // Blocks of four identical row graphs and singleton rows both occur.
        for(PetscInt j=rank?lo:0;j<(rank?hi:total);++j) {
            if(i-lo>=8&&(j+i)%5==2) continue;
            const double value=(((i+3)*(j+5))%73-32)/16.;
            EONSIM_PETSC(MatSetValue(a.get(),i,j,value,INSERT_VALUES));
        }
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    Vector z,masked,ref,results[3];
    EONSIM_PETSC(MatCreateVecs(a.get(),z.put(),nullptr));
    EONSIM_PETSC(VecDuplicate(z.get(),masked.put()));
    EONSIM_PETSC(VecDuplicate(z.get(),ref.put()));
    Vec w[3];
    for(int g=0;g<3;++g) {
        EONSIM_PETSC(VecDuplicate(z.get(),results[g].put()));
        w[g]=results[g].get();
    }
#if defined(__AVX2__)
    {
        nonlinear_detail::OuterSpMV interleaved;
        EONSIM_PETSC(VecSet(z.get(),.375));
        if(!interleaved.prepare(a.get(),z.get(),false,true,true,true))
            throw std::runtime_error("Streamed AIJ unavailable");
        interleaved.apply(a.get(),z.get(),ref.get());
        interleaved.set_pairs(true);
        interleaved.apply(a.get(),z.get(),w[0]);
        PetscBool equal;
        EONSIM_PETSC(VecEqual(ref.get(),w[0],&equal));
        if(!equal||(local&&!interleaved.pair_count))
            throw std::runtime_error("Interleaved streamed panel product mismatch");
    }
#endif
    nonlinear_detail::BipnProduct product;
    auto check=[&](Mat m) {
        product.begin_solve();
        for(int n:{2,3,2,3}) {
            const auto& labels=n==2?two:three;
            PetscScalar* v=nullptr;
            EONSIM_PETSC(VecGetArrayWrite(z.get(),&v));
            for(PetscInt i=0;i<local;++i) v[i]=((lo+i+3*n)%23-9)/8.;
            EONSIM_PETSC(VecRestoreArrayWrite(z.get(),&v));
            if(!product.apply(m,z.get(),w,n,labels))
                throw std::runtime_error(std::string("Fused BIPN path unavailable on ")+
                                         (m==a.get()?"AIJ":"M5")+" width "+std::to_string(n));
            for(int g=0;g<n;++g) {
                EONSIM_PETSC(VecGetArrayWrite(masked.get(),&v));
                for(PetscInt i=0;i<local;++i) v[i]=labels[i]==g?((lo+i+3*n)%23-9)/8.:0.;
                EONSIM_PETSC(VecRestoreArrayWrite(masked.get(),&v));
                EONSIM_PETSC(MatMult(a.get(),masked.get(),ref.get()));
                EONSIM_PETSC(VecAXPY(ref.get(),-1.,w[g]));
                PetscReal error=0;
                EONSIM_PETSC(VecNorm(ref.get(),NORM_INFINITY,&error));
                // Dyadic data keep all products and sums exactly representable.
                if(error!=0.) throw std::runtime_error("BIPN group product differs from masked MatMult");
            }
        }
    };
    check(a.get());
    EONSIM_PETSC(MatScale(a.get(),-.5));
    check(a.get());
    int other_two=1,other_three=1;
    const auto swap_owner=[&] {
        if(rank==(size>1?1:0)) {
            std::swap(two[1],other_two);
            std::swap(three[1],other_three);
        }
    };
    swap_owner();
    check(a.get());
    swap_owner();
    check(a.get());
    for(bool borrow:{false,true}) for(bool block:{false,true}) for(const auto* flags:{"0","12"})
    for(bool compact:{false,true}) {
        if(compact&&!(block&&borrow)) continue;
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_nest_compact",compact?"true":"false"));
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_nest_borrow",borrow?"true":"false"));
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_fsi_accel",flags));
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_nest_block_spmv",block?"true":"false"));
        PetscOwner<IS,ISDestroy> sets[4];
        IS fields[4];
        const std::vector<PetscInt>* maps[4];
        for(int i=0;i<4;++i) {
            maps[i]=&ids[i];
            EONSIM_PETSC(ISCreateGeneral(comm,ids[i].size(),ids[i].data(),PETSC_COPY_VALUES,sets[i].put()));
            fields[i]=sets[i].get();
        }
        Matrix leaves[16],nest;
        Mat parts[16];
        for(int i=0;i<16;++i) {
            EONSIM_PETSC(MatCreateSubMatrix(a.get(),fields[i/4],fields[i%4],MAT_INITIAL_MATRIX,leaves[i].put()));
            parts[i]=leaves[i].get();
        }
        EONSIM_PETSC(MatCreateNest(comm,4,fields,4,fields,parts,nest.put()));
        EONSIM_PETSC(MatNestSetVecType(nest.get(),VECSTANDARD));
        EONSIM_PETSC(MatAssemblyBegin(nest.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(nest.get(),MAT_FINAL_ASSEMBLY));
        nonlinear_detail::NestProduct::attach(nest.get(),maps);
        auto* packed=nonlinear_detail::NestProduct::find(nest.get());
        int mismatch=packed->blocks[0].active()!=(block&&local>0)||
                     packed->blocks[1].active()!=(block&&!rank&&total>local);
        if(borrow) {
            for(const auto& p:packed->panels) mismatch|=!p.coefficients.empty();
            for(const auto& s:packed->streams) mismatch|=s.active;
        }
        if(compact) for(int side=0;side<2;++side) if(packed->blocks[side].active())
            for(int k=side*16;k<side*16+16;++k) mismatch|=!packed->panels[k].col.empty();
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&mismatch,1,MPI_INT,MPI_MAX,comm));
        if(mismatch) throw std::runtime_error("M5 block plan does not match the local or remote graph");
        auto check_actions=[&] {
            Vec x=z.get(),y=w[0];
            EONSIM_PETSC(MatMult(a.get(),x,ref.get()));
            packed->apply<1>(&x,&y);
            PetscBool equal;
            EONSIM_PETSC(VecEqual(ref.get(),y,&equal));
            if(!equal) throw std::runtime_error("M5 block product differs from AIJ MatMult");
            Vec inputs[]={x,x,x,x},outputs[]={w[0],w[1],w[2],masked.get()};
            packed->apply<4>(inputs,outputs);
            for(auto out:outputs) {
                EONSIM_PETSC(VecEqual(ref.get(),out,&equal));
                if(!equal) throw std::runtime_error("M5 H4 product differs from AIJ MatMult");
            }
        };
        check(nest.get());
        check_actions(); // Reuse coefficients refreshed by BIPN.
        EONSIM_PETSC(MatScale(a.get(),-2.));
        for(auto leaf:parts) EONSIM_PETSC(MatScale(leaf,-2.));
        packed->invalidate();
        check_actions(); // Refresh first, then let BIPN reuse it.
        check(nest.get());
        if(packed->exchanges!=12||packed->single!=10||packed->batch!=2||packed->refreshes!=2)
            throw std::runtime_error("BIPN MatNest exchange or refresh count changed");
        swap_owner();
        product.begin_solve();
        if(product.apply(nest.get(),z.get(),w,2,two))
            throw std::runtime_error("M5 accepted inconsistent group metadata");
        swap_owner();
    }
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_nest_block_spmv"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_nest_borrow"));
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_nest_compact"));
}
// An off-diagonal pivot gives zero first Givens cosine. Keep a healthy
// Arnoldi direction even if the pressure-only candidate has rank zero.
void verify_outer(MPI_Comm comm) {
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX) && __has_include(<petsc/private/kspimpl.h>)
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_outer","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_bipn_fuse","true"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_bipn_check","true"));
    for(int mode=1;mode<=4;++mode) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_bipn_mode",std::to_string(mode).c_str()));
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_bipn_batch",mode==2?"false":"true"));
        Matrix a;
        EONSIM_PETSC(MatCreateAIJ(comm,4,4,PETSC_DECIDE,PETSC_DECIDE,1,nullptr,0,nullptr,a.put()));
        PetscInt start;
        EONSIM_PETSC(MatGetOwnershipRange(a.get(),&start,nullptr));
        for(int i=0;i<4;++i) EONSIM_PETSC(MatSetValue(a.get(),start+i,start+(i^1),1.,INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
        Vector b,x,r;
        EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),b.put()));
        EONSIM_PETSC(VecDuplicate(x.get(),r.put()));
        EONSIM_PETSC(VecSet(b.get(),0.));
        EONSIM_PETSC(VecSetValue(b.get(),start,1.,INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(b.get()));
        EONSIM_PETSC(VecAssemblyEnd(b.get()));
        PetscOwner<KSP,KSPDestroy> solver;
        EONSIM_PETSC(KSPCreate(comm,solver.put()));
        auto k=solver.get();
        EONSIM_PETSC(KSPSetOperators(k,a.get(),a.get()));
        EONSIM_PETSC(KSPSetType(k,KSPFGMRES));
        EONSIM_PETSC(KSPGMRESSetRestart(k,5));
        EONSIM_PETSC(KSPSetPCSide(k,PC_RIGHT));
        EONSIM_PETSC(KSPSetTolerances(k,1.e-11,1.e-13,PETSC_DEFAULT,8));
        PC pc;
        EONSIM_PETSC(KSPGetPC(k,&pc));
        EONSIM_PETSC(PCSetType(pc,PCNONE));
        nonlinear_detail::configure_outer_fgmres(k,true,{0,1,2,3});
        EONSIM_PETSC(KSPSolve(k,b.get(),x.get()));
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetConvergedReason(k,&reason));
        EONSIM_PETSC(MatMult(a.get(),x.get(),r.get()));
        EONSIM_PETSC(VecAXPY(r.get(),-1.,b.get()));
        double residual=0.;
        EONSIM_PETSC(VecNorm(r.get(),NORM_2,&residual));
        if(reason<=0||!(residual<=1.e-11)) throw std::runtime_error("BIPN zero-cosine recovery failed");
    }
#else
    (void)comm;
#endif
}

}

int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int result=0;
    try { verify(PETSC_COMM_WORLD); verify_outer(PETSC_COMM_WORLD); }
    catch(const std::exception& error) { std::cerr<<error.what()<<'\n'; result=1; }
    PetscFinalize();
    return result;
}
