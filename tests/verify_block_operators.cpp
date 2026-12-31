/** Distributed storage checks against a separately assembled PETSc AIJ. */
#include "../src/algebra/linear/block_operator.hpp"
#include "../src/algebra/linear/outer_spmv.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace eonsim;
void require(bool ok,const char* msg) { if(!ok) throw std::runtime_error(msg); }
void verify(MPI_Comm comm) {
    int rank=0,ranks=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&ranks);
    AlgebraLayout l;
    l.begin=rank*12; l.global=ranks*12; l.owned=12;
    l.nodal_width=3;
    for(PetscInt i=0;i<12;++i) {
        l.local_to_global.push_back(l.begin+i);
        l.diagonal.push_back(3); l.off_diagonal.push_back(0);
        DofKey key;
        key.entity=rank*4+(i<4?0:i<7?1:i<8?2:3);
        key.component=static_cast<std::uint16_t>(i<4?i:i<7?i-4:i==7?0:i-8);
        if(i==7) key.kind=DofEntity::body;
        l.owned_semantics.push_back(key);
    }
    PetscOwner<Mat,MatDestroy> src;
    EONSIM_PETSC(MatCreateAIJ(comm,12,12,l.global,l.global,6,nullptr,6,nullptr,src.put()));
    // First assembly compacts the preallocation. Later passes intentionally grow the graph.
    EONSIM_PETSC(MatSetOption(src.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
    PetscOwner<Vec,VecDestroy> x,y,oracle;
    EONSIM_PETSC(MatCreateVecs(src.get(),x.put(),y.put()));
    EONSIM_PETSC(VecDuplicate(y.get(),oracle.put()));
    for(PetscInt i:l.local_to_global) EONSIM_PETSC(VecSetValue(x.get(),i,.25+i,INSERT_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(x.get()));
    EONSIM_PETSC(VecAssemblyEnd(x.get()));
    nonlinear_detail::OuterSpMV packed;
    auto compare=[&](Mat op,bool transpose) {
        for(Mat a:{src.get(),op}) {
            Vec result=a==op?y.get():oracle.get();
            if(transpose) EONSIM_PETSC(MatMultTranspose(a,x.get(),result));
            else EONSIM_PETSC(MatMult(a,x.get(),result));
        }
        EONSIM_PETSC(VecAXPY(y.get(),-1.,oracle.get()));
        PetscReal error=0;
        EONSIM_PETSC(VecNorm(y.get(),NORM_INFINITY,&error));
        require(error<1.e-12,"Blocked action differs from AIJ");
        if(!transpose) {
            require(packed.prepare(src.get(),x.get(),false,false,true),"Outer SpMV packing failed");
            packed.apply(src.get(),x.get(),y.get());
            EONSIM_PETSC(VecAXPY(y.get(),-1.,oracle.get()));
            EONSIM_PETSC(VecNorm(y.get(),NORM_INFINITY,&error));
            require(error<1.e-12,"Outer SpMV differs from the same AIJ reference");
        }
    };
    require(!blocked::create(comm,l).get(),"Default storage changed");
    for(const char* mode:{"bsr","vbr"}) {
        const bool fixed=std::string(mode)=="bsr";
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_matrix_format",mode));
        auto op=blocked::create(comm,l);
        PetscBool correct=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(op.get()),
            fixed?(ranks==1?MATSEQBAIJ:MATMPIBAIJ):MATSHELL,&correct));
        require(correct,"Wrong PETSc operator type");
        for(int step=0;step<3;++step) {
            if(step||!fixed) EONSIM_PETSC(MatZeroEntries(src.get()));
            for(PetscInt i:l.local_to_global) {
                EONSIM_PETSC(MatSetValue(src.get(),i,i,4.+step,INSERT_VALUES));
                if(i%3!=1&&i%12!=11) EONSIM_PETSC(MatSetValue(src.get(),i,(i+1)%l.global,-.25,INSERT_VALUES));
                // Only rank zero needs remote columns. Keep gaps and empty receiving ranks.
                if(rank==0&&i%4==0&&step!=1)
                    EONSIM_PETSC(MatSetValue(src.get(),i,(i+12+2)%l.global,.5,INSERT_VALUES));
                if(rank==0&&step==2&&i==1)
                    EONSIM_PETSC(MatSetValue(src.get(),i,(fixed?20:21)%l.global,-.125,INSERT_VALUES));
            }
            EONSIM_PETSC(MatAssemblyBegin(src.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(src.get(),MAT_FINAL_ASSEMBLY));
            blocked::refresh(op.get(),src.get());
            compare(op.get(),false);
            compare(op.get(),true);
        }

        // Same fixed constrained columns, new RHS and cached KSP.
        LinearSystem system(comm,l);
        SolverConfig config;
        config.absolute_tolerance=1.e-12; config.relative_tolerance=1.e-12;
        for(int pass=0;pass<2;++pass) {
            const std::vector<PetscInt> fixed_rows{l.begin};
            require(system.begin_assembly(pass?LinearSystem::Assembly::reuse:LinearSystem::Assembly::save,
                                          fixed_rows)==bool(pass),"Linear reuse failed");
            for(PetscInt i=l.begin;i<l.begin+12;i+=2) {
                const PetscInt dofs[]={i,i+1};
                const double k[]={3.,-1.,-1.,3.},rhs[]={2.*(pass+1),2.*(pass+1)};
                system.add(2,dofs,k,rhs);
            }
            system.constrain(fixed_rows,{double(pass+1)});
            const auto result=system.solve(config,true);
            for(double v:result.values) require(std::abs(v-pass-1.)<1.e-11,"Linear solve changed");
        }
    }
    auto rejected=[&](bool matrix_free) {
        bool bad=false;
        try { (void)blocked::create(comm,l,matrix_free); }
        catch(const std::exception&) {bad=true;}
        require(bad,"Invalid block selection accepted");
    };
    rejected(true);
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_outer_spmv","true"));
    rejected(false);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_outer_spmv"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_matrix_format","coo"));
    rejected(false);
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_matrix_format","bsr"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_block_size","5"));
    rejected(false);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_block_size"));
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,"-eon_matrix_format",rank?"vbr":"csr"));
    if(ranks>1) rejected(false);
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-eon_matrix_format"));
    if(!rank) std::cout<<"BSR/VBR action, transpose, graph changes, reuse and option validation passed\n";
}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    try { verify(PETSC_COMM_WORLD); }
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; MPI_Abort(PETSC_COMM_WORLD,1);}
    return PetscFinalize();
}
