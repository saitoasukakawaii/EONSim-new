/** Independent dense action checks for remote rectangular form supports. */
#include "eonsim/form_graph.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace eonsim;
namespace {
void require(bool ok,const char* what) {if(!ok)throw std::runtime_error(what);}
void verify(MPI_Comm comm) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    require(ranks==1||ranks==2||ranks==4,"Use 1, 2 or 4 ranks");
    AlgebraLayout layout;layout.global=4;
    layout.owned=ranks==1?4:(rank<2?2:0);layout.begin=ranks==1?0:std::min(rank,2)*2;
    std::vector<FormSupport> forms;
    std::vector<std::vector<double>> original;
    if(rank==0) {forms.push_back({{0,2,3},{0,1,3}});original.push_back({1,2,3,4,5,6,7,8,9});}
    // On four ranks, the last rank owns no rows but integrates an interface form.
    if(rank==ranks-1) {forms.push_back({{1,2},{0,2,3}});original.push_back({10,11,12,13,14,15});}
    const auto graph=build_form_graph(comm,layout,forms,true);
    const std::array<std::vector<PetscInt>,4> columns={{{0,1,3},{0,1,2,3},{0,1,2,3},{0,1,3}}};
    require(graph.row_offsets.size()==static_cast<std::size_t>(layout.owned+1),"Wrong CSR row count");
    for(PetscInt i=0;i<layout.owned;++i) {
        std::vector<PetscInt> got(graph.row_columns.begin()+graph.row_offsets[i],graph.row_columns.begin()+graph.row_offsets[i+1]);
        require(got==columns[layout.begin+i],"Remote form support or constraint diagonal missing");
        PetscInt diagonal=0;for(auto col:got)if(col>=layout.begin&&col<layout.begin+layout.owned)++diagonal;
        require(graph.diagonal[i]==diagonal&&graph.off_diagonal[i]==static_cast<PetscInt>(got.size())-diagonal,"AIJ ownership counts differ");
    }
    require(graph.coo_form_offsets.size()==forms.size()+1,"COO form offsets differ");
    require(graph.coo_rows.size()==graph.coo_columns.size()&&graph.coo_rows.size()==graph.coo_form_offsets.back()+layout.owned,"COO diagonal tail differs");
    PetscOwner<Mat,MatDestroy> aij,coo;
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,4,4,0,graph.diagonal.data(),0,graph.off_diagonal.data(),aij.put()));
    EONSIM_PETSC(MatSetOption(aij.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    EONSIM_PETSC(MatCreate(comm,coo.put()));
    EONSIM_PETSC(MatSetSizes(coo.get(),layout.owned,layout.owned,4,4));
    EONSIM_PETSC(MatSetType(coo.get(),MATAIJ));
    auto rows=graph.coo_rows,cols=graph.coo_columns;
    EONSIM_PETSC(MatSetPreallocationCOO(coo.get(),static_cast<PetscCount>(rows.size()),rows.data(),cols.data()));
    PetscOwner<Vec,VecDestroy> x,y,rhs,lift;
    EONSIM_PETSC(MatCreateVecs(aij.get(),x.put(),y.put()));
    EONSIM_PETSC(VecDuplicate(y.get(),rhs.put()));EONSIM_PETSC(VecDuplicate(x.get(),lift.put()));
    const std::array<double,16> dense={{1,2,0,3,10,0,11,12,17,5,14,21,7,8,0,9}};
    for(int phase=0;phase<3;++phase) {
        EONSIM_PETSC(MatZeroEntries(aij.get()));
        std::vector<double> packed(graph.coo_rows.size(),0);
        for(std::size_t b=0;b<forms.size();++b) {
            const auto& f=forms[b];auto values=original[b];
            for(std::size_t i=0;i<f.rows.size();++i)for(std::size_t j=0;j<f.columns.size();++j) {
                auto& value=values[i*f.columns.size()+j];
                if(phase==1&&f.rows[i]!=f.columns[j])value=0;
                if(phase==2)value*=2;
            }
            EONSIM_PETSC(MatSetValues(aij.get(),static_cast<PetscInt>(f.rows.size()),f.rows.data(),static_cast<PetscInt>(f.columns.size()),f.columns.data(),values.data(),ADD_VALUES));
            std::copy(values.begin(),values.end(),packed.begin()+graph.coo_form_offsets[b]);
        }
        for(PetscInt i=0;i<layout.owned;++i)EONSIM_PETSC(MatSetValue(aij.get(),layout.begin+i,layout.begin+i,0,ADD_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(aij.get(),MAT_FINAL_ASSEMBLY));EONSIM_PETSC(MatAssemblyEnd(aij.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatSetValuesCOO(coo.get(),packed.data(),INSERT_VALUES));
        double* xx=nullptr;EONSIM_PETSC(VecGetArray(x.get(),&xx));
        for(PetscInt i=0;i<layout.owned;++i)xx[i]=layout.begin+i+1;
        EONSIM_PETSC(VecRestoreArray(x.get(),&xx));
        for(Mat matrix:{aij.get(),coo.get()}) {
            EONSIM_PETSC(MatMult(matrix,x.get(),y.get()));
            const double* yy=nullptr;EONSIM_PETSC(VecGetArrayRead(y.get(),&yy));
            for(PetscInt i=0;i<layout.owned;++i) {
                const PetscInt row=layout.begin+i;double expected=0;
                for(PetscInt col=0;col<4;++col)if(phase!=1||col==row)expected+=dense[4*row+col]*(col+1)*(phase==2?2:1);
                require(std::abs(yy[i]-expected)<1e-13,"AIJ/COO action differs from independent dense matrix or retains old values");
            }
            EONSIM_PETSC(VecRestoreArrayRead(y.get(),&yy));
        }
    }
    // Nonzero symmetric lifting uses a remote column reserved by the form graph.
    for(Mat matrix:{aij.get(),coo.get()}) {
        EONSIM_PETSC(VecSet(rhs.get(),1));EONSIM_PETSC(VecSet(lift.get(),0));
        if(layout.begin<=2&&2<layout.begin+layout.owned)EONSIM_PETSC(VecSetValue(lift.get(),2,3,INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(lift.get()));EONSIM_PETSC(VecAssemblyEnd(lift.get()));
        const PetscInt fixed=2;const PetscInt count=layout.begin<=2&&2<layout.begin+layout.owned?1:0;
        EONSIM_PETSC(MatZeroRowsColumns(matrix,count,&fixed,1,lift.get(),rhs.get()));
        const double* rr=nullptr;EONSIM_PETSC(VecGetArrayRead(rhs.get(),&rr));
        for(PetscInt i=0;i<layout.owned;++i) {
            const PetscInt row=layout.begin+i;const double expected=row==2?3:1-6*dense[4*row+2];
            require(std::abs(rr[i]-expected)<1e-13,"Nonzero remote lifting differs from dense oracle");
        }
        EONSIM_PETSC(VecRestoreArrayRead(rhs.get(),&rr));
    }
    auto invalid=forms;if(rank==ranks-1)invalid.push_back({{4},{0}});
    bool rejected=false;try{build_form_graph(comm,layout,invalid);}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"Rank-local invalid form did not fail collectively");
    auto bad_layout=layout;if(rank==ranks-1)++bad_layout.begin;
    rejected=false;try{build_form_graph(comm,bad_layout,forms);}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"Rank-local inconsistent ownership did not fail collectively");
    const auto empty=build_form_graph(comm,layout,{},true);
    require(empty.row_columns.size()==static_cast<std::size_t>(layout.owned),"Constraint-only graph differs");
    if(rank==0)std::cout<<"Form graph: rectangular remote forms, empty owners, exact AIJ/COO actions, reset, lifting and collective rejection passed on "<<ranks<<" ranks\n";
}
}
int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr))return 1;
    try {EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));verify(PETSC_COMM_WORLD);EONSIM_PETSC(PetscPopErrorHandler());}
    catch(const std::exception& error){std::cerr<<error.what()<<'\n';MPI_Abort(PETSC_COMM_WORLD,1);}
    return PetscFinalize();
}
