#include "../src/algebra/preconditioner/pressure_low_order.hpp"
#include "../src/core/collective_stage.hpp"
#include <cmath>
#include <iostream>
#include <string>

namespace {
using namespace eonsim;
using namespace eonsim::pc_detail;
using Matrix=PetscOwner<Mat,MatDestroy>;
using Vector=PetscOwner<Vec,VecDestroy>;
constexpr PetscInt np=12,nv=18;
constexpr auto option="-eon_pressure_low_order";

void check_options(MPI_Comm comm,int rank,int size) {
    LowOrderPressure op;
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,option));
    op.read(comm);
    common_check(comm,op.scale==0.,"low-order pressure must be opt-in");
    auto reject=[&](const char* value) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,option,value));
        bool caught=false;
        try { op.read(comm); }
        catch(const std::runtime_error& e) {
            caught=std::string(e.what()).find("pressure low-order scale")!=std::string::npos;
        }
        common_check(comm,caught,"missing collective low-order pressure scale diagnostic");
    };
    EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
    for(auto value:{"-0.25","nan","inf","invalid"}) reject(value);
    if(size>1) {
        reject(rank==1?"2":"0.5");
        reject(rank==1?"-1":"0.5");
    }
    EONSIM_PETSC(PetscPopErrorHandler());
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,option,"0"));
    op.read(comm);
    common_check(comm,op.scale==0.,"explicit low-order pressure opt-out failed");
}

template<class Fill>
void assemble(Mat a,Fill fill) {
    PetscInt lo,hi;
    EONSIM_PETSC(MatGetOwnershipRange(a,&lo,&hi));
    for(PetscInt i=lo;i<hi;++i)
        fill(i,[&](PetscInt j,double value) { EONSIM_PETSC(MatSetValue(a,i,j,value,INSERT_VALUES)); });
    EONSIM_PETSC(MatAssemblyBegin(a,MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a,MAT_FINAL_ASSEMBLY));
}

void run(MPI_Comm comm) {
    int rank,size;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    check_options(comm,rank,size);
    // Rank 1 is empty and rank 2 owns only pressure in the four-rank case.
    // Rectangular B and C use different, non-transposed periodic stencils.
    const PetscInt p=size==4?(rank==1?0:4):PETSC_DECIDE;
    const PetscInt v=size==4?(rank==0||rank==3?9:0):PETSC_DECIDE;
    Matrix b,c,h,d;
    EONSIM_PETSC(MatCreateAIJ(comm,v,p,nv,np,2,nullptr,2,nullptr,b.put()));
    EONSIM_PETSC(MatCreateAIJ(comm,p,v,np,nv,2,nullptr,2,nullptr,c.put()));
    EONSIM_PETSC(MatCreateAIJ(comm,v,v,nv,nv,2,nullptr,2,nullptr,h.put()));
    EONSIM_PETSC(MatCreateAIJ(comm,p,p,np,np,3,nullptr,3,nullptr,d.put()));
    Vector x,y;
    EONSIM_PETSC(MatCreateVecs(d.get(),x.put(),y.put()));
    PetscInt lo,hi;
    EONSIM_PETSC(VecGetOwnershipRange(x.get(),&lo,&hi));
    for(auto scale:{"0.5","1.5"}) {
        LowOrderPressure op;
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,option,scale));
        op.read(comm);
        const double alpha=std::stod(scale);
        common_check(comm,op.scale==alpha,"incorrect low-order pressure scale");
        Matrix aux;
        PetscObjectId first_id=0;
        for(int t=0;t<3;++t) {
            const double weight=2.+t;
            auto mass=[&](PetscInt i) { return 1.+(i+1)/16.+t*.25; };
            assemble(d.get(),[&](PetscInt i,auto put) {
                put((i+np-1)%np,-weight);
                put(i,2.*weight+mass(i));
                put((i+1)%np,-weight);
            });
            assemble(b.get(),[&](PetscInt i,auto put) {
                put(i%np,2.+t+i*.25);
                put((i+7)%np,-.5);
            });
            assemble(h.get(),[&](PetscInt i,auto put) {
                put(i,1.+t*.25);
                put((i+11)%nv,-.25);
            });
            assemble(c.get(),[&](PetscInt i,auto put) {
                put((2*i+15)%nv,.5);
                put((2*i+6)%nv,.25+t*.125);
            });
            op.update(d.get(),c.get(),h.get(),b.get(),aux,t==0);
            PetscObjectId id;
            EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(aux.get()),&id));
            if(!t) first_id=id;
            common_check(comm,id==first_id,"pressure refresh replaced the auxiliary matrix");

            // Closed form of P x = alpha * L x + diag((D - C H B) 1) x.
            // L is the gradient stencil in D. The mass term survives unscaled.
            auto load=[&](PetscInt i) { return 1.5+t+i*.25; };
            auto velocity=[&](PetscInt i) { return (1.+t*.25)*load(i)-.25*load((i+11)%nv); };
            for(bool constant:{true,false}) {
                auto field=[&](PetscInt i) { return constant?1.:.125*i*i-.75*i+1.; };
                PetscScalar* input=nullptr;
                EONSIM_PETSC(VecGetArrayWrite(x.get(),&input));
                for(auto i=lo;i<hi;++i) input[i-lo]=field(i);
                EONSIM_PETSC(VecRestoreArrayWrite(x.get(),&input));
                EONSIM_PETSC(MatMult(aux.get(),x.get(),y.get()));
                const PetscScalar* out=nullptr;
                EONSIM_PETSC(VecGetArrayRead(y.get(),&out));
                bool good=true;
                for(auto i=lo;i<hi;++i) {
                    const auto row_sum=mass(i)-.5*velocity((2*i+15)%nv)-(.25+t*.125)*velocity((2*i+6)%nv);
                    const auto laplace=weight*(2.*field(i)-field((i+np-1)%np)-field((i+1)%np));
                    const auto expected=alpha*laplace+row_sum*field(i);
                    good=good&&std::abs(out[i-lo]-expected)<1e-12;
                }
                EONSIM_PETSC(VecRestoreArrayRead(y.get(),&out));
                common_check(comm,good,constant?"pressure update lost (D-C H B) 1":"incorrect scaled pressure gradient");
            }
        }
    }
    EONSIM_PETSC(PetscOptionsClearValue(nullptr,option));
    EONSIM_PETSC(PetscPrintf(comm,"pressure_low_order_test ranks=%d scales=2 refreshes_per_scale=2\n",size));
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int status=0;
    try { run(PETSC_COMM_WORLD); }
    catch(const std::exception& e) { std::cerr<<e.what()<<'\n';status=1; }
    if(PetscFinalize()) return 1;
    return status;
}
