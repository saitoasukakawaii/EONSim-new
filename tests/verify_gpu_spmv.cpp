// Exercise the actual operator on the same vectors in both formats.
// Optionally load a PETSc binary AIJ and alternate measured batches.
#include "gpu_aij.hpp"
#include <cmath>
#include <cstdio>
#include <petscviewer.h>

namespace {
using namespace eonsim;
using namespace eonsim::gpu;

void require(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}

void exercise(Mat a,SellOptions format,int pairs,int repeats,bool fixture,bool mixed=false) {
    Team csr_team(PETSC_COMM_SELF),sell_team(PETSC_COMM_SELF,format);
    Stream stream;
    Aij csr(csr_team,stream),sell(sell_team,stream);
    PetscInt m,n;
    EONSIM_PETSC(MatGetSize(a,&m,&n));
    require(m>0&&m<=INT_MAX&&n>0&&n<=INT_MAX,"Invalid SpMV test matrix");
    std::vector<double> x(n),rhs(m),expected(m),observed(m);
    for(int i=0;i<n;++i) x[i]=std::sin(0.017*i)+0.25*std::cos(0.13*i);
    std::vector<int> index;
    for(int i=int(m)-1;i>=0;--i) {
        rhs[i]=double(i%11)-5.;
        if(i%3!=1) index.push_back(i);
    }
    Buffer<double> input,output,source;
    Buffer<int> rows;
    input.reserve(n); output.reserve(m); source.reserve(m); rows.reserve(index.size());
    stream.upload(input.data(),x.data(),x.size());
    stream.upload(rows.data(),index.data(),index.size());
    stream.upload(source.data(),rhs.data(),rhs.size());
    stream.wait();
    PetscOwner<Vec,VecDestroy> v,w;
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,x.data(),v.put()));
    EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,m,expected.data(),w.put()));
    auto check_result=[&](bool selected) {
        const std::size_t count=selected?index.size():expected.size();
        stream.download(observed.data(),output.data(),count);
        stream.wait();
        double delta=0.,ref=0.;
        for(std::size_t i=0;i<count;++i) {
            const double t=selected?rhs[index[i]]-expected[index[i]]:expected[i];
            require(std::isfinite(t)&&std::isfinite(observed[i]),"Nonfinite CUDA SpMV result");
            delta=std::max(delta,std::abs(observed[i]-t));
            ref=std::max(ref,std::abs(t));
        }
        const double error=ref?delta/ref:delta;
        require(error<1.e-11,"GPU product or selected residual disagrees with PETSc");
        return error;
    };
    for(int step=0;step<(fixture?3:1);++step) {
        if(step==2) EONSIM_PETSC(MatScale(a,-0.375));
        EONSIM_PETSC(MatMult(a,v.get(),w.get()));
        for(auto* op:{&csr,&sell}) {
            op->prepare(a);
            require(op->rebuilt==(step==0)&&op->refreshed==(step!=1),"Incorrect operator refresh");
            op->apply(input.data(),output.data());
            const double product_error=check_result(false);
            op->residual(int(index.size()),rows.data(),source.data(),input.data(),output.data());
            const double residual_error=check_result(true);
            const auto stats=op->storage();
            require(stats.nnz>0&&stats.nnz<=stats.slots,"Invalid device matrix size");
            const bool share=op==&sell&&format.share;
            require(stats.narrow_slots<=stats.column_slots&&stats.column_slots<=stats.slots&&
                    stats.column_bytes<=stats.slots*sizeof(int)&&
                    stats.column_bytes>=stats.column_slots*sizeof(int)-stats.narrow_slots*sizeof(std::uint16_t)&&
                    (stats.shared_blocks?share&&stats.column_slots<stats.slots:stats.column_slots==stats.slots),
                    "Invalid device column storage");
            if(op==&sell) {
                if(mixed) require(stats.narrow_slots>0&&stats.narrow_slots<stats.column_slots&&
                                  stats.column_bytes<stats.slots*sizeof(int),"Missing mixed column encoding");
                if(mixed&&share&&format.height>=16)
                    require(stats.shared_blocks==1,"Missing shared SELL column lists");
                require(stats.slots%format.height==0,"Incomplete SELL slice");
                if(format.sigma==1) require(!stats.permuted,"Unsorted SELL changed row order");
                if(fixture&&format.sigma>1) require(stats.permuted>0,"Missing SELL row order");
            }
            std::printf("spmv_check format=%s rows=%d columns=%d pass=%d nnz=%zu slots=%zu permuted=%zu bytes=%zu "
                        "relative_inf=%.15g selected_relative_inf=%.15g narrow_slots=%zu column_bytes=%zu "
                        "column_slots=%zu shared_blocks=%zu share_columns=%d\n",
                        op==&csr?"csr":"sell_c_sigma",int(m),int(n),step,stats.nnz,stats.slots,
                        stats.permuted,op->bytes(),product_error,residual_error,stats.narrow_slots,stats.column_bytes,
                        stats.column_slots,stats.shared_blocks,int(share));
        }
    }
    if(!pairs) return;
    Handle<cudaEvent_t,cudaEventDestroy> start,end;
    check(cudaEventCreate(&start.value),"start event");
    check(cudaEventCreate(&end.value),"end event");
    const auto h2d=stream.h2d,d2h=stream.d2h;
    const auto batch=[&](Aij& op,int count) {
        check(cudaEventRecord(start,stream.queue),"start SpMV measurement");
        for(int j=0;j<count;++j) op.apply(input.data(),output.data());
        check(cudaEventRecord(end,stream.queue),"end SpMV measurement");
        check(cudaEventSynchronize(end),"wait for SpMV measurement");
        float ms=0.;
        check(cudaEventElapsedTime(&ms,start,end),"SpMV elapsed");
        return double(ms)/count;
    };
    batch(csr,5); batch(sell,5);
    for(int i=0;i<pairs;++i) {
        double a_ms,b_ms;
        if(i%2) { b_ms=batch(sell,repeats); a_ms=batch(csr,repeats); }
        else { a_ms=batch(csr,repeats); b_ms=batch(sell,repeats); }
        require(a_ms>0.&&b_ms>0.,"Invalid SpMV timing");
        std::printf("spmv_timing pair=%d first=%s c=%d sigma=%d repeats=%d csr_ms=%.9g sell_ms=%.9g ratio=%.9g\n",
                    i+1,i%2?"sell":"csr",format.height,format.sigma,repeats,a_ms,b_ms,a_ms/b_ms);
    }
    require(stream.h2d==h2d&&stream.d2h==d2h,"Host transfer in timed SpMV");
}
void probe() {
    int size;
    MPI_Comm_size(PETSC_COMM_WORLD,&size);
    require(size==1,"This isolated SpMV comparison runs on one rank");
    const auto opt=options(PETSC_COMM_WORLD);
    require(opt.enabled&&opt.sell.height,"Set -eon_gpu -eon_gpu_sell");
    DeviceScope device(select_device(PETSC_COMM_WORLD,opt,"spmv_probe"));
    PetscOwner<Mat,MatDestroy> a;
    char file[PETSC_MAX_PATH_LEN]={};
    PetscBool load=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-matrix_file",file,sizeof(file),&load));
    PetscInt pairs=load?6:0,repeats=32;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-pairs",&pairs,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-repeats",&repeats,nullptr));
    require(pairs>=0&&pairs<=INT_MAX&&repeats>0&&repeats<=INT_MAX,"Invalid timing counts");
    if(load) {
        PetscOwner<PetscViewer,PetscViewerDestroy> reader;
        EONSIM_PETSC(PetscViewerBinaryOpen(PETSC_COMM_SELF,file,FILE_MODE_READ,reader.put()));
        EONSIM_PETSC(MatCreate(PETSC_COMM_SELF,a.put()));
        EONSIM_PETSC(MatSetType(a.get(),MATSEQAIJ));
        EONSIM_PETSC(MatLoad(a.get(),reader.get()));
    } else {
        // Rectangular, with long rows, empty rows and incomplete final slices.
        EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,77,41,41,nullptr,a.put()));
        for(int i=0;i<77;++i) {
            const int len=i%9==0?0:(7*i)%41+1;
            for(int j=0;j<len;++j)
                EONSIM_PETSC(MatSetValue(a.get(),i,(j*3+i)%41,0.125*(i-3*j+1),INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    }
    exercise(a.get(),opt.sell,int(pairs),int(repeats),!load);
    if(!load) {
        // Most rows lie entirely above 65535. Row zero spans 65536 and
        // must stay wide. Exercise both branches in the same kernel.
        PetscOwner<Mat,MatDestroy> wide;
        EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,531,131072,31,nullptr,wide.put()));
        EONSIM_PETSC(MatSetValue(wide.get(),0,0,1.,INSERT_VALUES));
        EONSIM_PETSC(MatSetValue(wide.get(),0,65536,-2.,INSERT_VALUES));
        for(int i=1;i<531;++i) {
            // Four rows share a list but have different FP64 coefficients.
            const int group=(i-1)/4+1,len=i%11==0?0:(7*group)%30+2;
            for(int j=0;j<len;++j) {
                const int col=65536+65535*j/(len-1);
                EONSIM_PETSC(MatSetValue(wide.get(),i,col,0.125*(i-3*j+1),INSERT_VALUES));
            }
        }
        EONSIM_PETSC(MatAssemblyBegin(wide.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(wide.get(),MAT_FINAL_ASSEMBLY));
        exercise(wide.get(),opt.sell,0,0,true,true);
    }
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int code=0;
    try { probe(); }
    catch(const std::exception& e) {
        std::fprintf(stderr,"GPU SpMV test: %s\n",e.what());
        code=1;
    }
    return PetscFinalize()?1:code;
}
