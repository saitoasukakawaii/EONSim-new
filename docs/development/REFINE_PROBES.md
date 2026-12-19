# REFINE 计数试验复现

与[验证记录](REFINE_01_15.md)配套。在仓库根目录激活相同的锁定环境，并设置 `BUILD` 为已构建的 Release 目录。以下为独立复现片段，仅统计事件和数值误差。两个试验均不修改求解输入的容差。

## 标量时变边值

使用已有独立稠密装配与端点对照。以下代码在 `$BUILD/scalar-cache-*/evidence.json` 保存端点差和 PETSc 事件。

```bash
python - <<'PYTHON'
import sys, re, os, shutil, tempfile
from pathlib import Path
sys.path.insert(0,str(Path("tests").resolve()))
sys.dont_write_bytecode=True
from argparse import Namespace
from verify_scalar_time_series import make_problem, transient_scalar, SPACES, Runner, reference_trajectory, verify_trajectory
work=Path(tempfile.mkdtemp(prefix="scalar-cache-",dir=os.environ['BUILD']))
args=Namespace(work=work,checks="constant-effective-dt",mpiexec=shutil.which('mpiexec'),executable=os.environ['BUILD']+'/eonsim')
r=Runner(args)
print(work,r.evidence['binary_sha256'])
for space,scheme in zip(SPACES,['be','generalized_alpha','bdf2']):
    cfg=transient_scalar(space[2])
    cfg.update(dt=1/128,steps=8)
    p=make_problem(r,space[0],space,cfg,2,scheme,layered=True)
    p['cfg'].pop('time_control')
    output=r.solve(p,extra=['-log_view'])
    ref,_=reference_trajectory(p,output['dataset'])
    _,diff,diag=verify_trajectory(p,output,ref)
    text=(output['folder']/'run.log').read_text()
    events={k:int(v) for k,v in re.findall(r'^(KSPSetUp|KSPSolve|PCSetUp|MatZeroRows|MatCreateSubMat\w*)\s+(\d+)\s',text,re.M)}
    print(space[0],scheme,len(diff),max(c['max_abs'] for c in diff),events)
    assert events["KSPSetUp"]==events["PCSetUp"]==(1 if scheme=="be" else 2)
    assert events["KSPSolve"]==len(diff)==8
    r.record(space[0],scheme=scheme,comparisons=diff,diagnostics=diag,events=events)
r.evidence['status']='passed';r.store()
PYTHON
```

## FGMRES 回收空间

在同一套头文件和运行库下，仅替换被测实现。基线从 Git 读取，需本地对象库包含基线提交。用 PMPI 统计一次进程内的归约调用，不将多进程的本地调用数相加。第一代构造回收空间，第二代使用变化的矩阵和右端。检查真残差、解误差与空间维数。

```bash
set -e
work=$(mktemp -d)
git show e422e6d29c40f531c182479fd840ba96db7cda3f:src/algebra/deflated_fgmres.cpp > "$work/baseline.cpp"
cp src/algebra/deflated_fgmres.cpp "$work/refine.cpp"
cat > "$work/count.c" <<'COUNTS'
#include <mpi.h>
long allreduces=0;
int MPI_Allreduce(const void *sendbuf,void *recvbuf,int count,MPI_Datatype datatype,MPI_Op op,MPI_Comm comm) {
    ++allreduces;
    return PMPI_Allreduce(sendbuf,recvbuf,count,datatype,op,comm);
}
int MPI_Iallreduce(const void *sendbuf,void *recvbuf,int count,MPI_Datatype datatype,MPI_Op op,MPI_Comm comm, MPI_Request*req) {
    ++allreduces;
    return PMPI_Iallreduce(sendbuf,recvbuf,count,datatype,op,comm,req);
}
COUNTS
cat > "$work/maxspace.cpp" <<'PROBE'
#include "eonsim/deflated_fgmres.hpp"
#include <cmath>
#include <iostream>
using namespace eonsim;
extern "C" long allreduces;
void check_case(MPI_Comm comm) {
    int rank=0,size=0; MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&size);
    constexpr PetscInt N=300;
    if(size!=2&&size!=4) throw std::runtime_error("Use two or four ranks");
    const PetscInt local=rank==0?0:N/(size-1);
    PetscOwner<Mat,MatDestroy> matrix;
    EONSIM_PETSC(MatCreateAIJ(comm,local,local,N,N,2,nullptr,1,nullptr,matrix.put()));
    PetscInt begin,end; EONSIM_PETSC(MatGetOwnershipRange(matrix.get(),&begin,&end));
    PetscOwner<Vec,VecDestroy> x,b,truth,diff;
    EONSIM_PETSC(MatCreateVecs(matrix.get(),x.put(),b.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),truth.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),diff.put()));
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetType(ksp.get(),KSPFGMRES));
    EONSIM_PETSC(KSPSetPCSide(ksp.get(),PC_RIGHT));
    EONSIM_PETSC(KSPGMRESSetRestart(ksp.get(),128));
    EONSIM_PETSC(KSPSetTolerances(ksp.get(),1e-11,1e-13,PETSC_DEFAULT,300));
    PC orig; EONSIM_PETSC(KSPGetPC(ksp.get(),&orig)); EONSIM_PETSC(PCSetType(orig,PCNONE));
    for(int gen=0;gen<2;++gen) {
        for(auto i=begin;i<end;++i) {
            EONSIM_PETSC(MatSetValue(matrix.get(),i,i,.01+gen*.002+i/300.,INSERT_VALUES));
            EONSIM_PETSC(MatSetValue(matrix.get(),i,(i+1)%N,.002,INSERT_VALUES));
            EONSIM_PETSC(VecSetValue(truth.get(),i,.25+std::sin(1.2321*i+.5*gen),INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(VecAssemblyBegin(truth.get()));
        EONSIM_PETSC(VecAssemblyEnd(truth.get()));
        EONSIM_PETSC(MatMult(matrix.get(),truth.get(),b.get()));
        EONSIM_PETSC(KSPSetOperators(ksp.get(),matrix.get(),matrix.get()));
        if(!gen) configure_deflated_fgmres(ksp.get(),32);
        const auto n0=allreduces;
        prepare_deflated_fgmres(ksp.get(),b.get(),x.get());
        const auto n1=allreduces;
        EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
        const auto n2=allreduces;
        KSPConvergedReason reason; EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
        PetscInt its; EONSIM_PETSC(KSPGetIterationNumber(ksp.get(),&its));
        EONSIM_PETSC(MatMult(matrix.get(),x.get(),diff.get()));
        EONSIM_PETSC(VecAXPY(diff.get(),-1.,b.get()));
        PetscReal norm,err; EONSIM_PETSC(VecNorm(diff.get(),NORM_2,&norm));
        EONSIM_PETSC(VecWAXPY(diff.get(),-1.,truth.get(),x.get()));
        EONSIM_PETSC(VecNorm(diff.get(),NORM_INFINITY,&err));
        if(!(reason>0&&norm<2e-10&&err<2e-8)) throw std::runtime_error("Solution failed");
        const auto n3=allreduces;
        complete_deflated_fgmres(ksp.get(),x.get());
        const auto n4=allreduces;
        PC wrapper=nullptr; EONSIM_PETSC(KSPGetPC(ksp.get(),&wrapper));
        DeflatedFgmresStats stats;
        if(!query_deflated_fgmres_stats(wrapper,stats)||stats.vectors!=32) throw std::runtime_error("Truncated recycle space");
        if(rank==0) std::cout<<"ranks="<<size<<" gen="<<gen<<" its="<<its<<" residual="<<norm<<" error="<<err<<" vectors="<<stats.vectors<<" candidates="<<stats.candidates<<" fused_cumulative="<<stats.batched_norms<<" allreduce_prepare="<<n1-n0<<" solve="<<n2-n1<<" complete="<<n4-n3<<std::endl;
    }
}
int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int code=0;
    try {check_case(PETSC_COMM_WORLD);} catch(const std::exception& e) {std::cerr<<e.what()<<std::endl;code=1;}
    PetscFinalize();return code;
}
PROBE
mpicc -O3 -c "$work/count.c" -o "$work/count.o"
for v in baseline refine; do
  mpicxx -O3 -DNDEBUG -std=c++17 -Iinclude $(pkg-config --cflags PETSc) \
    "$work/maxspace.cpp" "$work/$v.cpp" "$work/count.o" "$BUILD/libeonsim_runtime.a" \
    $(pkg-config --libs PETSc) -lopenblas -Wl,--allow-shlib-undefined -o "$work/$v"
  for n in 2 4; do
    timeout 45s mpiexec -n "$n" "$work/$v"
  done
done
```

两种进程数下的实测次数相同。范数缓存可以免去部分原有归约，不能将批处理事件数直接解释为减少的通信次数。

| 版本 | 代 | prepare | solve | complete | 迭代 | 2 进程真残差 |
|---|---:|---:|---:|---:|---:|---:|
| 基线 | 0 | 0 | 463 | 450 | 91 | 6.17744e-11 |
| 本批 | 0 | 0 | 463 | 385 | 91 | 6.17744e-11 |
| 基线 | 1 | 128 | 618 | 687 | 62 | 6.00244e-11 |
| 本批 | 1 | 97 | 557 | 562 | 62 | 6.00244e-11 |
