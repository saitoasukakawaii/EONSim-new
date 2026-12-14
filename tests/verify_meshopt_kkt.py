"""Native KKT contract: independent raw equations; no production solver reuse."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def write(path,n,m,A,C,h):
    with path.open("w",encoding="ascii") as f:
        f.write(f"EONKKT 1 {n} {m} {len(A)} {len(C)}\n")
        for entries in (A,C):
            for i,j,v in sorted(entries):
                f.write(f"{i} {j} {v:.17g}\n")
        for value in h:
            f.write(f"{value:.17g}\n")


def audit(record,A,C,h,expected):
    x=record["correction"];lam=record["multipliers"]
    assert len(x)==len(expected) and len(lam)==len(h)
    assert all(math.isfinite(v) for v in x+lam)
    assert max(abs(a-b) for a,b in zip(x,expected))<1e-8
    r=[0.]*len(x);q=[-v for v in h]
    for i,j,v in A:
        r[i]+=v*x[j]
    for i,j,v in C:
        r[j]+=v*lam[i];q[i]+=v*x[j]
    assert max(map(abs,r))<1e-7
    assert max(map(abs,q))<1e-9


def run(exe,mpiexec,ranks,deck,out,ok=True,unscaled=False):
    cmd=[str(mpiexec),"-n",str(ranks),str(exe),str(deck),str(out)]
    if unscaled:
        cmd.append("--unscaled")
    env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",
             OMPI_ALLOW_RUN_AS_ROOT="1",OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
    p=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=50)
    if not ok:
        assert p.returncode!=0 and not out.exists() and not Path(str(out)+".tmp").exists(),p.stdout+p.stderr
        return
    assert p.returncode==0,p.stdout+p.stderr
    record=json.loads((out/"report.json").read_text())
    assert record["protocol"]==1 and record["ranks"]==ranks
    assert record["scaling"]==("none" if unscaled else "mass-schur-diagonal")
    return record


def main(exe,mpi):
    with tempfile.TemporaryDirectory(prefix="native-kkt-") as tmp:
        root=Path(tmp);deck=root/"small.kkt"
        # Minimize (2*x0^2+2*x0*x1+4*x1^2+3*x2^2)/2,
        # subject to x0+x1=1, twice the same row, and an empty row.
        A=[(0,0,2.),(0,1,1.),(1,0,1.),(1,1,4.),(2,2,3.)]
        C=[(0,0,1.),(0,1,1.),(1,0,2.),(1,1,2.)]
        h=[1.,2.,0.];expected=[.75,.25,0.]
        write(deck,3,3,A,C,h)
        for ranks in (1,2):
            for unscaled in (False,True):
                r=run(exe,mpi,ranks,deck,root/f"small-{ranks}-{unscaled}",unscaled=unscaled)
                audit(r,A,C,h,expected)
        # All variables constrained; rank-deficient repeated rows and
        # eight orders of magnitude in the positive mass diagonal.
        n=1500
        A=[(i,i,10.**(-4+8*i/(n-1))) for i in range(n)]
        C=[(i,i,1.) for i in range(n)]+[(n+i,i,2.) for i in range(100)]
        exact=[math.sin(i) for i in range(n)]
        h=exact+[2*v for v in exact[:100]]+[0.]
        write(deck,n,len(h),A,C,h)
        for ranks in (1,2):
            audit(run(exe,mpi,ranks,deck,root/f"large-{ranks}"),A,C,h,exact)
        # Impossible constraints and malformed transport must not publish.
        A=[(0,0,1.)];C=[(0,0,1.),(1,0,1.)]
        write(deck,1,2,A,C,[1.,2.])
        run(exe,mpi,2,deck,root/"infeasible",ok=False)
        write(deck,1,2,A,[(0,0,1.)],[1.,1.])
        run(exe,mpi,2,deck,root/"zero-row",ok=False)
        write(deck,2,1,[(0,0,1.),(0,1,1.),(1,1,1.)],[(0,0,1.)],[1.])
        run(exe,mpi,2,deck,root/"nonsymmetric",ok=False)
        print("native velocity KKT: independent one/two-rank primal and residual contracts passed")


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve(),sys.argv[2])
