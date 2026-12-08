"""Exercise both binary readers and LU with a manufactured partitioned system."""
from pathlib import Path
import struct
import tempfile

import numpy as np

from frozen_reference import replay


def write(stream, dtype, *fields):
    for field in fields:
        stream.write(np.asarray(field,dtype=dtype).tobytes())


def run(folder, equation):
    g = 19565
    d = 3 if equation == "MS" else 4
    # Node zero is shared on every rank. Each rank stores its ghost first in application order.
    block = np.diag(np.arange(3.,3+d))
    block[0,1], block[1,0] = .5,-.25
    x = np.ones((g,d))
    x[1,0] = 0
    port = np.zeros_like(x)
    port[[0,2],1] = [1.5,-.5]
    rho = 2. if equation=="FS" else 0.
    b = x@block.T + rho*port*np.sum(port*x)
    native = x.copy()
    native[0,1] += .125
    defect = b-native@block.T-rho*port*np.sum(port*native)
    defect[1,0] = 0.
    for rank,owned_ids in enumerate(np.array_split(np.arange(1,g),32)):
        ids = np.r_[0,owned_ids]
        n = len(ids)
        perm = np.roll(np.arange(n),1) if rank != 31 else np.arange(n)
        owned = n-1 if rank != 31 else n
        stem = ("ms-1-" if equation=="MS" else "fs4-")+f"{rank:03}"
        blocks = np.tile(block,(n,1,1))
        blocks[0] /= 32.
        mask = np.ones((n,d))
        mask[ids==1,0] = 0.
        with (folder/(stem+".raw")).open("wb") as f:
            write(f,"<i4",[n,g,n,owned,d])
            if equation=="FS":
                write(f,"<i4",1)
            write(f,"<i4",ids+1,perm+1,np.arange(n+1)+1,np.arange(n)+1)
            if equation=="FS":
                write(f,"<i4",1)
                write(f,"<f8",rho)
            else:
                write(f,"<f8",mask)
            write(f,"<f8",b[ids],blocks)
        with (folder/(stem+".returned")).open("wb") as f:
            f.write(bytes(20 if equation=="MS" else 32))
            write(f,"<f8",native[ids])
            if equation=="MS":
                write(f,"<f8",blocks)
        if equation=="FS":
            rows = np.flatnonzero(np.any(port[ids]!=0,axis=1))
            with (folder/(stem+".scaled")).open("wb") as f:
                f.write(struct.pack("<5i2d",0,0,701,24,850,.001,1e-23))
                write(f,"<i4",perm+1,np.zeros(4*n))
                write(f,"<f8",blocks*mask[:,:,None]*mask[:,None,:],(b[ids]*mask)[np.argsort(perm)],mask[np.argsort(perm)])
                f.write(struct.pack("<7idi",1,1,1,1,len(rows),3,1,rho,1))
                write(f,"<i4",perm[rows]+1)
                write(f,"<f8",port[ids[rows],:3],port[ids[rows],:3])
    outcome = replay(folder,equation,1 if equation=="MS" else 4)
    assert outcome["free_rows"] == g*d-1
    assert np.isclose(outcome["native_owner_residual"],np.linalg.norm(defect),rtol=1e-13)
    assert outcome["reference_residual"] < 1e-12
    assert abs(outcome["solution_difference"]-.125) < 1e-12
    print(equation, outcome)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        for equation in ("MS","FS"):
            run(Path(folder),equation)
