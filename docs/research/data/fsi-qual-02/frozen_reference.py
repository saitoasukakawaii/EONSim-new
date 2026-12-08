"""Independent owner-coordinate reference for B416 mesh or coupled FS snapshots.

Input is one complete capture directory, with the rank-local native files from
the same call. The reference assembles unscaled matrices and uses sparse LU.
"""
import argparse
import json
from pathlib import Path
import struct

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def array(stream, dtype, count):
    data = np.fromfile(stream, dtype, count)
    if len(data) != count or not np.isfinite(data).all():
        raise ValueError(f"truncated or nonfinite data in {stream.name}")
    return data


def end(stream):
    if stream.read(1):
        raise ValueError("unexpected trailing data in " + stream.name)


def fs_metadata(path, n, nz, perm, included, coefficients, dof):
    with path.open("rb") as f:
        _, nreq, prec, cycles, restart, rt, at = struct.unpack("<5i2d", f.read(36))
        if (prec, restart, rt, at) != (701, 850, .001, 1e-23) or cycles not in (20, 24):
            raise ValueError("unsupported FS scaling or solver controls")
        if not np.array_equal(array(f,"<i4",n)-1, perm):
            raise ValueError("scaled mapping differs")
        f.seek(4*(3*n+nz)+8*(nz*dof*dof+n*dof),1)
        weights = array(f,"<f8",n*dof).reshape(n,dof)
        for _ in range(nreq):
            _, count = struct.unpack("<2i", f.read(8))
            f.seek(4*count,1)
        bases = []
        for face in range(len(included)):
            _, inc, coupled, shared, size, dim, group, rho, available = struct.unpack("<7idi",f.read(40))
            if bool(inc) != bool(included[face]):
                raise ValueError("inconsistent face inclusion")
            if available:
                indices = array(f,"<i4",size)-1
                values = array(f,"<f8",size*dim).reshape(size, dim)
            if coupled:
                scaled = array(f,"<f8",size*dim).reshape(size,dim)
                if not inc or group != 1 or rho != coefficients[face] or not rho:
                    raise ValueError("unsupported coupled face")
                if size:
                    if not available or not shared or not np.allclose(scaled,values*weights[indices,:dim],rtol=5e-15,atol=0):
                        raise ValueError("missing or inconsistent B416 port basis")
                    bases.append((face,rho,indices,values))
        end(f)
    return weights[perm] != 0, bases


def solve(matrix, rhs, x, free, port, coefficient):
    matrix = matrix[free][:,free].tocsr()
    rhs, x, port = rhs[free], x[free], port[free]
    matrix.eliminate_zeros()
    # A bordered system avoids forming a dense outer product.
    if coefficient:
        u = sparse.csc_matrix(port[:,None])
        operator = sparse.bmat([[matrix, u],[u.T, sparse.csc_matrix([[-1/coefficient]])]],format="csc")
        load = np.r_[rhs,0.]
    else:
        operator = matrix.tocsc()
        load = rhs
    # Identically empty row/column pairs with zero load carry no equation.
    empty = (np.diff(operator.indptr)==0) & (np.diff(operator.tocsr().indptr)==0)
    if np.any(load[empty] != 0):
        raise ValueError("inconsistent zero equation")
    active = ~empty
    lu = splu(operator[active][:,active])
    sol = np.zeros_like(load)
    sol[active] = lu.solve(load[active])
    def residual(v):
        return rhs - matrix@v - port*(coefficient*np.dot(port,v))
    ref = sol[:len(rhs)]
    return dict(free_rows=len(rhs), empty_paired_rows=int(empty.sum()), rhs_norm=float(np.linalg.norm(rhs)),
                native_owner_residual=float(np.linalg.norm(residual(x))),
                reference_residual=float(np.linalg.norm(residual(ref))),
                solution_difference=float(np.linalg.norm(x-ref)), port_coefficient=float(coefficient))


def replay(folder, equation, slot):
    mesh = equation == "MS"
    d = 3 if mesh else 4
    g = 19565
    rhs = np.zeros((g,d))
    x = np.zeros_like(rhs)
    mask = np.zeros_like(rhs)
    port = np.zeros_like(rhs)
    owners = np.zeros(g,int)
    rows, cols, blocks = [], [], []
    faces = set()
    for rank in range(32):
        stem = f"ms-{slot}-{rank:03}" if mesh else f"fs{slot}-{rank:03}"
        with (folder/(stem+".raw")).open("rb") as f:
            n,gn,nz,owned,dof = struct.unpack("<5i",f.read(20))
            if gn!=g or dof!=d or not 0<=owned<=n<=g:
                raise ValueError("invalid B416 partition header")
            nf = 0 if mesh else struct.unpack("<i",f.read(4))[0]
            ids = array(f,"<i4",n)-1
            perm = array(f,"<i4",n)-1
            ptr = array(f,"<i4",n+1)-1
            col = array(f,"<i4",nz)-1
            if (len(np.unique(ids))!=n or ids.min()<0 or ids.max()>=g or
                not np.array_equal(np.sort(perm),np.arange(n)) or ptr[0]!=0 or ptr[-1]!=nz
                or np.any(np.diff(ptr)<1) or col.min()<0 or col.max()>=n):
                raise ValueError("invalid map or block CSR")
            keep = perm<owned
            if mesh:
                np.add.at(mask,ids,array(f,"<f8",n*d).reshape(n,d))
            else:
                included = array(f,"<i4",nf)
                coefficients = array(f,"<f8",nf)
                local_free, bases = fs_metadata(folder/(stem+".scaled"),n,nz,perm,included,coefficients,d)
                mask[ids[keep]] = local_free[keep]
                for face,rho,indices,values in bases:
                    faces.add((face,rho))
                    own = indices<owned
                    face_ids = ids[np.argsort(perm)[indices[own]]]
                    port[face_ids,:values.shape[1]] = values[own]
            rhs[ids[keep]] = array(f,"<f8",n*d).reshape(n,d)[keep]
            blocks.append(array(f,"<f8",nz*d*d).reshape(nz,d,d))
            end(f)
        with (folder/(stem+".returned")).open("rb") as f:
            f.seek(20 if mesh else 32)
            x[ids[keep]] = array(f,"<f8",n*d).reshape(n,d)[keep]
            if mesh:
                array(f,"<f8",nz*d*d)
            end(f)
        np.add.at(owners,ids[keep],1)
        rows.append(np.repeat(ids,np.diff(ptr)))
        cols.append(ids[col])
    if not np.all(owners==1) or (not mesh and len(faces)!=1):
        raise ValueError("missing unique owners or B416 RCR port")
    row, col = np.concatenate(rows), np.concatenate(cols)
    index = np.arange(d)
    rs = np.broadcast_to((d*row[:,None]+index)[:,:,None],(len(row),d,d))
    cs = np.broadcast_to((d*col[:,None]+index)[:,None,:],rs.shape)
    matrix = sparse.coo_matrix((np.concatenate(blocks).ravel(),(rs.ravel(),cs.ravel())),shape=(d*g,d*g)).tocsr()
    return solve(matrix,rhs.ravel(),x.ravel(),mask.ravel()>.5,port.ravel(),next(iter(faces))[1] if faces else 0.)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory",type=Path)
    cli.add_argument("equation",choices=["MS","FS"])
    cli.add_argument("slot",type=int)
    args = cli.parse_args()
    print(json.dumps(replay(args.directory,args.equation,args.slot),indent=2,allow_nan=False))
