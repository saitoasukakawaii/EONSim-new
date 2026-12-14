"""Offline regression for the 357-row structure block only.

In an empty directory run this program with the 1113, 1134, 1141 run
directories as arguments. Build verify_pc_plan against
real, double, 32-bit-index PETSc with MUMPS. Run it at 1, 2 or 4 ranks
with -pc_test_frozen_spectral -options_left, then call this program with --check. Keep each
layout's output separately. This is not a production PC or timing gate.
"""
from collections import deque
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from numpy.linalg import norm


def require(value, message):
    if not value:
        raise ValueError(message)


def interpolation(A, ix):
    """Two graph patches with local modes and moment-preserving extensions."""
    n = len(A)
    require(A.shape == (357, 357) and np.isfinite(A).all(), "structure layout")
    require(norm(A-A.T) <= 1e-13*norm(A), "nonsymmetric structure")
    np.linalg.cholesky((A+A.T)/2)
    D = np.sqrt(A.diagonal())
    H = A/np.outer(D, D)
    W = abs(H)
    def distance(seed):
        dst=np.full(n,-1)
        dst[seed]=0
        queue=deque([seed])
        while queue:
            i=queue.popleft()
            for j in np.flatnonzero(W[i]):
                if dst[j]<0:
                    dst[j]=dst[i]+1
                    queue.append(j)
        require(dst.min()>=0, "Disconnected graph")
        return dst
    a=distance(int(np.argmin(np.count_nonzero(W,axis=1)))).argmax()
    da=distance(a)
    db=distance(da.argmax())
    order=np.lexsort((ix,da,da-db))
    print('seeds',a,da.argmax(),'depth',da.max())

    # Balanced pair exchanges minimizing the cut of normalized stiffness.
    side=np.ones(n)
    side[order[:178]]=-1
    weights=(W+W.T)*.5
    np.fill_diagonal(weights,0)
    def cut():return float(weights[side<0][:,side>0].sum())
    initial=cut()
    gain=-side*(weights@side)
    for it in range(n):
        left=np.flatnonzero((side<0)&(gain>=0))
        right=np.flatnonzero((side>0)&(gain>=0))
        if not len(left) or not len(right):break
        gain2=gain[left,None]+gain[right]-2*weights[np.ix_(left,right)]
        i,j=np.unravel_index(gain2.argmax(),gain2.shape)
        if gain2[i,j]<1e-12:break
        side[[left[i],right[j]]]*=-1
        gain=-side*(weights@side)
    order=np.argsort(side,kind="stable")
    print("cut",initial,cut(),"passes",it)


    Z=np.zeros((n,24))
    patch=[]
    for i,I in enumerate(np.array_split(order,[178])):
        Z[I,12*i:12*i+12]=np.linalg.eigh(H[np.ix_(I,I)])[1][:,:12]
        patch.append(np.flatnonzero(W[I].any(0)))
    T=Z.copy()
    Hs=(H+H.T)/2
    def energy(V):return float(np.sum(V*(Hs@V)))
    before=energy(T)
    # Alternating constrained minimization until energy stationarity.
    local=[]
    for K in patch:
        U,s,_=np.linalg.svd(Z[K],full_matrices=True)
        V=U[:,sum(s>1e-12):]
        M=V.T@Hs[np.ix_(K,K)]@V
        local.append((K,V,np.linalg.cholesky(M)))
    for sweep in range(32):
        start=energy(T)
        for K,V,R in local:
            grad=V.T@Hs[K]@T
            T[K]-=V@np.linalg.solve(R.T,np.linalg.solve(R,grad))
        require(energy(T)<=start*(1+1e-13), "Energy increase")
        if start-energy(T)<=1e-10*start:break
    else:
        raise ValueError("Unresolved interpolation")
    print('sweeps',sweep+1,'last drop',start-energy(T))

    require(norm(Z.T@T-np.eye(24))<1e-8 and energy(T)<=before, "Invalid interpolation")
    return T/D[:,None]


def vectors(blob, count):
    frame = np.dtype([("code", ">i4"), ("n", ">i4"), ("x", ">f8", 357)])
    v = np.frombuffer(blob, dtype=frame)
    require(len(v) == count and np.all(v["code"] == 1211214) and
            np.all(v["n"] == 357) and np.isfinite(v["x"]).all(), "vector layout")
    return v["x"].T.astype(float)


def prepare(paths):
    require(len(paths) == 3, "three frozen trajectories required")
    blobs = []
    hashes = ("36efd8b892bd6bc5614f23538e6f9745c08daea9c8a1bdef6bf52a5498bd3332",
              "0fb3d6ef7891fd004ae35d3f6cb88a0effc4d98d0e90163f01424ef107a9b978",
              "444b8ab1c6d0eba6086ad6bf912cd6fe1861297f10efa4ed26ca7c782cfbac91")
    for folder, expected in zip(paths, hashes):
        raw = (folder/"J.bin").read_bytes()
        require(sha256(raw).hexdigest() ==
                "c3244e19296e1b6d062b7f316d6a6b607618f735f80f156e13ddbe77f6f0a77c", "Jacobian")
        payload = (folder/"sb.bin").read_bytes()
        require(sha256(payload).hexdigest() == expected, "RHS identity or ordering")
        blobs.append(payload)
    rows = [line.split() for line in (paths[0]/"out").read_text().splitlines()
            if line.startswith("solid_probe ")]
    ix = np.array([int(r[2]) for r in rows])
    require([int(r[1]) for r in rows] == list(range(357)) and len(set(ix)) == 357,
            "invalid structure rows")
    mapping = "".join(f"{i} {j}\n" for i, j in enumerate(ix)).encode()
    require(sha256(mapping).hexdigest() ==
            "2259598a0263cc49f5b6650f8a69b0a4fc8a28b5e90728a21e0425b4890e52b4", "row identity")

    code, m, k, z = map(int, np.frombuffer(raw, ">i4", 4))
    require(code == 1211216 and m == k == 1027 and min(ix) >= 0 and max(ix) < m,
            "matrix header or map")
    sizes = np.frombuffer(raw, ">i4", m, 16)
    cols = np.frombuffer(raw, ">i4", z, 16+4*m)
    mat = np.zeros((m, m))
    mat[np.repeat(np.arange(m), sizes), cols] = np.frombuffer(raw, ">f8", z, 16+4*(m+z))
    A = mat[np.ix_(ix, ix)]
    N = interpolation(A, ix)
    B = vectors(b"".join(blobs), 300)
    with Path("inputs.bin").open("xb") as f:
        for M in (A, N):
            i, j = np.nonzero(M)
            np.asarray([1211216, *M.shape, len(i)], dtype=">i4").tofile(f)
            np.bincount(i, minlength=M.shape[0]).astype(">i4").tofile(f)
            j.astype(">i4").tofile(f)
            M[i, j].astype(">f8").tofile(f)
        f.write(b"".join(blobs))
    np.savez("reference.npz", A=A, B=B)


def check():
    with np.load("reference.npz") as data:
        A, B = data["A"], data["B"]
    X = vectors(Path("output.bin").read_bytes(), 300)
    ref = np.linalg.solve(A, B)
    limit = np.maximum(1e-23, 1e-10*norm(B, axis=0))
    ratio = norm(B-A@X, axis=0)/limit
    error = norm(ref-X, axis=0)/norm(ref, axis=0)
    print("worst residual/limit", max(ratio), "worst solution error", max(error))
    require(np.all(ratio <= 1) and np.isfinite(error).all(), "independent residual check")


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        check()
    else:
        prepare(list(map(Path, sys.argv[1:])))
