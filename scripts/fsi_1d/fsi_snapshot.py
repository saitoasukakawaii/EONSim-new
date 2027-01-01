"""Read matched v3 FSI snapshots offline. All arrays use SI units."""
from pathlib import Path
from contextlib import contextmanager
import ctypes as ct
import os
from functools import lru_cache

import numpy as np
from scipy.spatial import cKDTree

from .periodic import load, check


@contextmanager
def arrays(path):
    """Use h5py or the exact HDF5 (1.10+) linked by the solver on HPC nodes."""
    root = os.environ.get("EONSIM_HDF5_LIB")
    if not root:
        import h5py
        with h5py.File(path, "r") as f:
            yield lambda key: f[key][...]
        return
    lib, hl = hdf5(root)
    h = lib.H5Fopen(os.fsencode(path), 0, 0)
    check(h >= 0, f"Cannot open {path}")

    def read(name):
        key = name.encode()
        rank, size, kind, count = ct.c_int(), ct.c_size_t(), ct.c_int(), ct.c_uint64()
        check(hl.H5LTget_dataset_ndims(h, key, ct.byref(rank)) >= 0 and rank.value == 1 and
              hl.H5LTget_dataset_info(h, key, ct.byref(count), ct.byref(kind), ct.byref(size)) >= 0
              and size.value == 8 and kind.value in (0, 1), f"Bad dataset {path}/{name}")
        real = kind.value == 1
        a = np.empty(count.value, dtype=np.float64 if real else np.uint64)
        tid = ct.c_int64.in_dll(lib, "H5T_NATIVE_" + ("DOUBLE_g" if real else "ULLONG_g"))
        check(hl.H5LTread_dataset(h, key, tid, a.ctypes.data) >= 0, f"Cannot read {path}/{name}")
        return a
    try:
        yield read
    finally:
        lib.H5Fclose(h)


@lru_cache(None)
def hdf5(root):
    lib = ct.CDLL(str(Path(root)/"libhdf5.so"))
    hl = ct.CDLL(str(Path(root)/"libhdf5_hl.so"))
    I, S, P = ct.c_int64, ct.c_char_p, ct.c_void_p
    lib.H5Fopen.argtypes = [S, ct.c_uint, I]
    lib.H5Fopen.restype = I
    lib.H5Fclose.argtypes = [I]
    hl.H5LTget_dataset_ndims.argtypes = [I, S, P]
    hl.H5LTget_dataset_info.argtypes = [I, S, P, P, P]
    hl.H5LTread_dataset.argtypes = [I, S, I, P]
    return lib, hl


def snapshot(case, cycle, ports, x, wall, pc, solid=None, *, at_step=None):
    # x is the reference fluid mesh. Its interface nodes coincide with the solid.
    expected = cycle*ports.n if at_step is None else at_step
    check((cycle-1)*ports.n < expected <= cycle*ports.n, "Step outside cycle")
    if expected == cycle*ports.n:
        line = (case/f"cycle-{cycle}.current").read_text().split()
        check(len(line) == 2 and line[0] == "EONSim_checkpoint_v3" and
              line[1].startswith("generation_") and line[1][11:].isdigit(), "Invalid pointer")
        folder = case/"checkpoint"/line[1]
    else:
        found = []
        for file in (case/"checkpoint").glob("generation_*/manifest"):
            meta = file.read_text().split()
            if len(meta) == 5 and meta[2] == str(expected):
                found.append(file.parent)
        check(len(found) == 1, f"Missing or duplicate checkpoint at step {expected}")
        folder = found[0]
    version, ranks, step, t, dt = (folder/"manifest").read_text().split()
    check(version == "EONSim_checkpoint_v3" and int(step) == expected and
          abs(float(t)-expected*ports.dt) < 1e-10 and abs(float(dt)-ports.dt) < 1e-12,
          "Manifest mismatch")
    ranks = int(ranks)
    fields = []
    offset = 0
    for k in range(ranks):
        with arrays(case/f"parts{ranks}/rank_{k}.h5") as part, arrays(
                folder/f"state_rank{k}.h5") as state:
            meta = state("metadata")
            check(meta.shape == (9,) and list(meta[:3]) == [3, k, ranks] and
                  meta[4] == offset and meta[8] == expected and
                  np.array_equal(meta[1:7], part("meta")[1:]) and
                  np.allclose(state("clock"), [float(t), ports.dt], atol=1e-10, rtol=0),
                  f"Wrong partition, step or clock at rank {k}")
            n = int(meta[3])
            field = state("physical").reshape(-1, 10)
            xyz = part("coordinates").reshape(-1, 3)
            d = state("solid_displacement").reshape(-1, 3)
            check(len(xyz) == len(field) == len(d) >= n, "Wrong FSI layout")
            fields.append(np.c_[xyz[:n], field[:n], d[:n]])
            offset += n
            saved = state("rcr_capacitor").reshape(-1, 3)
            check(np.allclose(saved[:, 0], pc, rtol=0, atol=1e-5), "Stale capacitor state")
    all_nodes = np.vstack(fields)
    check(offset == int(meta[5]) and np.isfinite(all_nodes).all(), "Missing owned nodes")
    distance, index = cKDTree(all_nodes[:, :3]).query(x)
    check(np.max(distance) < 1e-9 and len(np.unique(index)) == len(x), "Reference mesh mismatch")
    f = all_nodes[index, 3:]
    slip = float(np.max(abs(f[wall, :3]-f[wall, 7:10])))
    gap = float(np.max(abs(f[wall, 4:7]-f[wall, 10:13])))
    check(slip < 1e-8 and gap < 1e-9, f"Nonmatching FSI interface {slip} {gap}")
    print("snapshot", expected, folder.name, "slip", slip, "gap", gap, flush=True)
    if solid is None:
        return f[:, :7], f[wall, 10:13], f[wall, 7:10]
    distance, index = cKDTree(all_nodes[:, :3]).query(solid)
    check(np.max(distance) < 1e-9 and len(np.unique(index)) == len(solid),
          "Solid mesh mismatch")
    return f[:, :7], all_nodes[index, 13:16], all_nodes[index, 10:13]


def geometry(case, mesh):
    tag = load(case/"case.json")["fsi"]["domains"]["fluid_interface"]
    with np.load(mesh/"fluid.npz") as a:
        x, cells, wall = a["x"], a["t"], np.unique(a[f"f{tag}"])
    data = np.loadtxt(case/"input/initial.dat", usecols=range(7))
    check(np.allclose(data[:, :3], x, atol=1e-12, rtol=0), "C0 coordinates differ")
    initial = np.c_[data[:, 3:7], np.zeros_like(x)]
    return x, cells, wall, initial
