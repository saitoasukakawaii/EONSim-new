"""Pair CPU and CUDA CG solves for Tet4 AIJ or warped Q3 Hex partial assembly."""
import argparse
from array import array
import json
import math
import os
from pathlib import Path
import re
import statistics
import struct
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
HEX_SOLVER = dict(relative_tolerance=2.e-12, absolute_tolerance=1.e-12, maximum_iterations=1500)


def hex_case(work, subdivisions):
    """Use the same mesh generator and rotated element ordering as the independent Hex checks."""
    sys.path.insert(0, str(ROOT / "tests"))
    from verify_scalar_hex import input_data, write_mesh
    case, mesh = work / "case.json", work / "warped.msh"
    write_mesh(mesh, (subdivisions,)*3, True)
    case.write_text(json.dumps(dict(mesh=str(mesh.resolve()), output=str((work / "solution.vtu").resolve()),
                                    scalar3d=input_data(3, "partial_assembly", "dirichlet", "sine"),
                                    solver=HEX_SOLVER), indent=2))
    return case.resolve(), mesh.resolve()


def solution(path, partial):
    """Read the Q3 nodal field or the appended FP64 Poisson solution."""
    if partial:
        field = ET.parse(path).find(".//PointData/DataArray[@Name='scalar']")
        return array("d", map(float, field.text.split()))
    with path.open("rb") as stream:
        header = stream.read(16384)
        match = re.search(rb'<DataArray type="Float64" Name="u" format="appended" offset="(\d+)"', header)
        start = header.index(b"_", header.index(b"<AppendedData")) + 1
        if not match or b'header_type="UInt64"' not in header or b'byte_order="LittleEndian"' not in header:
            raise ValueError(f"Unsupported EONSim VTU header in {path}")
        stream.seek(start + int(match[1]))
        size, = struct.unpack("<Q", stream.read(8))
        if size % 8 or size > path.stat().st_size - stream.tell():
            raise ValueError("Invalid VTU solution size")
        values = array("d")
        values.fromfile(stream, size // 8)
        if sys.byteorder != "little":
            values.byteswap()
        return values


def run_measured(command, log):
    """Measure one single-rank process, including startup, file I/O and teardown."""
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    peak = None
    start = time.perf_counter()
    with log.open("w") as stream, subprocess.Popen(command, env=env, stdout=stream, stderr=subprocess.STDOUT) as proc:
        if sys.platform.startswith("linux"):
            # RUSAGE_CHILDREN would include previous solves. Use only this child.
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
            peak = usage.ru_maxrss * 1024
        else:
            proc.wait()
        if proc.returncode:
            raise RuntimeError(f"EONSim returned {proc.returncode}, see {log}")
    elapsed = time.perf_counter() - start
    return log.read_text(), elapsed, peak


def solve(executable, device, case, mesh, partial, out, log):
    command = [executable, "-case", case, "-mesh", mesh, "-output", out, "-log_format", "kv"]
    command += (["-hex_ksp_type", "cg", "-hex_pc_type", "jacobi"] if partial else ["-vtu_format", "binary"])
    if device:
        command += ["-eon_gpu", "-eon_gpu_report"]
    text, elapsed, peak = run_measured(command, log)

    def record(prefix):
        line, = (row for row in text.splitlines() if row.startswith(prefix))
        return dict(re.findall(r"(\w+)=([^\s]+)", line))

    if partial:
        method = equation = record("scalar_hex ")
        if (method["assembly"] != "partial_assembly" or method["degree"] != "3"
                or any(int(method[key]) for key in ("high_matrix_nonzeros", "coarse_matrix_nonzeros",
                                                    "interpolation_nonzeros"))):
            raise RuntimeError(f"Unexpected Hex operator allocation in {log}")
        mesh_info = dict(cells=method["cells"], nodes=method["dofs"], nnz=0)
        timings = {k.removesuffix("_seconds_max"): v for k, v in method.items() if k.endswith("_seconds_max")}
        rtol, atol = HEX_SOLVER["relative_tolerance"], HEX_SOLVER["absolute_tolerance"]
    else:
        method, equation = record("ksp="), record("rtol=")
        if method["ksp"] != ("eon_cuda_cg" if device else "cg"):
            raise RuntimeError(f"Unexpected KSP in {log}")
        mesh_info = record("nodes=")
        timings = record("seconds(max_rank)")
        rtol, atol = float(equation["rtol"]), float(equation["atol"])
    observed = float(equation["true_residual"])
    bound = max(atol, rtol*float(equation["rhs_norm"]))
    if ("status=success" not in text or ("gpu_solve " in text) != device
            or method["pc"] != "jacobi" or not math.isfinite(observed) or not 0 <= observed <= bound):
        raise RuntimeError(f"Unexpected solver or invalid residual in {log}")
    data = dict(wall_s=elapsed, solve_s=float(timings["solve"]), max_rss_bytes=peak,
                phase_s={name: float(value) for name, value in timings.items()},
                iterations=int(method["iterations"]), true_residual=observed, residual_limit=bound,
                nodes=int(mesh_info["nodes"]), cells=int(mesh_info["cells"]), nnz=int(mesh_info["nnz"]))
    if device:
        gpu = record("gpu_solve ")
        if (int(gpu["matvec"]) <= 0 or int(gpu["reason"]) <= 0 or gpu["pc_path"] != "jacobi"
                or gpu["method"] != "cg" or gpu["operator"] != ("hex_partial" if partial else "aij")
                or int(gpu["host_pc_bytes"]) != 0):
            raise RuntimeError(f"No successful GPU computation in {log}")
        data.update(buffer_bytes=int(gpu["buffer_bytes"]), gpu_phase_s=float(gpu["total_s"]),
                    matvec=int(gpu["matvec"]), h2d_bytes=int(gpu["h2d_bytes"]), d2h_bytes=int(gpu["d2h_bytes"]))
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gpu", type=Path, required=True, help="CUDA-enabled EONSim")
    parser.add_argument("--cpu", type=Path, help="Optional separate CPU-only build of the same source")
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--mesh", type=Path, help="Tet4 cube from cases/poisson/generate_mesh.py")
    inputs.add_argument("--hex-subdivisions", type=int, metavar="N", help="Generate an N by N by N warped Q3 mesh")
    parser.add_argument("--work", type=Path, required=True, help="New log and report directory")
    parser.add_argument("--pairs", type=int, default=3)
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("Expected a positive number of pairs")
    partial = args.hex_subdivisions is not None
    if partial and args.hex_subdivisions < 1:
        parser.error("Expected a positive number of subdivisions")
    if not partial and not args.mesh.is_file():
        parser.error(f"Mesh does not exist: {args.mesh!r}")
    args.work.mkdir(parents=True, exist_ok=False)
    case, mesh = (hex_case(args.work, args.hex_subdivisions) if partial else
                  (ROOT / "cases/poisson/case.yaml", args.mesh.resolve()))
    pairs = []
    for k in range(args.pairs):
        pair = {}
        with tempfile.TemporaryDirectory(dir=args.work) as tmp:
            output = {name: Path(tmp)/f"{name}.vtu" for name in ("cpu", "gpu")}
            for name in (("cpu", "gpu") if k % 2 == 0 else ("gpu", "cpu")):
                exe = args.cpu if name == "cpu" and args.cpu else args.gpu
                pair[name] = solve(exe.resolve(), name == "gpu", case, mesh, partial,
                                   output[name].resolve(), args.work/f"pair-{k+1}-{name}.log")
            cpu, gpu = (solution(output[name], partial) for name in ("cpu", "gpu"))
            if any(pair["cpu"][key] != pair["gpu"][key] for key in ("cells", "nnz", "residual_limit")):
                raise RuntimeError("The equations or convergence limits differ")
            if not (len(cpu) == len(gpu) == pair["cpu"]["nodes"] == pair["gpu"]["nodes"]
                    and all(map(math.isfinite, cpu)) and all(map(math.isfinite, gpu))):
                raise RuntimeError("Invalid node count or nonfinite output")
            pair["max_abs"] = max(abs(a-b) for a, b in zip(cpu, gpu))
            if pair["max_abs"] > 1.e-9:
                raise RuntimeError(f"CPU/GPU solution discrepancy {pair['max_abs']}")
        print(json.dumps(pair), flush=True)
        pairs.append(pair)
    medians = {name: {key: statistics.median(pair[name][key] for pair in pairs)
                      for key in ("solve_s", "wall_s")} for name in ("cpu", "gpu")}
    report = {"case": str(case), "mesh": str(mesh), "operator": "hex_partial" if partial else "aij",
              "executables": {"cpu": str(args.cpu or args.gpu), "gpu": str(args.gpu)},
              "pairs": pairs, "median": medians,
              "cpu_over_gpu": {k: v / medians["gpu"][k] for k, v in medians["cpu"].items()}}
    (args.work/"summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(medians))


if __name__ == "__main__":
    main()
