#!/usr/bin/env python3
"""Paired four-step FSI timings on a common reference grid. First step included."""
import argparse
from datetime import datetime, timezone
import os
from pathlib import Path
import platform
import statistics as st
import subprocess

import benchmark_fsi_volumes as b
from compare_fsi_volume_fields import compare

MESH = {"tet": "tet", "hex": "aligned-hex", "hex-base": "aligned-hex", "tet-opt": "tet",
        "tet-prism": "aligned-tet-prism", "hybrid": "aligned-hybrid",
        "hex-block": "aligned-hex", "hex-low": "aligned-hex",
        "hex-gmg": "aligned-hex", "hex-mf": "aligned-hex",
        "hex-previous": "aligned-hex", "hex-fast": "aligned-hex",
        "hex-full": "aligned-hex", "tet-fast": "tet",
        "hex-blocks": "aligned-hex", "tet-blocks": "tet",
        "hex-before": "aligned-hex", "tet-before": "tet",
        "hex-spmv": "aligned-hex", "tet-spmv": "tet",
        "hex-index": "aligned-hex", "hex-halo": "aligned-hex"}

LAYER = {f"{prefix}-{variant}": mesh for prefix, mesh in
         (("tet", "tet"), ("prism", "aligned-tet-prism")) for variant in ("prior", "base", "ale", "layer")}
MESH.update(LAYER)
SPMV = ("hex-spmv", "tet-spmv", "hex-index", "hex-halo", *LAYER)
PREVIOUS = {"hex-previous", "hex-before", "tet-before", "prism-prior", "tet-prior"}
NATIVE_BLOCKS = ("hex-blocks", "tet-blocks", "hex-fast", "tet-fast", "hex-full",
                 "hex-before", "tet-before", *SPMV)


def options(label):
    opts = ["-options_file", b.PRESETS/"34.opts"]
    if label == "hex-mf":
        return [*opts, *(v for v in b.OPT if v != "-fsi_direct_vms"),
                "-nonlinear_adaptive_pc", "false", "-pc_trace_compact", "true",
                "-fsi_matrix_free", "-fsi_reduced_pc", "-fsi_partial_assembly",
                "-fsi_matrix_free_simd", "-fsi_matrix_free_overlap"]
    opts.extend(["-options_file", b.PRESETS/"native-split.opts", *b.OPT])
    if label == "hex-block":
        opts.extend(["-eon_nest_block_spmv", "true"])
    elif label == "hex-low":
        opts.extend(["-eon_pressure_low_order", "1.35"])
    elif label not in ("tet", "hex-base"):
        opts.extend(["-options_file", b.PRESETS/"native-tube.opts"])
        if label in NATIVE_BLOCKS:
            opts.extend(["-options_file", b.PRESETS/"native-tube-blocks.opts"])
        if label in ("hex-spmv", "tet-spmv") or label in LAYER:
            opts.extend(["-options_file", b.PRESETS/"native-tube-spmv.opts"])
        if label.endswith("-layer"):
            opts.extend(["-options_file", b.PRESETS/"native-tube-layer.opts"])
        if label.endswith("-ale"):
            opts.extend(["-eon_ale_fused_rhs", "true"])
        if label == "hex-index":
            opts.extend(["-eon_nest_compact", "true"])
        if label == "hex-halo":
            opts.extend(["-eon_coupling_halo", "true"])
        if label in ("hex-fast", "tet-fast"):
            # Screening arm. This changes the ALE acceleration at fixed KSP
            # tolerances, so the production overlay retains the old history.
            opts.extend(["-nonlinear_krylov_ordinals", "1"])
        if label == "hex-full":
            opts.extend(["-eon_fsi_accel", "39947", "-nonlinear_krylov_ordinals", "3"])
        if label == "hex-gmg":
            opts.extend(["-eon_pressure_gmg_levels", "2"])
    return opts


def verify(work, count, ranks, geo, dt, label):
    mf = label == "hex-mf"
    r = b.check(work, count, ranks, geo, dt, "aij" if mf else "m5")
    text = (work/"solver.log").read_text(encoding="utf8")
    reports = b.rows(text, "solver_report ")
    b.require(all(int(x["matrix_free"]) == mf and int(x["inexact_linear_solves"]) == 0
                  for x in reports), f"Unexpected linear policy in {work}")
    if mf:
        r["actions"] = [int(x["matrix_free_actions"]) for x in reports]
        r["packet_batches"] = [int(x["mapped_point_batches"]) for x in b.rows(text, "fsi_action_report ")]
        b.require(min(r["actions"]) > 0 and max(r["packet_batches"]) > 0, f"Missing packet actions in {work}")
    else:
        cost, apply = b.rows(text, "nest_cost "), b.rows(text, "nest_apply ")
        b.require(len(cost) == len(apply) == count, f"Incomplete M5 timings in {work}")
        r["spmv_s"] = [float(x["spmv"]) for x in cost]
        r["pressure_s"] = [float(x["pressure"]) for x in apply]
        r["pc_applications"] = [int(x["calls"]) for x in apply]
        for field in ("velocity", "ale", "solid", "coupling"):
            r[field+"_s"] = [float(x[field]) for x in apply]
        for field in ("callback", "assembly_finalize", "failure_sync", "ghost", "constraint"):
            r[field+"_s"] = [float(x[field+"_seconds"]) for x in reports]
        r["cache_s"] = [float(x["cache"]) for x in cost]
        r["wait_s"] = [float(x["wait"]) for x in cost]
        r["spmm_s"] = [float(x["spmm"]) for x in cost]
        r["insert_s"] = [float(x["insert_seconds"]) for x in b.rows(text, "nest_coo ")]
        r["validation"] = b.rows(text, "nest_validation ")
        traffic = b.rows(text, "nest_traffic ")
        if traffic:
            r["traffic"] = traffic
            r["coupling_halo"] = b.rows(text, "nest_coupling_halo ")
        if label in SPMV:
            compressed = label != "hex-halo"
            b.require(len(traffic) == count and all(
                int(x["compact"]) == compressed and int(x["calls"]) > 0 and
                (not compressed or (int(x["compact_index_bytes"]) > 0 and
                 int(x["compact_index_bytes"])+int(x["retained_index_bytes"]) < int(x["scalar_index_bytes"])))
                for x in traffic), f"Incorrect compact SpMV graph in {work}")
            paired = ranks > 1 and label != "hex-index"
            b.require(any(int(x.get("verified", 0)) == 4 for x in r["coupling_halo"]) == paired,
                      f"Incorrect paired products in {work}")
        if label.endswith(("-layer", "-ale")):
            for tag in ("ale_fused_rhs", "velocity_fused_ilu"):
                checks = b.rows(text, tag+" ")
                if label.endswith("-ale") and tag == "velocity_fused_ilu":
                    b.require(not checks, f"Unexpected fused velocity solve in {work}")
                    continue
                b.require(checks and all(int(x["active"]) == int(x["owners"]) > 0
                                         and int(x["native"]) == 0 for x in checks),
                          f"Missing {tag} or fallback on a participating rank in {work}")
                r[tag] = checks
        r["max_matnest_error"] = max(float(x["check"]) for x in b.rows(text, "nest_update "))
        b.require(r["max_matnest_error"] <= 1.e-11, f"MatNest disagreement in {work}")
        if label in NATIVE_BLOCKS:
            borrowed, = b.rows(text, "nest_borrow ")
            velocity, = b.rows(text, "velocity_block_ilu ")
            ale, = b.rows(text, "ale_components ")
            checks = b.rows(text, "ale_components_check ")
            r.update(borrowed_rank0=borrowed, velocity_block=velocity, ale_shared=ale, ale_checks=checks)
            b.require(int(borrowed["avoided_cache_bytes"]) > 0 and int(velocity["block_size"]) == 3
                      and 3*int(ale["scalar_rows"]) == int(ale["rows"]) and checks
                      and all(float(x["max_relative_difference"]) <= float(x["tolerance"]) for x in checks)
                      and len(r["validation"]) == 1
                      and int(r["validation"][0]["comparisons"]) == (22 if label == "hex-full" else 5)
                      and all(int(x["krylov_ordinals"]) == (1 if label.endswith("-fast") else 3)
                              for x in reports), f"Missing native block optimization in {work}")
        r["block_rank0"] = b.rows(text, "nest_block_spmv ")
        r["gmg"] = b.rows(text, "pressure_gmg ")
        pc, = b.rows(text, "nest_pressure ")
        r["pressure_nnz"], r["pressure_scale"] = int(pc["nnz"]), float(pc["low_order"])
        sparse = label not in ("tet", "hex-base", "hex-block")
        block = label not in ("tet", "hex-base", "hex-low")
        b.require((r["pressure_scale"] > 0) == sparse and
                  any(int(x["shared_nnz"]) > 0 for x in r["block_rank0"]) == block and
                  bool(r["gmg"]) == (label == "hex-gmg"), f"Wrong optimization path in {work}")
    return r


def summarize(data):
    summary = {k: b.statistics_for(runs, data["meshes"][k]) for k, runs in data["runs"].items()}
    pairs = {}
    for k, runs in data["runs"].items():
        if "pressure_nnz" in runs[0]:
            summary[k].update(pressure_nnz=runs[0]["pressure_nnz"],
                              spmv_s=st.median(st.mean(r["spmv_s"]) for r in runs),
                              pressure_s=st.median(st.mean(r["pressure_s"]) for r in runs))
            for field in ("velocity", "ale", "solid", "coupling", "cache", "wait", "spmm",
                          "callback", "assembly_finalize", "failure_sync", "ghost", "constraint"):
                summary[k][field+"_s"] = st.median(st.mean(r[field+"_s"]) for r in runs)
        for ref in ("tet", "hex-base", "tet-opt", "hex-previous", "tet-fast", "tet-blocks",
                    "hex-blocks", "hex-before", "tet-before", "tet-spmv", "hex-index", "hex-halo", *LAYER):
            if k == ref or ref not in data["runs"]:
                continue
            ratios = [sum(r["step_s"])/sum(s["step_s"]) for r, s in zip(runs, data["runs"][ref])]
            pairs[k+"_over_"+ref] = dict(ratios=ratios, median=st.median(ratios),
                                         min=min(ratios), max=max(ratios))
    common = {s["dofs"] for k, s in summary.items() if k not in ("hybrid", "tet-prism")}
    b.require(len(common) <= 1, "Tet4 and Hex8 must have equal global DOF counts")
    data.update(summary=summary, paired=pairs)
    if "prism-layer" in summary and "tet-layer" in summary:
        b.require(data["metadata"]["options"]["tet-layer"] == data["metadata"]["options"]["prism-layer"],
                  "Different solver options for the two boundary-layer meshes")
        data["phase_pairs"] = layer_ratios(data["runs"])


def layer_ratios(runs):
    """Median of paired totals. Preserve each trial to expose run-to-run scatter."""
    def total(r, field):
        if field == "after_first_s":
            return sum(r["step_s"][1:])
        return r[field] if field == "wall_s" else sum(r[field])

    result = {}
    for name, ref in (("prism-layer", "tet-layer"), ("prism-layer", "prism-prior"),
                      ("tet-layer", "tet-prior"), ("prism-layer", "prism-base"),
                      ("tet-layer", "tet-base"), ("prism-prior", "tet-prior"),
                      ("prism-layer", "prism-ale"), ("tet-layer", "tet-ale"), ("prism-ale", "tet-ale")):
        if name not in runs or ref not in runs:
            continue
        ratios = {}
        for field in ("step_s", "assembly_s", "callback_s", "linear_s", "velocity_s", "ale_s",
                      "pressure_s", "spmv_s", "solid_s", "coupling_s", "wall_s", "after_first_s"):
            samples = [(total(a, field), total(baseline, field)) for a, baseline in zip(runs[name], runs[ref])]
            if all(t > 0 for _, t in samples):
                q = [s/t for s, t in samples]
                ratios[field] = dict(ratios=q, median=st.median(q))
        result[name+"_over_"+ref] = ratios
    return result


def endpoints(directory, labels, trial=1):
    fields, failures = {}, []
    base = directory/f"run-{trial}"
    for k in labels:
        ref = "tet" if k in ("tet-opt", "tet-fast", "tet-blocks") else None
        if k == "tet-blocks" and "tet-opt" in labels:
            ref = "tet-opt"
        if MESH[k] == "aligned-hex" and k != "hex-base":
            ref = "hex-previous" if "hex-previous" in labels and k != "hex-previous" else "hex-base"
        if k in LAYER:
            prefix, variant = k.split("-")
            if variant == "prior":
                continue
            ref = next((prefix+s for s in ("-prior", "-base", "-ale") if prefix+s != k and prefix+s in labels), None)
        elif k in SPMV:
            prefix = k.split("-")[0]
            ref = next((prefix+s for s in ("-before", "-blocks") if prefix+s in labels), None)
        elif trial > 1:
            continue
        if ref and ref != k and ref in labels:
            fields[k] = compare(base/ref, base/k)
            errors = [v["max_abs"] for d in fields[k]["domains"].values() for v in d["fields"].values()]
            fields[k].update(reference=ref, max_abs=max(errors), passed=max(errors) < 2.e-9)
            if not fields[k]["passed"]:
                failures.extend((ref, k))
                print(f"Endpoint max_abs above 2e-9 for {k}: {max(errors)}", flush=True)
    return fields, list(dict.fromkeys(failures))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exe", type=Path, required=True)
    p.add_argument("--previous", type=Path, help="Reference executable for hex-previous, *-before or *-prior")
    p.add_argument("--layer-fraction", type=float, default=.2, help="Outer layer thickness divided by radius")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--inputs", type=Path)
    p.add_argument("--reuse-inputs", action="store_true")
    p.add_argument("--resume", action="store_true")
    p.add_argument("--strict", action="store_true", help="Tighten linear tolerances 1000x for endpoint verification")
    p.add_argument("--ranks", type=int, default=8)
    p.add_argument("--repeat", type=int, default=4)
    p.add_argument("--warmup", type=int, choices=[0, 1], default=1)
    p.add_argument("--only", choices=list(MESH), nargs="+", default=["tet", "hex", "hex-base", "tet-opt"])
    p.add_argument("--mpiexec", default="mpiexec")
    args = p.parse_args()
    args.steps, args.mapped_high_order = 4, False
    args.exe = args.exe.resolve()
    if PREVIOUS.intersection(args.only):
        b.require(args.previous and args.previous.is_file(), "Reference arm requires --previous")
        args.previous = args.previous.resolve()
    args.out = args.out.resolve()
    args.inputs = (args.inputs or args.out/"inputs").resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = args.out/"results.json"
    b.require(min(args.repeat, args.ranks) > 0 and len(args.only) == len(set(args.only)), "Invalid study")
    b.require(args.resume or not manifest.exists(), f"Results exist in {args.out}")
    env = dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    os.environ.update(env)
    launch = [args.mpiexec, "--bind-to", "core", "-n", str(args.ranks)]
    extra = ["-ksp_rtol", "1e-12", "-ksp_atol", "1e-16"] if args.strict else []
    configs = {k: [str(v.relative_to(b.ROOT)) if isinstance(v, Path) else v for v in options(k)]+extra
               for k in args.only}
    files = {v for k in args.only for v in options(k) if isinstance(v, Path)}
    files.update([Path(__file__).resolve(), b.ROOT/"benchmarks/solvers/benchmark_fsi_volumes.py",
                  b.ROOT/"benchmarks/solvers/compare_fsi_volume_fields.py", b.ROOT/"cases/fsi/generate_mixed_tube.py"])
    meta = dict(launch=launch, ranks=args.ranks, options=configs, order=args.only,
                steps=args.steps, warmup=args.warmup, repeat=args.repeat, environment=env,
                files_sha256={str(v.relative_to(b.ROOT)): b.digest(v) for v in sorted(files)},
                exe_sha256=b.digest(args.exe), source_sha256=b.source_id(), platform=platform.release(),
                cpu=next(x.split(":", 1)[1].strip() for x in Path("/proc/cpuinfo").read_text().splitlines()
                         if x.startswith("model name")),
                mpi=subprocess.check_output([args.mpiexec, "--version"], text=True).splitlines()[0])
    if PREVIOUS.intersection(args.only):
        meta["previous_sha256"] = b.digest(args.previous)
    inputs = {k: b.prepare(args, k, b.MEDIUM["tet"], layer_fraction=args.layer_fraction)
              for k in dict.fromkeys(MESH[v] for v in args.only)}
    if "tet" in inputs and "aligned-tet-prism" in inputs:
        # Equal counts alone would miss moving the layers on one side.
        for domain in ("fluid", "solid"):
            def nodes(mesh):
                with (args.inputs/mesh/(domain+".msh")).open(encoding="ascii") as f:
                    for line in f:
                        if line.strip() == "$Nodes":
                            return [next(f).split() for _ in range(int(next(f)))]
                raise ValueError("Missing Gmsh node section")
            b.require(nodes("tet") == nodes("aligned-tet-prism"), f"Unmatched {domain} nodes")
    case = next(iter(inputs.values()))[1]
    b.require(all(c == case for _, c in inputs.values()), "Physical inputs differ")
    data = dict(metadata=meta, case=case, meshes={k: inputs[MESH[k]][0] for k in args.only},
                order=[], runs={}, warmup={})
    if manifest.exists():
        old = b.read(manifest)
        b.require(all(old[k] == data[k] for k in ("metadata", "case", "meshes")), "Incompatible resume")
        data = old
    b.write(manifest, data)
    for i in range(1-args.warmup, args.repeat+1):
        order = args.only if i % 2 else args.only[::-1]
        for k in order:
            if (i and [i, k] in data["order"]) or (not i and k in data["warmup"]):
                continue
            root, work = args.inputs/MESH[k], args.out/f"run-{i}"/k
            work.mkdir(parents=True, exist_ok=True)
            n = args.steps if i else 1
            exe = args.previous if k in PREVIOUS else args.exe
            cmd = [*launch, exe, "-case", root/"case.json", "-partition", root/f"parts{args.ranks}",
                   *options(k), *extra, "-output", work/"tube.vtu", "-stop_after", n]
            key = "previous_sha256" if k in PREVIOUS else "exe_sha256"
            b.require(b.digest(exe) == meta[key], "Executable changed")
            started = datetime.now(timezone.utc).isoformat()
            print(f"{started} trial={i} case={k}", flush=True)
            elapsed, rss = b.run(cmd, work/"solver.log")
            r = verify(work, n, args.ranks, data["meshes"][k], case["fsi"]["dt"], k)
            if args.strict:
                residuals = b.rows((work/"solver.log").read_text(encoding="utf8"), "linear_residual ")
                r["strict_fraction"] = max(float(x["norm"])/max(1.e-16, 1.e-12*float(x["rhs_norm"])) for x in residuals)
                b.require(r["strict_fraction"] <= 1., f"Strict residual failed in {work}")
            r.update(wall_s=elapsed, rss_bytes=rss, started_utc=started,
                     log_sha256=b.digest(work/"solver.log"), history_sha256=b.digest(work/"tube.csv"))
            if i:
                data["order"].append([i, k])
                data["runs"].setdefault(k, []).append(r)
            else:
                data["warmup"][k] = r
            b.write(manifest, data)
            print(f"{k} step={st.mean(r['step_s']):.4f} linear={st.mean(r['linear_s']):.4f} "
                  f"iterations={r['iterations']}", flush=True)
    summarize(data)
    b.write(manifest, data)
    data["first_trial_fields"], failed = endpoints(args.out, args.only)
    if any(k in SPMV for k in args.only):
        data["subsequent_fields"] = []
        for trial in range(2, args.repeat+1):
            checks, failures = endpoints(args.out, args.only, trial)
            data["subsequent_fields"].append(checks)
            failed.extend(failures)
        b.write(manifest, data)
        b.require(not set(failed).intersection(SPMV), "SpMV changed matched-tolerance fields")
    b.write(manifest, data)
    b.require("hex-blocks" not in failed, "Hex8 block overlay failed matched-tolerance field comparison")
    if failed:
        # Differentiating ALE displacements twice amplifies linear solve errors.
        # Keep the timed discrepancies. Check both arms again at higher accuracy
        # without pooling the tighter solves with the timings.
        b.require(not args.strict, f"Strict endpoint comparison failed for {failed}")
        import sys
        study = args.out/"precision"
        subprocess.run([sys.executable, __file__, "--strict", "--resume", "--reuse-inputs",
                        "--inputs", args.inputs, "--layer-fraction", args.layer_fraction,
                        "--exe", args.exe, "--mpiexec", args.mpiexec,
                        "--out", study, "--ranks", str(args.ranks), "--warmup", "0", "--repeat", "1",
                        *(["--previous", args.previous] if PREVIOUS.intersection(failed) else []),
                        "--only", *failed], check=True)
        data["precision_fields"] = b.read(study/"results.json")["first_trial_fields"]
        b.write(manifest, data)


if __name__ == "__main__":
    main()
