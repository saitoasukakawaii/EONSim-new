"""Compare CSR and SELL-C-sigma on one retained, CPU-verified FSI benchmark mesh."""
import argparse
from contextlib import nullcontext
import json
from pathlib import Path
import statistics
import tempfile

from benchmark_gpu_fsi import check_balance, compare_fields, compare_history, digest, require, rows, run_case


def audit_storage(path, c, sigma, nnz, share):
    text = path.read_text()
    records = rows(text, "gpu_sparse ")
    require(len(records) == len(rows(text, "gpu_solve ")) > 0, f"Missing storage reports in {path}")
    for r in records:
        require(r["format"] == ("sell_c_sigma" if c else "csr") and int(r["c"]) == c
                and int(r["sigma"]) == sigma and int(r["nnz"]) == nnz and int(r["blocks"]) == 1
                and int(r["share_columns"]) == share and int(r["pc_blocks"]) >= 2,
                "Unexpected root or Schur format")
        for prefix in ("", "pc_"):
            entries, slots = int(r[prefix+"nnz"]), int(r[prefix+"slots"])
            require(slots >= entries > 0 and (slots % c == 0 if c else slots == entries),
                    f"Invalid slice sizes in {path}")
            narrow, storage = int(r[prefix+"narrow_slots"]), int(r[prefix+"column_bytes"])
            indices, shared = int(r[prefix+"column_slots"]), int(r[prefix+"shared_blocks"])
            require(0 <= narrow <= indices <= slots and 4*indices - 2*narrow <= storage <= 4*slots
                    and (c or narrow == 0) and 0 <= shared <= int(r[prefix+"blocks"])
                    and bool(shared) == (indices < slots) and (share or not shared),
                    f"Invalid column encoding in {path}")
            if sigma == 1:
                require(int(r[prefix+"permuted_rows"]) == 0, f"Unexpected permutation in {path}")
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True,
                        help="A --schur --keep-fields benchmark_gpu_fsi.py directory")
    parser.add_argument("--gpu", type=Path, required=True, help="Same CUDA executable for every arm")
    parser.add_argument("--work", type=Path, required=True, help="New output directory")
    parser.add_argument("--rounds", type=int, default=4)
    parser.add_argument("--sell", nargs=2, action="append", metavar=("C", "SIGMA"), type=int,
                        help="Repeat to include several formats. Default is 32 256")
    parser.add_argument("--unshared", nargs=2, action="append", metavar=("C", "SIGMA"), type=int,
                        help="Also measure SELL with -eon_gpu_sell_share_columns false")
    parser.add_argument("--gpu-assembly", action="store_true", help="Enable CUDA fluid integration in every arm")
    parser.add_argument("--keep-fields", action="store_true")
    args = parser.parse_args()
    arms = {"csr": (0, 1)}
    sharing = {"csr": False}
    for kind, formats in (("sell", args.sell or [(32, 256)]), ("unshared", args.unshared or [])):
        for c, sigma in formats:
            if not 1 <= c <= 256 or not 1 <= sigma <= 2147483647:
                parser.error("Expected 1 <= C <= 256 and 1 <= sigma <= INT_MAX")
            label = f"{kind}_{c}_{sigma}"
            arms[label] = (c, sigma)
            sharing[label] = kind == "sell"
    if args.rounds < 1:
        parser.error("Expected at least one round")
    root, exe, work = args.reference.resolve(), args.gpu.resolve(), args.work.resolve()
    case = root / "svfsi_vms.json"
    original = json.loads((root / "summary.json").read_text())
    require(original["cpu_cgs2"] and original["schur"] and original["keep_fields"]
            and original["rtol"] == 1.e-9 and original["atol"] == 1.e-13, "Incompatible CPU reference")
    for key, path in [("case", case), ("fluid", root/"fluid.msh"), ("solid", root/"solid.msh")]:
        require(original["sha256"][key] == digest(path), f"Reference input changed: {path}")
    outlet = json.loads(case.read_text())["fsi"]["domains"].get("rcr_outlet")
    reference = root / "round-1/cpu.vtu"
    base = original["rounds"][0]["cpu"]
    steps = original["steps"]
    check_balance(reference.with_suffix(".csv"), steps, outlet)
    work.mkdir(parents=True, exist_ok=False)
    modes = list(arms)
    results = []
    report = dict(reference=root.name, sha256={**original["sha256"], "gpu": digest(exe)},
                  gpu_assembly=args.gpu_assembly, steps=steps, restart=original["restart"], dt=original["dt"],
                  max_it=original["max_it"], rtol=original["rtol"], atol=original["atol"],
                  formats=arms, share_columns=sharing, requested_rounds=args.rounds, rounds=results)
    for k in range(1, args.rounds+1):
        trial = {}
        folder = nullcontext(work/f"round-{k}") if args.keep_fields else tempfile.TemporaryDirectory(dir=work)
        with folder as path:
            folder = Path(path)
            if args.keep_fields:
                folder.mkdir()
            for label in modes:
                c, sigma = arms[label]
                flags = ["-eon_gpu", "-eon_gpu_schur"]
                if args.gpu_assembly:
                    flags.append("-fsi_gpu_assembly")
                if c:
                    flags.extend(["-eon_gpu_sell", "-eon_gpu_sell_c", str(c), "-eon_gpu_sell_sigma", str(sigma)])
                    if not sharing[label]:
                        flags.extend(["-eon_gpu_sell_share_columns", "false"])
                log = work/f"{label}-{k}.log"
                out = folder/f"{label}.vtu"
                record = run_case(exe, case, out, log, flags, True, steps, True, report["restart"],
                                  report["max_it"], report["dt"])
                require(all(record[key] == base[key] for key in ("dofs", "nnz", "accepted_dt")),
                        f"System or time grid changed for {label}")
                record["storage"] = audit_storage(log, c, sigma, record["nnz"], sharing[label])
                trial[label] = record
                print(k, label, f"wall_s={record['wall_s']:.6g}", record["linear_iterations"], flush=True)
            # Include conversion and all output in process time. Re-read the
            # CPU reference outside the timed runs to avoid a fitted pressure shift.
            for label, record in trial.items():
                out = folder/f"{label}.vtu"
                record["max_stage_residuals"] = check_balance(out.with_suffix(".csv"), steps, outlet)
                record["history_errors"] = compare_history(reference.with_suffix(".csv"), out.with_suffix(".csv"), steps)
                record["fields"] = compare_fields(reference, out, steps)
                entries = [r for seq in record["fields"].values() for r in seq]
                record["max_abs"] = max(r["max_abs"] for r in entries)
                record["max_relative_l2"] = max((r["relative_l2"] for r in entries if r["relative_l2"] is not None),
                                                default=None)
                if label != "csr":
                    paired = compare_fields(folder/"csr.vtu", out, steps)
                    record["max_abs_vs_csr"] = max(r["max_abs"] for seq in paired.values() for r in seq)
        results.append(trial)
        modes = modes[1:]+modes[:1]
        timing = ("wall_s", "linear_s", "nonlinear_s", "assembly_s", "device_pc_setup_s", "device_pc_s")
        med = report["median"] = {label: {key: statistics.median(r[label][key] for r in results)
                                        for key in timing} for label in arms}
        report["csr_over_sell"] = {label: {key: med["csr"][key]/med[label][key]
                                           for key in timing if med[label][key] > 0} for label in list(arms)[1:]}
        (work/"summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report["median"]))
    print(json.dumps(report["csr_over_sell"]))


if __name__ == "__main__":
    main()
