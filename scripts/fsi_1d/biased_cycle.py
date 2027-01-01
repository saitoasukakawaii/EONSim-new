"""First-cycle anchored 1D predictor for fixed WK3 ports. All internal units are SI."""
import argparse
import hashlib
import os
from contextlib import contextmanager
from pathlib import Path
import subprocess

import numpy as np
import yaml

from .periodic import Ports, check, diagnose, dump, load

MM = 133.322


def solve_fixed_point(mapping, x0, x1, *, tol_pa=.01 * MM, maximum=100,
                      relaxation=.8, limit_pa=MM):
    """D is frozen. Stop on the undamped residual at the reported state."""
    x0, x1 = np.asarray(x0, float), np.asarray(x1, float)
    check(x0.ndim == 1 and x0.shape == x1.shape and x0.size > 0 and
          np.isfinite([x0, x1]).all(), "Invalid cycle endpoints")
    check(np.isfinite([tol_pa, relaxation, limit_pa]).all() and tol_pa > 0 and
          maximum >= 1 and 0 < relaxation <= 1 and limit_pa > 0, "Invalid iteration controls")

    def predict(x):
        value = np.asarray(mapping(x.copy()), float)
        check(value.shape == x.shape and np.isfinite(value).all(), "Invalid 1D response")
        return value

    ref = predict(x0)
    bias = x1 - ref
    history = []
    x = x1.copy()  # G(x0) is x1 by construction, not a successful forecast.
    for k in range(1, maximum + 1):
        step = predict(x) + bias - x
        residual = float(np.max(np.abs(step)))
        history.append(dict(iteration=k, state_Pa=x.copy(), residual_Pa=step, norm_Pa=residual))
        if residual < tol_pa:
            raw = x - x1
            scale = min(relaxation, limit_pa / max(1e-30, float(np.max(np.abs(raw)))))
            return dict(reference_end_Pa=ref, bias_Pa=bias, fixed_Pa=x, raw_end_shift_Pa=raw,
                        suggested_end_shift_Pa=scale * raw, factor=scale, tol_Pa=tol_pa,
                        limit_Pa=limit_pa, relaxation=relaxation, iterations=history)
        x = x + step
    raise RuntimeError(f"Unclosed biased map after {maximum} iterations ({residual:g} Pa)")


def prepare(path, spec, case, p, names):
    """Only change the startup guess and phase. Keep the fitted model intact."""
    net = spec["network"]
    vessels = {a["label"]: a for a in net}
    check(len(vessels) == len(net) and len(set(names)) == len(names) == len(p.tags)
          and set(names) == {a["label"] for a in net if a.get("outletType") == "wk3"},
          "Mismatched outlet labels")
    solver = spec["solver"]
    check(abs(solver["Period"] - p.period) < 1e-10 and solver["nsteps"] % p.n == 0,
          "Incompatible 1D clock")
    samples = np.asarray(case["fsi"]["inlet"]["flow_rate"]["samples"], float)
    check(samples.shape == (p.n + 1, 2) and np.isfinite(samples).all() and
          np.allclose(samples[:, 0], np.arange(p.n + 1)*p.dt, atol=1e-10, rtol=0) and
          abs(samples[0, 1] - samples[-1, 1]) < 1e-12, "Invalid inlet table")
    inlet, = [a for a in net if "inlet" in a]
    check(inlet["inlet"] == "Q", "Expected one flow inlet")
    inlet["inlet file"] = "phase-flow.dat"
    for a in net:
        a["Pinit"] = float(p.pc.mean())
    for i, label in enumerate(names):
        a = vessels[label]
        check(np.allclose([a[k] for k in ("R1", "R2", "Cc", "Pout")],
                          [p.rp[i], p.rd[i], p.c[i], p.pd[i]], rtol=1e-9, atol=0),
              "RCR differs at " + label)
        a["PcInit"] = float(p.pc[i])
    solver["OMP_NUM_THREADS"] = 1
    np.savetxt(path/"phase-flow.dat", samples, fmt="%.17g")
    (path/"model.yaml").write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")
    return samples[1:, 1]


@contextmanager
def one_d(executable, path, p, names, *, cells=0):
    """One persistent CPU process owns a read-only periodic A/Q snapshot."""
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
    args = [str(executable.resolve(strict=True)), "model.yaml", str(p.n), *names]
    with (path/"worker.log").open("x") as log, subprocess.Popen(
            args, cwd=path, env=env, text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=log) as process:
        def read(key, count):
            while True:
                line = process.stdout.readline()
                if not line:
                    raise RuntimeError(f"1D worker stopped before {key}, see {path}/worker.log")
                if line.startswith(key + " "):
                    a = np.array(line.split()[1:], dtype=float)
                    check(len(a) == count and np.isfinite(a).all(), "Invalid " + key)
                    return a
                log.write(line)

        def shoot(x, trace=False):
            check(np.shape(x) == p.pc.shape and np.isfinite(x).all(), "Invalid input Pc")
            print(int(trace), *(float(u) for u in x), file=process.stdin, flush=True)
            n = len(names)
            values = read("MAP", n * (1 + p.n * int(trace)))
            return values[:n], values[n:].reshape((-1, n))

        def state(x=None, *, phases=0):
            """Read warm cells or advance prescribed (Pc, A, Q) by one period."""
            n = len(names)
            if phases:
                check(isinstance(phases, int) and phases > 0 and p.n % phases == 0 and
                      x is not None and x.shape == (n+2*cells,) and np.isfinite(x).all(),
                      "Invalid checkpoint phases")
                print(4, phases, *(float(u) for u in x), file=process.stdin, flush=True)
                values = np.stack([read("CELLS", n+4*cells) for _ in range(2*phases)])
                table = values[:, n:].reshape(phases, 2, cells, 4)
                check(np.min(table[..., 0]) > 0, "Invalid phase area")
                return values[1::2, :n], table[..., :3].copy()
            if x is None:
                print(2, file=process.stdin, flush=True)
            else:
                check(x.shape == (n+2*cells,) and np.isfinite(x).all(), "Invalid state")
                print(3, *(float(u) for u in x), file=process.stdin, flush=True)
            v = read("CELLS", n+4*cells)
            a = v[n:].reshape(cells, 4)
            check(np.min(a[:, 0]) > 0, "Nonpositive section")
            return np.r_[v[:n], a[:, :2].ravel()], a[:, 2:].copy()

        try:
            data = read("WARM", 4 + len(names))
            warm = dict(cycles=int(data[0]), drift_Pa=data[1], max_relative_dA=data[2],
                        max_dQ_m3_s=data[3], end_Pc_Pa=data[4:])
            print("Warm", warm, flush=True)
            yield state if cells else shoot, warm
            process.stdin.close()
            check(process.wait(timeout=30) == 0, "1D worker failed")
        finally:
            if process.poll() is None:
                process.terminate()


def history(path):
    return np.atleast_1d(np.genfromtxt(path, names=True, delimiter=","))


def flow(p, h):
    return np.column_stack([h[f"endpoint_rcr_flow_{i}"] for i in p.tags])


def anchor_forecast(p, shoot, x, bias, ref_flow, h1):
    """Pc uses G directly. For Q use the change relative to the reference 1D shot."""
    end, q = shoot(x, True)
    return end + bias, flow(p, h1) + (q - ref_flow)


def predict(directory, executable, out, *, maximum=100, relaxation=.8, limit_pa=MM,
            tol_mmhg=.01):
    files = [directory/s for s in ("case.json", "network.yaml", "seed.json",
                                   "results/field.csv")]
    case, seed = load(files[0]), load(files[2])
    old = None
    if (directory/"after1.json").exists():
        files.append(directory/"after1.json")
        old = load(files[-1])
    p = Ports(case)
    names = seed["columns"]
    check(seed["tags"] == p.tags and
          np.allclose(seed["Pc_Pa"], p.pc, atol=1e-7, rtol=0), "Invalid first-cycle seed")
    out.mkdir(parents=True, exist_ok=False)
    inlet = prepare(out, yaml.safe_load(files[1].read_text()), case, p, names)
    h1 = history(files[3])
    diagnostic = diagnose(p, h1, p.pc, seed["Q0_m3_s"])
    x1 = diagnostic["end_Pc_Pa"]
    check(diagnostic["step"] == p.n and
          np.allclose(inlet, h1["endpoint_inlet_flow"], atol=1e-12, rtol=0),
          "Not the matching C1")
    applied = np.zeros_like(x1)
    if old is not None:
        check(old["tags"] == p.tags and old["step"] == p.n and
              np.allclose(old["end_Pc_Pa"], x1, atol=1e-6, rtol=0), "Stale C1 report")
        applied = np.asarray(old["applied_Pa"], float)
        check(applied.shape == x1.shape and np.isfinite(applied).all() and
              np.allclose(old["next_Pc_Pa"], x1+applied, atol=1e-6, rtol=0),
              "Inconsistent historical update")
    with one_d(executable, out, p, names) as (shoot, warm):
        ref, refq = shoot(p.pc, True)
        solution = solve_fixed_point(lambda x: shoot(x)[0], p.pc, x1, maximum=maximum,
                                     relaxation=relaxation, limit_pa=limit_pa, tol_pa=tol_mmhg*MM)
        # Reproduce the original restart intervention, not the proposed update.
        x = x1 + applied
        forecasts, waves = [], []
        for j in (2, 3):
            y, q = anchor_forecast(p, shoot, x, solution["bias_Pa"], refq, h1)
            forecasts.append(dict(cycle=j, start_Pc_Pa=x, end_Pc_Pa=y))
            waves.append(q)
            x = y
        again, againq = shoot(p.pc, True)
        check(np.max(abs(ref-again)) < 1e-6 and np.max(abs(refq-againq)) < 1e-13 and
              np.max(abs(solution["reference_end_Pa"]-ref)) < 1e-6, "1D reset not repeatable")
    # Diagnostic only. No automatically consumable restart file in offline mode.
    np.savez(out/"forecast.npz", q_m3_s=np.stack(waves), reference_q_m3_s=refq)
    report = dict(signature=p.signature(), labels=names, input_sha256={
        str(f.relative_to(directory)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files},
        executable_sha256=hashlib.sha256(executable.read_bytes()).hexdigest(), warm=warm,
        ref_repeat_max_Pa=float(np.max(abs(ref-again))), C1=diagnostic,
        historical_shift_Pa=applied, prediction=forecasts, **solution)
    dump(out/"prediction.json", report)
    print("Closed", len(solution["iterations"]), "steps. Suggested change (mmHg)",
          solution["suggested_end_shift_Pa"]/MM, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("directory", "executable", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--maximum", type=int, default=100)
    parser.add_argument("--relaxation", type=float, default=.8)
    parser.add_argument("--limit-pa", type=float, default=MM)
    parser.add_argument("--tol-mmhg", type=float, default=.01)
    predict(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
