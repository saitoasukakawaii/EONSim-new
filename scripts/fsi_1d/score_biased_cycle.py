"""Evaluate frozen first-cycle forecasts against existing C2 and C3 histories."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np

from .biased_cycle import MM, flow, history
from .convergence import read_cycle
from .periodic import Ports, check, load


def observe(directory, forecast):
    """Strictly separate from prediction. Never pass held-out endpoints back to G."""
    report = load(forecast/"prediction.json")
    for name, expected in report["input_sha256"].items():
        check(hashlib.sha256((directory/name).read_bytes()).hexdigest() == expected,
              "Mismatch against first-cycle inputs: " + name)
    p = Ports(load(directory/"case.json"))
    check(report["signature"] == p.signature(), "Different WK3 or timestep")
    h1 = history(directory/"results/field.csv")
    q1 = flow(p, h1)
    with np.load(forecast/"forecast.npz") as f:
        qhat = f["q_m3_s"]
    check(qhat.shape == (2, p.n, len(p.tags)) and np.isfinite(qhat).all(),
          "Invalid forecast shape")
    x1 = np.array(report["C1"]["end_Pc_Pa"])
    x = x1 + report["historical_shift_Pa"]
    start_q = q1[-1]
    times = np.arange(p.n+1)*p.dt
    results = []
    baseline_pc = pred_pc = actual_pc = x.copy()
    pred_q0 = start_q
    for i, wave in enumerate(qhat):
        cycle = i+2
        path = directory/"results"/f"field_restart{(cycle-1)*p.n}.csv"
        st, _, q, inlet = read_cycle(p, path, cycle, actual_pc, start_q)
        check(np.allclose(inlet, h1["endpoint_inlet_flow"], atol=1e-12, rtol=0),
              "Inlet changed")
        h = history(path)
        pb = np.column_stack([h[f"endpoint_rcr_pressure_{tag}"] for tag in p.tags])
        shot = report["prediction"][i]
        check(shot["cycle"] == cycle and np.allclose(shot["start_Pc_Pa"], pred_pc,
              atol=1e-7, rtol=0), "Invalid forecast handoff")
        end = np.asarray(shot["end_Pc_Pa"])
        # Independent flow-based reconstruction. Keep its small discrepancy with
        # the endpoint map visible rather than rescaling to force agreement.
        replay = p.march(times, np.vstack([pred_q0, wave]), pred_pc)[1:]
        pb_hat = replay + wave*p.rp
        constant = p.march(times, np.vstack([q1[-1], q1]), baseline_pc)[1:]
        baseline_pc = constant[-1]
        truth = st["end_Pc_Pa"]
        q = q.T

        def relative(y, ref):
            scale = np.linalg.norm(ref, axis=0)
            check(np.min(scale) > 0, "Zero norm")
            return 100*np.linalg.norm(y-ref, axis=0)/scale

        def share(q):
            check(q.sum() > 0, "Nonpositive net flow")
            return 100*q.sum(axis=0)/q.sum()

        data = dict(Pc_pred=end/MM, Pc_true=truth/MM, Pc_err=(end-truth)/MM,
                    Pc_repeat_end_err=(x1-truth)/MM, Pc_repeat_Q_err=(baseline_pc-truth)/MM,
                    Pc_replay_minus_map=(replay[-1]-end)/MM,
                    Q_pred_mLs=wave.mean(0)*1e6, Q_true_mLs=q.mean(0)*1e6,
                    share_pred_pct=share(wave), share_true_pct=share(q),
                    Q_rel_pct=relative(wave, q), Q_repeat_rel_pct=relative(q1, q),
                    Pb_mean_pred=pb_hat.mean(0)/MM, Pb_mean_true=pb.mean(0)/MM,
                    Pb_rel_pct=relative(pb_hat, pb),
                    Pb_repeat_Q_rel_pct=relative(constant+q1*p.rp, pb),
                    fixed_minus_observed=(report["fixed_Pa"]-truth)/MM)
        for k, tag in enumerate(p.tags):
            results.append(dict(cycle=cycle, label=report["labels"][k], tag=tag,
                                **{field: values[k] for field, values in data.items()}))
        actual_pc, start_q = truth, q[-1]
        pred_pc, pred_q0 = end, wave[-1]
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("forecast", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = observe(args.directory, args.forecast)
    with args.output.open("x", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
