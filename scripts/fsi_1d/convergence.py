"""Compare adjacent, aligned EONSim cycles using accepted endpoint data."""

import argparse
from pathlib import Path

import numpy as np

from .periodic import Ports, check, diagnose, dump, load


def read_cycle(ports, path, index, start_pc, start_q):
    """A history can contain several complete cycles. Index starts at one."""
    def read(file):
        data = np.atleast_1d(np.genfromtxt(file, delimiter=",", names=True))
        return data[(data["step"] > (index-1)*ports.n) & (data["step"] <= index*ports.n)]

    h = read(path)
    f = read(path.with_name(path.stem+"_pressure_faces.csv"))
    report = diagnose(ports, h, start_pc, start_q)
    check(len(f) == len(ports.tags)*ports.n, "Missing or unexpected pressure faces")
    faces = [f[f["tag"] == k] for k in ports.tags]
    for k, rows in zip(ports.tags, faces):
        check(np.array_equal(rows["step"], h["step"]) and np.array_equal(rows["time"], h["time"])
              and np.allclose(rows["endpoint_outward_flow"], h[f"endpoint_rcr_flow_{k}"],
                              rtol=1e-8, atol=1e-12), "Mismatched face flow, step or time")
    p = np.stack([rows["endpoint_mean_pressure"] for rows in faces])
    q = np.stack([rows["endpoint_outward_flow"] for rows in faces])
    inlet = h["endpoint_inlet_flow"]
    wall = h["endpoint_wall_flux"]
    err = np.max(abs(inlet-wall-q.sum(axis=0)))
    check(np.isfinite(p).all() and np.isfinite(err) and q.sum() > 0, "Unusable endpoint history")
    min_j = np.array([np.min(h[k]) for k in ("endpoint_min_fluid_j", "endpoint_min_solid_j")])
    check(np.all(min_j > 0), "Invalid mesh")
    report.update(max_imbalance_m3_s=float(err), min_j=min_j, mean_P_Pa=p.mean(1),
                  mean_Q_m3_s=q.mean(1), net_percent=q.sum(1)/q.sum()*100,
                  newton_iterations=int(h["snes_iterations"].sum()))
    return report, p, q, inlet


def compare(first, second, thresholds=(1., 2., .2, .5*133.322)):
    """Pressure and flow L2 %, signed net share change in pp, fixed-Q mean error in Pa."""
    prev, p0, q0, i0 = first
    curr, p1, q1, i1 = second
    check(curr["step"]-prev["step"] == len(i1) and prev["tags"] == curr["tags"]
          and np.allclose(i0, i1, rtol=1e-9, atol=1e-13), "Different phases or inlet")
    def relative(a, b):
        scale = np.linalg.norm(b, axis=1)
        check(np.all(scale > 0), "Undefined relative error")
        return 100*np.linalg.norm(b-a, axis=1)/scale
    p, q = relative(p0, p1), relative(q0, q1)
    split = curr["net_percent"]-prev["net_percent"]
    shift = curr["fixed_mean_shift_Pa"]
    limits = np.array(thresholds, float)
    check(limits.shape == (4,) and np.all(np.isfinite(limits)) and min(limits) > 0, "Thresholds")
    ratios = np.abs([p, q, split, shift])/limits[:, None]
    return dict(tags=curr["tags"], end_step=curr["step"], pressure_pct=p, flow_pct=q,
                share_pp=split, fixed_mean_shift_Pa=shift, peak_diff_Pa=np.max(abs(p1-p0), axis=1),
                peak_diff_m3_s=np.max(abs(q1-q0), axis=1), limits=limits,
                max_relative_to_limit=ratios.max(axis=1), passed=bool(np.all(ratios < 1)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("seed", type=Path, help="Seed report with Pc_Pa, Q0_m3_s, tags")
    parser.add_argument("histories", nargs="+", type=Path, help="One path per cycle, repeat if needed")
    parser.add_argument("--applied", type=Path, nargs="*", default=[],
                        help="Reports for corrections actually applied before subsequent cycles")
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    ports, start = Ports(load(args.case)), load(args.seed)
    pc, q = np.array(start["Pc_Pa"]), np.array(start["Q0_m3_s"])
    check(start["tags"] == ports.tags and np.allclose(pc, ports.pc, rtol=0, atol=1e-6),
          "Incompatible seed")
    changes = [load(file) for file in args.applied]
    applied = {d["step"]: d for d in changes}
    check(len(applied) == len(changes) and
          set(applied).issubset(range(ports.n, len(args.histories)*ports.n, ports.n)),
          "Missing adjacent cycle or duplicate correction")
    reports, pairs, previous = [], [], None
    for i, path in enumerate(args.histories, 1):
        this = read_cycle(ports, path, i, pc, q)
        if previous is not None:
            pairs.append(compare(previous, this))
        previous = this
        d = this[0]
        reports.append(d)
        pc, q = d["end_Pc_Pa"], d["end_Q_m3_s"]
        if i*ports.n in applied:
            change = applied[i*ports.n]
            check(change["tags"] == ports.tags and
                  np.allclose(change["end_Pc_Pa"], pc, atol=1e-5, rtol=0), "Incorrect update")
            pc = pc+np.asarray(change["applied_Pa"])
    dump(args.report, dict(cycles=reports, pairs=pairs,
                           first_pass=next((i for i, d in enumerate(pairs, 2) if d["passed"]), None)))


if __name__ == "__main__":
    main()
