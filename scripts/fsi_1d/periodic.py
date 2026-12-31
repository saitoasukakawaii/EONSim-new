"""Periodic endpoint-linear WK3 initialization and cycle-boundary updates (SI)."""

import argparse
import json
from pathlib import Path

import numpy as np


def check(condition, message):
    if not condition:
        raise ValueError(message)


def dump(path, data):
    text = json.dumps(data, indent=2, allow_nan=False, default=lambda a: a.tolist())
    with Path(path).open("x", encoding="utf-8") as out:
        out.write(text + "\n")


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


class Ports:
    def __init__(self, case):
        f = case["fsi"]
        self.period = float(f["inlet"]["flow_rate"]["period"])
        self.dt = float(f["dt"])
        self.models = f["domains"]["rcr_outlets"]
        self.tags = [m["tag"] for m in self.models]
        check(self.tags and len(set(self.tags)) == len(self.tags), "Duplicate or empty port list")
        check(f.get("rcr_integration") == "endpoint_linear" and f["svfsi_time_integration"]
              and f["inlet"].get("ramp_time", 0) == 0
              and not any("distal_pressure_time" in m or m.get("moving_plane_axis", -1) >= 0
                          for m in self.models), "Expected fixed WK3 ports, no ramps, constant Pd")
        self.rp, self.rd, self.c, self.pd, self.pc = np.array([
            [m[k] for m in self.models] for k in ("proximal_resistance", "distal_resistance",
                                                  "compliance", "distal_pressure",
                                                  "initial_capacitor_pressure")], dtype=float)
        self.tau = self.rd * self.c
        check(np.isfinite([self.rp, self.rd, self.c, self.pd, self.pc, self.tau]).all()
              and np.min([self.rp, self.rd, self.c, self.tau]) > 0
              and np.isfinite([self.dt, self.period]).all() and self.period > self.dt > 0,
              "Invalid WK3 or clock")
        self.n = round(self.period / self.dt)
        check(abs(self.n*self.dt - self.period) < 1e-10*self.period, "Nonintegral cycle")
        self.b = -np.expm1(-self.period / self.tau)

    def signature(self):
        return dict(period_s=self.period, dt_s=self.dt, ports=self.models)

    def march(self, t, flow, start):
        """Return Pc at all knots. Include both endpoints, retain reversed flows."""
        t, q = np.asarray(t, float), np.asarray(flow, float)
        check(t.ndim == 1 and len(t) > 1 and q.shape == (len(t), len(self.tags))
              and np.isfinite(t).all() and np.isfinite(q).all() and np.all(np.diff(t) > 0)
              and abs(t[-1]-t[0]-self.period) <= 1e-10*self.period, "Expected one full cycle")
        z = np.diff(t)[:, None]/self.tau
        b = -np.expm1(-z)
        w = np.where(z < 1e-4, z*(.5 + z*(-1/6 + z*(1/24-z/120))), 1-b/z)
        forcing = self.rd*((b-w)*q[:-1] + w*q[1:])
        # Evolve excess over Pd to avoid cancellation in the fixed point.
        state = np.empty_like(q)
        state[0] = start - self.pd
        for j in range(len(b)):
            state[j+1] = state[j] - b[j]*state[j] + forcing[j]
        check(np.isfinite(state).all(), "Nonfinite WK3 trajectory")
        return state + self.pd

    def periodic(self, t, q):
        check(np.array_equal(q[0], q[-1]), "Periodic flow must close")
        pc = self.pd + (self.march(t, q, self.pd)[-1] - self.pd)/self.b
        end = self.march(t, q, pc)[-1]
        check(np.allclose(pc, end, atol=1e-7, rtol=1e-11), "Periodic pressure failed to close")
        return pc


def shifted_cycle(ports, times, flows, phase):
    """Rotate the piecewise linear knots exactly, retaining a knot at the cut."""
    t, q = np.asarray(times, float), np.asarray(flows, float)
    T = ports.period
    check(t.ndim == 1 and len(t) >= 3 and np.isfinite(phase) and np.isfinite(t).all()
          and t[0] >= 0 and np.all(np.diff(t) > 0) and abs(t[-1]-T) < T*1e-10
          and q.shape == (len(t), len(ports.tags)) and np.isfinite(q).all(),
          "Expected ordered 1D endpoints in (0,T] or [0,T]")
    if t[0] == 0:
        check(np.allclose(q[0], q[-1], rtol=1e-6, atol=1e-12), "Inconsistent 1D seam")
        t, q = t[1:], q[1:]
    check(t[0] > 0 and t[-2] < T, "Invalid seam")
    t = np.r_[0., t[:-1], T]
    q = np.vstack([q[-1], q])
    # Do not interpolate across a missing window or a truncated export.
    check(np.max(np.diff(t)) <= 1.51*np.median(np.diff(t)), "Gap in sampled cycle")
    s = phase % T
    q0 = np.array([np.interp(s, t, x) for x in q.T])
    x = (t[:-1] - s) % T
    ix = np.argsort(x)
    ix = ix[(x[ix] > 1e-12*T) & (x[ix] < T-1e-12*T)]
    return np.r_[0., x[ix], T], np.vstack([q0, q[ix], q0])


def seed(case, wave, columns, time_column, scale, phase):
    ports = Ports(case)
    check(len(columns) == len(set(columns)) == len(ports.tags) and scale > 0, "Port columns")
    q = np.column_stack([wave[c] for c in columns])*scale
    t, q = shifted_cycle(ports, wave[time_column], q, phase)
    pc = ports.periodic(t, q)
    for model, value in zip(ports.models, pc):
        model["initial_capacitor_pressure"] = float(value)
    return dict(tags=ports.tags, phase_s=phase, columns=columns, tau_s=ports.tau,
                old_Pc_Pa=ports.pc, Pc_Pa=pc, Q0_m3_s=q[0], P0_Pa=pc+ports.rp*q[0],
                closure_Pa=ports.march(t, q, pc)[-1]-pc)


def coupling(jac, residual, relaxation, limit):
    """Solve for a shift at T (not at 0). J maps initial Pc to final Pc."""
    n = len(residual)
    j = np.asarray(jac, float)
    check(j.shape == (n, n) and np.isfinite(j).all() and np.isfinite(residual).all()
          and 0 < relaxation <= 1 and np.isfinite(limit) and limit > 0, "Invalid cycle update")
    rho = float(max(abs(np.linalg.eigvals(j))))
    system = np.eye(n)-j
    check(rho < 1-1e-6 and np.linalg.cond(system) < 1e6, "Unreliable cycle response")
    raw = j @ np.linalg.solve(system, residual)
    check(np.isfinite(raw).all(), "Nonfinite cycle update")
    # A single trust factor preserves the coupled direction.
    factor = relaxation * min(1., limit/max(np.max(abs(raw))*relaxation, 1e-30))
    return raw*factor, dict(raw_end_shift_Pa=raw, spectral_radius=rho, factor=factor)


def diagnose(ports, history, start_pc, start_q):
    h = history
    n = ports.n
    check(len(h) == n and h["step"][-1] % n == 0 and h["step"][0] >= 1
          and np.all(np.diff(h["step"]) == 1)
          and np.allclose(h["time"], h["step"]*ports.dt, rtol=0, atol=1e-9)
          and np.allclose(h["accepted_dt"], ports.dt, atol=1e-12, rtol=0),
          "Need a complete, phase-aligned, fixed-step history")
    def values(key):
        v = np.column_stack([h[f"{key}_{i}"] for i in ports.tags])
        check(np.isfinite(v).all(), "Nonfinite " + key)
        return v
    check(np.all(values("rcr_tag") == ports.tags), "Mismatched tags")
    pc = values("endpoint_capacitor_pressure")
    q = values("endpoint_rcr_flow")
    pb = values("endpoint_rcr_pressure")
    check(np.allclose(pb, pc + ports.rp*q, rtol=1e-9, atol=1e-5), "WK3 port identity")
    t = np.arange(n+1)*ports.dt
    replay = ports.march(t, np.vstack([start_q, q]), start_pc)
    err = np.max(abs(replay[1:] - pc), axis=0)
    check(max(err) < 1e-3, f"Stale state or incompatible WK3 replay (Pa): {err}")
    periodic_q = np.vstack([q[-1], q])
    target = ports.periodic(t, periodic_q)
    target_pc = ports.march(t, periodic_q, target)[1:]
    return dict(step=int(h["step"][-1]), time_s=float(h["time"][-1]), tags=ports.tags,
                start_Pc_Pa=start_pc, end_Pc_Pa=pc[-1], end_Q_m3_s=q[-1], end_P_Pa=pb[-1],
                replay_error_Pa=err, drift_Pa=pc[-1]-start_pc, fixed_Pc_Pa=target,
                fixed_end_shift_Pa=target-pc[-1], fixed_mean_shift_Pa=(target_pc-pc).mean(0))


def update(ports, diagnostic, response, relaxation, limit, path):
    check(response["signature"] == ports.signature(), "Stale response matrix")
    shift, info = coupling(response["J"], diagnostic["drift_Pa"], relaxation, limit)
    new = diagnostic["end_Pc_Pa"] + shift
    diagnostic.update(info, applied_Pa=shift, next_Pc_Pa=new, limit_Pa=limit)
    rows = zip(ports.tags, diagnostic["end_Pc_Pa"], diagnostic["end_P_Pa"], shift)
    with Path(path).open("x", encoding="ascii") as f:
        print("EON_WK3_1", diagnostic["step"], diagnostic["time_s"], len(ports.tags), limit, file=f)
        for tag, pc, pb, dx in rows:
            print(tag, float(pc), float(pb), float(dx), file=f)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    start = sub.add_parser("seed")
    start.add_argument("case", type=Path)
    start.add_argument("wave", type=Path)
    start.add_argument("output", type=Path)
    start.add_argument("--columns", nargs="+", required=True, help="In case RCR order")
    start.add_argument("--scale", type=float, default=1., help="Convert flows to m3/s")
    start.add_argument("--time-column", default="time_s")
    start.add_argument("--phase", type=float, default=0.)
    step = sub.add_parser("cycle")
    step.add_argument("case", type=Path)
    step.add_argument("history", type=Path)
    step.add_argument("start", type=Path, help="Seed report or previous cycle report")
    step.add_argument("--response", type=Path)
    step.add_argument("--update", type=Path)
    step.add_argument("--relax", type=float, default=0.8)
    step.add_argument("--limit-pa", type=float, default=133.322)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    case = load(args.case)
    if args.action == "seed":
        w = np.genfromtxt(args.wave, delimiter=",", names=True, encoding="utf-8-sig")
        report = seed(case, w, args.columns, args.time_column, args.scale, args.phase)
        dump(args.output, case)
    else:
        ports = Ports(case)
        h = np.atleast_1d(np.genfromtxt(args.history, delimiter=",", names=True))
        prev = load(args.start)
        check(prev["tags"] == ports.tags and h["step"][0] == prev.get("step", 0)+1,
              "Wrong start state")
        p = prev.get("next_Pc_Pa", prev.get("end_Pc_Pa", prev.get("Pc_Pa")))
        q = prev.get("end_Q_m3_s", prev.get("Q0_m3_s"))
        report = diagnose(ports, h, np.array(p), np.array(q))
        check(bool(args.response) == bool(args.update), "Supply both response and update or neither")
        if args.update:
            update(ports, report, load(args.response), args.relax, args.limit_pa, args.update)
    dump(args.report, report)


if __name__ == "__main__":
    main()
