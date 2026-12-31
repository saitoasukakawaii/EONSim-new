"""Check complete quadratic-rcr histories and compare successive inlet cycles."""
import argparse
import math
from pathlib import Path


def history(lines):
    steps = []
    for line in lines:
        if not line.startswith(("time=", "control=")):
            continue
        data = {k: float(v) for k, v in (pair.split("=") for pair in line.split())}
        if not all(map(math.isfinite, data.values())):
            raise ValueError("Nonfinite diagnostic")
        if "time" in data:
            prev = steps[-1]["time"] if steps else 0.
            if data["step_size"] <= 0 or not math.isclose(
                    data["time"] - prev, data["step_size"], rel_tol=1e-10, abs_tol=1e-14):
                raise ValueError("Missing step or concatenated runs")
            data["d"] = []
            steps.append(data)
        else:
            if not steps or data["control"] != len(steps[-1]["d"]):
                raise ValueError("Missing or duplicated control")
            steps[-1]["d"].append(data["displacement"])
    if not steps or any(len(s["d"]) != 48 for s in steps):
        raise ValueError("Expected all 48 wall displacements at every time")
    return steps


def cycles(steps):
    period = .32  # prescribed by quadratic-rcr
    n = next((i+1 for i, s in enumerate(steps)
              if math.isclose(s["time"], period, rel_tol=1e-11)), None)
    if not n or len(steps) % n:
        raise ValueError("Supply a whole number of 0.32 s cycles")
    for i, s in enumerate(steps):
        if not math.isclose(s["step_size"], steps[i % n]["step_size"], rel_tol=1e-11):
            raise ValueError("Cycle comparisons require repeated time grids")
    yield "cycle,q_min,q_max,p_min,p_max,max_abs_d,delta_q,delta_p,delta_d,max_div_l2,max_power_residual"
    prev = None
    for i in range(0, len(steps), n):
        window = steps[i:i+n]
        flow = [s["outlet_flow"] for s in window]
        pressure = [s["outlet_pressure"] for s in window]
        disp = [x for s in window for x in s["d"]]
        wave = (flow, pressure, disp)
        # Absolute changes at matched phases. Do not normalize by a
        # near-zero flow or infer periodicity from just the last sample.
        changes = [""]*3 if prev is None else [
            max(abs(x-y) for x, y in zip(a, b)) for a, b in zip(wave, prev)]
        values = [i//n+1, min(flow), max(flow), min(pressure), max(pressure),
                  max(map(abs, disp)), *changes, max(s["divergence_l2"] for s in window),
                  max(abs(s["energy_residual"]) for s in window)]
        yield ",".join(str(x) if isinstance(x, str) else f"{x:.10g}" for x in values)
        prev = wave


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path, help="rank-zero quadratic-rcr stdout")
    args = parser.parse_args()
    try:
        with args.log.open(encoding="utf-8") as stream:
            print("\n".join(cycles(history(stream))))
    except (KeyError, ValueError, OSError) as error:
        parser.error(str(error))
