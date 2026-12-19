"""Run a fixed local C++ M94 diagnostic on the B80 pure wall support."""
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from fsi_weak_row import TOOLS, dec, module, read, replay, require, sha256


def main(exe, settings, bundle, capture):
    paths = dict(exe=exe, settings=settings, bundle=bundle, capture=capture)
    hashes = {k: sha256(v) for k, v in paths.items()}
    weak = module(Path(__file__).resolve().parents[2]/TOOLS/"fsi-qual-01/weak-form/verify.py",
                  "qual01_weak")
    spec = read(settings)
    p = weak.weak.Physics(**spec["physics"])
    protocol = weak.Protocol(**spec["protocol"])
    state, rhs, _, _ = weak.read_capture(capture)
    data, _ = weak.bundle(bundle, len(state), spec["expected_counts"])
    reference = replay(data, state, rhs, p, protocol, 93410)
    require((reference["node"], reference["slot"], reference["cells"]) == (38754, 8, 8),
            "unexpected support")
    stream = [p.dt, p.alpha_f, p.alpha_m, p.gamma, p.wall_beta_over_gamma,
              p.solid_young, p.solid_poisson, p.solid_density]
    for cell, local in zip(*np.where(data["solid_tets"] == 38754)):
        nodes = data["solid_tets"][cell]
        stream.append(int(3*local+1))
        for values in (data["xyz"][nodes], data["solid_displacement"][nodes],
                       data["previous"][nodes, 7:10], data["solid_acceleration"][nodes]):
            stream.extend(values.ravel().tolist())
        stream.extend(float(state[i]) if i >= 0 else 0.
                      for i in data["free_row"][nodes, 7:10].ravel())
    output = subprocess.run([str(exe.resolve())], input=" ".join(map(str, stream)),
                            text=True, capture_output=True, timeout=60)
    require(output.returncode == 0, f"kernel error {output.returncode}: {output.stderr[:150]}")
    rows = [list(map(float, line.split())) for line in output.stdout.splitlines()]
    require(len(rows) == 16 and all(len(r) == 4 and all(map(math.isfinite, r)) and r[3] > 0
                                    for r in rows), "invalid kernel report")
    report = dict(scope="diagnostic_only", sha256=hashes, historical=reference)
    with localcontext() as ctx:
        ctx.prec = 60
        exact = Decimal(reference["inertia"])+Decimal(reference["m94"])
        for index, name in enumerate(("original", "relative")):
            values = rows[index::2]
            total = sum(dec(r[0]) for r in values)
            report[name] = dict(kernel_minus_reference=str(total-exact),
                                residual_toggle_max=max(r[1] for r in values),
                                action_max_abs=max(r[2] for r in values),
                                action_max_scaled=max(r[2]/r[3] for r in values))
    require(all(sha256(v) == hashes[k] for k, v in paths.items()), "changed input")
    print(json.dumps(report, allow_nan=False))
    return int(reference["exceeds"])


if __name__ == "__main__":
    raise SystemExit(main(*map(Path, sys.argv[1:])))
