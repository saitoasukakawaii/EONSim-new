"""Build dPc(T)/dPc(0) with the supported EONCardio1D network, in SI."""

import argparse
import copy
import subprocess
from pathlib import Path

import numpy as np
import yaml

from .periodic import Ports, check, dump, load


def response(case, spec, labels, solver, work, amplitude):
    ports = Ports(case)
    tags = ports.tags
    n = len(tags)
    check(len(set(labels)) == len(labels) == n and np.isfinite(amplitude) and amplitude > 0,
          "Expected different terminal segment labels and a positive perturbation")
    network = {v["label"]: v for v in spec["network"]}
    check(len(network) == len(spec["network"]) and
          {k for k, v in network.items() if v.get("outletType") == "wk3"} == set(labels),
          "Unmapped or duplicate 1D outlets")
    check(all(Path(k).name == k for k in labels), "Invalid vessel label")
    cfg = spec["solver"]
    check(abs(cfg["Period"]-ports.period) <= 1e-10, "Period mismatch")
    inlet = [v for v in network.values() if "inlet" in v]
    check(len(inlet) == 1 and inlet[0]["inlet"] == "Q", "Expected one prescribed inflow")
    qin = np.asarray(case["fsi"]["inlet"]["flow_rate"]["samples"], float)
    check(np.isfinite(qin).all() and qin[0, 0] == 0 and abs(qin[-1, 0]-ports.period) < 1e-10
          and np.all(np.diff(qin[:, 0]) > 0) and qin[0, 1] == qin[-1, 1], "Inlet waveform")
    inlet[0]["inlet file"] = "inlet_Q.dat"
    spec.update(outputDir="out", write_results=["Qface", "Pface"])
    cfg.update(cycles=1, outputCycles=0, output_cycle_end=True, output_precision="roundtrip",
               OMP_NUM_THREADS=1)
    # Same initial tube law state in both runs. Only Pc is perturbed.
    pinit = float((ports.pc + ports.rp * qin[0, 1]/n).mean())
    for v in network.values():
        v["Pinit"] = pinit
    for i, name in enumerate(labels):
        v = network[name]
        check(np.allclose([v["R1"], v["R2"], v["Cc"], v.get("Pout", 0.)],
                          [ports.rp[i], ports.rd[i], ports.c[i], ports.pd[i]], rtol=1e-9, atol=0.),
              "Different WK3 coefficients on " + name)
    work.mkdir()
    exe = solver.resolve(strict=True)

    def shot(name, offset):
        data = copy.deepcopy(spec)
        trial = {v["label"]: v for v in data["network"]}
        for k, p in zip(labels, ports.pc+offset):
            trial[k]["PcInit"] = float(p)
        folder = work/name
        folder.mkdir()
        np.savetxt(folder/"inlet_Q.dat", qin, fmt="%.17g")
        (folder/"case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        with (folder/"run.log").open("w") as log:
            subprocess.run([str(exe), "-i", "case.yaml"], cwd=folder, stdout=log,
                           stderr=subprocess.STDOUT, check=True, timeout=600)
        log = (folder/"run.log").read_text()
        check("program ok!" in log and "reach max" not in log, "1D failure in " + name)
        end = []
        for i, k in enumerate(labels):
            p, q = [np.loadtxt(folder/"out"/f"{k}_{field}face.dat", ndmin=2)[-1]
                    for field in ("P", "Q")]
            check(abs(p[0]-ports.period) < 1e-9 and abs(p[1]-trial[k]["L"]) < 1e-9
                  and np.array_equal(p[:2], q[:2]), "Bad 1D outlet or phase")
            end.append(p[2]-ports.rp[i]*q[2])
        return np.array(end)

    def central(h, prefix):
        result = []
        for i, unit in enumerate(np.eye(n)):
            pos, neg = [shot(f"{prefix}-{tags[i]}-{s}", sign*h*unit)
                        for s, sign in (("plus", 1), ("minus", -1))]
            result.append((pos-neg)/(2*h))
        return np.column_stack(result)

    full = central(amplitude, "full")
    j = central(amplitude/2, "half")
    error = float(np.linalg.norm(full-j)/max(np.linalg.norm(j), 1e-12))
    check(error < .05, f"1D response changed by {error:.2%} when halving the perturbation")
    return dict(signature=ports.signature(), labels=labels, J=j, J_full=full, init_Pa=pinit,
                relative_fd_error=error, perturbation_Pa=amplitude, evaluations=4*n)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "network", "solver", "work"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--labels", nargs="+", required=True)
    parser.add_argument("--amplitude-pa", type=float, default=66.661)
    args = parser.parse_args()
    spec = yaml.safe_load(args.network.read_text(encoding="utf-8"))
    result = response(load(args.case), spec, args.labels, args.solver, args.work, args.amplitude_pa)
    dump(args.work/"response.json", result)


if __name__ == "__main__":
    main()
