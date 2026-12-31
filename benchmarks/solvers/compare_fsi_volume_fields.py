#!/usr/bin/env python3
"""Compare two endpoint fields from benchmark_fsi_volumes on identical partitions.

Use the run directories, for example study/run-1/legacy and study/run-1/tet.
Count a physical node once per domain, even when its owner has no local cell
in that domain. Norms are discrete nodal norms without volume weighting.
"""
import argparse
from collections import Counter
import math
from pathlib import Path
import sys

from benchmark_fsi_volumes import ROOT, read, require, write
sys.path.insert(0, str(ROOT/"tests"))
from verify_sampled_output import decode


def identity(run):
    study = read(run.parent.parent/"results.json")
    index = int(run.parent.name.removeprefix("run-"))
    require([index, run.name] in study["order"], "Require a completed timed run")
    mesh = "tet" if run.name == "legacy" else run.name
    geo = study["meshes"][mesh]
    return study["case"], study["metadata"]["ranks"], geo


def compare(left, right):
    case, ranks, mesh = identity(left)
    other, size, geo = identity(right)
    require(case == other and ranks == size and mesh["input_sha256"] == geo["input_sha256"],
            "Different physical case, partition, or mesh")
    report = {}
    for domain, suffix in (("fluid", ""), ("solid", "_solid")):
        seen = set()
        types = Counter()
        sums = {}
        cells = 0
        for rank in range(ranks):
            stem = "tube"+suffix+(f"_rank{rank}" if ranks > 1 else "")+".vtu"
            n, count, a = decode(left/stem)
            m, total, b = decode(right/stem)
            require((n, count) == (m, total) and a.keys() == b.keys(), f"Output schema changed in {stem}")
            cells += count
            types.update(a["types"])
            skip = {"types", "connectivity", "offsets", "mesh_element_id", "physical_tag",
                    "mesh_node_id", "algebra_node_id", "owner"}
            for key in skip:
                require(a[key] == b[key], f"{stem} changed {key}")
            if not count:
                continue
            indices = []
            for i in sorted(set(a["connectivity"])):
                node = a["mesh_node_id"][i]
                if node not in seen:
                    indices.append(i)
                    seen.add(node)
            for name in sorted(a.keys()-skip):
                x, y = a[name], b[name]
                require(n and len(x) == len(y) and len(x) in (n, 3*n), f"Unsupported field {name}")
                width = len(x)//n
                data = sums.setdefault(name, [0., 0., 0., 0.])
                for i in indices:
                    for k in range(i*width, (i+1)*width):
                        d = x[k]-y[k]
                        if not math.isfinite(d):
                            raise ValueError(f"Nonfinite {name} at node {i}")
                        data[0] = max(data[0], abs(d))
                        data[1] = max(data[1], abs(x[k]))
                        data[2] += d*d
                        data[3] += x[k]*x[k]
        require(len(seen) == mesh[domain]["nodes"] and cells == sum(mesh[domain]["volumes"].values()),
                f"Incomplete {domain} endpoint")
        fields = {name: dict(max_abs=d, reference_max=maximum, l2=math.sqrt(diff),
                             relative_l2=math.sqrt(diff/ref) if ref > 0. else None)
                  for name, (d, maximum, diff, ref) in sums.items()}
        report[domain] = dict(nodes=len(seen), cells=cells, vtk_types=dict(types), fields=fields)
    return dict(input_sha256=mesh["input_sha256"], ranks=ranks, steps=case["fsi"]["steps"], domains=report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--max-abs", type=float, help="Optional absolute equality threshold")
    args = parser.parse_args()
    data = compare(args.reference.resolve(), args.candidate.resolve())
    for role in ("reference", "candidate"):
        data[role] = "/".join(getattr(args, role).resolve().parts[-3:])
    worst = max(f["max_abs"] for s in data["domains"].values() for f in s["fields"].values())
    print(f"max_abs={worst:.9g}")
    require(args.max_abs is None or worst <= args.max_abs, "Endpoint field tolerance exceeded")
    args.out.parent.mkdir(exist_ok=True, parents=True)
    write(args.out, data)


if __name__ == "__main__":
    main()
