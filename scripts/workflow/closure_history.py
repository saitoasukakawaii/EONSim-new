"""Order sensitivity of archived interface power and free ALE histories.

Diagnostic only. Authenticate the manifest before reading the rank files.
"""
import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path

from fsi_power_capture import SIDES, SUMS, TERMS, fused_total, neumaier, require, rows


def acceleration_weights(steps, rho):
    """Exact final acceleration sensitivity to stages, BE then generalized alpha.

    Fixed prior state. No assumption about how Newton produced each stage.
    Eliminate endpoint velocity from the Newmark displacement relation.
    """
    rho = Q(rho)
    require(0 <= rho <= 1 and len(steps) > 0, "invalid history")
    af = 1/(1+rho)
    am = (2-rho)*af
    gamma = Q(1, 2)+am-af
    beta = (1+am-af)**2/4
    # Reverse accumulation of the endpoint (d, v, a) adjoint.
    x, y, z = Q(0), Q(0), Q(1)
    weights = []
    for i in reversed(range(len(steps))):
        h = Q(steps[i])
        require(h > 0, "invalid accepted step")
        if i == 0:
            weights.append(x+y/h+z/h**2)
            break
        # a' = ((stage-d)/af - h v - h²(1/2-beta)a)/(beta h²)
        # v' = v + h ((1-gamma)a + gamma a')
        r = (z+h*gamma*y)/(beta*h*h)
        weight = (x+r)/af
        weights.append(weight)
        x, y, z = x-weight, y-h*r, h*(1-gamma)*y-h*h*(Q(1, 2)-beta)*r
    return tuple(reversed(weights))


def tree(values):
    layer = list(values)
    while len(layer) > 1:
        layer = [a+b for a, b in zip(layer[::2], layer[1::2])] + (
            layer[-1:] if len(layer) % 2 else [])
    return layer[0] if layer else 0.


def serial(values):
    total = 0.
    for value in values:
        total += value
    return total


def variants(values):
    return dict(forward=serial(values), reverse=serial(reversed(values)),
                magnitude=serial(sorted(values, key=abs)), pairwise=tree(values),
                compensated=neumaier(values)[1], accurate=math.fsum(values))


def audit(folder, step, ranks):
    paths = list(folder.glob("*_terms.csv"))
    require(len(paths) == ranks and ranks > 0, "rank file count")
    local = {s: [] for s in SIDES}
    exact = {s: Q(0) for s in SIDES}
    products = exact.copy()
    reported = {}
    absolute = {s: [] for s in SIDES}
    largest = fused = 0
    clock = None
    for rank in range(ranks):
        path, = [p for p in paths if p.name.endswith(f"_step{step}_rank{rank}_terms.csv")]
        summaries = list(rows(path.with_name(path.name[:-9]+"sums.csv"), SUMS))
        require(len(summaries) == 2, "side count")
        terms = {s: [] for s in SIDES}
        for row in rows(path, TERMS):
            v = float(row["velocity"])
            for side in SIDES:
                force = float(row[side+"_residual"])*(-1 if side == "fluid" else 1)
                term = float(row[side+"_term"])
                require(math.isfinite(term) and term == force*v, "product mismatch")
                terms[side].append(term)
                exact[side] += Q(force)*Q(v)
                products[side] += Q(term)
        for side, summary in zip(SIDES, summaries):
            values = terms[side]
            require(summary["side"] == side and
                    [int(summary[k]) for k in ("step", "rank", "ranks", "count")]
                    == [step, rank, ranks, len(values)], "rank identity")
            times = tuple(float(summary[k]) for k in ("time", "accepted_dt", "evaluation_time"))
            require(all(map(math.isfinite, times)) and times[1] > 0 and
                    times == (clock or times), "rank clock")
            clock = times
            options = variants(values)
            observed = float(summary["local_fp64"])
            if options["forward"] != observed:
                require(fused_total(path, side) == observed, "unexplained local sum")
                fused += 1
            options["observed"] = observed
            require(options["compensated"] == float(summary["local_compensated"])
                    and neumaier(map(abs, values))[1] == float(summary["abs_sum"]),
                    "compensated sum")
            local[side].append(options)
            largest = max(largest, len(values))
            absolute[side].append(math.fsum(map(abs, values)))
            for key, field in ((side, "mpi_fp64"), ("net", "mpi_net_fp64")):
                value = float(summary[field])
                require(math.isfinite(value) and reported.setdefault(key, value) == value,
                        "inconsistent MPI summary")
    require(reported["solid"]-reported["fluid"] == reported["net"], "net sign")
    def net(data):
        return data["solid"]-data["fluid"]
    net_orders = {}
    for mode in local["fluid"][0]:
        net_orders[mode] = net({s: tree([v[mode] for v in local[s]]) for s in SIDES})
    reductions = {s: variants([v["observed"] for v in local[s]]) for s in SIDES}
    local_exact = {s: sum(Q(v["observed"]) for v in local[s]) for s in SIDES}
    return dict(step=step, ranks=ranks, dt=clock[1], recorded=reported,
                exact_net=float(net(exact)), multiplication=float(net(products)-net(exact)),
                local_sum=float(net(local_exact)-net(products)),
                reduction_and_subtraction=float(Q(reported["net"])-net(local_exact)),
                local_orders_tree_net=net_orders, rank_orders_net={
                    mode: reductions["solid"][mode]-reductions["fluid"][mode]
                    for mode in reductions["solid"]},
                fused_only_sides=fused, max_terms_per_rank=largest, sum_abs={s: math.fsum(absolute[s]) for s in SIDES})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("step", type=int)
    parser.add_argument("ranks", type=int)
    args = parser.parse_args()
    print(json.dumps(audit(args.folder, args.step, args.ranks), allow_nan=False))
