"""Read PREFIX_rank{r}_{terms,sums}.csv for one accepted step. Python 3.9+."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def exact(value):
    return Fraction.from_float(float(value))


def replay(prefix, history=None):
    def filename(rank, kind):
        return Path(f"{prefix}_rank{rank}_{kind}.csv")

    def summaries(rank):
        with filename(rank, "sums").open(newline="") as stream:
            return list(csv.DictReader(stream))

    first = summaries(0)[0]
    ranks = int(first["ranks"])
    require(ranks > 0, "invalid rank count")
    clock = ("step", "time", "accepted_dt", "evaluation_time")
    sides = ("fluid", "solid")
    totals = {side: dict(count=0, terms=0, local=0, compensated=0, absolute=0)
              for side in sides}
    mpi = {}
    for rank in range(ranks):
        rows = summaries(rank)
        require([r["side"] for r in rows] == list(sides), f"invalid summaries on rank {rank}")
        counts, terms, absolute = [0, 0], [0, 0], [0, 0]
        with filename(rank, "terms").open(newline="") as stream:
            for row in csv.DictReader(stream):
                source = row["source"]
                require(source in ("cell", "outlet"), "unknown contribution")
                velocity = float(row["velocity"])
                for i, side in enumerate(sides):
                    residual, term = row[side+"_residual"], row[side+"_term"]
                    if side == "solid" and source == "outlet":
                        require(residual == term == "", "unexpected solid outlet operand")
                        continue
                    signed = (-1 if i == 0 else 1) * float(residual) * velocity
                    require(signed == float(term), f"{side} product mismatch on rank {rank}")
                    value = exact(term)
                    counts[i] += 1
                    terms[i] += value
                    absolute[i] += abs(value)
        for i, (side, row) in enumerate(zip(sides, rows)):
            require(int(row["rank"]) == rank and int(row["ranks"]) == ranks
                    and all(row[k] == first[k] for k in clock), "rank or clock mismatch")
            require(counts[i] == int(row["count"]), "term count mismatch")
            # Neumaier is a diagnostic, not an exact accumulator.
            require(abs(exact(row["abs_sum"]) - absolute[i]) <=
                    absolute[i] * Fraction(1, 2**51), "absolute sum mismatch")
            t = totals[side]
            t["count"] += counts[i]
            t["terms"] += terms[i]
            t["absolute"] += absolute[i]
            t["local"] += exact(row["local_fp64"])
            t["compensated"] += exact(row["local_compensated"])
            value = exact(row["mpi_fp64"])
            require(mpi.setdefault(side, value) == value, "inconsistent allreduce result")
            require(row["mpi_net_fp64"] == first["mpi_net_fp64"], "inconsistent net")
    net = exact(first["mpi_net_fp64"])
    require(net == exact(float(mpi["solid"] - mpi["fluid"])), "net sign or rounding mismatch")
    if history:
        with Path(history).open(newline="") as stream:
            matches = [r for r in csv.DictReader(stream) if r["step"] == first["step"]]
        require(len(matches) == 1, "missing or duplicate history step")
        row = matches[0]
        require(all(exact(row[k]) == exact(first[k]) for k in clock), "history clock mismatch")
        for col, value in zip(("evaluation_interface_power", "evaluation_body_power",
                               "evaluation_power_balance"), (mpi["fluid"], mpi["solid"], net)):
            require(exact(row[col]) == value, col+" disagrees with production history")
    for side, t in totals.items():
        print(f"{side} count={t['count']} mpi={float(mpi[side]):.17g} "
              f"local_error={float(t['local']-t['terms']):.17g} "
              f"compensated_error={float(t['compensated']-t['terms']):.17g} "
              f"mpi_error={float(mpi[side]-t['local']):.17g}")
    reference = totals["solid"]["terms"] - totals["fluid"]["terms"]
    print(f"net={float(net):.17g} exact_term_net={float(reference):.17g} "
          f"net_error={float(net-reference):.17g}")
    return totals, mpi


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", help="path ending in _power_stepN")
    parser.add_argument("--history", help="corresponding production history CSV")
    args = parser.parse_args()
    replay(args.prefix, args.history)
