"""Read the original per-rank CSVs. All intermediate sums are exact binary rationals."""
import argparse
import csv
import hashlib
import json
from itertools import zip_longest
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


def check(value, context):
    if not value:
        raise ValueError(context)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def add(bins, value, factor=1):
    if value and factor:
        a, b = value.as_integer_ratio()
        c, d = factor.as_integer_ratio()
        bins[b*d] += a*c


def total(bins):
    return sum((Fraction(n, d) for d, n in bins.items()), Fraction())


def gates(n, h, scale):
    delta = n-h
    return dict(net=n, historical_net=h, signed_delta=delta, fixed_pass=abs(delta)<=1e-7,
                mixed_limit=1e-7+1e-8*abs(h), mixed_pass=abs(delta)<=1e-7+1e-8*abs(h),
                exchange_scale=scale, relative_delta=abs(delta)/scale if scale else None)


def history(path, step):
    with path.open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if int(r["step"]) == step]
    check(len(rows)==1, path)
    row = rows[0]
    keys = ("evaluation_interface_power", "evaluation_body_power", "evaluation_power_balance")
    f, s, n = (float(row[k]) for k in keys)
    check(s-f == n, path)
    return f, s, n, tuple(float(row[k]) for k in ("time", "accepted_dt", "evaluation_time"))


def read_manifest(root, name):
    manifest = root/name
    return dict(line.split(maxsplit=1)[::-1] for line in manifest.read_text().splitlines())


def replay(root, step, manifest, prefix, expected):
    # The exact-product and rounded-product sums are distinct. FMA, if used by
    # the original binary, is included in the local accumulation remainder.
    sides = {}
    unique_sha = {}
    for rank in range(32):
        def file(kind):
            name = f"eonsim_pipe3d_restart{step-1}_power_step{step}_rank{rank}_{kind}.csv"
            p = root/name
            h = digest(p)
            check(h == manifest[prefix+name], p)
            unique_sha[name] = h
            return p

        with file("sums").open(newline="") as f:
            sums = list(csv.DictReader(f))
        check([r["side"] for r in sums] == ["fluid","solid"], root)
        counts = [0,0]
        with file("terms").open(newline="") as f:
            for row in csv.DictReader(f):
                check(row["source"] in ("outlet","cell"), row)
                v = float(row["velocity"])
                for i,r in enumerate(sums):
                    side = r["side"]
                    agg = sides.setdefault(side, {})
                    operand = row[side+"_residual"]
                    term = row[side+"_term"]
                    if side=="solid" and row["source"]=="outlet":
                        check(operand==term=="", row)
                        continue
                    r_signed = float(operand) * (-1 if side=="fluid" else 1)
                    rounded = float(term)
                    check(r_signed*v == rounded, row)
                    add(agg.setdefault("products",defaultdict(int)), r_signed, v)
                    add(agg.setdefault("terms",defaultdict(int)), rounded)
                    counts[i] += 1
        for i,r in enumerate(sums):
            check(int(r["rank"])==rank and int(r["ranks"])==32 and int(r["step"])==step
                  and int(r["count"])==counts[i], r)
            check(tuple(float(r[k]) for k in ("time","accepted_dt","evaluation_time"))==expected[3], r)
            check(float(r["mpi_fp64"])==expected[i] and float(r["mpi_net_fp64"])==expected[2], r)
            agg = sides[r["side"]]
            agg["count"] = agg.get("count", 0)+counts[i]
            for k in ("local_fp64","local_compensated"):
                add(agg.setdefault(k,defaultdict(int)),float(r[k]))
    signed = {}
    for i, (side, agg) in enumerate(sides.items()):
        p,t,l,c = (total(agg[k]) for k in ("products","terms","local_fp64","local_compensated"))
        g = Fraction(expected[i])
        signed[side] = dict(exact_operands=p, products=t-p, local=l-t, mpi=g-l, compensated=c-t, global_side=g)
    net = {k:signed["solid"][k]-signed["fluid"][k] for k in signed["solid"]}
    net["final_subtraction"] = Fraction(expected[2])-net["global_side"]
    check(sum(net[k] for k in ("exact_operands","products","local","mpi","final_subtraction"))==
          Fraction(expected[2]), "net budget")
    return net, dict(terms_and_sums_sha256=unique_sha, counts={s:d["count"] for s,d in sides.items()},
                     reported_sides={s:{k:float(v) for k,v in z.items()} for s,z in signed.items()},
                     net_budget={k:float(v) for k,v in net.items()})


def operand_split(adir, rdir, step, ametrics, rmetrics):
    """Hold R's velocity fixed when changing the reaction, then use A's reaction for Δv."""
    cross = defaultdict(int)
    for rank in range(32):
        name = f"eonsim_pipe3d_restart{step-1}_power_step{step}_rank{rank}_terms.csv"
        with (adir/name).open(newline="") as af, (rdir/name).open(newline="") as rf:
            for a, r in zip_longest(csv.DictReader(af), csv.DictReader(rf)):
                check(a and r and all(a[k]==r[k] for k in ("source","entity","node","component")),
                      f"unmatched term at step {step}, rank {rank}")
                # N = (+r_s*v) - (-r_f*v). Both raw reactions enter with + here.
                v = float(r["velocity"])
                add(cross, float(a["fluid_residual"]), v)
                if a["solid_residual"]:
                    add(cross, float(a["solid_residual"]), v)
    p = total(cross)
    return dict(reaction_difference_at_R_velocity=float(p-rmetrics["exact_operands"]),
                velocity_difference_at_A_reaction=float(ametrics["exact_operands"]-p))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("repo", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = args.repo/"docs/research/data"
    legacy_path = data/"fsi-opt-09-13/official-comparison/csv-exceedances.json"
    rows = json.loads(legacy_path.read_text())
    root = args.archive
    outputs = {}
    cold = {}
    for i, row in enumerate(rows):
        step = row["step"]
        check(step == (13,51,64,80)[i], step)
        ar = next(root.glob(f"pipe3d-A-replay-{871+2*i}.*"))
        rr = next(root.glob(f"pipe3d-R-replay-{903+i}.*"))
        old_dir = next((data/"fsi-validation-01/trajectory/steps").glob(f"step-{step:03}-job-*"))
        old = history(next(old_dir.glob("*restart*.csv")),step)
        s,f = row["iterative_exchanged_powers"]
        check([old[1],old[0]]==row["direct_exchanged_powers"] and old[2]==row["direct"] and s-f==row["iterative"],step)
        result = dict(legacy=gates(s-f,old[2],max(abs(x) for x in (s,f,*old[:2]))), arms={})
        exact = {}
        histories = []
        for label, directory in (("A",ar),("R",rr)):
            cp = (root/"lightweight-compact-862-865/862" if label=="A" else root/"R865-final-compact")/"eonsim_pipe3d.csv"
            # Only R865-final contains the complete 80-step R history.
            ch = history(cp,step)
            cold[label] = cp
            hp = directory/f"eonsim_pipe3d_restart{step-1}.csv"
            h = history(hp,step)
            check(ch[3]==h[3] and max(abs(u-v) for u,v in zip(h[3],old[3])) <= 1e-14,step)
            mf = read_manifest(directory,"archive.sha256")
            check(digest(hp)==mf["./"+hp.name],hp)
            budget, record = replay(directory,step,mf,"./",h)
            record.update(directory=directory.name, manifest_sha256=digest(directory/"archive.sha256"),
                          history_sha256=digest(hp), continuous_history_sha256=digest(cp),
                          time_dt_stage=h[3], historical_time_dt_stage=old[3],
                          continuous_net=ch[2], replay_minus_continuous=h[2]-ch[2])
            result["arms"][label] = record
            exact[label] = budget
            histories.append(h)
        a,r=histories
        result["qual_A_minus_R"]=gates(a[2],r[2],max(abs(x) for x in (*a[:2],*r[:2])))
        result["qual_signed_delta_budget"]={k:float(exact["A"][k]-exact["R"][k]) for k in exact["A"]}
        result["qual_operand_split"]=operand_split(ar,rr,step,exact["A"],exact["R"])
        outputs[str(step)] = result
    continuous = []
    for step in range(1,81):
        a,r=(history(cold[k],step) for k in ("A","R"))
        check(a[3]==r[3],step)
        old_dir=next((data/"fsi-validation-01/trajectory/steps").glob(f"step-{step:03}-job-*"))
        old=history(next(old_dir.glob("eonsim_pipe3d*.csv")),step)
        check(max(abs(u-v) for u,v in zip(a[3],old[3])) <= 1e-14, step)
        comparisons={}
        for name,new,ref in (("A_minus_R",a,r),("A_minus_historical_direct",a,old),("R_minus_historical_direct",r,old)):
            comparisons[name]=gates(new[2],ref[2],max(abs(x) for x in (*new[:2],*ref[:2])))
        continuous.append(dict(step=step, comparisons=comparisons))
    args.output.write_text(json.dumps(dict(legacy_sha256=digest(legacy_path),steps=outputs,
                                           qual_continuous=continuous),allow_nan=False,indent=2)+"\n")


if __name__ == "__main__":
    main()
