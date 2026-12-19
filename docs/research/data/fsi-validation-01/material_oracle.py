"""Independent 95-digit scalar energy, with FD gradient and mixed Hessian times V."""
import csv
import json
import sys
from decimal import Decimal as D, localcontext
from itertools import groupby


def energy(h):
    f = [x + int(i % 4 == 0) for i, x in enumerate(h)]
    j = (f[0]*(f[4]*f[8]-f[5]*f[7]) - f[1]*(f[3]*f[8]-f[5]*f[6]) + f[2]*(f[3]*f[7]-f[4]*f[6]))
    mu, k = D(10000000)/(2*(1+D(".3"))), D(10000000)/(3*(1-2*D(".3")))
    return mu/2*(j**(-D(2)/3)*sum(x*x for x in f)-3) + k*(j-1-j.ln())


def stress(h, delta):
    values = []
    for i in range(9):
        plus, minus = h.copy(), h.copy()
        plus[i] += delta
        minus[i] -= delta
        values.append((energy(plus)-energy(minus))/(2*delta))
    return values


def relative(actual, reference):
    diff = sum((a-b)**2 for a,b in zip(actual,reference))
    return float((diff/sum(v*v for v in reference)).sqrt())


def compare(rows):
    h = [D(x["H"]) for x in rows]
    v = [D(x["V"]) for x in rows]
    delta = D("1e-24")
    plus = stress([a+delta*b for a,b in zip(h,v)], delta)
    minus = stress([a-delta*b for a,b in zip(h,v)], delta)
    av = [(p-m)/(2*delta) for p,m in zip(plus,minus)]
    ref_w = energy(h)
    return dict(sample=int(rows[0]["sample"]),
                energy_relative=float(abs(D(rows[0]["W"])-ref_w)/abs(ref_w)),
                piola_relative=relative([D(x["P"]) for x in rows],stress(h,delta)),
                tangent_action_relative=relative([D(x["Av"]) for x in rows],av))


if __name__ == "__main__":
    with localcontext() as ctx, open(sys.argv[1],newline="") as stream:
        ctx.prec = 95
        results = [compare(list(group)) for _,group in groupby(csv.DictReader(stream),lambda row:row["sample"])]
        assert len(results) == 6
        print(json.dumps(results, indent=2, allow_nan=False))
