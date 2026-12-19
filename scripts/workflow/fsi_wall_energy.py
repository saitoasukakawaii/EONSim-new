"""Diagnostic M94 virtual work from energy differences, independent of the PK1 kernel."""
from decimal import Decimal as D, localcontext

import numpy as np

from fsi_evidence import require


def exact(x):
    return D.from_float(float(x))


def det(a):
    return sum(a[0][i]*(a[1][(i+1) % 3]*a[2][(i+2) % 3]
                        - a[1][(i+2) % 3]*a[2][(i+1) % 3]) for i in range(3))


def energy_force(x, y, local, component, young, nu):
    """Derivative of reference-volume energy with respect to one current coordinate."""
    edges = [[b-a for a, b in zip(x[0], v)] for v in x[1:]]
    volume6 = det(edges)
    require(volume6 != 0 and young > 0 and -1 < nu < D("0.5"), "invalid reference")
    shear, bulk = young/(2+2*nu), young/(3-6*nu)

    def energy(offset):
        points = [list(v) for v in y]
        points[local][component] += offset
        current = [[b-a for a, b in zip(points[0], v)] for v in points[1:]]
        jac = det(current)/volume6
        require(jac > 0, "invalid perturbed geometry")
        # Solve E_ref F^T = E_current by Cramer's rule. Only ||F||^2 is needed.
        invariant = D(0)
        for column in zip(*current):
            for j in range(3):
                m = [row[:j]+[value]+row[j+1:] for row, value in zip(edges, column)]
                invariant += (det(m)/volume6)**2
        logj = jac.ln()
        density = shear/2*((-2*logj/3).exp()*invariant-3) + bulk*(jac-1-logj)
        return abs(volume6)*density/6

    h = max(abs(v) for row in edges for v in row)*D("1e-13")
    slopes = [(energy(t)-energy(-t))/(2*t) for t in (h, h/2, h/4)]
    coarse, fine = [(4*b-a)/3 for a, b in zip(slopes, slopes[1:])]
    require(abs(fine-coarse) < D("1e-34")*(1+abs(fine)), "unstable energy derivative")
    return fine, abs(volume6)/6


def wall_check(data, state, rhs, p, protocol, row, reference, *, contributions=None):
    node, slot = map(int, data["representative"][row])
    require(7 <= slot <= 9 and not data["interface"][node], "not pure solid")
    require(protocol.residual_atol == 2e-12 and protocol.residual_rtol == 2048*np.finfo(float).eps
            and protocol.rhs_sign in (-1, 1), "unexpected weak gate")
    with localcontext() as ctx:
        ctx.prec = 90
        dt, af, am, gamma, q = map(exact, (p.dt, p.alpha_f, p.alpha_m, p.gamma, p.wall_beta_over_gamma))
        total = scale = D(0)
        cells, positions = np.where(data["solid_tets"] == node)
        require(len(cells) == reference["cells"] > 0 and reference["row"] == row
                and (node, slot) == (reference["node"], reference["slot"]), "support mismatch")
        for cell, local in zip(cells, positions):
            nodes = data["solid_tets"][cell]
            x = [[exact(v) for v in point] for point in data["xyz"][nodes]]
            y, accelerations = [], []
            for n, point in zip(nodes, x):
                out = []
                for j in range(3):
                    index = data["free_row"][n, 7+j]
                    stage = exact(state[index]) if index >= 0 else D(0)
                    old = exact(data["previous"][n, 7+j])
                    a0 = exact(data["solid_acceleration"][n, j])
                    a1 = ((stage-old)/(af*dt)-(1-gamma)*a0)/gamma
                    if j == slot-7:
                        accelerations.append(a0+am*(a1-a0))
                    # Reconstruct endpoint first, then interpolate to alpha_f.
                    delta = dt*old+dt*dt*(a0/2+q*gamma*(a1-a0))
                    out.append(point[j]+exact(data["solid_displacement"][n, j])+af*delta)
                y.append(out)
            force, volume = energy_force(x, y, local, slot-7, exact(p.solid_young), exact(p.solid_poisson))
            mass = volume*exact(p.solid_density)*sum((2 if i == local else 1)*a
                                                     for i, a in enumerate(accelerations))/20
            if contributions is not None:
                contributions[int(cell)] = (mass, force)
            total += mass+force
            scale += abs(mass)+abs(force)
        limit = exact(protocol.residual_atol)+exact(protocol.residual_rtol)*scale
        error = total-int(protocol.rhs_sign)*exact(rhs[row])
        require(abs(error-D(reference["signed_error"])) < limit*D("1e-10") and
                abs(limit-D(reference["limit"])) < limit*D("1e-10"), "PK1 and energy disagree")
        # Perturb the RHS in the direction increasing the defect, without mutating raw data.
        shifted = exact(rhs[row])-int(protocol.rhs_sign)*(2*limit if error >= 0 else -2*limit)
        negative = abs(total-int(protocol.rhs_sign)*shifted)/limit
        require(negative > 1, "ineffective RHS control")
        return dict(scope="diagnostic_only", ratio=str(abs(error)/limit),
                    negative_ratio=str(negative), exceeds=abs(error) > limit)
