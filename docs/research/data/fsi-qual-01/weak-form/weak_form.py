"""Independent Tet4/Tri3 weak form for conforming generalized-alpha FSI."""

from dataclasses import dataclass
import math

import numpy as np


MASS = (np.ones((4, 4)) + np.eye(4)) / 20
TRI_RULE = np.ones((3, 3)) / 6 + np.eye(3) / 2
I3 = np.eye(3)


@dataclass(frozen=True)
class Physics:
    dt: float
    alpha_f: float
    alpha_m: float
    gamma: float
    wall_beta_over_gamma: float
    internal_ale_beta_over_gamma: float
    density: float
    viscosity: float
    solid_density: float
    solid_young: float
    solid_poisson: float
    mesh_young: float
    mesh_poisson: float
    pressure: float
    backflow: float

    def __post_init__(self):
        if not all(math.isfinite(value) for value in vars(self).values()):
            raise ValueError("Nonfinite physical parameter")
        positive = (self.dt, self.alpha_f, self.alpha_m, self.gamma, self.wall_beta_over_gamma,
                    self.internal_ale_beta_over_gamma, self.density, self.viscosity, self.solid_density,
                    self.solid_young, self.mesh_young)
        if min(positive) <= 0 or self.backflow < 0:
            raise ValueError("Out-of-range physical parameter")
        if not all(-1 < v < .5 for v in (self.solid_poisson, self.mesh_poisson)):
            raise ValueError("Poisson ratio must be in (-1, 0.5)")


def tetrahedron(x):
    a, b, c = (x[:, 1:] - x[:, :1]).transpose(1, 0, 2)
    cofactors = np.stack((np.cross(b, c), np.cross(c, a), np.cross(a, b)), axis=1)
    determinant = np.sum(a * cofactors[:, 0], axis=1)
    if np.any(determinant.real == 0):
        raise ValueError("Degenerate tetrahedron")
    grad = cofactors / determinant[:, None, None]
    grad = np.concatenate((-grad.sum(axis=1)[:, None, :], grad), axis=1)
    return determinant, grad


def volume(determinant):
    return np.sign(determinant.real) * determinant / 6


def transpose(a):
    return a.swapaxes(-1, -2)


def trace(a):
    return np.trace(a, axis1=-2, axis2=-1)


def isotropic(s):
    return s[:, None, None] * I3


def time_lifts(physics, old, rates, interface):
    dt, af, am, gamma = physics.dt, physics.alpha_f, physics.alpha_m, physics.gamma
    time_factor = af * dt * (1 - gamma / am)
    mass_factor = 1 / (af * gamma * dt / am)
    q = np.where(interface, physics.wall_beta_over_gamma, physics.internal_ale_beta_over_gamma)[:, None]
    mesh_ref = (old[:, 4:7] + dt * (af - q) * rates["mesh_velocity"] +
                af * dt**2 * (0.5 - q) * rates["mesh_acceleration"])
    wall_q = physics.wall_beta_over_gamma
    solid_ref = (rates["solid_displacement"] + dt * (af - wall_q) * old[:, 7:10] +
                 af * dt**2 * (0.5 - wall_q) * rates["solid_acceleration"])
    return (old[:, :3] + time_factor * rates["fluid_rate"], mesh_ref, 1 / (dt * q),
            old[:, 7:10] + time_factor * rates["solid_acceleration"], solid_ref, mass_factor)


def fluid(q, physics, x, old_d, grad_accepted, history, split=False):
    """Return momentum, continuity and ALE rows for one batch of affine Tet4."""
    u, p, d = q[:, :, :3], q[:, :, 3:4], q[:, :, 4:7]
    old_u, mesh_ref, mesh_factor, mass_factor = history
    a = (u - old_u) * mass_factor
    w = (d - mesh_ref) * mesh_factor
    relative = u - w
    determinant, g = tetrahedron(x + d)
    v = volume(determinant)[:, None, None]
    gu = transpose(u) @ g
    gp = transpose(p) @ g
    div = trace(gu)[:, None, None]
    conv = relative @ transpose(gu)
    rho, mu = physics.density, physics.viscosity
    momentum = rho * (a + conv)
    mass_mom = MASS @ momentum
    metric = np.cbrt(0.25) * (transpose(g) @ g)
    transport_second = transpose(relative) @ (MASS @ relative)
    advection = (metric * transport_second).sum(axis=(1, 2))
    inv_tau = rho * np.sqrt((2 / physics.dt)**2 + advection + 36 * (mu/rho)**2 * (metric**2).sum(axis=(1, 2)))
    tau = (1 / inv_tau)[:, None, None]
    grad_div = (inv_tau / trace(metric))[:, None, None]
    viscous = mu * (g @ (gu + transpose(gu)))
    pressure = -p.mean(axis=1, keepdims=True) * g
    grad_div_term = grad_div * div * g
    supg = tau * (g @ (transpose(rho * relative) @ (mass_mom + gp / 4)))
    pspg = tau * (g @ transpose(momentum.mean(axis=1, keepdims=True) + gp))
    continuity = np.broadcast_to(div / 4, pspg.shape)

    delta_grad = transpose(d - old_d) @ grad_accepted
    young, poisson = physics.mesh_young, physics.mesh_poisson
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mesh_mu = young / (2 * (1 + poisson))
    elastic = (grad_accepted @ (isotropic(lam * trace(delta_grad)) +
                                mesh_mu * (delta_grad + transpose(delta_grad)))) / 6
    if split:
        return (("inertia", slice(0, 3), v * (MASS @ (rho * a))),
                ("convection", slice(0, 3), v * (MASS @ (rho * conv))),
                ("viscosity", slice(0, 3), v * viscous), ("pressure", slice(0, 3), v * pressure),
                ("grad_div", slice(0, 3), v * grad_div_term), ("supg", slice(0, 3), v * supg),
                ("continuity", slice(3, 4), v * continuity), ("pspg", slice(3, 4), v * pspg),
                ("mesh_elasticity", slice(4, 7), elastic))
    return np.concatenate((v * (mass_mom + viscous + pressure + grad_div_term + supg),
                           v * (continuity + pspg), elastic), axis=2)


def solid(v, physics, ref_volume, grad, old_velocity, displacement_ref, mass_factor, split=False, *, cofactor=False):
    if cofactor or (displacement_ref.dtype == np.longdouble and np.finfo(np.longdouble).nmant > 52):
        # Preserve complex perturbations in both optional wall audits.
        chain = np.longdouble(physics.wall_beta_over_gamma)*np.longdouble(physics.dt)
        velocity = v.astype(np.clongdouble if np.iscomplexobj(v) else np.longdouble)
        displacement = displacement_ref + chain*velocity
        if cofactor:
            # Sum_a grad(N_a) = 0. Cancel a common translation before the dot product.
            h = transpose(displacement[:, 1:] - displacement[:, :1]) @ grad[:, 1:]
        else:
            h = (transpose(displacement) @ grad).astype(v.dtype)
            grad = grad.astype(np.float64)
    else:
        displacement = displacement_ref + (physics.wall_beta_over_gamma * physics.dt) * v
        h = transpose(displacement) @ grad
    a = (v - old_velocity) * mass_factor
    ht = transpose(h)
    tr = trace(h)
    if cofactor:
        # NumPy LAPACK lacks longdouble support. These products are also
        # analytic along complex perturbations (no complex conjugation).
        x, y, z = h.transpose(1, 0, 2)
        det_h = np.sum(x * np.cross(y, z), axis=1)
    else:
        det_h = np.linalg.det(h)
    dilation = tr + (tr**2 - trace(h @ h)) / 2 + det_h
    if np.any(dilation.real <= -1):
        raise ValueError("Nonpositive solid deformation Jacobian")
    i1_shift = 2 * tr + (h * h).sum(axis=(1, 2))
    if cofactor:
        x, y, z = (I3 + h).transpose(1, 0, 2)
        cofactors = np.stack((np.cross(y, z), np.cross(z, x), np.cross(x, y)), axis=1)
        inv_t = cofactors / (1 + dilation)[:, None, None]
    else:
        inv_t = transpose(np.linalg.inv(I3 + h))
    young, poisson = physics.solid_young, physics.solid_poisson
    mu, bulk = young / (2 * (1 + poisson)), young / (3 * (1 - 2 * poisson))
    iso = mu * np.exp((-2 / 3) * np.log1p(dilation))
    dev = h + ht + h @ ht - isotropic(i1_shift / 3)
    piola = (iso[:, None, None] * dev + isotropic(bulk * dilation)) @ inv_t
    weight = ref_volume[:, None, None]
    inertia = physics.solid_density * (MASS @ a)
    internal = grad @ transpose(piola)
    if split:
        return (("solid_inertia", slice(None), weight * inertia), ("solid_m94", slice(None), weight * internal))
    return weight * (inertia + internal)


def pressure_face(q, physics, x, opposite, mesh_ref, mesh_factor, split=False):
    u, d = q[:, :, :3], q[:, :, 4:7]
    a, b, c = (x + d).transpose(1, 0, 2)
    n = np.cross(b - a, c - a)
    sign = -np.sign(np.sum(n.real * (opposite.real - a.real), axis=1))
    if np.any(sign == 0):
        raise ValueError("Degenerate pressure face or parent")
    area_vector = n * (sign / 2)[:, None]
    transport = TRI_RULE @ (u - (d - mesh_ref) * mesh_factor)
    flux = np.sum(transport * area_vector[:, None, :], axis=2, keepdims=True)
    # At zero normal speed and nonzero transport, the backflow term has no unique derivative.
    if split and physics.backflow and np.any((flux.real[..., 0] == 0) & np.any(transport.real != 0, axis=2)):
        raise ValueError("Backflow derivative is undefined at tangential flow")
    negative_flux = np.where(flux.real < 0, flux, 0)
    backflow = (-physics.density * physics.backflow / 3) * (TRI_RULE.T @ (negative_flux * transport))
    traction = np.broadcast_to((physics.pressure / 3) * area_vector[:, None, :], backflow.shape)
    if split:
        return (("pressure_traction", slice(None), traction), ("backflow", slice(None), backflow))
    return traction + backflow
