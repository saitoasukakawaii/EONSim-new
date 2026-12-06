"""Independent signed ALE lumen terms for the official pipe_3D Tet4/Tri3 paths."""
from dataclasses import dataclass

import numpy as np


AF = 2 / 3
AM = 5 / 6
GAMMA = 2 / 3
TET_RULE = (5 - np.sqrt(5)) / 20 + (np.sqrt(5) / 5) * np.eye(4)
TRI_RULE = np.ones((3, 3)) / 6 + np.eye(3) / 2
TERMS = ("inertia", "convection", "viscosity", "pressure", "divergence", "grad_div",
         "supg", "pspg", "vms_cross", "vms_reynolds", "vms_tau_b", "traction", "backflow")
COMPONENTS = ("momentum_x", "momentum_y", "momentum_z", "continuity")


@dataclass
class Stage:
    x: np.ndarray
    u: np.ndarray
    p: np.ndarray
    a: np.ndarray
    w: np.ndarray


def array(name, values, shape):
    result = np.asarray(values, dtype=np.float64)
    if result.shape != shape or not np.all(np.isfinite(result)):
        raise ValueError(f"{name}: expected finite array of shape {shape}")
    return result


def endpoint(values):
    return {key: array(key, values[key], (4, 7)) for key in ("Y", "A", "D")}


def interpolate_stage(reference, previous, following, dt, interface, model):
    """Same registered endpoints, each model's rate reconstruction at rho_inf=0.5."""
    previous, following = endpoint(previous), endpoint(following)
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("Expected positive physical dt")
    interface = array("interface", interface, (4,)).astype(bool)
    y0, a0, d0 = (previous[key] for key in ("Y", "A", "D"))
    y1, a1, d1 = (following[key] for key in ("Y", "A", "D"))
    y, d = (1 - AF) * y0 + AF * y1, (1 - AF) * d0 + AF * d1
    if model == "svfsi":
        a = (1 - AM) * a0[:, :3] + AM * a1[:, :3]
        w = y[:, 4:]
    elif model == "eonsim":
        a = (y[:, :3] - (y0[:, :3] + AF * dt * (1 - GAMMA / AM) * a0[:, :3])) / (AF * GAMMA * dt / AM)
        beta_over_gamma = np.where(interface, 49 / 96, 8 / 15)[:, None]
        d_ref = d0[:, 4:] + dt * (AF - beta_over_gamma) * y0[:, 4:] + AF * dt**2 * (0.5 - beta_over_gamma) * a0[:, 4:]
        w = (d[:, 4:] - d_ref) / (dt * beta_over_gamma)
    else:
        raise ValueError(f"Unknown stage mapping {model}")
    return Stage(array("reference", reference, (4, 3)) + d[:, 4:], y[:, :3], y[:, 3], a, w)


def barycentric_geometry(x, origin):
    others = [i for i in range(4) if i != origin]
    jacobian = (x[others] - x[origin]).T
    determinant = np.linalg.det(jacobian)
    if not np.isfinite(determinant) or determinant <= 0:
        raise ValueError(f"Nonpositive Tet4 Jacobian in native order (origin vertex {origin})")
    gradient = np.zeros((4, 3))
    gradient[others] = np.linalg.inv(jacobian)
    gradient[origin] = -gradient.sum(axis=0)
    return determinant, gradient


def zero_terms(nodes):
    return {name: np.zeros((nodes, 4)) for name in TERMS}


def volume_terms(stage, model, dt, rho=1.0, mu=0.04):
    """Return each signed residual in the passed native vertex order."""
    if model not in ("eonsim", "svfsi"):
        raise ValueError(f"Unknown volume model {model}")
    if not all(np.isfinite(x) and x > 0 for x in (dt, rho, mu)):
        raise ValueError("Expected positive finite dt, rho and viscosity")
    x, u, p, a, w = (array(name, getattr(stage, name), (4,) if name == "p" else (4, 3))
                      for name in ("x", "u", "p", "a", "w"))
    origin = 3 if model == "svfsi" else 0
    det, gradient = barycentric_geometry(x, origin)
    volume = det / 6
    grad_u, grad_p = u.T @ gradient, p @ gradient
    div_u = np.trace(grad_u)
    relative = u - w
    # The terms shared by both weak forms are integrated with exact affine P1 moments.
    mass = volume * (np.eye(4) + np.ones((4, 4))) / 20
    convection = relative @ grad_u.T
    terms = zero_terms(4)
    terms["inertia"][:, :3] = rho * (mass @ a)
    terms["convection"][:, :3] = rho * (mass @ convection)
    terms["viscosity"][:, :3] = volume * mu * (gradient @ (grad_u + grad_u.T))
    terms["pressure"][:, :3] = -volume * p.mean() * gradient
    terms["divergence"][:, 3] = volume / 4 * div_u

    strong_nodal = rho * (a + convection) + grad_p
    strong = TET_RULE @ strong_nodal
    transport = TET_RULE @ relative
    if model == "svfsi":
        metric = gradient[:3].T @ gradient[:3]
        k_u = np.einsum("qi,ij,qj->q", transport, metric, transport)
    else:
        metric = np.cbrt(0.25) * (gradient.T @ gradient)
        k_u = np.full(4, np.mean(np.einsum("qi,ij,qj->q", transport, metric, transport)))
    k_t = (2 / dt)**2
    k_s = 36 * (mu / rho)**2 * np.sum(metric**2)
    tau = 1 / (rho * np.sqrt(k_t + k_u + k_s))
    tau_c = 1 / (tau * np.trace(metric))
    subscale = -tau[:, None] * strong
    tau_b_q = np.einsum("qi,ij,qj->q", subscale, metric, subscale)
    # Fortran ISZERO(x) compares abs(x)/max(abs(x),eps) to 10 eps.
    eps = np.finfo(float).eps
    tau_b = rho / np.sqrt(np.where(np.abs(tau_b_q) / np.maximum(np.abs(tau_b_q), eps) < 10 * eps, eps, tau_b_q))
    weight = volume / 4
    for q, shape in enumerate(TET_RULE):
        grad_transport = gradient @ transport[q]
        grad_subscale = gradient @ subscale[q]
        advected_subscale = grad_u @ subscale[q]
        terms["grad_div"][:, :3] += weight * tau_c[q] * div_u * gradient
        terms["supg"][:, :3] -= weight * rho * np.outer(grad_transport, subscale[q])
        terms["pspg"][:, 3] -= weight * grad_subscale
        if model == "svfsi":
            terms["vms_cross"][:, :3] += weight * rho * np.outer(shape, advected_subscale)
            terms["vms_reynolds"][:, :3] -= weight * rho * np.outer(grad_subscale, subscale[q])
            terms["vms_tau_b"][:, :3] += weight * tau_b[q] * np.outer(grad_subscale, advected_subscale)
    diagnostic = {
        "current_jacobian": det, "volume": volume, "gradient": gradient, "metric": metric,
        "stage_acceleration_at_q": TET_RULE @ a, "relative_velocity_at_q": transport,
        "strong_momentum_at_q": strong, "tau_m_at_q": tau, "tau_c_at_q": tau_c,
        "tau_b_at_q": tau_b if model == "svfsi" else None,
        "tau_b_quadratic_at_q": tau_b_q if model == "svfsi" else None,
        "time_frequency_squared": k_t, "metric_advection_at_q": k_u,
        "metric_viscous_frequency_squared": k_s, "subscale_at_q": subscale,
        "grad_velocity": grad_u, "grad_pressure": grad_p, "divergence": float(div_u),
    }
    return terms, diagnostic


def face_terms(x, u, w, local_face, tag, pressure=50000.0, rho=1.0, backflow=0.2):
    """Evaluate explicit natural fluid terms on an original face, returned in Tet4 order.

    Pass x from the caller-selected layer. The native 772 Neumann path passes
    accepted start geometry, while native 827 uses the Newton stage geometry.
    """
    x, u, w = (array(name, v, (4, 3)) for name, v in (("x", x), ("u", u), ("w", w)))
    local_face = list(local_face)
    if len(local_face) != 3 or len(set(local_face)) != 3 or not set(local_face) <= set(range(4)):
        raise ValueError("Expected three distinct local Tet4 face vertices")
    if tag not in ("lumen_inlet", "lumen_outlet", "lumen_wall"):
        raise ValueError(f"Unknown official lumen face {tag}")
    opposite = next(i for i in range(4) if i not in local_face)
    a, b, c = x[local_face]
    normal = np.cross(b - a, c - a)
    inward = normal @ (x[opposite] - a)
    norm = np.linalg.norm(normal)
    if norm == 0 or inward == 0:
        raise ValueError("Degenerate face or parent")
    unit = np.copysign(1, -inward) * normal / norm
    area = norm / 2
    relative = TRI_RULE @ (u[local_face] - w[local_face])
    normal_speed = relative @ unit
    terms = zero_terms(4)
    if tag == "lumen_inlet":
        terms["traction"][local_face, :3] = area / 3 * pressure * unit
        backflow_flux = (-rho * backflow * np.minimum(normal_speed, 0))[:, None] * relative
        terms["backflow"][local_face, :3] = area / 3 * (TRI_RULE.T @ backflow_flux)
    return terms, {"area": area, "outward_normal": unit, "relative_normal_velocity_at_q": normal_speed}


def compare_terms(reference, candidate, near_zero):
    """Preserve signed rows and scale momentum and continuity separately."""
    report = {}
    for name in reference:
        a, b = reference[name], candidate[name]
        delta = b - a
        abs_delta = np.linalg.norm(delta, axis=0)
        scale = np.maximum(np.linalg.norm(a, axis=0), np.linalg.norm(b, axis=0))
        report[name] = {
            "svfsi": a, "eonsim": b, "eonsim_minus_svfsi": delta,
            "absolute_l2_by_component": abs_delta, "term_l2_scale_by_component": scale,
            "relative_l2_by_component": [float(d / s) if s > near_zero else None for d, s in zip(abs_delta, scale)],
        }
    return report
