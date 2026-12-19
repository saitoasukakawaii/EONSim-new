"""Independent P1 pressure tests for a conforming moving Tet4 fluid.

Use the volume-based stabilization branch with no prescribed tau. Supply
fluid nodes in one consistent physical order, including the moving wall.
No pressure gauge, boundary lift or acceptance tolerance is inferred.
"""
import numpy as np


def pressure_stage(cells, reference, previous, current, *, dt, density, viscosity,
                   alpha_f, alpha_m, gamma):
    """Return integrated continuity and PSPG by node and stage volume rates.

    Each endpoint contains position, velocity, pressure, mesh velocity and
    algorithmic fluid acceleration. Use unit weights for a BE startup with
    the endpoint rate recovered from that step. This does not reconstruct
    the regular-tetrahedron metric or a BDF2 history.
    """
    parameters = np.array([dt, density, viscosity, alpha_f, alpha_m, gamma], float)
    if (parameters.shape != (6,) or not np.isfinite(parameters).all()
            or np.any(parameters <= 0)):
        raise ValueError("invalid stage parameters")
    points = np.asarray(reference, float)
    tet = np.asarray(cells)
    if (points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all()
            or tet.ndim != 2 or not len(tet) or tet.shape[1] != 4
            or tet.dtype.kind not in 'iu' or np.any(tet < 0) or np.any(tet >= len(points))
            or len(np.unique(tet)) != len(points)):
        raise ValueError("expected connected fluid vertices and Tet4 indices")
    if len(np.unique(np.sort(tet, axis=1), axis=0)) != len(tet):
        raise ValueError("duplicate fluid cell")

    def field(state, name):
        value = np.asarray(state[name], float)
        shape = (len(points),) if name == "pressure" else points.shape
        if value.shape != shape or not np.isfinite(value).all():
            raise ValueError("invalid endpoint " + name)
        return value

    def stage(name, weight=alpha_f):
        return (1 - weight) * field(previous, name) + weight * field(current, name)

    def edges(x):
        return x[tet[:, 1:]] - x[tet[:, :1]]

    x = stage("position")
    u = stage("velocity")
    p = stage("pressure")
    w = stage("mesh_velocity")
    acceleration = stage("fluid_rate", alpha_m)
    jac = edges(x)
    ref_det = np.linalg.det(edges(points))
    for position in (jac, edges(field(previous, "position")), edges(field(current, "position"))):
        if not np.all(ref_det * np.linalg.det(position) > 0):
            raise ValueError("degenerate or inverted tetrahedron")
    volume = np.abs(np.linalg.det(jac)) / 6
    gradients = np.linalg.inv(jac).transpose(0, 2, 1)
    gradients = np.concatenate((-gradients.sum(axis=1, keepdims=True), gradients), axis=1)
    du = u[tet].transpose(0, 2, 1) @ gradients
    dw = w[tet].transpose(0, 2, 1) @ gradients
    divergence = np.trace(du, axis1=1, axis2=2)

    # Volume stabilization freezes the speed at the accepted endpoint.
    # Convection instead uses relative velocity in the stage geometry.
    h = np.cbrt(np.abs(ref_det))
    speed2 = (field(previous, "velocity")[tet] ** 2).sum(axis=2).mean(axis=1)
    effective_dt = dt * alpha_f * gamma / alpha_m
    tau = (4 * density**2 * (effective_dt**-2 + speed2 / h**2)
           + 16 * viscosity**2 / h**4) ** -.5
    adv = np.einsum("eij,ej->ei", du, (u - w)[tet].mean(axis=1))
    grad_p = np.einsum("ea,eai->ei", p[tet], gradients)
    momentum = density * (acceleration[tet].mean(axis=1) + adv) + grad_p
    continuity = np.zeros(len(points))
    pspg = np.zeros_like(continuity)
    np.add.at(continuity, tet, (volume * divergence / 4)[:, None])
    np.add.at(pspg, tet, (volume * tau)[:, None] *
              np.einsum("eai,ei->ea", gradients, momentum))
    rates = np.array([volume @ divergence, volume @ np.trace(dw, axis1=1, axis2=2)])
    if not all(np.isfinite(a).all() for a in (rates, continuity, pspg)):
        raise ValueError("nonfinite pressure audit")
    return dict(continuity=continuity, pspg=pspg, divergence=rates[0], volume_rate=rates[1])

