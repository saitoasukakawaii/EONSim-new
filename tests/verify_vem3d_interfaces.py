"""Plane friction, two deformable bodies and prescribed self-contact on polyhedra."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from verify_vem3d import (CASES, ZERO, cell_check, close, compare, energies, enriched_mesh, fields,
                          history, mesh, node_check, require)


FRICTION = ("friction_force", "friction_dissipation", "sliding_nodes")


def pair(lower, upper):
    x, a = lower
    y, b = upper
    return x + y, a + [[[i+len(x) for i in face] for face in cell] for cell in b]


def blocks():
    p, cells = mesh(2)
    return pair((p, cells), ([(x, y, z+1.02) for x, y, z in p], cells))


def u_shape():
    # Three cells across the base and two cells in each arm.
    points = [(x, y, z) for z in range(4) for x in (0, 1, 1.1, 2.1) for y in range(2)]
    cells = []
    for i in (0, 2, 4, 8, 12, 16, 20):
        a = [i, i+2, i+3, i+1]
        b = [j+8 for j in a]
        cells.append([a, b] + [[a[k-1], a[k], b[k], b[k-1]] for k in range(4)])
    return points, cells


def friction_summary(row, force=0, loss=0, sliding=0):
    close([row[k] for k in FRICTION], (force, loss, sliding), f"friction at step {row['step']}")


def plane(row, nodes, elements):
    # Fixed pressure 50 Pa. The tangential spring stretches by 10 mm per
    # increment until it reaches 15 mm. Only the plastic slip dissipates.
    t = row["time"]
    shear = min(1000*.04*t, 15)
    loss = {1: 0, 2: .075, 3: .15, 4: .15}[row["step"]]
    friction_summary(row, shear, loss, 4 if loss else 0)
    energies(row, 1-.02*t, .2*t*t, penalty=.25+shear**2/2000, force=50, active=4)
    cell_check(elements, 1-.02*t, zz=-20*t)
    for i, (_, _, z) in enumerate(mesh(1)[0]):
        f = (-.6*shear/4, -.8*shear/4, 50/4) if not z else ZERO
        r = (-f[0], -f[1], (20*t-50)/4) if not z else ZERO
        node_check(nodes, i, (.024*t, .032*t, -.02*t*z), reaction=r, contact=f)


def compression(row, nodes, elements, upper_modulus=1000):
    # Two compliant layers and the penalty spring are in series. Both
    # interface displacements are unknown. Even the unloaded gap is tested.
    approach = .13*row["time"]
    p = max(0., approach-.02)/(1/1000 + 1/upper_modulus + 1/5000)
    strains = (p/1000, p/upper_modulus)
    energies(row, 1-max(strains), p*sum(strains), penalty=p*p/5000, force=2*p, active=6 if p else 0)
    friction_summary(row)
    for cid, value in elements.items():
        cell_check({cid: value}, 1-strains[cid//2], zz=-p)
    for i, (x, _, z) in enumerate(blocks()[0]):
        upper = i >= 12
        fixed = z > 2 if upper else z == 0
        u = -approach + (2.02-z)*strains[1] if upper else -z*strains[0]
        f = p*(.5 if x == 1 else .25)*(1 if upper else -1)
        node_check(nodes, i, (0, 0, u), reaction=(0, 0, -f if fixed else 0),
                   contact=(0, 0, 0 if fixed else f))


def pinch(row, nodes, elements, loaded=False):
    # Only the two middle cells shear. Their tractions integrate to a
    # quarter of the face resultant at each corner, including the contact edge.
    amplitude = .055*row["time"]
    tau = 500*amplitude
    p = 5000*max(0., 2*amplitude-.1)
    energies(row, 1, tau*amplitude, penalty=p*p/10000, force=p, active=4 if p else 0)
    friction_summary(row)
    for cid, value in elements.items():
        shear = {3: tau, 4: -tau}.get(cid, 0.)
        close(value, (1, 0, 0, shear, 0, 0, 0, shear, 0, 0), f"arm {cid} stress")
    for i, (x, _, z) in enumerate(u_shape()[0]):
        side = 1 if x <= 1 else -1
        displacement = side*amplitude if z >= 2 else 0
        fx = -side*p/4 if z >= 2 and x in (1, 1.1) else 0
        rx = side*tau*(2*z-3)/4 if z in (1, 2) else 0
        rz = side*tau*(1 if x in (1, 2.1) else -1)/4 if z in (1, 2) else 0
        free = loaded and z >= 2 and x in (1, 1.1)
        node_check(nodes, i, (displacement, 0, 0), reaction=(0 if free else rx-fx, 0, rz),
                   contact=(fx, 0, 0))


def loaded_pinch(path):
    # Replace prescribed closure on both contact faces by the corresponding
    # end loads. All eight normal displacements now depend on contact.
    points, cells = u_shape()
    fixed, forces = [], []
    for i, (x, _, z) in enumerate(points):
        side = 1 if x <= 1 else -1
        if z >= 2 and x in (1, 1.1):
            forces.append([i, side*(12.5 + (6.875 if z == 2 else 0)), 0, 0])
        else:
            fixed.append([i, 0, side*.055 if z >= 2 else 0])
        fixed.extend([[i, 1, 0], [i, 2, 0]])
    contact = dict(type="self", search_distance=.2, penalty=5000,
                   faces=[[18, 19, 27, 26]], master_faces=[[20, 21, 29, 28]])
    path.write_text(json.dumps(dict(points=points, cells=cells, dirichlet=fixed, loads=forces,
                                    young=1000, poisson=0, model="linear", output_interval=1,
                                    contact=contact)))
    return path


def impact_case():
    # The larger lower face leaves at least 0.25 m of initial lateral margin.
    # Both bodies translate and deform freely, with no applied body forces.
    points, cells = mesh(1)
    lower = [(2*x-.5, 1.5*y-.25, z) for x, y, z in points]
    upper = [(x, y, z+1.012) for x, y, z in points]
    p, c = pair((lower, cells), (upper, cells))
    contact = dict(type="deformable", search_distance=1, penalty=4000, friction=.3,
                   tangential_penalty=1000, faces=[[8, 9, 13, 12]], master_faces=[[3, 7, 6, 2]])
    return dict(model="linear", young=1000, poisson=0, density=2, points=p, cells=c, steps=30,
                dt=.005, output_interval=1, velocity=[[i, .35, 0, -1] for i in range(8, 16)],
                contact=contact)


def diff(a, b):
    return [x-y for x, y in zip(a, b)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def block_balance(cid, lengths, points, nodes, elements, model):
    """Independent rectangular-cell projection, internal force and nodal dynamics."""
    ids = range(8*cid, 8*cid+8)
    volume = math.prod(lengths)
    center = [sum(points[i][d] for i in ids)/8 for d in range(3)]
    offset = {i: diff(points[i], center) for i in ids}
    g = {i: [offset[i][d]/(2*lengths[d]**2) for d in range(3)] for i in ids}
    mean = [sum(nodes[i][0][d] for i in ids)/8 for d in range(3)]
    h = [[sum(nodes[i][0][d]*g[i][k] for i in ids) for k in range(3)] for d in range(3)]
    f = [[h[d][k]+(d == k) for k in range(3)] for d in range(3)]
    j = dot(f[0], cross(f[1], f[2]))
    if model == "neo_hookean":
        # With nu=0 the volumetric log-squared term vanishes.
        cof = [cross(f[d-2], f[d-1]) for d in range(3)]
        piola = [[500*(f[d][k]-cof[d][k]/j) for k in range(3)] for d in range(3)]
        stress = [[500*(dot(a, b)-(d == k))/j for k, b in enumerate(f)] for d, a in enumerate(f)]
        strain = 250*volume*(sum(dot(a, a) for a in f)-3-2*math.log(j))
    else:
        piola = stress = [[500*(h[d][k]+h[k][d]) for k in range(3)] for d in range(3)]
        strain = .5*volume*sum(dot(a, b) for a, b in zip(h, stress))
    close(elements[cid], (j, *sum(stress, [])), f"impact cell {cid} stress")
    # On a rectangular cell the affine projector is orthogonal. Thus
    # (I-P)^T(I-P)u is simply u minus its mean and affine part.
    alpha = 1000*volume**(1/3)
    kinetic = 0.
    for i in ids:
        u, v, a, reaction, contact = nodes[i]
        close(reaction, ZERO, "reaction on free body")
        r = diff(diff(u, mean), [dot(d, offset[i]) for d in h])
        strain += .5*alpha*dot(r, r)
        kinetic += .5*(volume/4)*dot(v, v)
        internal = [volume*dot(s, g[i])+alpha*q for s, q in zip(piola, r)]
        close([fi+volume*ai/4 for fi, ai in zip(internal, a)], contact, f"impact equilibrium {i}")
    return j, strain, kinetic


def impact_contact(row, nodes, x, measures):
    # Reflection symmetry in y keeps the four moving master nodes coplanar.
    n = cross(diff(x[7], x[3]), diff(x[2], x[3]))
    n = [a/math.hypot(*n) for a in n]
    close([dot(n, diff(x[6], x[3]))], [0], "master planarity", 1e-10)
    normal = friction = stored = 0.
    active = saturated = 0
    for i in (8, 9, 12, 13):
        depth = max(0., -dot(n, diff(x[i], x[3])))
        force = nodes[i][4]
        fn = 4000*depth/4
        close([dot(n, force)], [fn], f"normal force {i}")
        ft = math.hypot(*diff(force, [fn*a for a in n]))
        require(ft <= .3*fn+1e-8, f"Coulomb bound {i}")
        active += depth > 0
        saturated += fn > 0 and abs(ft-.3*fn) < 1e-8
        normal += fn
        friction += ft
        stored += .5*(fn*depth + ft*ft/250)
    for i in (0, 1, 4, 5, 10, 11, 14, 15):
        close(nodes[i][4], ZERO, f"off-patch contact {i}")
    for values in ([nodes[i][4] for i in nodes], [cross(x[i], nodes[i][4]) for i in nodes]):
        close(list(map(sum, zip(*values))), ZERO, "contact resultant and moment")
    j, strain, kinetic = zip(*measures)
    energies(row, min(j), sum(strain), sum(kinetic), stored, normal, active)
    close([row["friction_force"]], [friction], "tangential resultant")
    require(row["sliding_nodes"] == saturated, f"sliding nodes at step {row['step']}")
    loss = row["friction_dissipation"]
    require(loss >= 0 and (loss > 0) == (saturated > 0), f"friction loss at step {row['step']}")


def collision(case, rows, frames):
    points = case["points"]
    dt = case["dt"]
    previous = {i: (ZERO, ZERO if i < 8 else (.35, 0, -1), ZERO, ZERO, ZERO) for i in range(16)}
    for step, row in enumerate(rows, 1):
        nodes, elements = frames[step]
        x = {}
        for i, (u, v, a, _, _) in nodes.items():
            r, w, b = previous[i][:3]
            close(diff(u, r), [dt*(s+t)/2 for s, t in zip(v, w)], f"Newmark u {i}", 1e-10)
            close(diff(v, w), [dt*(s+t)/2 for s, t in zip(a, b)], f"Newmark v {i}", 1e-10)
            x[i] = [p+d for p, d in zip(points[i], u)]
        bounds = [max(math.hypot(*nodes[i][0]) for i in ids) for ids in (range(8), range(8, 16))]
        require(sum(bounds) < case["contact"]["search_distance"], "impact exceeds search bound")
        measures = []
        for cid, lengths in enumerate(((2, 1.5, 1), (1, 1, 1))):
            measures.append(block_balance(cid, lengths, points, nodes, elements, case["model"]))
            ids = range(8*cid, 8*cid+8)
            mass = math.prod(lengths)/4
            momentum = [mass*sum(nodes[i][1][d]-previous[i][1][d] for i in ids) for d in range(3)]
            impulse = [.5*dt*sum(nodes[i][4][d]+previous[i][4][d] for i in ids) for d in range(3)]
            close(momentum, impulse, f"body {cid} impulse", 1e-9)
        impact_contact(row, nodes, x, measures)
        previous = nodes
    require(rows[0]["active_nodes"] == rows[-1]["active_nodes"] == 0, "expected impact and release")
    require(any(r["sliding_nodes"] > 0 for r in rows), "no sliding in collision")
    require(any(r["friction_force"] > 0 and r["sliding_nodes"] == 0 for r in rows), "no sticking")


def verify(launch, path, shape, steps, check, ranks, dynamic=None, materials=None):
    output = launch(path, ranks)
    rows = history(output, steps, dynamic["dt"] if dynamic else 0)
    samples = ET.parse(output.with_suffix(".pvd")).findall("Collection/DataSet")
    require(len(samples) == steps, "expected every accepted frame")
    frames = {}
    for i, (sample, row) in enumerate(zip(samples, rows), 1):
        close([float(sample.get("timestep"))], [row["time"]], "frame time")
        frame = output.parent / sample.get("file")
        require(i != steps or frame == output, "last frame")
        frames[i] = fields(frame, ranks, shape, materials)
        if not dynamic:
            check(row, *frames[i])
    if dynamic:
        check(dynamic, rows, frames)
    print(f"{path.stem} ranks={ranks} peak_normal={max(r['contact_force'] for r in rows):.9g} "
          f"peak_friction={max(r['friction_force'] for r in rows):.9g} "
          f"dissipated={sum(r['friction_dissipation'] for r in rows):.9g}", flush=True)
    return rows, frames


def contact_shells(launch, work, impact):
    # Compare the same projected bulk law on both sides. At free flight
    # Newton can converge before requesting a Jacobian.
    for name, shape, steps, dt, check in (
            ("friction", mesh(1), 4, 0, plane),
            ("bodies", blocks(), 8, 0, compression),
            ("loaded_pinch", u_shape(), 1, 0, lambda *a: pinch(*a, loaded=True)),
            ("sliding_impact", (impact["points"], impact["cells"]), impact["steps"], impact["dt"], None)):
        if name == "loaded_pinch":
            data = json.loads(loaded_pinch(work / "pinch.json").read_text())
            data.update(formulation="sfvem")
            source = json.dumps(data)
        else:
            source = (CASES / f"{name}.yaml").read_text()+"\nformulation: sfvem\n"
        for mode in ("reference", "assembled", "jacobi"):
            shell = mode != "reference"
            case = work / f"{name}_{mode}.yaml"
            if name == "loaded_pinch":
                data = json.loads(source)
                if shell:
                    data.update(matrix_free=True, matrix_free_pc=mode)
                case.write_text(json.dumps(data))
            else:
                case.write_text(source+(f"matrix_free: true\nmatrix_free_pc: {mode}\n" if shell else ""))
            ranks = 2 if shell else 1
            output = launch(case, ranks)
            rows = history(output, steps, dt, shell, mode == "jacobi", allow_idle=True)
            samples = ET.parse(output.with_suffix(".pvd")).findall("Collection/DataSet")
            require(len(samples) == steps, "missing contact frame")
            frames = {}
            for step, (frame, row) in enumerate(zip(samples, rows), 1):
                minima = {}
                frames[step] = fields(output.parent / frame.get("file"), ranks, shape, order=2,
                                      sampled_minima=minima)
                close([min(minima.values())], [row["min_J"]], "contact sampled minimum J")
                if check:
                    check(row, *frames[step])
            if not shell:
                ref = rows, frames
                continue
            compare(ref, (rows, frames))
            for a, b in zip(ref[0], rows):
                close([a[k] for k in FRICTION], [b[k] for k in FRICTION], "projected friction")
            calls = sum(r["matrix_free_actions"] for r in rows)
            require(calls > 0 and any(r["active_nodes"] > 0 for r in rows), "missing contact or Jv")
            if dt:
                require(any(r["sliding_nodes"] for r in rows) and not rows[-1]["active_nodes"],
                        "expected sliding and release")
            print(f"{case.stem} ranks={ranks} actions={calls:g}", flush=True)


def sliding_patch():
    # The right face penetrates the zero-gap stop by .025*t. Each corner
    # can sustain a friction force of at most .2*50*t/4.
    # Balance the Coulomb traction on three free corners to keep the
    # displacement affine. The fourth lies on both symmetry planes.
    points, cells = mesh(2)
    fixed = [[i, d, .145 if d == 0 else 0] for i, point in enumerate(points)
             for d, x in enumerate(point) if x == 0]
    diag = 2.5/math.sqrt(2)
    return dict(points=points, cells=cells, dirichlet=fixed, model="linear", young=1200, poisson=.5,
                formulation="sfvem", incompressible=True, steps=3, output_interval=1,
                traction=[dict(face=[8, 9, 10, 11], value=[-22, 0, 0])],
                loads=[[9, 0, 2.5, 0], [10, 0, diag, diag], [11, 0, 0, 2.5]],
                contact=dict(normal=[-1, 0, 0], offset=-2, penalty=2000, faces=[[8, 9, 10, 11]],
                             friction=.2, tangential_penalty=1000))


def mixed_frame(path, ranks, row, sliding, enriched):
    t = row["time"]
    require(row["pressure_dofs"] == 2 and row["volume_constraint"] < 1.e-10,
            "expected two independent volume constraints")
    if sliding:
        # Linear incompressibility enforces div u = 0. J remains geometric.
        drive, axial, lateral = .145*t, -.06*t, .03*t
        normal, shear, stress = 50*t, 2.5*t, -72*t
        j, energy = (1+axial)*(1+lateral)**2, stress*axial
        # Each returned spring extends by .01*t. Dissipation uses slip
        # in this increment, including the diagonal corner's longer path.
        loss = shear*(.03*(2+math.sqrt(2))-3*.01)/3
        friction_summary(row, 3*shear, loss, 3)
        energies(row, j, energy, penalty=.5*(normal*.025*t+3*shear*.01*t), force=normal, active=4)
    else:
        # Neo-Hookean nominal traction plus the stop force balances the
        # applied traction. The two free sides set the pressure datum.
        drive, shear, j = .18*t, 0., 1.
        lo, hi = .5, 1.
        for _ in range(60):
            stretch = .5*(lo+hi)
            normal = 5000*max(0., drive+2*(stretch-1)-.07)
            if 400*(stretch-stretch**-2)+normal < -24*t:
                lo = stretch
            else:
                hi = stretch
        axial, lateral = stretch-1, stretch**(-.5)-1
        stress = -stretch*(24*t+normal)
        energy = 400*(stretch**2+2/stretch-3)
        friction_summary(row)
        energies(row, 1., energy, penalty=normal**2/10000, force=normal, active=4 if normal else 0)
    shape = mesh(2)
    if enriched:
        shape = enriched_mesh(*shape)
    nodes, elements = fields(path, ranks, shape, order=2, pressures=[-stress/3]*2,
                             original_points=12 if enriched else None)
    cell_check(elements, j, xx=stress)
    support = (22 if sliding else 24)*t+normal
    # This also checks the free shared center against the affine field.
    for i, (x, y, z) in enumerate(shape[0]):
        tangential = shear/math.hypot(y, z) if y or z else 0.
        node_check(nodes, i, (drive+axial*x, lateral*y, lateral*z),
                   reaction=(support/4 if x == 0 else 0, 0, 0),
                   contact=(-normal/4, -tangential*y, -tangential*z) if x == 2 else ZERO)
    return nodes, elements


def mixed_contact(launch, work):
    source = CASES / "sfvem_incompressible_contact.yaml"
    cases = [(e, s) for e in (False, True, "normal") for s in (False, True)]
    cases.append(("follower", False))  # The sliding patch uses small-strain linear elasticity.
    for enriched, sliding in cases:
        normal = enriched in ("normal", "follower")
        name = "mixed_sliding" if sliding else source.stem
        if enriched:
            name += f"_{enriched}" if normal else "_enriched"
        modes = ("reference", "gamg") if enriched else ("reference", "assembled", "gamg")
        for mode in modes:
            shell = mode != "reference"
            ranks = 2 if shell else 1
            case = work / f"{name}_{mode}.yaml"
            if sliding:
                data = sliding_patch()
                if enriched:
                    data.update(formulation="sfvem_adaptive", enrich_internal_faces=enriched)
                if shell:
                    data.update(matrix_free=True, matrix_free_pc=mode)
                case.write_text(json.dumps(data))
            elif mode == "gamg" and not enriched:
                case = source
            else:
                text = source.read_text()
                if enriched:
                    text += f"\nenrich_internal_faces: {str(enriched).lower()}\n"
                if shell:
                    text = text.replace("matrix_free_pc: gamg", f"matrix_free_pc: {mode}")
                else:
                    text = "\n".join(line for line in text.splitlines() if not line.startswith("matrix_free"))
                case.write_text(text)
            reports = []
            output = launch(case, ranks, reports=reports if mode == "gamg" else None)
            rows = history(output, 3, 0, shell)
            frames = ET.parse(output.with_suffix(".pvd")).findall("Collection/DataSet")
            require(len(frames) == len(rows), "missing mixed contact frame")
            states = {i: mixed_frame(output.parent/frame.get("file"), ranks, row, sliding, enriched)
                      for i, (row, frame) in enumerate(zip(rows, frames), 1)}
            if mode == "gamg":
                require(len(reports) == len(rows) and all(
                    int(s["dofs"]) == (39 if normal else 41 if enriched else 38) and
                    int(s["gamg_levels"]) >= 1 and int(s["gamg_modes"]) > 0 and
                    int(s["gamg_block_size"]) == (1 if normal else 3) and int(s["pressure_mass"]) == 1
                    for s in reports),
                    "missing displacement GAMG or pressure mass block")
            if shell:
                compare(reference, (rows, states))
            else:
                reference = rows, states
            print(f"{case.stem} ranks={ranks} actions={sum(r['matrix_free_actions'] for r in rows):g} "
                  f"normal={rows[-1]['contact_force']:.10g} sliding={rows[-1]['sliding_nodes']:g} "
                  f"max_constraint={max(r['volume_constraint'] for r in rows):.3g}", flush=True)


def mixed_bodies(launch, work):
    # A 2 x 2 master and a 1 x 1 slave have different pressures. Doubling
    # the slave modulus keeps their centres aligned under lateral expansion.
    unit, cells = mesh(1)
    points, cells = pair(([(2*x, 2*y, z) for x, y, z in unit], cells),
                         ([(.5+x, .5+y, 1.02+z) for x, y, z in unit], cells))
    fixed = [[i, k, 0] for i, p in enumerate(points) for k in (0, 1) if p[k] == (0 if i < 8 else .5)]
    fixed += [[i, 2, -.065 if z > 2 else 0] for i, (_, _, z) in enumerate(points) if z == 0 or z > 2]
    problem = dict(points=points, cells=cells, dirichlet=fixed, steps=4, output_interval=1,
                   formulation="sfvem_adaptive", incompressible=True, cell_materials=[0, 1],
                   materials=[dict(model="linear", young=e, poisson=.5) for e in (1200, 2400)],
                   contact=dict(type="deformable", search_distance=.2, penalty=2000,
                                faces=[[8, 9, 13, 12]], master_faces=[[2, 3, 7, 6]]))
    for mode in ("reference", "assembled", "gamg"):
        shell = mode != "reference"
        ranks = 2 if shell else 1
        case = work / f"mixed_bodies_{mode}.yaml"
        config = dict(problem, matrix_free=True, matrix_free_pc=mode) if shell else problem
        case.write_text(json.dumps(config))
        path = launch(case, ranks)
        rows = history(path, 4, 0, shell)
        frames = ET.parse(path.with_suffix(".pvd")).findall("Collection/DataSet")
        require(len(frames) == len(rows), "missing two-body frame")
        states = {}
        for step, (row, frame) in enumerate(zip(rows, frames), 1):
            require(row["pressure_dofs"] == 2 and row["volume_constraint"] < 1.e-10, "mixed body constraints")
            approach = .065*row["time"]
            force = max(0., approach-.02)/(1/4800+1/2400+1/2000)
            strain = (force/4800, force/2400)
            jac = [(1-e)*(1+e/2)**2 for e in strain]
            energies(row, min(jac), .5*force*sum(strain), penalty=force**2/4000,
                     force=force, active=4 if force else 0)
            friction_summary(row)
            nodes, elements = fields(path.parent/frame.get("file"), ranks, (points, cells), (0, 1),
                                     order=2, pressures=[force/12, force/3])
            for k, stress in enumerate((-force/4, -force)):
                cell_check({k: elements[k]}, jac[k], zz=stress)
            for i, (x, y, z) in enumerate(points):
                top = i >= 8
                e, origin = strain[top], .5 if top else 0
                uz = -approach+e*(2.02-z) if top else -e*z
                held = z == 0 or z > 2
                f = force/4 if top else -force/4
                node_check(nodes, i, (e*(x-origin)/2, e*(y-origin)/2, uz),
                           reaction=(0, 0, -f if held else 0), contact=(0, 0, 0 if held else f))
            states[step] = nodes, elements
        if shell:
            compare(reference, (rows, states))
        else:
            reference = rows, states
        print(f"{case.stem} ranks={ranks} actions={sum(r['matrix_free_actions'] for r in rows):g} "
              f"normal={rows[-1]['contact_force']:.10g} "
              f"max_constraint={max(r['volume_constraint'] for r in rows):.3g}", flush=True)


def rejections(launch, work, impact):
    base = impact["contact"]
    invalid = (
        ("friction_without_stiffness", dict(tangential_penalty=0)),
        ("negative_friction", dict(friction=-.1)),
        ("wrong_self", dict(type="self")),
        ("same_body", dict(master_faces=[[10, 11, 15, 14]])),
        ("shared_corner", dict(type="self", master_faces=[[8, 9, 10, 11]])),
        ("repeated_master", dict(master_faces=base["master_faces"]*2)),
        ("no_candidates", dict(search_distance=.001)),
        ("motion_bound", dict(search_distance=.013)),
    )
    for name, change in invalid:
        path = work / f"{name}.yaml"
        path.write_text(json.dumps(dict(impact, contact=dict(base, **change))))
        launch(path, 2 if name == "wrong_self" else 1, reject=True)
    # The projected J is positive, yet two sectors of the top quad turn over.
    fixed = [[i, k, (-1.7, -1.275, 0)[k] if i == 6 else 0]
             for i in range(16) for k in range(3)]
    path = work / "folded_master.yaml"
    path.write_text(json.dumps(dict(points=impact["points"], cells=impact["cells"], model="linear",
                                    young=1000, poisson=0, dirichlet=fixed,
                                    contact=dict(base, search_distance=3))))
    launch(path, 2, reject=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="vem3d-interfaces-") as tmp:
        work = Path(tmp)

        def launch(case, ranks, reject=False, reports=None):
            output = work / f"{case.stem}_{ranks}.pvtu"
            cmd = [args.executable.resolve(), case, output]
            if reports is not None:
                cmd.append("-solver_report")
            if ranks > 1:
                cmd = [args.mpiexec, "-n", str(ranks), *cmd]
            result = subprocess.run(cmd, cwd=work, text=True, timeout=60,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if reject:
                require(result.returncode > 0 and "eonsim-vem3d:" in result.stdout and not output.exists(),
                        f"expected {case.stem} rejection: {result.stdout}")
                print(f"rejected {case.stem}", flush=True)
            else:
                require(result.returncode == 0, f"{case} failed: {result.stdout}")
                if reports is not None:
                    reports.extend(dict(item.split("=", 1) for item in line.split()[1:] if "=" in item)
                                   for line in result.stdout.splitlines() if line.startswith("solver_report "))
            return output

        impact = impact_case()
        path = work / "linear_impact.yaml"
        path.write_text(json.dumps(impact))
        shape_impact = (impact["points"], impact["cells"])
        for source, shape, steps, check, extra, dynamic in (
            (CASES / "friction.yaml", mesh(1), 4, plane, (), None),
            (CASES / "bodies.yaml", blocks(), 8, compression, (2, 4), None),
            (CASES / "self_contact.yaml", u_shape(), 4, pinch, (2,), None),
            (loaded_pinch(work / "loaded_pinch.yaml"), u_shape(), 1,
             lambda *data: pinch(*data, loaded=True), (2,), None),
            (path, shape_impact, impact["steps"], collision, (2,), impact),
            (CASES / "sliding_impact.yaml", shape_impact, impact["steps"], collision, (2,),
             dict(impact, model="neo_hookean")),
        ):
            serial = verify(launch, source, shape, steps, check, 1, dynamic)
            for ranks in extra:
                other = verify(launch, source, shape, steps, check, ranks, dynamic)
                compare(serial, other)
                for a, b in zip(serial[0], other[0]):
                    close([a[k] for k in FRICTION], [b[k] for k in FRICTION], "MPI friction history")
        # Across two ranks the softer master and stiffer slave reside on
        # different ranks. Each rank sees two cells with one shared material.
        heterogeneous = work / "different_bodies.yaml"
        points, cells = blocks()
        fixed = [[i, d, 0] for i in range(len(points)) for d in (0, 1)]
        fixed += [[i, 2, -.13 if z > 2 else 0] for i, (_, _, z) in enumerate(points) if z == 0 or z > 2]
        contact = dict(type="deformable", search_distance=1, penalty=5000,
                       faces=[[12, 13, 17, 16], [16, 17, 21, 20]],
                       master_faces=[[2, 3, 7, 6], [6, 7, 11, 10]])
        heterogeneous.write_text(json.dumps(dict(
            points=points, cells=cells, dirichlet=fixed, contact=contact, steps=8, output_interval=1,
            materials=[dict(model="linear", young=e, poisson=0) for e in (1000, 2000)],
            cell_materials=[0, 0, 1, 1])))
        verify(launch, heterogeneous, blocks(), 8, lambda *data: compression(*data, upper_modulus=2000),
               2, materials=(0, 0, 1, 1))
        contact_shells(launch, work, impact)
        mixed_contact(launch, work)
        mixed_bodies(launch, work)
        rejections(launch, work, impact)


if __name__ == "__main__":
    main()
