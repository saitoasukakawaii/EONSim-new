"""Independent static and Newmark references for the distributed polyhedral solver."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET


CASES = Path(__file__).resolve().parents[1] / "cases/vem3d"
POINT_FIELDS = ("displacement", "velocity", "acceleration", "reaction", "contact_force")
HISTORY = ("min_J", "strain_energy", "kinetic_energy", "contact_energy", "contact_force", "active_nodes")
ZERO = (0, 0, 0)


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def close(actual, expected, label, atol=2e-8):
    require(len(actual) == len(expected), f"{label}: array length")
    for a, e in zip(actual, expected):
        require(math.isclose(a, e, rel_tol=2e-9, abs_tol=atol), f"{label}: got {a}, expected {e}")


def mesh(n):
    """Reference extrusion, specified independently of the YAML face numbering."""
    if n == "oblique":
        points, cells = mesh(2)
        return [(x, .8*y+.6*z, .8*z-.6*y) for x, y, z in points], cells
    if n == "shaft":
        ring = [(math.cos(i*math.tau/5), math.sin(i*math.tau/5)) for i in range(5)]
        points = [(x, y, z/4) for z in range(5) for x, y in ring]
        n = 4
    elif n == "octagon":
        ring = [(math.cos(i*math.tau/8), math.sin(i*math.tau/8)) for i in range(8)]
        points = [(x, y, z) for z in (0, 1) for x, y in ring]
        n = 1
    elif n == "star":
        ring = [(0, 0), (3, 0), (3, 2), (2, 2), (2, 3), (0, 3)]
        points = [(x, y, z) for z in (0, 1) for x, y in ring]
        n = 1
    elif n == "prism":
        ring = [(0, 0), (2, 0), (2, 1), (1, 2), (0, 1)]
        points = [(x, y, z) for z in (0, 2) for x, y in ring]
        n = 1
    else:
        ring = [(0, 0), (1, 0), (1, 1), (0, 1)]
        points = [(x, y, z) for x in range(n+1) for y, z in ring]
    width = len(ring)
    cells = []
    for i in range(n):
        a = list(range(i*width, (i+1)*width))
        b = [k+width for k in a]
        cells.append([a, b] + [[a[j-1], a[j], b[j], b[j-1]] for j in range(width)])
    return points, cells


def enriched_mesh(points, cells):
    """Build the expected VTK topology independently of cell and face traversal order."""
    uses = {}
    for cell in cells:
        for face in cell:
            key = tuple(sorted(face))
            uses[key] = uses.get(key, 0)+1
    vertices = list(points)
    centers = {}
    for key in sorted(uses):
        if uses[key] == 2:
            centers[key] = len(vertices)
            vertices.append(tuple(sum(points[i][d] for i in key)/len(key) for d in range(3)))
    result = []
    for cell in cells:
        faces = []
        for face in cell:
            center = centers.get(tuple(sorted(face)))
            if center is None:
                faces.append(face)
            else:
                faces.extend([face[j-1], v, center] for j, v in enumerate(face))
        result.append(faces)
    return vertices, result


def array(piece, section, name, count, width=1, dtype=float):
    selector = f"[@Name='{name}']" if name else ""
    data = piece.find(f"{section}/DataArray{selector}")
    require(data is not None and data.get("format") == "ascii", f"missing ASCII {section}/{name}")
    require(int(data.get("NumberOfComponents", "1")) == width, f"{name} width")
    values = list(map(dtype, (data.text or "").split()))
    require(len(values) == count*width and all(map(math.isfinite, values)), f"bad {section}/{name}")
    return values if width == 1 else list(zip(*[iter(values)]*width))


def topology(piece, gids, ids, cells, points, star=False):
    """Check VTK_POLYHEDRON face streams in local numbering, including shared faces."""
    def data(name, n):
        return array(piece, "Cells", name, n, dtype=int)

    def mean(indices):
        return tuple(sum(points[i][d] for i in indices)/len(indices) for d in range(3))

    count = len(ids)
    require(data("types", count) == [42]*count, "lost polyhedra")
    offsets = data("offsets", count)
    ends = data("faceoffsets", count)
    conn = data("connectivity", offsets[-1] if count else 0)
    faces = data("faces", ends[-1] if count else 0)
    start = pos = 0
    for cid, stop, end in zip(ids, offsets, ends):
        expected = cells[cid]
        vertices = set().union(*expected)
        local = conn[start:stop]
        require(all(0 <= i < len(gids) for i in local) and len(local) == len(vertices)
                and {gids[i] for i in local} == vertices, f"cell {cid} connectivity")
        start = stop
        require(faces[pos] == len(expected), f"cell {cid} face count")
        pos += 1
        # A vertex outside a triangular facet may lie on the same parent
        # polygon. The vertex mean is strictly inside these convex or
        # mean-star-shaped fixtures, even with coplanar subdivisions.
        inside = mean(vertices)
        rings = []
        for _ in expected:
            size = faces[pos]
            indices = faces[pos+1:pos+1+size]
            pos += 1+size
            require(size >= 3 and set(indices) <= set(local), f"cell {cid} invalid face")
            face = [gids[i] for i in indices]
            rings.append(sorted(face))
            # Keep the corner-triangle test for convex fixtures. At a reflex
            # corner the sign flips, so check each face-center fan triangle
            # against the cell's star center for the concave fixture.
            center = mean(face) if star else None
            for j in range(size):
                origin = center if star else points[face[j-2]]
                a, b, c = [[p-q for p, q in zip(x, origin)] for x in (points[face[j-1]], points[face[j]], inside)]
                det = sum(c[k]*(a[k-2]*b[k-1]-a[k-1]*b[k-2]) for k in range(3))
                require(det < 0, f"cell {cid} invalid winding {face}")
        require(pos == end and sorted(rings) == sorted(map(sorted, expected)), f"cell {cid} faces")


def fields(path, ranks, shape, materials=None, expected_minima=None, sampled_minima=None,
           order=0, pressures=None, stretches=None, original_points=None, fan_minima=None):
    points, cells = shape if isinstance(shape, tuple) else mesh(shape)
    grid = ET.parse(path).find("PUnstructuredGrid")
    for name, dtype in (("material_id", "Int32"), ("J_min", "Float64"),
                        ("projection_order", "Int32"), ("pressure", "Float64"),
                        ("fiber_stretch", "Float64"), ("sheet_stretch", "Float64")):
        require(grid.find(f"PCellData/PDataArray[@Name='{name}'][@type='{dtype}']") is not None,
                f"missing PVTU {name}")
    for name in ("J_boundary", "J_fan_min"):
        present = grid.find(f"PCellData/PDataArray[@Name='{name}'][@type='Float64']") is not None
        require(present == (fan_minima is not None), f"unexpected PVTU schema for {name}")
    if original_points is not None:
        require(grid.find("PPointData/PDataArray[@Name='internal_face_node'][@type='Int32']") is not None,
                "missing PVTU internal_face_node")
    sources = [p.attrib["Source"] for p in grid.findall("Piece")]
    require(len(sources) == len(set(sources)) == ranks, "PVTU partition count")
    nodes, elements = {}, {}
    for src in sources:
        piece = ET.parse(path.parent / src).find("UnstructuredGrid/Piece")
        n, m = int(piece.get("NumberOfPoints")), int(piece.get("NumberOfCells"))
        gids = array(piece, "PointData", "GlobalId", n, dtype=int)
        if original_points is not None:
            require(piece.find("PointData/DataArray[@Name='internal_face_node'][@type='Int32']") is not None,
                    f"{src} missing internal_face_node")
            require(array(piece, "PointData", "internal_face_node", n, dtype=int) ==
                    [int(i >= original_points) for i in gids], f"{src} internal face node mask")
        ids = array(piece, "CellData", "GlobalId", m, dtype=int)
        require(len(set(gids)) == n and set(gids) <= set(range(len(points))), f"{src} point IDs")
        require(len(set(ids)) == m and set(ids) <= set(range(len(cells))), f"{src} cell IDs")
        expected = [materials[i] for i in ids] if materials is not None else [0]*m
        require(array(piece, "CellData", "material_id", m, dtype=int) == expected, f"{src} material IDs")
        orders = array(piece, "CellData", "projection_order", m, dtype=int)
        expected_orders = [order[i] for i in ids] if isinstance(order, list) else [order]*m
        require(orders == expected_orders, f"{src} unexpected projection order {orders}")
        expected = [pressures[i] for i in ids] if pressures is not None else [0]*m
        close(array(piece, "CellData", "pressure", m), expected, f"{src} pressure")
        if stretches is not None:
            for d, name in enumerate(("fiber_stretch", "sheet_stretch")):
                close(array(piece, "CellData", name, m), [stretches[i][d] for i in ids], f"{src} {name}")
        topology(piece, gids, ids, cells, points, star=shape == "star")
        xyz = array(piece, "Points", "", n, 3)
        vectors = [array(piece, "PointData", name, n, 3) for name in POINT_FIELDS]
        for i, gid in enumerate(gids):
            close(xyz[i], points[gid], f"{src} point {gid}", 1e-13)
            value = tuple(x[i] for x in vectors)
            if gid in nodes:
                for actual, other in zip(value, nodes[gid]):
                    close(actual, other, f"{src} shared node {gid}", 1e-11)
            nodes[gid] = value
        if fan_minima is not None:
            close(array(piece, "CellData", "J_boundary", m), [1]*m, f"{src} closed volumes", 1e-10)
            close(array(piece, "CellData", "J_fan_min", m), [fan_minima[i] for i in ids], f"{src} fan minima")
        jac = array(piece, "CellData", "J", m)
        minima = array(piece, "CellData", "J_min", m)
        if sampled_minima is not None:
            require(all(0 < v <= j+1.e-12 for v, j in zip(minima, jac)), f"{src} sampled J range")
            sampled_minima.update(zip(ids, minima))
        else:
            # Standard VEM and affine SFVEM patches have a constant projected J.
            expected = jac if expected_minima is None else [expected_minima[i] for i in ids]
            close(minima, expected, f"{src} minimum quadrature J", 1e-10)
        stress = array(piece, "CellData", "cauchy", m, 9)
        for cid, j, s in zip(ids, jac, stress):
            require(cid not in elements, f"cell {cid} emitted twice")
            elements[cid] = (j, *s)
    require(len(nodes) == len(points) and len(elements) == len(cells), "incomplete distributed output")
    return nodes, elements


def history(path, steps, dt, matrix_free=False, jacobi=False, allow_idle=False, boundary=False):
    with path.with_suffix(".csv").open(newline="") as f:
        rows = [{key: float(v) for key, v in r.items()} for r in csv.DictReader(f)]
    require(len(rows) == steps, f"{path} expects {steps} accepted steps")
    require(("min_J_fan" in rows[0]) == boundary, f"{path} unexpected CSV schema for min_J_fan")
    for i, row in enumerate(rows, 1):
        require(all(map(math.isfinite, row.values())), f"nonfinite CSV step {i}")
        close((row["step"], row["time"]), (i, i*dt if dt else i/steps), "step/time", 1e-13)
        require(0 <= row["residual"] < 1e-6 and row["iterations"] >= 0, f"step {i} convergence")
        active = not allow_idle or row["iterations"] > 0
        actions = row["matrix_free_actions"]
        require(actions.is_integer() and (actions > 0 if matrix_free and active else actions == 0),
                f"{path} step {i} unexpected MatShell action count {actions}")
        updates = row["diagonal_updates"]
        require(updates.is_integer() and (updates > 0 if jacobi and active else updates == 0),
                f"{path} step {i} unexpected diagonal update count {updates}")
    return rows


def energies(row, j, strain, kinetic=0, penalty=0, force=0, active=0):
    close([row[k] for k in HISTORY], (j, strain, kinetic, penalty, force, active), f"step {row['step']}")


def cell_check(elements, j, xx=0, yy=0, zz=0):
    for cid, value in elements.items():
        close(value, (j, xx, 0, 0, 0, yy, 0, 0, 0, zz), f"cell {cid} J and stress")


def node_check(nodes, i, u, v=ZERO, a=ZERO, reaction=ZERO, contact=ZERO):
    for name, actual, expected in zip(POINT_FIELDS, nodes[i], (u, v, a, reaction, contact)):
        if expected is not None:
            close(actual, expected, f"node {i} {name}", 1e-9 if name == "displacement" else 2e-8)


def tension(rows, nodes, elements):
    # Invert the logarithmic Neo-Hookean nominal traction with nu=0.
    for row in rows:
        p = 225*row["time"]
        stretch = p/1000 + math.sqrt(1+(p/1000)**2)
        energies(row, stretch, 4*250*(stretch**2 - 1 - 2*math.log(stretch)))
    cell_check(elements, 1.25, xx=225)
    for i in nodes:
        node_check(nodes, i, (0.25*(i//4), 0, 0), reaction=(-225/4, 0, 0) if i < 4 else ZERO)


def layered(rows, nodes, elements, dt):
    # Along x each cross section moves as one. The interface receives half
    # the mass of each cube, giving M=diag(4,3) and K=[[5000,-4000],[-4000,4000]].
    for step, row in enumerate(rows, 1):
        u, v, a = [0.]*3, [0.]*3, [0.]*3
        if not dt:
            u[1], u[2] = .04*row["time"], .05*row["time"]
        else:
            # det(K-lambda M)=0. Each mode (1,r) undergoes an exact
            # Newmark rotation around the static response to the 40 N load.
            for sign in (-1, 1):
                lam = (31000+sign*math.sqrt(31000**2-4*12*4000000))/24
                r = (5000-4*lam)/4000
                omega = math.sqrt(lam)
                phase = step*2*math.atan(.5*dt*omega)
                amplitude = 40*r/((4+3*r*r)*lam)
                for i, mode in ((1, 1), (2, r)):
                    u[i] += amplitude*mode*(1-math.cos(phase))
                    v[i] += amplitude*mode*omega*math.sin(phase)
                    a[i] += amplitude*mode*lam*math.cos(phase)
        e0, e1 = u[1], u[2]-u[1]
        energies(row, 1+min(e0, e1), .5*(1000*e0**2+4000*e1**2), .5*(4*v[1]**2+3*v[2]**2))
    cell_check({0: elements[0]}, 1+e0, xx=1000*e0)
    cell_check({1: elements[1]}, 1+e1, xx=4000*e1)
    for i in nodes:
        j = i//4
        node_check(nodes, i, (u[j], 0, 0), (v[j], 0, 0), (a[j], 0, 0),
                   reaction=(-1000*e0/4, 0, 0) if j == 0 else ZERO)
    return (-1000*e0/3, -4000*e1/3)


def layered_cases(launch, work):
    static = CASES / "layered.yaml"
    dynamic = work / "layered_dynamic.yaml"
    dynamic.write_text(static.read_text()+"\ndt: 0.01\n")
    for case, dt in ((static, 0), (dynamic, .01)):
        for ranks in (1, 2):
            output = launch(case, ranks)
            rows = history(output, 4, dt)
            frame = fields(output, ranks, 2, materials=(1, 0))
            expected = layered(rows, *frame, dt)
            result = rows, {4: frame}
            if ranks == 1:
                serial = result
                if dt:
                    dynamic_reference, pressures = result, expected
            else:
                compare(serial, result)
            print(f"{case.stem} ranks={ranks} strain={rows[-1]['strain_energy']:.10g}", flush=True)

    # For uniaxial strain with nu=0, p=-sigma_xx/3. Retain the analytic
    # two-mode Newmark reference while exercising the shifted shell operator.
    # Four ranks leave two partitions empty during the diagonal reduction.
    for pc, ranks in (("assembled", 2), ("jacobi", 4)):
        shell = work / f"mixed_newmark_{pc}.yaml"
        shell.write_text(dynamic.read_text()+"formulation: sfvem\nmixed_pressure: true\n"
                         f"matrix_free: true\nmatrix_free_pc: {pc}\n")
        output = launch(shell, ranks)
        rows = history(output, 4, .01, matrix_free=True, jacobi=pc == "jacobi")
        frame = fields(output, ranks, 2, materials=(1, 0), order=2, pressures=pressures)
        layered(rows, *frame, .01)
        compare(dynamic_reference, (rows, {4: frame}))
        print(f"{shell.stem} ranks={ranks} updates={sum(r['diagonal_updates'] for r in rows):g}", flush=True)


def fiber_layers(launch, case, order=0):
    # F=diag(l,1,1). Nominal axial traction equals Cauchy stress. Only
    # family 6 is stretched in layer 1, with the full (not isochoric) I6.
    def reference(load, a6):
        mu, bulk = 500., 2000/3
        lo, hi = 1., 1.5
        for _ in range(60):
            stretch = (lo+hi)/2
            strain = stretch**2-1
            dev = mu/3*strain*stretch**(-5/3)
            pressure = bulk*(stretch-1)
            axial = pressure+2*dev+2*a6*stretch*strain*math.exp(2*strain**2)
            if axial < load:
                lo = stretch
            else:
                hi = stretch
        energy = (.5*mu*((stretch**2+2)*stretch**(-2/3)-3)
                  + .5*bulk*(stretch-1)**2 + a6/4*math.expm1(2*strain**2))
        return stretch, pressure-dev, energy

    output = launch(case, 2)
    for row in history(output, 3, 0):
        load = 120*row["time"]
        layers = [reference(load, a6) for a6 in (0, 200)]
        energies(row, min(x[0] for x in layers), sum(x[2] for x in layers))
    nodes, elements = fields(output, 2, 2, materials=(0, 1), order=order,
                             stretches=[(0, 0), (1, layers[1][0])])
    for cid, (stretch, lateral, _) in enumerate(layers):
        cell_check({cid: elements[cid]}, stretch, xx=load, yy=lateral, zz=lateral)
    for i, (x, y, z) in enumerate(mesh(2)[0]):
        ux = sum(layer[0]-1 for layer in layers[:x])
        # Pyy=Pzz=J*sigma_yy. Both cells supply the transverse support at x=1.
        support = sum(j*t for k, (j, t, _) in enumerate(layers) if k <= x <= k+1)/4
        node_check(nodes, i, (ux, 0, 0),
                   reaction=(-load/4 if x == 0 else 0, (2*y-1)*support, (2*z-1)*support))
    print(f"{case.stem} ranks=2 stretches={layers[0][0]:.9g},{layers[1][0]:.9g}", flush=True)


def mixed_fiber_layers(launch, work):
    # F=diag(J,1,1). Sum the two families analytically on this diagonal
    # path. In HGO the off-diagonal parts cancel by reflection symmetry.
    def response(j, modified):
        mu, bulk = 500., 7000/3
        bar = (j**(4/3), j**(-2/3), j**(-2/3))
        if modified:  # M94 and full C invariants, directions z and x
            pressure = -bulk*(1-1/j)
            volume = bulk*(j-1-math.log(j))
            families = ((.1, .1, .8), (.8, .1, .1))
            c = (j*j, 1., 1.)
        else:  # ST91 and isochoric invariants, directions (.8,+/-.6,0)
            pressure = -.5*bulk*(j-1/j)
            volume = .25*bulk*(j*j-1-2*math.log(j))
            families = ((.548, .352, .1),)*2
            c = bar
        energy = volume+.5*mu*(sum(bar)-3)
        stress = [mu*(b-sum(bar)/3)/j-pressure for b in bar]
        for d in families:  # diagonal of kappa*I+(1-3*kappa)*outer(f,f)
            stretch2 = sum(t*b for t, b in zip(d, c))
            strain = stretch2-1
            energy += 350/4*math.expm1(2*strain**2)
            scale = 700*strain*math.exp(2*strain**2)/j
            for i in range(3):
                stress[i] += scale*(c[i]*d[i]-(0 if modified else stretch2/3))
        return stress, pressure, energy

    def solve(load, modified):
        lo, hi = 1., 1.5
        for _ in range(60):
            j = (lo+hi)/2
            if response(j, modified)[0][0] < load:
                lo = j
            else:
                hi = j
        return j, *response(j, modified)

    jacobi = CASES / "sfvem_fiber_layers.yaml"
    assembled = work / "fiber_assembled.yaml"
    shell = work / "fiber_shell.yaml"
    shell.write_text(jacobi.read_text().replace("matrix_free_pc: jacobi\n", ""))
    assembled.write_text(shell.read_text().replace("matrix_free: true\n", ""))
    for case, ranks in ((assembled, 1), (shell, 2), (jacobi, 2), (jacobi, 4)):
        reports = [] if case == jacobi else None
        options = ("-nonlinear_matrix_free_pc_interval", "2") if ranks == 4 else ()
        path = launch(case, ranks, options=options, reports=reports)
        rows = history(path, 3, 0, matrix_free=case != assembled, jacobi=case == jacobi)
        if reports is not None:
            require(len(reports) == len(rows), "missing Jacobi solver report")
            for row, stats in zip(rows, reports):
                require(all(float(stats[key]) == 0 for key in ("nnz", "nnz_allocated", "jacobian_assemblies")),
                        "Jacobi allocated or assembled a sparse matrix")
                updates = int(stats["diagonal_updates"])
                require(int(stats["diagonal_entries"]) == 36 and updates == row["diagonal_updates"],
                        "wrong Jacobi storage or update count")
                calls = int(stats["jacobian_callbacks"])
                require(updates < calls if ranks == 4 else updates == calls, "Jacobi refresh interval")
        frames = ET.parse(path.with_suffix(".pvd")).findall("Collection/DataSet")
        require(len(frames) == len(rows), "missing mixed fiber step")
        snapshots = {}
        for step, (row, frame) in enumerate(zip(rows, frames), 1):
            close([float(frame.get("timestep"))], [row["time"]], "fiber PVD load factor")
            load = 300*row["time"]
            layers = [solve(load, modified) for modified in (False, True)]
            (j0, j1), stress, pressure, energy = zip(*layers)
            energies(row, min(j0, j1), sum(energy))
            # Both arrays are physical stretches, independent of kappa.
            oblique = math.hypot(.8*j0, .6)
            nodes, elements = fields(path.parent/frame.get("file"), ranks, 2, materials=(0, 1),
                                     order=2, pressures=pressure, stretches=[(oblique, oblique), (1., j1)])
            for cid, (j, sigma, _, _) in enumerate(layers):
                cell_check({cid: elements[cid]}, j, *sigma)
            for i, (x, y, z) in enumerate(mesh(2)[0]):
                # P_yy and P_zz equal J times their Cauchy components.
                incident = [k for k in range(2) if k <= x <= k+1]
                ry, rz = (sum(layers[k][0]*stress[k][d] for k in incident)/4 for d in (1, 2))
                ux = sum(t[0]-1 for t in layers[:x])
                node_check(nodes, i, (ux, 0, 0),
                           reaction=(-load/4 if x == 0 else 0, (2*y-1)*ry, (2*z-1)*rz))
            snapshots[step] = (nodes, elements)
        if ranks == 1:
            serial = rows, snapshots
        else:
            compare(serial, (rows, snapshots))
        print(f"{case.stem} ranks={ranks} J={j0:.9g},{j1:.9g} p={pressure[0]:.9g},{pressure[1]:.9g} "
              f"actions={sum(r['matrix_free_actions'] for r in rows):g} "
              f"updates={sum(r['diagonal_updates'] for r in rows):g}", flush=True)


def sfvem_twist(launch, ranks):
    # Y=y-1/2, Z=z-1/2. For u=(0,-a*x*Z,a*x*Y) the centered bilinear
    # terms have zero P1 moments. On faces where their traces are bilinear,
    # fan interpolation preserves those moments by reflection symmetry.
    # Thus the projected gradient is exact and only sigma_xy=-mu*a*Z
    # and sigma_xz=mu*a*Y (and their transposes) are nonzero.
    output = launch(CASES / "sfvem_twist.yaml", ranks)
    rows = history(output, 2, 0)
    mu = 480.
    # det(I+grad u)=1+a^2*x^2. The nearest quadrature point to each
    # left face assigns the smallest barycentric coordinate to the cube center.
    dx = .5*.04550370412564965
    for row in rows:
        # Integral of Y^2+Z^2 over the section is 1/6, so M=mu*a/6.
        torque = 4*row["time"]
        a = 6*torque/mu
        minima = [1+(a*(i+dx))**2 for i in range(2)]
        energies(row, min(minima), .5*torque*(2*a))
    nodes, elements = fields(output, ranks, 2, expected_minima=minima, order=2)
    for i in range(2):
        cell_check({i: elements[i]}, 1+a*a*(i*i+i+1/3))
    for i, (x, y, z) in enumerate(mesh(2)[0]):
        # End-face nodal first moments are (Y,Z)/12. The two side
        # faces at a corner contribute equal and opposite axial forces.
        y, z = y-.5, z-.5
        reaction = (0, mu*a*z/12, -mu*a*y/12) if x == 0 else ZERO
        node_check(nodes, i, (0, -a*x*z, a*x*y), reaction=reaction)
    print(f"sfvem_twist ranks={ranks} strain={rows[-1]['strain_energy']:.10g} "
          f"min_J={rows[-1]['min_J']:.12g}", flush=True)
    return rows, {2: (nodes, elements)}


def sfvem_shear(launch, ranks):
    # Exact isochoric Neo-Hookean solution u_z=a*x*y. With g=a*(y,x,0),
    # P=mu*(ez (x) g + g (x) ez) has zero divergence. F maps it to
    # sigma=P+mu*|g|^2 ez (x) ez. Cell averaging must retain the variance.
    output = launch(CASES / "sfvem_shear.yaml", ranks)
    rows = history(output, 2, 0)
    mu = 480.
    for row in rows:
        a = .1*row["time"]
        # Integral of x^2 + y^2 over [0,2] x [0,1]^2 is 10/3.
        energies(row, 1, mu*a*a*5/3)
    nodes, elements = fields(output, ranks, 2, order=2)
    for i, value in elements.items():
        xz, yz = mu*a/2, mu*a*(i+.5)
        zz = mu*a*a*(i*i+i+2/3)
        close(value, (1, 0, 0, xz, 0, 0, yz, xz, yz, zz), f"shear cell {i}")
    for i, (x, y, _) in enumerate(mesh(2)[0]):
        # Integral of y*N_i over x=0 is (1+y_i)/12.
        reaction = (0, 0, -mu*a*(1+y)/12) if x == 0 else ZERO
        node_check(nodes, i, (0, 0, a*x*y), reaction=reaction)
    print(f"sfvem_shear ranks={ranks} strain={rows[-1]['strain_energy']:.10g} "
          f"mean_zz={elements[0][-1]:.10g},{elements[1][-1]:.10g}", flush=True)
    return rows, {2: (nodes, elements)}


def sfvem_mixed(launch, work):
    # u_x=x*(a*Y+b), Y=y-.5. Only the mean b contributes to P0 pressure.
    # Each cube stores mu*integral(2/3*(a*Y+b)^2 + (a*x)^2/2) + K*b^2/2.
    mu, bulk, a, b = 300., 1499900., .03, -1.e-5
    axial = (bulk+4*mu/3)*b
    lateral = (bulk-2*mu/3)*b
    energy = mu*(13*a*a/9+4*b*b/3)+bulk*b*b
    min_strain = b-a*.5*(1-.04550370412564965)
    points, cells = mesh(2)
    source = CASES / "sfvem_mixed.yaml"
    shell = work / "mixed_shell.yaml"
    shell.write_text(source.read_text()+"\nmatrix_free: true\n")
    for case, ranks in ((source, 1), (source, 2), (shell, 2)):
        path = launch(case, ranks)
        rows = history(path, 2, 0, matrix_free=case == shell)
        for row in rows:
            factor = row["time"]
            energies(row, 1+factor*min_strain, energy*factor**2)
        nodes, elements = fields(path, ranks, 2, order=2, pressures=[-bulk*b]*2,
                                 expected_minima=[1+min_strain]*2)
        for cid, value in elements.items():
            shear = mu*a*(cid+.5)
            close(value, (1+b, axial, shear, 0, shear, lateral, 0, 0, 0, lateral), f"mixed cell {cid}")
        for i, (x, y, z) in enumerate(points):
            t, w = 2*y-1, 2*z-1
            # On each unit cube, first moments give int(d_x N)=s/4
            # and int(Y*d_x N)=s*t/24 for local corner signs s,t.
            # Integrate the affine stress against these gradients.
            rx = ry = rz = 0.
            for cid in range(2):
                if cid <= x <= cid+1:
                    s, center = 2*(x-cid)-1, cid+.5
                    rx += axial*s/4+mu*a*t*(7*s/72+center/4)
                    ry += lateral*t/4+mu*a*center*s/4
                    rz += lateral*w/4-mu*a*t*w/36
            node_check(nodes, i, (x*(a*(y-.5)+b), 0, 0), reaction=(rx if x == 0 else 0, ry, rz))
        result = rows, {2: (nodes, elements)}
        if ranks == 1:
            serial = result
        else:
            compare(serial, result)
        print(f"{case.stem} ranks={ranks} strain={rows[-1]['strain_energy']:.10g} "
              f"actions={sum(r['matrix_free_actions'] for r in rows):g}", flush=True)

    # Same displacement, pointwise volumetric penalty. Prescribe only
    # the ends in x. The extra axial forces cancel at the free interface.
    fixed = [[i, d, u] for i, (x, y, _) in enumerate(points)
             for d, u in enumerate((x*(a*(y-.5)+b), 0, 0)) if x != 1 or d != 0]
    loads = [[i, mu*a*(y-.5), 0, 0] for i, (x, y, _) in enumerate(points) if x == 1]
    pointwise = work / "pointwise.yaml"
    pointwise.write_text(json.dumps(dict(formulation="sfvem", model="linear", young=899.94,
                                         poisson=.4999, points=points, cells=cells, dirichlet=fixed, loads=loads)))
    path = launch(pointwise, 1)
    row, = history(path, 1, 0)
    energies(row, 1+min_strain, energy+bulk*a*a/12)
    nodes, _ = fields(path, 1, 2, order=2, expected_minima=[1+min_strain]*2)
    for i, (x, y, _) in enumerate(points):
        node_check(nodes, i, (x*(a*(y-.5)+b), 0, 0), reaction=None)


def sfvem_octagon(launch, work):
    # P2 fails the rank test on this prism. A higher-order projection
    # recovers the confined Neo-Hookean compression F=diag(1,1,l).
    points, cells = mesh("octagon")
    stretch = .99
    mu, bulk = 1200/(2*1.49), 20000.
    p = bulk*(1-stretch)
    dev = mu/3*(stretch**2-1)*stretch**(-5/3)
    traction = 2*dev-p
    fixed = [[i, d, 0] for i, (_, _, z) in enumerate(points) for d in range(3) if z == 0 or d < 2]
    problem = dict(formulation="sfvem_adaptive", max_order=6, mixed_pressure=True,
                   model="nhk_quad", young=1200, poisson=.49, points=points, cells=cells,
                   dirichlet=fixed, traction=[dict(face=cells[0][1], value=[0, 0, traction])])
    area = 2*math.sqrt(2)
    energy = .5*mu*((2+stretch**2)*stretch**(-2/3)-3)+.5*bulk*(stretch-1)**2
    # The second rank owns neither cells nor rows but participates in Jv.
    for ranks, shell in ((1, False), (2, True)):
        case = work / f"adaptive_octagon_{ranks}.yaml"
        case.write_text(json.dumps(dict(problem, matrix_free=shell)))
        path = launch(case, ranks)
        row, = history(path, 1, 0, matrix_free=shell)
        energies(row, stretch, area*energy)
        nodes, elements = fields(path, ranks, "octagon", order=4, pressures=[p])
        cell_check(elements, stretch, -p-dev, -p-dev, traction)
        for i, (_, _, z) in enumerate(points):
            node_check(nodes, i, (0, 0, z*(stretch-1)), reaction=None)
        close([sum(nodes[i][3][2] for i in range(8))], [-area*traction], "adaptive axial reaction")
        result = [row], {1: (nodes, elements)}
        if not shell:
            serial = result
        else:
            compare(serial, result)
        print(f"adaptive_octagon ranks={ranks} order=4 actions={row['matrix_free_actions']:g}", flush=True)


def sfvem_star(launch):
    # A 3x3 square with the top-right unit square removed. lambda=mu=480,
    # so the axial modulus in confined compression is 1440 Pa.
    path = launch(CASES / "sfvem_star.yaml", 2)
    row, = history(path, 1, 0, matrix_free=True)
    energies(row, .95, .5*8*72*.05)
    nodes, elements = fields(path, 2, "star", order=2, pressures=[40])
    cell_check(elements, .95, -24, -24, -72)
    points, _ = mesh("star")
    # The six triangles about (5/3,5/3) have areas 5/2,4/3,1/6,
    # 1/6,4/3,5/2. Each gives 1/3 to each endpoint and 1/3 to
    # the center, whose displacement averages all six vertices.
    bottom = (152, 124, 68, 40, 68, 124)
    for i, (_, _, z) in enumerate(points):
        x0, y0, _ = points[(i-1) % 6]
        x1, y1, _ = points[(i+1) % 6]
        reaction = (-6*(y1-y0), 6*(x1-x0), bottom[i] if z == 0 else 0)
        node_check(nodes, i, (0, 0, -.05*z), reaction=reaction)
    print(f"sfvem_star ranks=2 strain={row['strain_energy']:.10g} actions={row['matrix_free_actions']:g}", flush=True)


def incompressible(launch, work):
    # The two free lateral faces determine the hydrostatic datum.
    source = CASES / "sfvem_incompressible.yaml"
    small = work / "incompressible_linear.yaml"
    small.write_text(source.read_text().replace("nhk_quad", "linear"))
    for case in (source, small):
        for ranks in (1, 2):
            path = launch(case, ranks)
            rows = history(path, 3, 0)
            frames = ET.parse(path.with_suffix(".pvd")).findall("Collection/DataSet")
            require(len(frames) == 3, "missing incompressible frame")
            snapshots = {}
            for step, (row, frame) in enumerate(zip(rows, frames), 1):
                load = 60*step
                require(row["pressure_dofs"] == 2 and row["volume_constraint"] < 1.e-10,
                        "missing independent pressure or volume conservation")
                if case == small:
                    axial, lateral = load/1200, -load/2400
                    sigma, energy = load, load*axial
                else:
                    lo, hi = 1., 2.
                    for _ in range(60):
                        stretch = .5*(lo+hi)
                        if 400*(stretch-stretch**-2) < load:
                            lo = stretch
                        else:
                            hi = stretch
                    axial, lateral = stretch-1, stretch**(-.5)-1
                    sigma = stretch*load
                    energy = 400*(stretch**2+2/stretch-3)
                j = (1+axial)*(1+lateral)**2
                energies(row, j, energy)
                nodes, elements = fields(path.parent/frame.get("file"), ranks, 2, order=2,
                                         pressures=[-sigma/3]*2)
                cell_check(elements, j, xx=sigma)
                for i, (x, y, z) in enumerate(mesh(2)[0]):
                    node_check(nodes, i, (axial*x, lateral*y, lateral*z),
                               reaction=(-load/4 if x == 0 else 0, 0, 0))
                snapshots[step] = nodes, elements
            if ranks == 1:
                ref = rows, snapshots
            else:
                compare(ref, (rows, snapshots))
            print(f"{case.stem} ranks={ranks} p={-sigma/3:.9g} energy={row['strain_energy']:.9g} "
                  f"max_constraint={max(r['volume_constraint'] for r in rows):.3g}", flush=True)

    # Closed ends: internal pressure difference supported by a mid-plane
    # load. The right cell fixes the arbitrary constant. Reject a boundary
    # motion violating the equation removed by this gauge.
    points, cells = mesh(2)
    fixed = [[i, d, 0] for i, (x, _, _) in enumerate(points) for d in range(3) if x != 1 or d]
    problem = dict(points=points, cells=cells, dirichlet=fixed, young=1200, poisson=.5, model="linear",
                   formulation="sfvem", incompressible=True, pressure_pin=1,
                   loads=[[i, 5, 0, 0] for i in range(4, 8)])
    gauge = work / "pressure_gauge.yaml"
    gauge.write_text(json.dumps(problem))
    path = launch(gauge, 2)
    row, = history(path, 1, 0)
    energies(row, 1, 0)
    fields(path, 2, 2, order=2, pressures=[-20, 0])
    # Check that the pressure mass and symmetric constraint elimination
    # preserve the pressure datum and do not regularize the physical system.
    shell = work / "pressure_gauge_gamg.yaml"
    shell.write_text(json.dumps(dict(problem, matrix_free=True, matrix_free_pc="gamg")))
    target = launch(shell, 2)
    mg, = history(target, 1, 0, matrix_free=True)
    energies(mg, 1, 0)
    fields(target, 2, 2, order=2, pressures=[-20, 0])
    for bc in fixed:
        if bc[0] >= 8 and bc[1] == 0:
            bc[2] = .01
    bad = work / "pressure_incompatible.yaml"
    bad.write_text(json.dumps(problem))
    launch(bad, 2, "volume constraint")


def pressure_stats(case, work, executable, extra=0):
    run = subprocess.run([executable, case, "--pressure-spectrum"], cwd=work, text=True, timeout=30,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    require(run.returncode == (3 if extra else 0), f"{case} pressure spectrum failed: {run.stdout}")
    line, = [s for s in run.stdout.splitlines() if s.startswith("sfvem_pressure_spectrum ")]
    stats = dict(item.split("=", 1) for item in line.split()[1:])
    require(int(stats["extra_null"]) == extra and
            (float(stats["beta"]) == 0 if extra else float(stats["beta"]) > 0), f"{case} pressure modes")
    print(line.split(" eigenvalues=")[0], flush=True)
    return stats


def check_face_rank(case, work, executable, cells, added, gauges, components=1):
    run = subprocess.run([executable, case, "--pressure-rank"], cwd=work, text=True, timeout=30,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    require(run.returncode == 0, f"face flux graph failed: {run.stdout}")
    line, = [s for s in run.stdout.splitlines() if s.startswith("sfvem_pressure_rank ")]
    stats = dict(item.split("=", 1) for item in line.split()[1:])
    for key, value in (("cells", cells), ("internal_face_nodes", added), ("components", components),
                       ("constant_modes", gauges), ("rank", cells-gauges)):
        require(int(stats[key]) == value, f"incorrect enriched pressure rank: {line}")
    print(line, flush=True)


def enriched_pressure_jump(launch, work, executable, enrichment=True):
    # A continuous affine displacement gives different deviatoric stresses
    # in the two materials. The pressure jump preserves sigma_xx = 12 Pa.
    points, cells = mesh(2)
    fixed = [[i, k, 0] for i, p in enumerate(points) for k, x in enumerate(p) if x == 0]
    traction = [dict(face=[8, 9, 10, 11], value=[12, 0, 0])]
    for a, t in ((0, -24), (4, -60)):
        traction.append(dict(face=[a+1, a+2, a+6, a+5], value=[0, t, 0]))
        traction.append(dict(face=[a+2, a+3, a+7, a+6], value=[0, 0, t]))
    data = dict(points=points, cells=cells, dirichlet=fixed, traction=traction,
                formulation="sfvem_adaptive", incompressible=True, enrich_internal_faces=enrichment,
                materials=[dict(model="linear", young=e, poisson=.5) for e in (1200, 2400)],
                cell_materials=[0, 1])
    shape = enriched_mesh(points, cells)
    require(shape[0][12] == (1., .5, .5), "missing material interface center")
    name = "normal_pressure_jump" if enrichment == "normal" else "enriched_pressure_jump"
    for ranks in (1, 2):
        case = work / f"{name}_{ranks}.yaml"
        config = data if ranks == 1 else dict(data, matrix_free=True, matrix_free_pc="gamg")
        case.write_text(json.dumps(config))
        if ranks == 1:
            check_face_rank(case, work, executable, 2, 1, 0)
            stats = pressure_stats(case, work, executable)
            require(stats["constant_modes"] == "0" and int(stats["free_dofs"]) ==
                    (21 if enrichment == "normal" else 23), "pressure jump space or traction datum")
        path = launch(case, ranks, options=("-ksp_rtol", "1e-12") if ranks == 2 else ())
        row, = history(path, 1, 0, matrix_free=ranks == 2)
        require(row["pressure_dofs"] == 2 and row["volume_constraint"] < 1.e-10, "pressure jump constraints")
        j = 1.03*.985**2
        energies(row, j, 1.62)
        nodes, elements = fields(path, ranks, shape, (0, 1), order=2, pressures=[12, 36], original_points=12)
        for cid, t in enumerate((-24, -60)):
            cell_check({cid: elements[cid]}, j, xx=12, yy=t, zz=t)
        for i, (x, y, z) in enumerate(shape[0]):
            # Each transverse support corner carries a quarter-face load
            # from every incident layer. The free center has no reaction.
            f = (6 if x <= 1 else 0)+(15 if x >= 1 else 0)
            reaction = (-3 if x == 0 else 0, f if y == 0 else 0, f if z == 0 else 0)
            node_check(nodes, i, (.03*x, -.015*y, -.015*z), reaction=reaction)
        if ranks == 1:
            reference = [row], {1: (nodes, elements)}
        else:
            compare(reference, ([row], {1: (nodes, elements)}))
    print(f"{name} ranks=2 actions={row['matrix_free_actions']:g} "
          f"max_constraint={row['volume_constraint']:.3g}", flush=True)


def normal_shear(launch, work, shape):
    # Fully prescribed boundary, ux = gamma*y. For J = 1 and pinned p=0,
    # sigma = mu dev(F F^T), first Piola stress = sigma F^(-T).
    source = CASES / "sfvem_normal.yaml"
    launch(source, 2, "-pressure_history requires a single-rank", options=("-pressure_history",))
    direct = work / "normal_direct.yaml"
    direct.write_text("\n".join(s for s in source.read_text().splitlines() if not s.startswith("matrix_free")))
    spectra = []
    for ranks, case in ((1, direct), (2, source)):
        reports = []
        path = launch(case, ranks, reports=reports, spectra=spectra if ranks == 1 else None,
                      options=("-ksp_rtol", "1e-12") if ranks == 2 else ())
        require(len(reports) == 3 and all(int(s["dofs"]) == 101 for s in reports), "expected 81+12+8 unknowns")
        if ranks == 2:
            require(all(int(s["gamg_block_size"]) == 1 and int(s["pressure_mass"]) == 1
                        and int(s["gamg_modes"]) > 0 for s in reports), "normal-face GAMG blocks")
        rows = history(path, 3, 0, matrix_free=ranks == 2)
        frames = ET.parse(path.with_suffix(".pvd")).findall("Collection/DataSet")
        require(len(frames) == len(spectra) == 3, "missing normal shear snapshot or spectrum")
        states = {}
        # For this homogeneous shear B_y(gamma) = B_y(0) - gamma B_x(0)
        # before reducing the face columns. Keep the reference strain norm.
        expected = (.437578573, .421782977, .409943990)
        for step, (row, frame, spec) in enumerate(zip(rows, frames, spectra), 1):
            require(int(spec["step"]) == step and int(spec["cells"]) == 8 and int(spec["free_dofs"]) == 15
                    and int(spec["constant_modes"]) == 1 and int(spec["extra_null"]) == 0, "pressure history")
            close([float(spec["beta"])], [expected[step-1]], "deformed beta", 1.e-6)
            require(row["pressure_dofs"] == 8 and row["volume_constraint"] < 1.e-10, "finite shear constraints")
            gamma = .2*step
            energies(row, 1, 200*gamma**2)
            nodes, cells = fields(path.parent/frame.get("file"), ranks, shape, order=2, original_points=27)
            a, b = 400*gamma**2/3, 400*gamma
            for cid, value in cells.items():
                close(value, (1, 2*a, b, 0, b, -a, 0, 0, 0, -a), f"finite shear cell {cid}")
            for i, pt in enumerate(shape[0]):
                # Integrate traction P n over the nodal patch on each
                # exterior face. All internal vertices have zero reaction.
                dx, dy, dz = [(2*t-1)*math.prod(.5 if s == .5 else .25 for j, s in enumerate(pt) if j != d)
                              if t in (0, 1) else 0 for d, t in enumerate(pt)]
                reaction = (-a*dx+b*dy, (b+gamma*a)*dx-a*dy, -a*dz)
                node_check(nodes, i, (gamma*pt[1], 0, 0), reaction=reaction)
            states[step] = nodes, cells
        if ranks == 1:
            reference = rows, states
        else:
            compare(reference, (rows, states))
    print(f"normal_shear ranks=2 beta={[s['beta'] for s in spectra]} energy={row['strain_energy']:g} "
          f"max_constraint={max(r['volume_constraint'] for r in rows):.3g}", flush=True)


def normal_oblique(launch, work, executable):
    # Rotate a two-cube patch so that every component of its common
    # normal is nonzero. The four shared corners move 0.01 along n.
    # A linear tent integrates to A/3, so incompressibility enforces
    # u_center - shift = -0.02 n, i.e. q = -0.03, independent of its sign convention.
    vertices, cells = mesh(2)
    def rotate(x, y, z):
        return ((x-2*y-2*z)/3, (2*x+2*y-z)/3, (2*x-y+2*z)/3)

    points = [rotate(*pt) for pt in vertices]
    normal = (1/3, 2/3, 2/3)
    shift = (.02, -.01, .015)

    def motion(dx):
        return [a+dx*b for a, b in zip(shift, normal)]

    fixed = [[i, d, v] for i, (x, _, _) in enumerate(vertices)
             for d, v in enumerate(motion(.01 if x == 1 else 0))]
    shape = enriched_mesh(points, cells)
    for mode in (True, "normal"):
        case = work / f"oblique_face_{mode}.yaml"
        case.write_text(json.dumps(dict(points=points, cells=cells, dirichlet=fixed, young=1200, poisson=.5,
                            model="linear", formulation="sfvem_adaptive", incompressible=True,
                            enrich_internal_faces=mode, pressure_pin=0)))
        stats = pressure_stats(case, work, executable)
        require(int(stats["free_dofs"]) == (3 if mode is True else 1)
                and stats["constant_modes"] == "1", "oblique patch pressure kernel")
        path = launch(case, 1)
        row, = history(path, 1, 0)
        require(row["volume_constraint"] < 1.e-10 and row["strain_energy"] > 0, "oblique patch equilibrium")
        # At the interface the total reaction is p_right*A*n; by virtual
        # work the imposed displacement times this force equals 2*energy.
        pressure = 2*row["strain_energy"]/.01
        minima = {}
        nodes, elements = fields(path, 1, shape, order=2, pressures=[0, pressure],
                                 original_points=12, sampled_minima=minima)
        close([row["min_J"]], [min(minima.values())], "oblique minimum J")
        cell_check({0: elements[0]}, 1)
        cell_check({1: elements[1]}, 1, -pressure, -pressure, -pressure)
        for i, (x, _, _) in enumerate(vertices):
            node_check(nodes, i, motion(.01 if x == 1 else 0), reaction=None)
        node_check(nodes, 12, motion(-.02))
        for start, force in ((0, 0), (4, pressure), (8, -pressure)):
            total = [sum(nodes[i][3][d] for i in range(start, start+4)) for d in range(3)]
            close(total, [force*s for s in normal], "rotated section reaction")
        if mode is True:
            reference = [row], {1: (nodes, elements)}
        else:
            compare(reference, ([row], {1: (nodes, elements)}))
    print(f"normal_oblique q_abs=.03 pressure={pressure:.10g} energy={row['strain_energy']:.10g}", flush=True)

    # Fix all corners. The scalar tests a body force with both normal
    # and tangential components. Its volume weight on each side is
    # (4/9)*(1/3)/4 + 1/36 = 7/108. Thus p_right/3 = 2*(7/108)*(n dot b).
    body = (12, -3, 24)
    fixed = [[i, d, 0] for i in range(12) for d in range(3)]
    case = work / "normal_body.yaml"
    case.write_text(json.dumps(dict(points=points, cells=cells, dirichlet=fixed, young=1200, poisson=.5,
                        model="linear", formulation="sfvem_adaptive", incompressible=True, body=body,
                        enrich_internal_faces="normal", pressure_pin=0)))
    path = launch(case, 1)
    row, = history(path, 1, 0)
    energies(row, 1, 0)
    nodes, elements = fields(path, 1, shape, order=2, pressures=[0, 7], original_points=12)
    cell_check({0: elements[0]}, 1)
    cell_check({1: elements[1]}, 1, -7, -7, -7)
    node_check(nodes, 12, ZERO)
    for i, (x, y, z) in enumerate(vertices):
        # T^T distributes the center load equally to all four corners.
        # Each incident cube then contributes 1/8 of its total body force.
        area = rotate(2*x-3, 2*y-1, 2*z-1) if x else ZERO
        reaction = [-7*a/4-b*(2 if x == 1 else 1)/8 for a, b in zip(area, body)]
        node_check(nodes, i, ZERO, reaction=reaction)
    print("normal_body ranks=1 pressure=7", flush=True)


def follower_turn(launch, work, executable):
    # The fixed reference normal loses its pressure column in this patch.
    # The current face normal must follow the 90-degree rotation about y.
    case = CASES / "sfvem_follower.yaml"
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1)]
    cells = [[[0, 1, 2], [0, 1, a], [1, 2, a], [2, 0, a]] for a in (3, 4)]
    shape = enriched_mesh(points, cells)
    check_face_rank(case, work, executable, 2, 1, 1)
    spectra = []
    path = launch(case, 1, spectra=spectra)
    spec, = spectra
    require(int(spec["free_dofs"]) == 1 and int(spec["constant_modes"]) == 1
            and int(spec["extra_null"]) == 0 and float(spec["beta"]) > .4, "lost rotating face pressure")
    row, = history(path, 1, 0)
    require(row["pressure_dofs"] == 2 and row["volume_constraint"] < 1.e-10, "quarter-turn volume")
    energies(row, 1, 0)
    nodes, elements = fields(path, 1, shape, order=1, original_points=5)
    cell_check(elements, 1)
    for i, (x, _, z) in enumerate(shape[0]):
        node_check(nodes, i, (z-x, 0, -x-z))
    print(f"follower_turn beta={spec['beta']} max_constraint={row['volume_constraint']:.3g}", flush=True)


def follower_patch(launch, work):
    # Warp the shared quadrilateral. Only vertex 4, the face amplitude
    # and both pressures are free. A dead body force has a tangential
    # component at the center, so the curvature of the map matters.
    points, cells = mesh(2)
    shape = enriched_mesh(points, cells)
    origin = points[4]

    def rotate(v):
        return v[2], v[1], -v[0]

    def turn(i, u):
        relative = [x-x0 for x, x0 in zip(shape[0][i], origin)]
        moved = rotate([a+b for a, b in zip(relative, u)])
        return [a-b for a, b in zip(moved, relative)]

    # An independent six-variable dense Newton solve used the two
    # diagonals for the current area and centered differences for J.
    pressure = [-24.02974007803, 33.80461391589]
    for rotated in (False, True):
        fixed = []
        for i, (x, _, _) in enumerate(points):
            if i == 4:
                continue
            u = (.025 if x == 1 else 0., 0., 0.)
            fixed.extend([i, d, a] for d, a in enumerate(turn(i, u) if rotated else u))
        body = (12, -3, 24)
        data = dict(points=points, cells=cells, dirichlet=fixed, body=rotate(body) if rotated else body,
                    formulation="sfvem_adaptive", incompressible=True, enrich_internal_faces="follower",
                    model="nhk_quad", young=1200, poisson=.5)
        for ranks in (1, 2):
            case = work / f"follower_patch_{int(rotated)}_{ranks}.yaml"
            config = data if ranks == 1 else dict(data, matrix_free=True, matrix_free_pc="gamg")
            case.write_text(json.dumps(config))
            spectra, reports = [], []
            path = launch(case, ranks, spectra=spectra if ranks == 1 else None, reports=reports,
                          options=("-ksp_rtol", "1e-12", "-nonlinear_matrix_free_pc_interval", "2")
                          if ranks == 2 else ())
            report, = reports
            require(int(report["dofs"]) == 39, "expected 36+1+2 unknowns")
            if ranks == 1:
                spec, = spectra
                require(int(spec["free_dofs"]) == 4 and int(spec["constant_modes"]) == 0
                        and int(spec["extra_null"]) == 0 and float(spec["beta"]) > 0, "warped face rank")
            else:
                require(int(report["gamg_block_size"]) == 1 and int(report["pressure_mass"]) == 1 and
                        int(report["gamg_modes"]) > 0, "missing follower GAMG split")
                require(int(report["assembled_pc_reuses"]) > 0, "missing follower PC reuse")
            row, = history(path, 1, 0, matrix_free=ranks == 2)
            require(row["pressure_dofs"] == 2 and row["volume_constraint"] < 1.e-10, "warped face volume")
            energies(row, .960394473409, .663253437153)
            minima = {}
            nodes, elements = fields(path, ranks, shape, order=2, original_points=12, pressures=pressure,
                                     sampled_minima=minima)
            close([min(minima.values())], [row["min_J"]], "warped patch minimum J")
            close([e[0] for e in elements.values()], [1, 1], "cell mean J")
            gap = [nodes[12][0][k]-.25*sum(nodes[j][0][k] for j in range(4, 8)) for k in range(3)]
            close([math.hypot(*gap)], [.038649181138], "nonzero follower amplitude")
            if not rotated:
                node_check(nodes, 4, (-.023437541165, -.011951464839, .011951464839))
                node_check(nodes, 5, (.025, 0, 0), reaction=(14.47648695808, -.39979326439, -1.88896274156))
            else:
                # Apply the same rigid motion to the loading and all
                # prescribed positions. Forces and Cauchy stresses rotate.
                for i, (u, _, _, reaction, _) in original_nodes.items():
                    node_check(nodes, i, turn(i, u), reaction=rotate(reaction))
                for cid, (_, *sigma) in original_cells.items():
                    axes = ((2, 1), (1, 1), (0, -1))
                    stress = [a*b*sigma[3*i+j] for i, a in axes for j, b in axes]
                    close(elements[cid][1:], stress, "rotated follower stress")
            if ranks == 1:
                reference = [row], {1: (nodes, elements)}
                if not rotated:
                    original_nodes, original_cells = nodes, elements
            else:
                compare(reference, ([row], {1: (nodes, elements)}))
        print(f"follower_patch rotated={int(rotated)} ranks=2 amplitude={math.hypot(*gap):.10g} "
              f"actions={row['matrix_free_actions']:g} max_constraint={row['volume_constraint']:.3g}", flush=True)


def boundary_volume(launch, work):
    # Shear a cube and a flared frustum. The total volume is fixed, even
    # when vertex 4 slides along the common edge of the y=0 and z=0 walls.
    source = CASES / "sfvem_boundary_volume.yaml"
    pinned = work / "boundary_pin1.yaml"
    pinned.write_text(source.read_text().replace("pressure_pin: 0", "pressure_pin: 1"))
    shell = work / "boundary_gamg.yaml"
    shell.write_text(source.read_text()+"\nmatrix_free: true\nmatrix_free_pc: gamg\n")
    overlapped = work / "boundary_overlap.yaml"
    overlapped.write_text(shell.read_text()+"matrix_free_overlap: true\n")
    # At step 3 the first full Newton update gives 0.42197446 on
    # rank zero. The converged minimum is 0.42254179. Force a retry.
    retry = work / "boundary_retry.yaml"
    retry.write_text(overlapped.read_text().replace("min_fan_jacobian: 0.0", "min_fan_jacobian: 0.42225"))
    points, faces = mesh(2)
    shape = enriched_mesh([(x, 2*y, 2*z) if x == 2 else (x, y, z) for x, y, z in points], faces)

    # Independent scalar reduction. With corner shift z and face area vector A,
    # the cube gains m + |A| q / 3. Eliminate q, find the stationary point of
    # the projected isochoric energy, then recover p1-p0 from the center force.
    # Columns: z, pressure jump, reaction 0x at p0=0, energy, min J, mean J1, beta.
    expected = [
        (.056661105169, 134.228027740, -18.123232614, 26.931716407, .894387184261, 1.000001306530, .389354498),
        (.105288624249, 275.237739345, -34.028007863, 108.199398298, .785537226814, 1.000008432652, .405867846),
        (.141538987240, 425.722980627, -47.941270016, 244.760854791, .683812198217, 1.000020376222, .432127519),
    ]
    # Independent ratios of signed tetrahedron volumes from the cell vertex
    # mean to each face-center fan, including the moving interior node.
    fan = [(.834228644022, .953111272288), (.630692540807, .914023747197), (.422541791917, .887419621716)]
    for case, ranks, pin in ((source, 1, 0), (pinned, 1, 1), (shell, 2, 0), (overlapped, 2, 0), (retry, 2, 0)):
        overlap = case in (overlapped, retry)
        spectra, reports = [], []
        path = launch(case, ranks, spectra=spectra if ranks == 1 else None, reports=reports,
                      options=("-ksp_rtol", "1e-12") if ranks == 2 else ())
        rows = history(path, 3, 0, matrix_free=ranks == 2, boundary=True)
        frames = ET.parse(path.with_suffix(".pvd")).findall("Collection/DataSet")
        require(len(frames) == len(reports) == 3 and all(int(s["dofs"]) == 39 for s in reports),
                "boundary volume fields and algebraic size")
        if case == retry:
            require(rows[-1]["domain_rejections"] > 0, "fan floor did not trigger collective backtracking")
        if ranks == 2:
            for stats in reports:
                expected_count = int(stats["matrix_free_actions"]) if overlap else 0
                require(int(stats["matrix_free_overlapped_actions"]) == expected_count, "boundary overlap count")
            require(all(int(s["gamg_block_size"]) == 1 and int(s["pressure_mass"]) == 1
                        and int(s["gamg_modes"]) > 0 for s in reports), "boundary GAMG blocks")
        else:
            require(len(spectra) == 3, "missing boundary pressure history")
        states = {}
        for step, (row, frame, target) in enumerate(zip(rows, frames, expected), 1):
            z, jump, reaction, energy, minimum, mean, beta = target
            if ranks == 1:
                s = spectra[step-1]
                require(int(s["step"]) == step and int(s["free_dofs"]) == 2 and int(s["constant_modes"]) == 1
                        and int(s["extra_null"]) == 0, "lost hydrostatic gauge on curved patch")
                close([float(s["beta"])], [beta], "boundary pressure beta", 1e-6)
            require(row["pressure_dofs"] == 2 and row["volume_constraint"] < 1e-10, "geometric volume error")
            close([row["min_J_fan"]], [min(fan[step-1])], "minimum fan Jacobian")
            energies(row, minimum, energy)
            pressures = [-jump, 0] if pin else [0, jump]
            nodes, cells = fields(path.parent/frame.get("file"), ranks, shape, order=2, pressures=pressures,
                                  sampled_minima={}, original_points=12, fan_minima=fan[step-1])
            close([cells[0][0], cells[1][0]], [1, mean], "projected cell Jacobians")
            for cid, (_, *stress) in cells.items():
                close([sum(stress[::4])], [-3*pressures[cid]], "mean pressure stress")
            close([nodes[0][3][0]], [reaction+pressures[0]/4], "pressure gauge reaction")
            node_check(nodes, 4, (z, 0, 0), reaction=None)
            a, gamma = .0525*step/3, .6*step/3
            m = (z+3*a)/4
            area = (1, (z-a)/2, (z-a)/2-gamma)
            q = -3*m/math.hypot(*area)
            center = [v+q*n/math.hypot(*area) for v, n in zip((m+gamma/2, 0, 0), area)]
            node_check(nodes, 12, center)
            states[step] = nodes, cells
        if case == source:
            reference = rows, states
        elif ranks == 2:
            compare(reference, (rows, states))
        print(f"boundary_volume ranks={ranks} overlap={int(overlap)} pin={pin} q={q:.10g} J={cells[1][0]:.12g} "
              f"fan_min={rows[-1]['min_J_fan']:.9g} rejected={rows[-1]['domain_rejections']:g} "
              f"actions={sum(r['matrix_free_actions'] for r in rows):g} "
              f"max_constraint={max(r['volume_constraint'] for r in rows):.3g}", flush=True)


def boundary_fold(launch, work):
    # A stationary tetrahedron shares a triangular face with a pyramid.
    # Opposite x shifts preserve the signed base area. At shift 1/4 the
    # base edges 1-2 and 3-0 intersect at (0,1/11,0), with positive sampled J.
    points = [(0, 0, 0), (.125, 0, 0), (1, 1, 0), (0, 1, 0), (.25, .5, 1), (-1, 0, 0)]
    cells = [[[3, 0, 4], [5, 0, 3], [5, 3, 4], [5, 4, 0]],
             [[0, 1, 2, 3], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]]

    def case(name, shift, **options):
        # The independent volume constraints determine the two free components.
        u = [ZERO, (-shift, 0, 0), (shift, 0, 0), ZERO, ZERO, ZERO]
        fixed = [[i, d, v] for i, row in enumerate(u) for d, v in enumerate(row) if (i, d) not in ((4, 2), (5, 0))]
        path = work / f"fan_{name}.yaml"
        path.write_text(json.dumps(dict(model="nhk_quad", young=1200, poisson=.5, incompressible=True,
                                        formulation="sfvem_adaptive", boundary_volume=True, points=points,
                                        cells=cells, dirichlet=fixed, **options)))
        return path

    # Without a threshold the negative minimum remains visible. The minimum
    # occurs on the second rank, so the CSV also exercises the global reduction.
    output = launch(case("diagnostic", .25), 2)
    row, = history(output, 1, 0, boundary=True)
    close([row["min_J"], row["min_J_fan"]], [.170309635153, -1], "self-intersecting base")
    _, elements = fields(output, 2, (points, cells), order=1, pressures=[0, -9.080173190508],
                         expected_minima=[1, .170309635153], fan_minima=[1, -1])
    close([elements[i][0] for i in range(2)], [1, 1], "folded patch projected volumes")

    # A strictly positive floor must also reject a valid but compressed fan
    # (minimum 1/2). A rejected initial Dirichlet state publishes no frames.
    shell = dict(matrix_free=True, matrix_free_pc="gamg", matrix_free_overlap=True)
    for path, ranks in ((case("fold", .25, min_fan_jacobian=0, **shell), 2),
                        (case("floor", .0625, min_fan_jacobian=.75), 1)):
        output = launch(path, ranks, (f"origin_rank={ranks-1}: VEM3D cell 1:", "boundary fan Jacobian"))
        require(not any(work.glob(output.stem+"*")), f"{path.stem} emitted rejected state")


def enriched_shear(launch, work, executable):
    # Preserve the cube geometry, boundary constraints and pressure space.
    # Only the independent interior face displacements change.
    def weight(t):
        return .5 if t == .5 else .25

    case = CASES / "sfvem_enriched.yaml"
    for n in (2, 3, 4, 6):
        w = n+1
        points = [(i/n, j/n, k/n) for k in range(w) for j in range(w) for i in range(w)]
        cells = []
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    a = i+w*j+w*w*k
                    lo = [a, a+1, a+1+w, a+w]
                    hi = [b+w*w for b in lo]
                    cells.append([lo, hi]+[[lo[t-1], lo[t], hi[t], hi[t-1]] for t in range(4)])
        fixed = [[a, d, .02*p[1] if d == 0 else 0] for a, p in enumerate(points)
                 if min(p) == 0 or max(p) == 1 for d in range(3)]
        data = dict(points=points, cells=cells, dirichlet=fixed, young=1200, poisson=.5, model="linear",
                    formulation="sfvem_adaptive", incompressible=True, pressure_pin=0)
        added = 3*n*n*(n-1)
        direct = work / f"enriched_{n}.yaml"
        direct.write_text(json.dumps(dict(data, enrich_internal_faces=True)))
        check_face_rank(direct, work, executable, n**3, added, 1)
        normal = work / f"normal_{n}.yaml"
        normal.write_text(json.dumps(dict(data, enrich_internal_faces="normal")))
        check_face_rank(normal, work, executable, n**3, added, 1)
        if n == 6:
            # Beyond the dense spectrum cell limit. Check the actual
            # mixed field split and nontrivial halo on four ranks.
            large = work / "normal_distributed.yaml"
            large.write_text(json.dumps(dict(data, enrich_internal_faces="normal", matrix_free_overlap=True,
                                            matrix_free=True, matrix_free_pc="gamg")))
            reports = []
            path = launch(large, 4, options=("-ksp_gmres_restart", "200", "-ksp_rtol", "1e-12"),
                          reports=reports)
            row, = history(path, 1, 0, matrix_free=True)
            info, = reports
            require(int(info["matrix_free_overlapped_actions"]) == row["matrix_free_actions"] > 0,
                    "distributed normal-face overlap")
            require(int(info["dofs"]) == 3*w**3+added+n**3 and int(info["gamg_levels"]) > 1
                    and int(info["gamg_modes"]) == 6 and int(info["gamg_block_size"]) == 1
                    and int(info["pressure_mass"]) == 1, "distributed normal-face GAMG")
            require(row["pressure_dofs"] == n**3 and row["volume_constraint"] < 1.e-10,
                    "distributed normal-face constraints")
            energies(row, 1, .08)
            shape = enriched_mesh(points, cells)
            # P2 has an extra projected strain kernel for the four-
            # and six-center cube patterns. Those cells require P3.
            orders = [3 if len(faces) in (18, 24) else 2 for faces in shape[1]]
            nodes, elements = fields(path, 4, shape, order=orders, pressures=[0]*len(cells),
                                     original_points=len(points))
            for i, (_, y, _) in enumerate(shape[0]):
                close(nodes[i][0], (.02*y, 0, 0), "distributed shear displacement", 1.e-9)
            for cid, cell in elements.items():
                close(cell, (1, 0, 8, 0, 8, 0, 0, 0, 0, 0), f"distributed shear stress {cid}")
            print(f"normal_distributed ranks=4 dofs={info['dofs']} levels={info['gamg_levels']} "
                  f"iterations={row['linear_iterations']:g} actions={row['matrix_free_actions']:g} "
                  f"solve_s={info['solve_seconds']} peak_rank_bytes={info['peak_rss_max_bytes']} "
                  f"max_constraint={row['volume_constraint']:.3g}", flush=True)
            continue
        free = 3*(n-1)**3
        reduced = pressure_stats(normal, work, executable)
        require(int(reduced["free_dofs"]) == free+added and int(reduced["internal_face_nodes"]) == added
                and reduced["constant_modes"] == "1", "incorrect normal face space")
        # Independent dense reduction of the vector-face strain metric by
        # u_c = mean(u_corner) + n*q. Compare beta before pinning pressure.
        beta = {2: .458258487, 3: .337262847, 4: .326913504}
        close([float(reduced["beta"])], [beta[n]], "normal reference beta", 1.e-6)
        original = work / f"unenriched_{n}.yaml"
        original.write_text(json.dumps(data))
        before = pressure_stats(original, work, executable, extra=3*n-2)
        require(int(before["free_dofs"]) == free and before["constant_modes"] == "1"
                and before["internal_face_nodes"] == "0", "hex pressure kernel")
        stats = pressure_stats(case if n == 2 else direct, work, executable)
        require(int(stats["free_dofs"]) == free+3*added and int(stats["internal_face_nodes"]) == added and
                stats["constant_modes"] == "1" and
                len(stats["eigenvalues"].split(",")) == n**3 and float(stats["beta"]) > .30,
                f"insufficient enriched inf-sup indicator for n={n}")
        if n != 2:
            continue

        # The second body has three symmetry planes and a free surface.
        # Only the first component carries a hydrostatic gauge.
        offset = len(points)
        other = [[i+offset, d, 0] for i, p in enumerate(points) for d, t in enumerate(p) if t == 0]
        duplicate = [[[i+offset for i in f] for f in c] for c in cells]
        disconnected = work / "two_components.yaml"
        disconnected.write_text(json.dumps(dict(data, enrich_internal_faces=True,
            points=points+[(x+2, y, z) for x, y, z in points], cells=cells+duplicate, dirichlet=fixed+other)))
        check_face_rank(disconnected, work, executable, 16, 24, 1, components=2)
        require(pressure_stats(disconnected, work, executable)["constant_modes"] == "1", "gauge count")

        capped = work / "enriched_capped.yaml"
        capped.write_text(json.dumps(dict(data, enrich_internal_faces=True, max_order=1)))
        launch(capped, 2, "rank insufficient")
        shape = enriched_mesh(points, cells)
        require(len(shape[0]) == 39 and all(len(c) == 15 for c in shape[1]), "enriched fan topology")
        normal_shear(launch, work, shape)
        for ranks, source in ((1, direct), (2, case)):
            path = launch(source, ranks, options=("-ksp_rtol", "1e-12") if ranks == 2 else ())
            row, = history(path, 1, 0, matrix_free=ranks == 2)
            require(row["pressure_dofs"] == 8 and row["volume_constraint"] < 1.e-10, "enriched constraints")
            energies(row, 1, .08)
            nodes, elements = fields(path, ranks, shape, order=2, pressures=[0]*8, original_points=len(points))
            # The unit-square boundary weights are tensor products of
            # (.25, .5, .25). All added interior nodes carry zero reaction.
            for i, (x, y, z) in enumerate(shape[0]):
                rx = 8*(2*y-1)*weight(x)*weight(z) if y in (0, 1) else 0
                ry = 8*(2*x-1)*weight(y)*weight(z) if x in (0, 1) else 0
                node_check(nodes, i, (.02*y, 0, 0), reaction=(rx, ry, 0))
            for cid, cell in elements.items():
                close(cell, (1, 0, 8, 0, 8, 0, 0, 0, 0, 0), f"enriched stress {cid}")
            if ranks == 1:
                reference = [row], {1: (nodes, elements)}
            else:
                compare(reference, ([row], {1: (nodes, elements)}))
        print(f"enriched_shear ranks=2 beta={stats['beta']} actions={row['matrix_free_actions']:g} "
              f"max_constraint={row['volume_constraint']:.3g}", flush=True)


def mixed_voronoi(launch, work, executable):
    # Clipped Voronoi cells, not a tensor product. The prescribed boundary
    # shear has div u = 0. Fix the hydrostatic gauge only for the solve.
    case = CASES / "sfvem_incompressible_voronoi.yaml"
    data = json.loads("".join(s for s in case.read_text().splitlines() if not s.startswith("#")))
    stats = pressure_stats(case, work, executable)
    require(stats["constant_modes"] == "1" and stats["extra_null"] == "0" and
            .3522 < float(stats["beta"]) < .3523, "Voronoi pressure space")
    del data["matrix_free"], data["matrix_free_pc"]
    direct = work / "voronoi_direct.yaml"
    direct.write_text(json.dumps(data))
    for ranks, source in ((1, direct), (2, case)):
        path = launch(source, ranks, options=("-ksp_rtol", "1e-12") if ranks == 2 else ())
        row, = history(path, 1, 0, matrix_free=ranks == 2)
        require(row["pressure_dofs"] == 8 and row["volume_constraint"] < 1.e-10, "Voronoi constraints")
        energies(row, 1, .08)
        nodes, elements = fields(path, ranks, (data["points"], data["cells"]),
                                 order=[2, 2, 2, 2, 2, 2, 1, 2], pressures=[0]*8)
        for i, (_, y, _) in enumerate(data["points"]):
            close(nodes[i][0], (.02*y, 0, 0), "Voronoi displacement", 1.e-9)
        for i, cell in elements.items():
            close(cell, (1, 0, 8, 0, 8, 0, 0, 0, 0, 0), f"Voronoi stress {i}")
        if ranks == 1:
            reference = [row], {1: (nodes, elements)}
        else:
            compare(reference, ([row], {1: (nodes, elements)}))
    print(f"mixed_voronoi ranks=2 beta={stats['beta']} actions={row['matrix_free_actions']:g} "
          f"max_constraint={row['volume_constraint']:.3g}", flush=True)


def mixed_multilevel(launch, work, executable):
    # Nonuniform brick patch, traction-free lateral faces. Unlike a fully
    # clamped box these symmetry conditions leave no pressure gauge.
    grid = (0., .28, .61, 1.)
    w = len(grid)
    points, cells, fixed, faces = [], [], [], []
    for k, z in enumerate(grid):
        for j, y in enumerate(grid):
            for i, x in enumerate(grid):
                a = len(points)
                points.append((x, y, z))
                fixed.extend([a, d, .12 if not d else 0.] for d, v in enumerate((x, y, z)) if not v)
                if max(i, j, k) == w-1:
                    continue
                lo = [a, a+1, a+w+1, a+w]
                hi = [b+w*w for b in lo]
                cells.append([lo, hi]+[[lo[t-1], lo[t], hi[t], hi[t-1]] for t in range(4)])
                if i == w-2:
                    faces.append([lo[1], lo[2], hi[2], hi[1]])
    case = work / "mixed_multilevel.yaml"
    case.write_text(json.dumps(dict(points=points, cells=cells, dirichlet=fixed, young=1200, poisson=.5,
               model="linear", formulation="sfvem_adaptive", incompressible=True, matrix_free=True,
               matrix_free_overlap=True, matrix_free_pc="gamg", contact=dict(normal=[-1, 0, 0], offset=-1.03, penalty=1200, faces=faces))))
    # Reuse the exact same topology for a closed-boundary negative control.
    closed = work / "closed_spectrum.yaml"
    data = json.loads(case.read_text())
    del data["contact"]
    data["dirichlet"] = [[a, d, 0.] for a, xyz in enumerate(points) if min(xyz) == 0 or max(xyz) == 1
                         for d in range(3)]
    closed.write_text(json.dumps(data))
    for source, gauges, extra in ((case, 0, 0), (closed, 1, 7)):
        values = pressure_stats(source, work, executable, extra)
        require(int(values["constant_modes"]) == gauges and len(values["eigenvalues"].split(",")) == len(cells),
                "incorrect pressure kernel dimensions")
    reports = []
    path = launch(case, 2, options=("-ksp_gmres_restart", "180", "-ksp_rtol", "1e-12"), reports=reports)
    row, = history(path, 1, 0, matrix_free=True)
    stats, = reports
    require(int(stats["matrix_free_overlapped_actions"]) == row["matrix_free_actions"] > 0,
            "multilevel contact overlap count")
    require(int(stats["gamg_levels"]) > 1 and int(stats["gamg_modes"]) == 6 and
            int(stats["gamg_block_size"]) == 3 and int(stats["pressure_mass"]) == 1,
            "missing mixed multilevel PC")
    require(row["pressure_dofs"] == len(cells) and row["volume_constraint"] < 1.e-10,
            "mixed multilevel constraint")
    # Two equal stiffnesses in series absorb .09 m of imposed motion.
    eps = -.045
    j = (1+eps)*(1-eps/2)**2
    energies(row, j, 600*eps**2, penalty=600*eps**2, force=54, active=w*w)
    nodes, elements = fields(path, 2, (points, cells), order=2, pressures=[18]*len(cells))
    cell_check(elements, j, xx=-54)
    for i, (x, y, z) in enumerate(points):
        close(nodes[i][0], (.12+eps*x, -.5*eps*y, -.5*eps*z), "mixed multilevel displacement", 1.e-9)
    print(f"mixed_multilevel ranks=2 cells={len(cells)} levels={stats['gamg_levels']} "
          f"iterations={row['linear_iterations']:g} actions={row['matrix_free_actions']:g} "
          f"max_constraint={row['volume_constraint']:.3g}", flush=True)


def shear_problem(points, cells, steps):
    # Fully prescribed boundary of a unit cube. X -> X + Y^2/4,
    # p=100 X + 120 Y^2 + const. With mu=400, the split NHK law gives
    # -Div P=(-100, 770 Y/3, 0), including the shear in F^{-T} grad p.
    fixed = [[i, d, v] for i, p in enumerate(points) if min(p) == 0 or max(p) == 1
             for d, v in enumerate((.25*p[1]**2, 0, 0))]
    return dict(formulation="sfvem_adaptive", model="nhk_quad", young=1200, poisson=.5,
                incompressible=True, boundary_volume=True, min_fan_jacobian=0,
                enrich_internal_faces="follower", pressure_pin=0, steps=steps,
                points=points, cells=cells, dirichlet=fixed,
                body=dict(value=[-100, 0, 0], gradient=[ZERO, (0, 770/3, 0), ZERO]))


def pressure_shear(n, shift):
    grid = [(i+shift*(-1)**i)/n if 0 < i < n else i/n for i in range(n+1)]
    points = [(x, y, z) for z in grid for y in grid for x in grid]
    w = n+1
    cells = []
    for k in range(n):
        for j in range(n):
            for i in range(n):
                a = i+w*j+w*w*k
                lo = [a, a+1, a+w+1, a+w]
                hi = [b+w*w for b in lo]
                cells.append([lo, hi]+[[lo[t-1], lo[t], hi[t], hi[t-1]] for t in range(4)])
    # A single full boundary lift can invert projected gradients on fine grids.
    return shear_problem(points, cells, 2 if n > 2 else 1)


def shear_prisms():
    # Divide an interior vertex into four new vertices. Cutting the
    # incident corners creates four pentagons and a central diamond.
    xy = [(0, 0), (.5, 0), (1, 0), (0, .5), (1, .5), (0, 1), (.5, 1), (1, 1),
          (.5, .375), (.625, .5), (.5, .625), (.375, .5)]
    rings = [[0, 1, 8, 11, 3], [1, 2, 4, 9, 8], [3, 11, 10, 6, 5], [9, 4, 7, 6, 10], [8, 9, 10, 11]]
    points = [(x, y, z) for z in (0, .5, 1) for x, y in xy]
    cells = []
    for k in range(2):
        for ring in rings:
            lo = [a+k*len(xy) for a in ring]
            hi = [a+len(xy) for a in lo]
            cells.append([lo, hi]+[[lo[t-1], lo[t], hi[t], hi[t-1]] for t in range(len(lo))])
    return shear_problem(points, cells, 2)


def shear_moments(data):
    # Integrate the analytical centered pressure on each extruded polygon.
    # Signed base triangles (origin, i, j) include the exact second Y moment.
    points = data["points"]
    mass, means = [], []
    for lo, hi, *_ in data["cells"]:
        area = integral = 0.
        for j, b in enumerate(lo):
            x, y, _ = points[lo[j-1]]
            X, Y, _ = points[b]
            weight = (x*Y-X*y)/2
            area += weight
            integral += weight*(100*(x+X)/3+20*(y*y+y*Y+Y*Y)-90)
        volume = area*(points[hi[0]][2]-points[lo[0]][2])
        require(volume > 0, "invalid reference prism")
        mass.append(volume)
        means.append(integral/area)
    close([math.fsum(mass), math.fsum(v*p for v, p in zip(mass, means))], [1, 0], "exact moments", 1e-12)
    return mass, means


def shear_errors(path, ranks, data, row, pin):
    grid = ET.parse(path).find("PUnstructuredGrid")
    require(grid.find("PCellData/PDataArray[@Name='pressure_zero_mean'][@type='Float64']") is not None,
            "missing PVTU centered pressure")
    sources = [p.get("Source") for p in grid.findall("Piece")]
    require(len(sources) == ranks, "pressure study partition count")
    pressure, centered, nodes = {}, {}, {}
    for src in sources:
        piece = ET.parse(path.parent / src).find("UnstructuredGrid/Piece")
        m, n = int(piece.get("NumberOfCells")), int(piece.get("NumberOfPoints"))
        ids = array(piece, "CellData", "GlobalId", m, dtype=int)
        close(array(piece, "CellData", "J_boundary", m), [1]*m, "constrained volumes", 1e-10)
        require(len(set(ids)) == m and pressure.keys().isdisjoint(ids), "duplicate pressure cells")
        for name, field in (("pressure", pressure), ("pressure_zero_mean", centered)):
            field.update(zip(ids, array(piece, "CellData", name, m)))
        gids = array(piece, "PointData", "GlobalId", n, dtype=int)
        for i, u, r in zip(gids, array(piece, "PointData", "displacement", n, 3),
                           array(piece, "PointData", "reaction", n, 3)):
            if i in nodes:
                close(u+r, nodes[i][0]+nodes[i][1], "shared displacement and reaction")
            nodes[i] = u, r
    require(pressure.keys() == set(range(len(data["cells"]))), "missing pressure cells")
    close([pressure[pin]], [0], "pressure datum")
    # Count every shared support only once. The integrated reference
    # body force is independent of enrichment and the pressure datum.
    close([math.fsum(r[d] for _, r in nodes.values()) for d in range(3)], [100, -385/3, 0],
          "shear reaction", 1e-6)
    points = data["points"]
    max_u = max(math.dist(nodes[i][0], (.25*y*y, 0, 0)) for i, (_, y, _) in enumerate(points))
    mass, means = shear_moments(data)
    mean = math.fsum(v*pressure[i] for i, v in enumerate(mass))/math.fsum(mass)
    close([mean, math.fsum(v*centered[i] for i, v in enumerate(mass))], [row["pressure_mean"], 0],
          "volume-weighted pressure")
    close([centered[i] for i in range(len(mass))], [pressure[i]-mean for i in range(len(mass))],
          "pressure shift")
    avg2 = math.fsum(v*(centered[i]-means[i])**2 for i, v in enumerate(mass))
    # Pythagoras for the L2 projection onto cell constants. The exact
    # pressure variance is 100^2/12 + 120^2*(1/5 - 1/9) on the unit cube.
    floor2 = 6340/3-math.fsum(v*p*p for v, p in zip(mass, means))
    return math.sqrt(avg2+floor2), math.sqrt(avg2), max_u, centered, nodes


def pressure_refinement(launch, work):
    # Small assembled reference independent of distributed factorization.
    # At most 288 free unknowns. Reorthogonalize and verify the true residual.
    options = ("-ksp_type", "fgmres", "-pc_type", "none", "-ksp_pc_side", "right",
               "-ksp_norm_type", "unpreconditioned", "-ksp_gmres_restart", "320",
               "-ksp_gmres_cgs_refinement_type", "refine_always",
               "-ksp_rtol", "1e-11", "-ksp_atol", "1e-13", "-nonlinear_true_residual", "true",
               "-snes_monitor", "-ksp_converged_reason")
    # Independent dense Newton reference, with the follower map and its
    # force-dependent second derivative. Columns are L2 and cell-mean errors.
    references = {0: [(33.12255869, 22.55594292), (22.00842974, 14.76317129), (15.91895037, 10.12816111)],
                  .15: [(34.56920298, 22.05920071), (23.38624222, 16.10631627), (17.26233318, 10.92024036)]}
    for shift, values in references.items():
        previous = None
        for n, target in enumerate(values, 2):
            data = pressure_shear(n, shift)
            case = work / f"pressure_shear_{shift}_{n}.yaml"
            case.write_text(json.dumps(data))
            ranks = 1 if n == 2 else 2
            stats = []
            path = launch(case, ranks, options=options, reports=stats)
            rows = history(path, data["steps"], 0, boundary=True)
            require(len(stats) == len(rows) and all(int(s["true_residual_checks"]) > 0 for s in stats),
                    "missing original-system residual checks")
            require(all(r["volume_constraint"] < 1e-9 and r["min_J_fan"] > 0 and r["min_J"] > 0 and
                        r["pressure_dofs"] == n**3 for r in rows), "inadmissible shear step")
            l2, avg, u, p, nodes = shear_errors(path, ranks, data, rows[-1], 0)
            close([l2, avg], target, "manufactured pressure", 2e-6)
            if previous:
                require(all(a < b for a, b in zip((l2, avg, u), previous)), "shear refinement stalled")
            else:
                coarse = l2
            previous = l2, avg, u
            print(f"sfvem_pressure_shear shift={shift} n={n} ranks={ranks} L2={l2:.10g} "
                  f"cell_mean={avg:.10g} u_max={u:.8g} constraint={rows[-1]['volume_constraint']:.3g} "
                  f"newton={sum(r['iterations'] for r in rows):g} ksp={sum(r['linear_iterations'] for r in rows):g}",
                  flush=True)
            if shift and n == 2:
                # Same body field about a new origin, last-cell pin and a different solver.
                reports = []
                shell = launch(CASES / "sfvem_pressure_shear.yaml", 2, reports=reports,
                               options=("-ksp_rtol", "1e-12", "-ksp_gmres_restart", "100"))
                row, = history(shell, 1, 0, matrix_free=True, boundary=True)
                require(int(reports[0]["matrix_free_overlapped_actions"]) == row["matrix_free_actions"] > 0
                        and int(reports[0]["pressure_mass"]) == 1, "missing mixed overlap or mass block")
                _, _, _, other, remote = shear_errors(shell, 2, data, row, n**3-1)
                for i in p:
                    close([other[i]], [p[i]], "pin-independent pressure", 2e-6)
                for i in nodes:
                    close(remote[i][0], nodes[i][0], "pin-independent displacement")
        rate = math.log2(coarse/l2)
        require(rate > .95, "manufactured pressure convergence")
        print(f"sfvem_pressure_rate shift={shift} n=2..4 rate={rate:.6g}", flush=True)

    data = shear_prisms()
    case = work / "pressure_prisms.yaml"
    case.write_text(json.dumps(data))
    spectra = []
    path = launch(case, 1, spectra=spectra, options=options)
    rows = history(path, data["steps"], 0, boundary=True)
    l2, avg, _, p, _ = shear_errors(path, 1, data, rows[-1], 0)
    require(len(spectra) == 2 and all(int(s["constant_modes"]) == 1 and int(s["extra_null"]) == 0
                                    and int(s["internal_face_nodes"]) == 21 for s in spectra),
            "pressure kernel of the extruded polygon patch")
    beta = float(spectra[-1]["beta"])
    close([l2, avg, beta], [35.69470051, 26.86343345, .4464047854], "prism shear and pressure spectrum", 2e-6)
    layer = [0., 5.50288006, 34.37161467, 38.05071311, 11.28458203]
    close([p[i]-p[0] for i in range(10)], layer*2, "prism pressure differences", 2e-6)
    print(f"sfvem_pressure_prisms cells=10 beta={beta:.9g} L2={l2:.9g} cell_mean={avg:.9g}", flush=True)


def sfvem_refinement(launch, work):
    # u=(a*|X|^2,0,0) on the unit cube. lambda=mu=480 Pa, hence
    # -div(sigma)=-2*a*(lambda+4*mu)*e_x. Dirichlet data on all six sides.
    a = .01

    def exact(x, y, z):
        return (a*(x*x+y*y+z*z), 0, 0)

    def stress(x, y, z):
        return tuple(960*a*t for t in (3*x, y, z, y, x, 0, z, 0, x))

    norm2 = (960*a)**2*(9+2+4)/3  # integral of sigma:sigma
    previous = None
    for n in (2, 4, 8):
        points, fixed, free, cells = [], [], [], []
        width = n+1
        # Shift the interior grid lines alternately by 12% of h. Extrude
        # the same quadrilaterals on every z plane so all faces stay planar.
        for k in range(width):
            for j in range(width):
                for i in range(width):
                    x, y = i, j
                    if 0 < i < n and 0 < j < n:
                        x += .12*(-1)**j
                        y += .12*(-1)**i
                    p = (x/n, y/n, k/n)
                    gid = len(points)
                    points.append(p)
                    if min(i, j, k) == 0 or max(i, j, k) == n:
                        fixed.extend([gid, d, u] for d, u in enumerate(exact(*p)))
                    else:
                        free.append(gid)
                    if max(i, j, k) < n:
                        lo = [gid, gid+1, gid+width+1, gid+width]
                        hi = [b+width*width for b in lo]
                        cells.append([lo, hi]+[[lo[t-1], lo[t], hi[t], hi[t-1]] for t in range(4)])
        case = work / f"sfvem_refine_{n}.yaml"
        case.write_text(json.dumps(dict(formulation="sfvem", model="linear", young=1200, poisson=.25,
                                        body=[-4800*a, 0, 0], points=points, cells=cells, dirichlet=fixed)))
        path = launch(case, 2)
        row, = history(path, 1, 0)
        minima = {}
        nodes, elements = fields(path, 2, (points, cells), sampled_minima=minima, order=2)
        close([min(minima.values())], [row["min_J"]], "global sampled minimum J")
        if n == 8:
            shell = work / "sfvem_gamg.yaml"
            shell.write_text(json.dumps(dict(json.loads(case.read_text()), matrix_free=True, matrix_free_pc="gamg")))
            reports = []
            target = launch(shell, 2, reports=reports)
            mg, = history(target, 1, 0, matrix_free=True)
            mg_frame = fields(target, 2, (points, cells), sampled_minima={}, order=2)
            compare(([row], {1: (nodes, elements)}), ([mg], {1: mg_frame}))
            stats, = reports
            require(int(stats["gamg_levels"]) > 1 and int(stats["gamg_modes"]) == 6 and
                    int(stats["gamg_block_size"]) == 3, "missing multigrid hierarchy or elastic modes")
            print(f"sfvem_gamg ranks=2 levels={stats['gamg_levels']} modes={stats['gamg_modes']} "
                  f"iterations={mg['linear_iterations']:g} actions={mg['matrix_free_actions']:g}", flush=True)
        # Relative Euclidean error on the unconstrained nodes only.
        uerr = math.sqrt(sum(math.dist(nodes[i][0], exact(*points[i]))**2 for i in free) /
                         sum(exact(*points[i])[0]**2 for i in free))
        # True L2 error of the reported piecewise constant stress. The
        # cross term integrates exactly at the prism's volume centroid.
        error2 = norm2
        for cid, (lo, *_) in enumerate(cells):
            area2 = mx = my = 0.
            for t, b in enumerate(lo):
                x, y, z = points[b]
                xx, yy, _ = points[lo[t-1]]
                cross = xx*y-yy*x
                area2 += cross
                mx += (xx+x)*cross
                my += (yy+y)*cross
            avg = stress(mx/(3*area2), my/(3*area2), z+.5/n)
            error2 += area2/(2*n)*sum(s*(s-2*r) for s, r in zip(elements[cid][1:], avg))
        serr = math.sqrt(error2/norm2)
        print(f"sfvem_refine n={n} ranks=2 free_u={uerr:.8g} stress_L2={serr:.8g}", flush=True)
        if previous:
            require(uerr < .4*previous[0] and serr < .55*previous[1], "SFVEM refinement stalled")
        previous = (uerr, serr)
    require(uerr < 5.e-4 and serr < .065, "SFVEM finest mesh accuracy")


def contact(rows, nodes, elements):
    # For StVK, Pzz = E*stretch*(stretch²-1)/2. Balance it against
    # the pressure after subtracting the initial clearance.
    for row in rows:
        compression = .1271*row["time"] - .01
        lo, hi = 1-compression, 1
        for _ in range(60):
            z = (lo+hi)/2
            if 500*z*(z*z-1) + 5000*(compression+z-1) > 0:
                hi = z
            else:
                lo = z
        gap = compression + z - 1
        energies(row, z, 250*(z*z-1)**2, penalty=5000*gap**2, force=10000*gap, active=6)
    cell_check(elements, .9, zz=-85.5)
    for i, (x, _, z) in enumerate(mesh(2)[0]):
        force = 85.5*(.5 if x == 1 else .25)
        node_check(nodes, i, (0, 0, -.0271-.1*z), reaction=(0, 0, -z*force), contact=(0, 0, (1-z)*force))


def prism(rows, nodes, elements):
    # Pure dilation gives zero isochoric energy and P = K*(stretch² - 1/stretch) I.
    j = 1.1**3
    sigma = 1100*(1 - 1/j)
    energies(rows[-1], j, 6*1100*(j-1-math.log(j)))
    cell_check(elements, j, sigma, sigma, sigma)
    for i, p in enumerate(mesh("prism")[0]):
        node_check(nodes, i, tuple(.1*x for x in p), reaction=None)
    reaction = [sum(node[3][k] for node in nodes.values()) for k in range(3)]
    close(reaction, (-2*331, -4*331, -3*331), "prism reactions")


def vibration(rows, nodes, elements):
    # The trapezoidal rule is an exact rotation by theta about q_eq = F/k.
    omega = math.sqrt(1000)
    theta = 2*math.atan(.01*omega/2)
    for i, row in enumerate(rows, 1):
        c, s = math.cos(i*theta), math.sin(i*theta)
        q = .01*(1-c) + .2*s/omega
        v = .01*omega*s + .2*c
        energies(row, 1+q, 500*q*q, .5*v*v)
    cell_check(elements, 1+q, xx=1000*q)
    for i in nodes:
        if i < 4:
            node_check(nodes, i, ZERO, reaction=(-(1000*q+2)/4, 0, 0))
        else:
            node_check(nodes, i, (q, 0, 0), (v, 0, 0), (10-1000*q, 0, 0))


def impact(rows, snapshots):
    # Symmetry reduces each unit area to two masses of 1 kg. Solve the
    # effective 2x2 system exactly on both open and closed branches.
    dt, k, penalty, gap = .005, 1000, 4000, .012
    c = 4/dt**2
    q, v, a = [0, 0], [-1, -1], [0, 0]
    for step, row in enumerate(rows, 1):
        pred = [q[j]+dt*v[j]+a[j]/c for j in (0, 1)]
        for spring in (0, penalty):
            d, b = c+k, c+k+spring
            r, s = c*pred[0]-spring*gap, c*pred[1]
            det = b*d-k*k
            q = [(d*r+k*s)/det, (k*r+b*s)/det]
            if q[0] >= -gap:
                break
        an = [c*(q[j]-pred[j]) for j in (0, 1)]
        v = [v[j]+dt*(a[j]+an[j])/2 for j in (0, 1)]
        a = an
        e, depth = q[1]-q[0], max(0, -gap-q[0])
        energies(row, 1+e, k*e*e, v[0]**2+v[1]**2, penalty*depth**2, 2*penalty*depth, 6 if depth else 0)
        if step in snapshots:
            nodes, elements = snapshots[step]
            cell_check(elements, 1+e, zz=k*e)
            for i, (x, _, z) in enumerate(mesh(2)[0]):
                f = (1-z)*penalty*depth*(.5 if x == 1 else .25)
                node_check(nodes, i, (0, 0, q[z]), (0, 0, v[z]), (0, 0, a[z]), contact=(0, 0, f))
    require(v[0] > 0 and v[1] > 0 and depth == 0, "impact must finish in rebound")


def oblique(rows, snapshots):
    # Free Neo-Hookean block. In a frame normal to the plane the two unknown
    # displacements are determined by a single nominal stress, even in contact.
    # Solve for stretch by bisection independently of the 3D Newton tangent.
    dt, penalty, gap = .005, 4000, .012
    c = 4/dt**2
    normal = (0, .6, .8)
    q, v, a = [0, 0], [-1, -1], [0, 0]
    impulse, previous_force = 0, 0

    def along(magnitude):
        return tuple(magnitude*t for t in normal)

    for step, row in enumerate(rows, 1):
        pred = [q[j]+dt*v[j]+a[j]/c for j in (0, 1)]
        lo, hi = .5, 1.5
        for _ in range(60):
            stretch = (lo+hi)/2
            p = 500*(stretch-1/stretch)
            rhs = c*pred[0]+p
            q = [max(rhs/c, (rhs-penalty*gap)/(c+penalty)), pred[1]-p/c]
            if 1+q[1]-q[0] > stretch:
                lo = stretch
            else:
                hi = stretch
        depth = max(0, -gap-q[0])
        an = [p+penalty*depth, -p]
        v = [v[j]+dt*(a[j]+an[j])/2 for j in (0, 1)]
        a = an
        strain = 500*(stretch**2-1-2*math.log(stretch))
        energies(row, stretch, strain, sum(t*t for t in v), penalty*depth**2,
                 2*penalty*depth, 6 if depth else 0)
        impulse += .5*dt*(previous_force+row["contact_force"])
        previous_force = row["contact_force"]
        if step in snapshots:
            nodes, elements = snapshots[step]
            for cid, value in elements.items():
                close(value, (stretch, *(p*i*j for i in normal for j in normal)), f"oblique stress {cid}")
            momentum = [0., 0., 0.]
            for i, (x, _, z) in enumerate(mesh(2)[0]):
                mass = .5 if x == 1 else .25
                force = (1-z)*penalty*depth*mass
                node_check(nodes, i, along(q[z]), along(v[z]), along(a[z]), contact=along(force))
                for k in range(3):
                    momentum[k] += mass*nodes[i][1][k]
            close(momentum, along(impulse-4), "oblique momentum and contact impulse")
    require(min(v) > 0 and depth == 0, "nonlinear impact must finish in rebound")


def compare(serial, other):
    rows, snapshots = serial
    for a, b in zip(rows, other[0]):
        close([a[k] for k in HISTORY], [b[k] for k in HISTORY], "MPI step history")
    for step, (nodes, elements) in snapshots.items():
        remote, cells = other[1][step]
        for i, values in nodes.items():
            node_check(remote, i, *values)
        for cid, value in elements.items():
            close(cells[cid], value, f"MPI cell {cid}")


def run_case(launch, name, ranks, shape, steps, dt, verify):
    output = launch(CASES / f"{name}.yaml", ranks)
    rows = history(output, steps, dt)
    snapshots = {steps: fields(output, ranks, shape)}
    series = output.with_suffix(".pvd")
    if name in ("impact", "oblique"):
        samples = ET.parse(series).findall("Collection/DataSet")
        require(len(samples) == 4, "impact output interval")
        for data, step in zip(samples, (8, 16, 24, 30)):
            close([float(data.get("timestep"))], [step*dt], "PVD time")
            frame = series.parent / data.get("file")
            if step == steps:
                require(frame == output, "PVD final frame")
            else:
                snapshots[step] = fields(frame, ranks, shape)
        verify(rows, snapshots)
    else:
        require(not series.exists(), "unexpected time series")
        verify(rows, *snapshots[steps])
    last = rows[-1]
    print(f"{name} ranks={ranks} steps={steps} min_J={last['min_J']:.10g} "
          f"strain={last['strain_energy']:.10g} max_contact={max(r['contact_force'] for r in rows):.10g} "
          f"max_residual={max(r['residual'] for r in rows):.4g}", flush=True)
    return rows, snapshots


def compressed_shaft(launch, work):
    # The first Newton trial has J < 0 only in the bottom pentagonal prism.
    # All ranks must backtrack together, including those with admissible J.
    points, cells = mesh("shaft")
    geometry = dict(model="neo_hookean", young=1000, poisson=0, points=points, cells=cells,
                    body=[0, 0, -1000], dirichlet=[[i, d, 0] for i in range(5) for d in range(3)],
                    traction=[dict(face=cells[-1][1], value=[0, 0, -200])])
    case = work / "shaft.yaml"
    case.write_text(json.dumps(geometry))
    path = launch(case, 4)
    row, = history(path, 1, 0)
    require(row["domain_rejections"] > 0, "inverted trial was not rejected")
    nodes, elements = fields(path, 4, "shaft")
    area = 2.5*math.sin(math.tau/5)
    displacement = [0.]
    energy = 0.
    for i in range(4):
        p = -200-1000*(1-(i+.5)/4)
        stretch = p/1000+math.sqrt(1+(p/1000)**2)
        cell_check({i: elements[i]}, stretch, zz=p)
        energy += area/4*250*(stretch**2-1-2*math.log(stretch))
        displacement.append(displacement[-1]+(stretch-1)/4)
    energies(row, elements[0][0], energy)
    for i in nodes:
        node_check(nodes, i, (0, 0, displacement[i//5]), reaction=(0, 0, 1200*area/5) if i < 5 else ZERO)
    print(f"shaft ranks=4 min_J={row['min_J']:.10g} rejected_trials={row['domain_rejections']}", flush=True)


def rejections(launch, work):
    points, cells = mesh(2)
    base = dict(model="neo_hookean", young=1000, poisson=0, points=points, cells=cells,
                dirichlet=[[i, d, 0] for i in range(4) for d in range(3)])
    plane = dict(normal=[0, 0, 1], offset=0, penalty=100, faces=[[0, 1, 5, 4], [4, 5, 1, 0]])
    # Only one rank owns this prism. Projection failure must reach all ranks
    # before the first collective assembly, including the empty partition.
    ring_points, prism = mesh("octagon")
    singular = dict(points=ring_points, cells=prism, formulation="sfvem")
    # The extra tetrahedron touches the block at only one point.
    hinged = dict(points=points+[(3, 0, 0), (2, -1, 0), (2, 0, -1)],
                  cells=cells+[[[8, 12, 13], [8, 12, 14], [8, 13, 14], [12, 13, 14]]])
    for label, change, ranks, why in (
        ("body_value", dict(body=dict(gradient=[ZERO]*3)), 2, "Affine body requires value and gradient"),
        ("body_shape", dict(body=dict(value=ZERO, gradient=[ZERO]*2)), 1, "Wrong number of entries"),
        ("body_origin", dict(body=dict(value=ZERO, gradient=[ZERO]*3, origin=[0, 1])), 1, "Wrong number of entries"),
        ("singular_sfvem", singular, 2, "SFVEM P2 strain projection"),
        ("capped_sfvem", dict(singular, formulation="sfvem_adaptive", max_order=2), 2, "insufficient rank"),
        ("invalid_order", dict(formulation="sfvem_adaptive", max_order=7), 1, "max_order"),
        ("fixed_order", dict(formulation="sfvem", max_order=3), 1, "max_order"),
        ("standard_mixed", dict(model="linear", mixed_pressure=True), 1, "mixed_pressure"),
        ("bad_mixed_law", dict(formulation="sfvem", mixed_pressure=True), 1, "mixed_pressure"),
        ("incompressible_diagonal", dict(formulation="sfvem", incompressible=True, matrix_free=True,
                                          matrix_free_pc="jacobi"), 1, "zero diagonal"),
        ("incompressible_dt", dict(formulation="sfvem", incompressible=True, dt=.01), 1, "statics"),
        ("overlap_assembled", dict(matrix_free_overlap=True), 2,
         "matrix_free_overlap requires matrix_free and incompressible"),
        ("boundary_linear", dict(model="linear", formulation="sfvem_adaptive", poisson=.5,
                                 incompressible=True, boundary_volume=True), 2,
         "boundary_volume requires finite-strain materials"),
        ("boundary_compressible", dict(formulation="sfvem_adaptive", boundary_volume=True), 1,
         "boundary_volume requires incompressible and sfvem_adaptive"),
        ("fan_without_volume", dict(formulation="sfvem_adaptive", model="nhk_quad", incompressible=True,
                                    poisson=.5, min_fan_jacobian=0), 1, "min_fan_jacobian"),
        ("fan_negative", dict(formulation="sfvem_adaptive", model="nhk_quad", incompressible=True,
                              poisson=.5, boundary_volume=True, min_fan_jacobian=-1), 1, "min_fan_jacobian"),
        ("fan_one", dict(formulation="sfvem_adaptive", model="nhk_quad", incompressible=True,
                         poisson=.5, boundary_volume=True, min_fan_jacobian=1), 1, "min_fan_jacobian"),
        ("follower_linear", dict(model="linear", formulation="sfvem_adaptive", poisson=.5,
                                 incompressible=True, enrich_internal_faces="follower"), 2,
         "follower requires finite-strain materials"),
        ("enrich_without_pressure", dict(model="linear", formulation="sfvem_adaptive",
                                         enrich_internal_faces=True), 1,
         "enrich_internal_faces requires incompressible and sfvem_adaptive"),
        ("enrich_fixed", dict(model="linear", formulation="sfvem", poisson=.5, incompressible=True,
                              enrich_internal_faces=True), 1,
         "enrich_internal_faces requires incompressible and sfvem_adaptive"),
        ("bad_incompressible", dict(formulation="sfvem", incompressible=True), 1, "poisson"),
        ("unsupported_pin", dict(pressure_pin=1), 1, "pressure_pin"),
        ("contact_gamg", dict(formulation="sfvem", matrix_free=True, matrix_free_pc="gamg",
                              contact=dict(plane, faces=plane["faces"][:1])), 1, "gamg"),
        ("standard_shell", dict(matrix_free=True), 1, "matrix_free"),
        ("pc_without_shell", dict(formulation="sfvem", matrix_free_pc="jacobi"), 1, "matrix_free_pc"),
        ("bad_shell_pc", dict(formulation="sfvem", matrix_free=True, matrix_free_pc="lu"), 1, "matrix_free_pc"),
        ("bad_formulation", dict(formulation="unknown"), 1, "formulation"),
        ("open_cell", dict(cells=[cells[0][:-1], cells[1]]), 1, "VEM"),
        ("free_rotation", dict(dirichlet=base["dirichlet"][:3]), 1, "rigid mode"),
        ("hinged", hinged, 2, "Non-manifold exterior vertex"),
        ("internal_load", dict(traction=[dict(face=[4, 5, 6, 7], value=[1, 0, 0])]), 2, "exterior face"),
        ("repeated_contact", dict(contact=plane), 1, "Duplicate contact face"),
        ("no_density", dict(dt=.01), 1, "density"),
        ("moving_support", dict(dt=.01, density=2, dirichlet=[[0, 0, 1]]), 1, "zero displacement"),
        ("nonconvergence", dict(max_iterations=1, traction=[dict(face=[8, 9, 10, 11], value=[225, 0, 0])]),
         2, "SNES did not converge"),
    ):
        case = work / f"{label}.yaml"
        case.write_text(json.dumps(dict(base, **change)))
        launch(case, ranks, why)

    # A command-line PC override must fail before attempting a factorization.
    launch(CASES / "sfvem_fiber_layers.yaml", 1, "jacobi", options=("-pc_type", "lu"))

    params = dict(fiber=[1, 0, 0], sheet=[0, 1, 0], a4=60, b4=1.5, a6=200, b6=2, kappa=0)
    for label, model, bad, why in (
        ("bad_fiber", "hgo", dict(params, fiber=[2, 0, 0]), "unit directions"),
        ("bad_dispersion", "hgo_ma", dict(params, kappa=.4), "kappa"),
        ("unexpected_coefficients", "linear", params, "material_parameters"),
        ("unknown_coefficient", "hgo", dict(params, extra=1), "extra"),
    ):
        case = work / f"{label}.yaml"
        case.write_text(json.dumps(dict(base, model=model, material_parameters=bad)))
        launch(case, 1, why)

    material = dict(model="linear", young=1000, poisson=0)
    mixed = dict(points=points, cells=cells, dirichlet=base["dirichlet"],
                 materials=[material, dict(material, young=4000, density=6)], cell_materials=[0, 1])
    for label, change, ranks, why in (
        ("mixed_syntax", dict(young=1000), 1, "materials"),
        ("short_material_map", dict(cell_materials=[0]), 1, "cell_materials"),
        ("negative_material", dict(cell_materials=[-1, 0]), 1, "cell_materials"),
        ("missing_material", dict(cell_materials=[0, 2]), 2, "cell_materials"),
        ("missing_layer_density", dict(dt=.01), 2, "density"),
    ):
        case = work / f"{label}.yaml"
        case.write_text(json.dumps(dict(mixed, **change)))
        launch(case, ranks, why)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--pressure-study", type=Path, metavar="DIR",
                        help="only run the manufactured pressure study and retain cases and fields in a new directory")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="vem3d-") as tmp:
        work = Path(tmp)
        if args.pressure_study:
            work = args.pressure_study.resolve()
            work.mkdir(parents=True)

        def launch(case, ranks, error=None, options=(), reports=None, spectra=None):
            output = work / f"{case.stem}_{ranks}.pvtu"
            cmd = [args.executable.resolve(), case, output, *options]
            if reports is not None:
                cmd.append("-solver_report")
            if spectra is not None:
                cmd.append("-pressure_history")
            if ranks > 1:
                cmd = [args.mpiexec, "-n", str(ranks), *cmd]
            result = subprocess.run(cmd, cwd=work, text=True, timeout=45,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if error:
                messages = (error,) if isinstance(error, str) else error
                require(result.returncode > 0 and "eonsim-vem3d:" in result.stdout
                        and all(message in result.stdout for message in messages)
                        and not output.exists(), f"expected {case.stem} rejection: {result.stdout}")
                print(f"rejected {case.stem} ranks={ranks}", flush=True)
            else:
                require(result.returncode == 0, f"{case} failed: {result.stdout}")
                if spectra is not None:
                    spectra.extend(dict(item.split("=", 1) for item in line.split()[1:] if "=" in item)
                                   for line in result.stdout.splitlines() if line.startswith("sfvem_pressure_history "))
                if reports is not None:
                    reports.extend(dict(item.split("=", 1) for item in line.split()[1:] if "=" in item)
                                   for line in result.stdout.splitlines() if line.startswith("solver_report "))
            return output

        pressure_refinement(launch, work)
        if args.pressure_study:
            return

        for name, shape, steps, dt, verify, extra_ranks in (
            ("tension", 4, 3, 0, tension, (2, 4)),
            ("contact", 2, 3, 0, contact, (2, 4)),
            ("prism", "prism", 3, 0, prism, ()),
            ("vibration", 1, 12, .01, vibration, ()),
            ("impact", 2, 30, .005, impact, (2,)),
            ("oblique", "oblique", 30, .005, oblique, (2, 4)),
        ):
            serial = run_case(launch, name, 1, shape, steps, dt, verify)
            for ranks in extra_ranks:
                compare(serial, run_case(launch, name, ranks, shape, steps, dt, verify))
        layered_cases(launch, work)
        fiber = CASES / "fiber_layers.yaml"
        fiber_layers(launch, fiber)
        projected = work / "projected_fiber_layers.yaml"
        projected.write_text(fiber.read_text()+"\nformulation: sfvem\n")
        fiber_layers(launch, projected, order=2)
        mixed_fiber_layers(launch, work)
        compare(sfvem_twist(launch, 1), sfvem_twist(launch, 2))
        compare(sfvem_shear(launch, 1), sfvem_shear(launch, 2))
        sfvem_mixed(launch, work)
        sfvem_octagon(launch, work)
        sfvem_star(launch)
        incompressible(launch, work)
        mixed_multilevel(launch, work, args.executable.resolve())
        mixed_voronoi(launch, work, args.executable.resolve())
        enriched_shear(launch, work, args.executable.resolve())
        enriched_pressure_jump(launch, work, args.executable.resolve())
        enriched_pressure_jump(launch, work, args.executable.resolve(), "normal")
        normal_oblique(launch, work, args.executable.resolve())
        follower_turn(launch, work, args.executable.resolve())
        follower_patch(launch, work)
        boundary_volume(launch, work)
        boundary_fold(launch, work)
        sfvem_refinement(launch, work)
        compressed_shaft(launch, work)
        rejections(launch, work)


if __name__ == "__main__":
    main()
