"""Offline axial P1 sections and single-port BE diagnostics. Never qualify a run."""
import csv
import json
import math
from pathlib import Path
import sys


def be_port(pc0, pc, pb, flow, rp, rd, cap, distal, h):
    if not all(map(math.isfinite, (pc0, pc, pb, flow, rp, rd, cap, distal, h))) or min(
            rp, rd, cap, h) <= 0:
        raise ValueError("invalid port data")
    drain = (pc-distal)/rd
    stored = cap*(pc-pc0)*(pc+pc0)/(2*h)
    damping = cap*(pc-pc0)**2/(2*h)
    series = rp*flow**2
    downstream = rd*drain**2
    drive = distal*drain
    return dict(pressure_error=pb-pc-rp*flow,
                flow_error=flow-drain-cap*(pc-pc0)/h,
                storage_rate=stored, be_dissipation=damping, proximal=series,
                distal=downstream, remote_power=drive,
                power_error=math.fsum([pb*flow, -stored, -damping, -series, -downstream, -drive]))


def port(root):
    import h5py
    model = json.loads((root/"case.json").read_text())["fsi"]["domains"]["rcr_outlet"]
    with (root/"tube_pressure_faces.csv").open() as stream:
        row, = [r for r in csv.DictReader(stream) if int(r["tag"]) == model["tag"]]
    schema, generation = (root/"checkpoint/current").read_text().split()
    if schema != "EONSim_checkpoint_v3" or Path(generation).name != generation or not generation.startswith("generation_"):
        raise ValueError("checkpoint")
    with h5py.File(root/"checkpoint"/generation/"state_rank0.h5") as state:
        pc, old, rate = map(float, state["rcr_capacitor"][:])
    h = float(row["accepted_dt"])
    if int(row["step"]) != 1 or old != model["initial_capacitor_pressure"] or h != .002:
        raise ValueError("unexpected cold start")
    result = be_port(old, pc, float(row["stage_prescribed_pressure"]),
                     float(row["stage_outward_flow"]), model["proximal_resistance"],
                     model["distal_resistance"], model["compliance"], model["distal_pressure"], h)
    result["rate_error"] = rate-(pc-old)/h
    return result


def sections(root, ranks):
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"research/experiments"))
    import study_rigid_tube as tube
    config = json.loads((root/"case.json").read_text())["fluid"]
    if config != tube.case_config()["fluid"]:
        raise ValueError("unexpected Stokes deck")
    nodes, cells, faces = tube.read_mesh(root/"fluid.msh")
    field = tube.fields(root, ranks)
    planes = sorted(set(v[0] for v in nodes.values()))
    if len(planes) < 5 or planes[-1]-planes[0] != tube.LENGTH:
        raise ValueError("expected straight layered mesh")
    targets = [planes[i*(len(planes)-1)//4] for i in range(5)]
    selected = {x: {} for x in targets}
    for cell in cells:
        levels = [nodes[i][0] for i in cell]
        for x in set(levels).intersection(selected):
            face = tuple(sorted(i for i in cell if nodes[i][0] == x))
            if len(face) != 3:
                continue
            if x != targets[-1] and max(levels) == x:
                continue
            if face in selected[x]:
                raise ValueError("duplicate section face")
            selected[x][face] = cell
    result = []
    for x, parents in selected.items():
        if x in (targets[0], targets[-1]):
            tag = 1 if x == targets[0] else 2
            cap = [tuple(sorted(f)) for mark, f in faces if mark == tag]
            if set(cap) != parents.keys() or len(cap) != len(parents):
                raise ValueError("cap mismatch")
        # For an axial plane, the P1 axial derivative is the opposite-node
        # value minus its barycentric in-plane projection divided by height.
        f = np.array([[nodes[n][1:] for n in face] for face in parents])
        opp = [next(i for i in cell if i not in face) for face, cell in parents.items()]
        point = np.array([nodes[i] for i in opp])
        mat = np.concatenate((np.ones((*f.shape[:2], 1)), f), axis=2)
        areas = abs(np.linalg.det(mat))/2
        velocity = np.array([[field[i][0] for i in face] for face in parents])
        affine = np.linalg.solve(mat, velocity[..., None])[..., 0]
        projected = affine[:, 0]+(affine[:, 1:]*point[:, 1:]).sum(axis=1)
        grad = (np.array([field[i][0] for i in opp])-projected)/(point[:, 0]-x)
        pressure = np.array([[field[i][3] for i in face] for face in parents]).mean(axis=1)
        area = math.fsum(areas)
        if not math.isclose(area, 24*math.sin(math.pi/24), rel_tol=1e-10):
            raise ValueError("expected full 48-sided section")
        result.append(dict(x=x, area=area, p=math.fsum(areas*pressure)/area,
                           viscous=2*tube.VISCOSITY*math.fsum(areas*grad)/area,
                           flow=math.fsum(areas*velocity.mean(axis=1))))
    return result


if __name__ == "__main__":
    root = Path(sys.argv[1])
    print(json.dumps(dict(port=port(root/"energy-run"),
                          sections=sections(root/"cap-pressure", 16)), allow_nan=False))
