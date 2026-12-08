"""Rebuild native pipe_3D fields, their checkpoint endpoint and SNES block norms."""

import csv
import json
import math
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

from verify_direct_step import output_stem, read_history, require as check, sha256

try:
    import h5py
except ImportError:
    h5py = None

def snapshot(reader, path, mesh, step, time):
    inputs = reader.Inputs()
    fields = {}
    for domain, suffix in (("lumen", ""), ("wall", "_solid")):
        stem = output_stem(step)
        pvd = path / f"{stem}{suffix}.pvd"
        roster = reader.pvd_series(inputs, pvd)
        check(set(roster) == {step} and roster[step][0] == time, f"Wrong PVD series in {pvd}")
        pvtu = roster[step][1]
        shards = [piece.attrib["Source"] for piece in inputs.xml(pvtu).findall(".//Piece")]
        check(set(shards) == {f"{stem}_step{step}{suffix}_rank{i}.vtu" for i in range(32)},
              f"Wrong rank roster in {pvtu}")
        fields[domain] = reader.eon_snapshot(inputs, pvtu, domain, mesh[domain])
        check(all(np.isfinite(v).all() for v in fields[domain].values()), f"Nonfinite fields in {pvtu}")
    return fields


def checkpoint(directory):
    base = directory / "checkpoint"
    stamp, name = (base / "current").read_text().split()
    check(stamp == "EONSim_checkpoint_v3" and re.fullmatch(r"generation_\d+", name),
          f"Malformed checkpoint pointer in {directory}")
    return base / name


def read_hdf5(path, name, dtype):
    if h5py is not None:
        with h5py.File(path, "r") as file:
            data = file[name][()]
        check(data.dtype == np.dtype(dtype), f"Unexpected HDF5 dtype for {name} in {path}")
        return data
    raw = subprocess.check_output(["h5dump", "-d", "/" + name, "-b", "LE",
                                   "-o", "/dev/stdout", "-O", "/dev/null", str(path)])
    return np.frombuffer(raw, dtype=dtype)


def field_arguments(parser):
    parser.add_argument("--official", type=Path, required=True)
    parser.add_argument("--partition", type=Path, required=True)
    parser.add_argument("--capture-receipt", type=Path, required=True)
    parser.add_argument("--row-map", type=Path, required=True)
    parser.add_argument("--reader-dir", type=Path, default=Path(__file__).parent / "reader")


def native_audit(args, run, linear, previous, af):
    check(sha256(args.reader_dir / "verify_pipe3d_endpoints.py") ==
          "b6f742ee3cd8b46bbc61e781f9d7823f501a37229abd5cb4bb43f7896853b43a",
          "Endpoint reader SHA-256 differs from the pinned source")
    sys.path.insert(0, str(args.reader_dir.resolve()))
    import verify_pipe3d_endpoints as reader

    log = linear["step"]
    step = int(log["fsi_step"])
    time = float(log["time"])
    mesh, groups, pairs, _, _ = reader.load_mesh(reader.Inputs(), args.official)
    vtks = snapshot(reader, run, mesh, step, time)
    previous_checkpoint = checkpoint(previous) if previous else None
    before = None
    if previous_checkpoint:
        old_stamp, old_ranks, old_step, old_time, _ = (previous_checkpoint / "manifest").read_text().split()
        check(old_stamp == "EONSim_checkpoint_v3" and int(old_ranks) == 32 and int(old_step) == step - 1,
              f"Step {step} checkpoint predecessor differs")
        before = snapshot(reader, previous, mesh, step - 1, float(old_time))
    measures, stage_measures = {}, {}
    csv_row, = list(csv.DictReader((run / f"{output_stem(step)}.csv").read_text().splitlines()))
    for domain, key, label in (("lumen", "mesh_displacement", "fluid"), ("wall", "displacement", "solid")):
        endpoint = vtks[domain][key]
        start = before[domain][key] if before else np.zeros_like(endpoint)
        evaluation = start + af * (endpoint - start)
        measures[domain] = reader.jacobian(endpoint, mesh[domain])
        stage_measures[domain] = reader.jacobian(evaluation, mesh[domain])
        for observed, expected in ((measures[domain], log[f"endpoint_min_{label}_j"]),
                                   (stage_measures[domain], csv_row[f"stage_min_{label}_j"])):
            check(observed["min"] > 0 and math.isclose(observed["min"], float(expected), rel_tol=0, abs_tol=5e-14),
                  f"Step {step}, {domain}: nonpositive or inconsistent native Jacobian")
    iface = reader.interface_motion(vtks, vtks, groups, pairs)["eonsim"]
    for group in iface.values():
        check(all(group[k] == 0 for k in ("ale_wall_displacement_jump_max", "ale_wall_velocity_jump_max",
                                         "fluid_wall_velocity_jump_max")), f"Step {step}: nonzero interface jump")
    for tag in ("wall_inlet", "wall_outlet"):
        ids = mesh["wall"]["faces"][tag][0]
        check(all(np.all(vtks["wall"][key][ids, 2] == 0) for key in ("displacement", "velocity")),
              f"Step {step}: wall end constraint failed at {tag}")
    wallfit = None
    if step == 1:
        wallfit = reader.fit(vtks["wall"]["displacement"], vtks["wall"]["velocity"],
                             float(log["accepted_dt"]), groups["wall_all"])
        target = 1. if af == 1. else 49 / 96
        check(abs(wallfit["c"] - target) < 2e-15 and wallfit["normalized_remainder"] < 3e-15,
              "First-step wall velocity and displacement relation differs")

    g = checkpoint(run)
    fmt, ranks, saved_step, saved_time, next_dt = (g / "manifest").read_text().split()
    check(fmt == "EONSim_checkpoint_v3" and int(ranks) == 32 and int(saved_step) == step
          and math.isclose(float(saved_time), time, rel_tol=0, abs_tol=8e-18) and float(next_dt) > 0,
          f"Step {step}: checkpoint manifest disagrees with the endpoint")
    check({p.name for p in g.glob("state_rank*.h5")} == {f"state_rank{i}.h5" for i in range(32)},
          f"Step {step}: incomplete checkpoint roster")
    fkeys = ("physical", "reduced", "solid_displacement", "rigid", "fluid_rate",
             "solid_acceleration", "mesh_velocity", "mesh_acceleration", "time_metadata")
    n = linear["n"]
    count = len(linear["corrections"]) + 1
    ext = "petsc" if (run / "snes-state.petsc").exists() else "dat"
    stage = read_history(run / f"snes-state.{ext}", n, count)[-1]
    r0, *_, rf = read_history(run / f"snes-residual.{ext}", n, count)
    parts = json.loads(args.capture_receipt.read_text())["partition_sha256"]
    check(set(parts) == {"manifest.yaml"} | {f"rank_{i}.h5" for i in range(32)}, "Incomplete partition manifest")
    for name, artifact in parts.items():
        check(sha256(args.partition / name) == artifact, f"Partition shard changed: {name}")
    arm_path = args.row_map / "arm-receipt.json"
    arm = json.loads(arm_path.read_text())
    check(arm["partition_sha256"] == parts and arm["capture_sha256"] == sha256(args.capture_receipt),
          "Frozen row dump receipt disagrees with partition or capture")
    all_rows = np.full(n, "", dtype="U9")
    offset = node_offset = 0
    root_labels, ckpt_errors = {}, {}
    meta_sig = []
    requested = {entry["top_row"] for entry in linear["corrections"]}
    for rank in range(32):
        h=g/f'state_rank{rank}.h5'
        part=args.partition/f'rank_{rank}.h5'
        nodeid=read_hdf5(part,'node_ids','<i8')
        owners=read_hdf5(part,'owners','<i4')
        node_slots=len(nodeid)
        meta=read_hdf5(h,'metadata','<u8')
        local=int(meta[3])
        check(meta.shape==(9,) and meta[:3].tolist()==[3,rank,32] and meta[4]==node_offset and meta[5:7].tolist()==[53297,289925] and int(meta[8])==step, f'rank {rank} checkpoint metadata')
        node_offset+=local
        meta_sig.append(int(meta[7]))
        check(len(owners)==node_slots and np.all(owners[:local]==rank) and np.count_nonzero(owners==rank)==local,'owner node order')
        check(read_hdf5(h,'clock','<f8').tolist() == [float(saved_time), float(next_dt)],f'rank {rank} checkpoint clock')
        items={k:read_hdf5(h,k,'<f8') for k in fkeys}
        check(all(np.isfinite(x).all() for x in items.values()) and items['time_metadata'].tolist()==[1,0],'checkpoint field nonfinite or time metadata')
        check(items['physical'].size==10*node_slots and items['rigid'].size==2 and all(items[k].size==3*node_slots for k in ('solid_displacement','fluid_rate','solid_acceleration','mesh_velocity','mesh_acceleration')),'checkpoint shape')
        physical=items['physical'].reshape(-1,10)
        ids=nodeid.astype(np.int64)-1
        li=mesh['lumen']['from_joined'][ids]; si=mesh['wall']['from_joined'][ids]
        lm=li>=0; sm=si>=0
        src,known=vtks['lumen'],vtks['wall']
        for name,a,b in [('velocity',physical[lm,:3],src['velocity'][li[lm]]),('pressure',physical[lm,3],src['pressure'][li[lm]]),
            ('ale_displacement',physical[lm,4:7],src['mesh_displacement'][li[lm]]),('wall_velocity',physical[sm,7:10],known['velocity'][si[sm]]),
            ('wall_displacement',items['solid_displacement'].reshape(-1,3)[sm],known['displacement'][si[sm]]),
            ('ale_velocity',items['mesh_velocity'].reshape(-1,3)[lm],src['mesh_velocity'][li[lm]])]:
            delta=float(np.max(abs(a-b),initial=0))
            ckpt_errors[name]=max(ckpt_errors.get(name,0),delta)
            check(delta==0,f'rank {rank}: checkpoint native field differs: {name} {delta}')
        path=args.row_map/f'rows-{rank}.csv'
        check(sha256(path)==arm['output_sha256'][path.name], f'rank {rank}: row archive hash')
        rows=sorted(csv.DictReader(path.read_text().splitlines()),key=lambda x:int(x['root']))
        check([int(row['root']) for row in rows]==list(range(offset,offset+len(rows))),f'rank {rank}: range/order of algebraic ownership')
        known_ids={int(gid):i for i,gid in enumerate(nodeid[:local])}
        past = read_hdf5(previous_checkpoint / h.name, 'reduced', '<f8')[:len(rows)] if previous_checkpoint else np.zeros(len(rows))
        trial = stage[offset:offset + len(rows)]
        endpoint = past + (trial - past) / af if af != 1. else trial
        check(np.array_equal(items['reduced'][:len(rows)], endpoint),
              f'rank {rank}: SNES stage and predecessor do not reconstruct the checkpoint endpoint')
        for row in rows:
            root=int(row['root']); comp=int(row['component']); entity=int(row['entity']); kind=row['block']
            label,slot=('structure',7+comp) if kind=='solid' else (kind,{'mesh':4,'velocity':0,'pressure':3}[kind]+comp)
            check(all_rows[root]=='' and endpoint[root - offset]==physical[known_ids[entity],slot],f'row {root} semantic field differs from current checkpoint/VTU')
            all_rows[root]=label
            if root in requested:
                root_labels[root]=dict(rank=rank,field=label,node=entity,component=comp,interface=int(row['interface']))
        offset+=len(rows)
    check(offset==n and node_offset==53297 and all(meta_sig),'checkpoint total ownership/signature')
    computed={}
    stopping=linear['stopping_tolerances']
    for row in linear['field_log']:
        k = row['name']
        m=all_rows==k
        a=float(np.sqrt(np.mean(r0[m]**2)))
        z=float(np.sqrt(np.mean(rf[m]**2)))
        check(np.count_nonzero(m)==int(row['equation_rows']) and int(row['constraint_rows'])==0 and float(row['residual_scale'])==1,'field map/constraint count')
        check(math.isclose(a,float(row['initial_rms']),rel_tol=1e-13) and math.isclose(z,float(row['rms']),rel_tol=1e-13),
              f'{k}: native per-field RMS mismatch')
        limit = stopping['atol'] + stopping['rtol'] * a
        check(z <= limit, f'{k}: native per-field limit exceeded, RMS {z:.17g}, limit {limit:.17g}')
        computed[k]=dict(initial_rms=a,final_rms=z,limit=limit,logged_limit=float(row['limit']),
                         fraction_of_gate=z/limit,rows=int(np.count_nonzero(m)))
    return dict(checkpoint_generation=g.name, checkpoint_shards=32, checkpoint_dataset_count=len(fkeys) + 2,
                rank_signatures=meta_sig, fields=ckpt_errors, field_residuals=computed, worst_rows=root_labels,
                jacobian=measures, stage_jacobian=stage_measures, interface=iface, first_wall_fit=wallfit,
                row_archive_sha256=sha256(arm_path), partition_manifest_sha256=parts["manifest.yaml"])
