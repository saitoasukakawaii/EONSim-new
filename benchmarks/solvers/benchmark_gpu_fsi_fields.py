"""Read EONSim binary VTU output and compare all FSI fields outside the timed process."""
from array import array
import csv
import itertools
import math
from pathlib import Path
import struct
import sys
import xml.etree.ElementTree as ET


def _arrays(path: Path):
    with path.open("rb") as stream:
        header = stream.read(65536).split(b'<AppendedData encoding="raw">\n_', 1)
        if len(header) != 2:
            raise ValueError(f"Missing EONSim raw payload in {path}")
        root = ET.fromstring(header[0] + b"</VTKFile>")
        if root.get("byte_order") != "LittleEndian" or root.get("header_type") != "UInt64":
            raise ValueError(f"Unsupported header in {path}")
        offset = len(header[0]) + len(b'<AppendedData encoding="raw">\n_')
        piece = root.find(".//Piece")
        n = int(piece.get("NumberOfPoints"))
        cells = int(piece.get("NumberOfCells"))
        if n <= 0 or cells <= 0:
            raise ValueError(f"Empty mesh in {path}")
        required = {"Cells": {"connectivity", "offsets", "types"},
                    "CellData": {"physical_tag", "mesh_element_id"},
                    "PointData": {"mesh_node_id", "owner", "algebra_node_id"}, "Points": {"xyz"}}
        size = path.stat().st_size
        for group in ("Cells", "CellData", "Points", "PointData"):
            seen = set()
            for item in piece.findall(f"{group}/DataArray"):
                key = item.get("Name", "xyz")
                dtype = item.get("type")
                if key in seen or item.get("format") != "appended":
                    raise ValueError(f"Duplicate array or unexpected format for {key} in {path}")
                seen.add(key)
                components = int(item.get("NumberOfComponents", 1))
                pos = offset + int(item.get("offset"))
                if pos < offset or pos+8 > size:
                    raise ValueError(f"Invalid offset for {key} in {path}")
                stream.seek(pos)
                length, = struct.unpack("<Q", stream.read(8))
                width = {"Int64": 8, "UInt8": 1, "Int32": 4, "Float64": 8}.get(dtype)
                count = n if group in ("Points", "PointData") else cells
                if group == "Cells" and key == "connectivity":
                    count *= 3 if path.stem.endswith("_boundary") else 4  # Tri3 surfaces, Tet4 interiors.
                if not width or components < 1 or length != width*count*components or length > size-pos-8:
                    raise ValueError(f"Invalid array {key} in {path}")
                if dtype != "Float64":
                    yield group, key, dtype, stream.read(length)
                    continue
                if group not in ("Points", "PointData") or components != (1 if key == "pressure" else 3):
                    raise ValueError(f"Invalid point field {key} in {path}")
                data = array("d")
                data.fromfile(stream, n*components)
                if sys.byteorder != "little":
                    data.byteswap()
                yield group, key, dtype, data
            if not required[group] <= seen:
                raise ValueError(f"Missing {group} arrays in {path}")


def compare_fields(cpu, other, steps, tol=2.e-9):
    """Compare topology, IDs, coordinates and each vector/scalar entry on every output.

    The reference has an absolute pressure boundary. Do not fit or remove a constant.
    The relative norm is Euclidean over point components, not a physical L2 integral.
    """
    required = {"fluid": {"velocity", "pressure", "mesh_displacement", "mesh_velocity",
                          "fluid_algorithmic_acceleration", "mesh_algorithmic_acceleration"},
                "solid": {"displacement", "velocity", "algorithmic_acceleration"}}
    result = {}
    for step in [*(f"_step{k}" for k in range(1, steps+1)), ""]:
        for domain, suffix in (("fluid", ""), ("solid", "_solid"), ("fluid_boundary", "_boundary"),
                               ("solid_boundary", "_solid_boundary")):
            lhs, rhs = (p.with_stem(p.stem+step+suffix) for p in (cpu, other))
            seen = set()
            for a, b in itertools.zip_longest(_arrays(lhs), _arrays(rhs)):
                if not a or not b or a[:3] != b[:3] or len(a[3]) != len(b[3]):
                    raise ValueError(f"Missing array or shape mismatch in {rhs}")
                _, name, dtype, ref = a
                if dtype != "Float64":
                    if ref != b[3]:
                        raise ValueError(f"Topology or ID mismatch in {rhs} ({name})")
                    continue
                if name in seen or not all(map(math.isfinite, ref)) or not all(map(math.isfinite, b[3])):
                    raise ValueError(f"Duplicate or nonfinite {name} in {rhs}")
                seen.add(name)
                delta = array("d", (x-y for x, y in zip(ref, b[3])))
                error = max(map(abs, delta))
                if error > tol:
                    raise ValueError(f"{rhs} {name} max abs error {error} > {tol}")
                square = math.fsum(x*x for x in ref)
                rel = math.sqrt(math.fsum(x*x for x in delta)/square) if square else None
                key = f"{domain}.{name}"
                result.setdefault(key, []).append(dict(step=step[5:] or "final", max_abs=error, relative_l2=rel))
            if not (required[domain.removesuffix("_boundary")] | {"xyz"}) <= seen:
                raise ValueError(f"Missing physical fields in {rhs}")
    return result


def compare_history(cpu, other, steps, tol=2.e-9):
    """Check the scalar histories and the bend's independently integrated outlet face."""
    def read(path, required):
        with path.open(newline="") as source:
            table = csv.DictReader(source)
            data = list(table)
        keys = set(table.fieldnames or [])
        if len(data) != steps or not required <= keys or len(keys) != len(table.fieldnames or []):
            raise ValueError(f"Incomplete history in {path}")
        return data

    required = {"step", "time", "accepted_dt", "evaluation_time", "evaluation_fluid_force",
                "evaluation_body_balance", "evaluation_power_balance", "endpoint_position",
                "stage_volume", "stage_inlet_flow", "stage_outlet_flow", "stage_wall_flux",
                "stage_mass_residual", "secant_mass_residual", "endpoint_min_fluid_j", "endpoint_min_solid_j"}
    histories = [read(path, required) for path in (cpu, other)]
    if any("stage_rcr_pressure" in table[0] for table in histories):
        columns = {"step", "time", "accepted_dt", "evaluation_time", "tag"}
        columns.update(f"{when}_{field}" for when in ("stage", "endpoint")
                       for field in ("area", "mean_pressure", "mean_normal_traction", "outward_flow",
                                     "prescribed_pressure", "pressure_power"))
        for path, history in zip((cpu, other), histories):
            face = read(path.with_stem(path.stem+"_pressure_faces"), columns)
            for row, values in zip(history, face):
                if (values["tag"] != row["rcr_tag"] or any(row[k] != values[k] for k in
                        ("step", "time", "accepted_dt", "evaluation_time"))):
                    raise ValueError(f"Wrong outlet tag or time in {path}")
                for when in ("stage", "endpoint"):
                    p = float(row[when+"_rcr_pressure"])
                    q = float(row[when+"_rcr_flow"])
                    if not (float(values[when+"_area"]) > 0
                            and abs(float(values[when+"_prescribed_pressure"])-p) <= tol
                            and abs(float(values[when+"_outward_flow"])-q) <= tol
                            and abs(float(values[when+"_pressure_power"])+p*q) <= tol):
                        raise ValueError(f"RCR and face histories disagree in {path}, step {row['step']}")
                row.update({"face."+key: value for key, value in values.items()})
    errors = {}
    for step, (a, b) in enumerate(zip(*histories), 1):
        if a.keys() != b.keys() or int(a["step"]) != step or int(b["step"]) != step:
            raise ValueError(f"Mismatched history at step {step} in {other}")
        for key in a:
            if key == "snes_iterations":  # Counts are reported separately.
                continue
            error = abs(float(a[key])-float(b[key]))
            if not math.isfinite(error) or error > tol:
                raise ValueError(f"{other} step {step} {key} error {error} exceeds {tol}")
            errors[key] = max(error, errors.get(key, 0.))
    return errors


def check_balance(path, steps, outlet=None, tol=1.e-9):
    """Check the time-integration stage, including the bend's fixed three-element outlet."""
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    if len(rows) != steps:
        raise ValueError(f"Missing stage in {path}")
    maxima = {}
    for step, row in enumerate(rows, 1):
        residuals = {"stage_mass": float(row["stage_mass_residual"])}
        if outlet:
            if int(row["rcr_tag"]) != outlet["tag"] or float(row["stage_support_dissipation"]) < 0:
                raise ValueError(f"Wrong outlet or negative support dissipation at step {step} in {path}")
            p = float(row["stage_rcr_pressure"])
            pc = float(row["stage_capacitor_pressure"])
            q = float(row["stage_rcr_flow"])
            rate = float(row["stage_capacitor_rate"])
            residuals["stage_proximal_pressure"] = p-pc-outlet["proximal_resistance"]*q
            residuals["stage_capacitor_flow"] = (outlet["compliance"]*rate
                                                 + (pc-outlet["distal_pressure"])/outlet["distal_resistance"]-q)
        for key, value in residuals.items():
            if not math.isfinite(value) or abs(value) >= tol:
                raise ValueError(f"{key} residual {value} at step {step} in {path}")
            maxima[key] = max(maxima.get(key, 0.), abs(value))
    return maxima
