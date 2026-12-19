"""Read the first raw official VTU and check the wall and mesh interface recurrence."""
import argparse
import hashlib
import json
import struct
import tarfile
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

import numpy as np


def arrays(raw, names):
    header_end = raw.index(b"<AppendedData")
    xml = ET.fromstring(raw[:header_end] + b"</VTKFile>")
    start = raw.index(b"_", raw.index(b">", header_end)) + 1
    types = {"Float64": "<f8", "Float32": "<f4", "Int32": "<i4", "Int64": "<i8"}
    assert xml.get("byte_order") == "LittleEndian" and xml.get("compressor") == "vtkZLibDataCompressor"
    values = {}
    for field in xml.iter("DataArray"):
        name = field.get("Name")
        if name not in names:
            continue
        offset = start + int(field.get("offset"))
        count, block, last = struct.unpack_from("<III", raw, offset)
        sizes = struct.unpack_from("<" + "I"*count, raw, offset + 12)
        offset += 12 + 4*count
        pieces = []
        for i, size in enumerate(sizes):
            piece = zlib.decompress(raw[offset:offset+size])
            assert len(piece) == (last if last and i+1 == count else block)
            pieces.append(piece)
            offset += size
        values[name] = np.frombuffer(b"".join(pieces), dtype=types[field.get("type")]).reshape(
            -1, int(field.get("NumberOfComponents", 1)))
    assert set(values) == set(names)
    return values


def check(archive, case):
    with tarfile.open(archive) as bundle:
        raw = bundle.extractfile("result_001.vtu").read()
        expected = dict(row.split()[::-1] for row in bundle.extractfile("selected-vtu-772.sha256").read().decode().splitlines())
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == expected["result_001.vtu"]
    v = arrays(raw, {"Points", "Velocity", "FS_Displacement", "Displacement", "Domain_ID", "connectivity"})
    cells = v["connectivity"].reshape(-1, 4)
    domain = v["Domain_ID"].ravel()
    fluid, wall = (np.unique(cells[domain == tag]) for tag in (1, 2))
    for ids, region in ((fluid, "lumen"), (wall, "wall")):
        mesh = (case/"mesh"/region/"mesh-complete.mesh.vtu").read_bytes()
        assert np.array_equal(v["Points"][ids], arrays(mesh, {"Points"})["Points"])
    by_xyz = {tuple(v["Points"][n]): n for n in wall}
    pairs = np.array([(n, by_xyz[tuple(v["Points"][n])]) for n in fluid if tuple(v["Points"][n]) in by_xyz])
    assert len(by_xyz) == len(wall) and len(pairs) == 7294
    assert len(np.unique(pairs[:, 1])) == len(pairs)
    b = .0001 * v["Velocity"][wall]
    d = v["FS_Displacement"][wall]
    assert np.isfinite(b).all() and np.isfinite(d).all() and np.sum(b*b) > 0
    return dict(step=1, physical_dt=.0001, vtu_sha256=sha, wall_nodes=len(wall), fluid_nodes=len(fluid),
                interface_pairs=len(pairs), fitted_beta_over_gamma=float(np.sum(d*b)/np.sum(b*b)),
                max_abs_svfsi_displacement_error=float(abs(d-(49/96)*b).max()),
                max_abs_BE_displacement_error_on_same_velocity=float(abs(d-b).max()),
                interface_displacement_gap=float(abs(v["Displacement"][pairs[:,0]]-v["FS_Displacement"][pairs[:,1]]).max()),
                interface_velocity_gap=float(abs(v["Velocity"][pairs[:,0]]-v["Velocity"][pairs[:,1]]).max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.archive, args.case), indent=2, allow_nan=False))
