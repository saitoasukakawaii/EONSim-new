"""Actual projected FSI output: physical Tet4s, binary parity and atomic I/O recovery."""
import argparse
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from verify_reference_interface import Runner, fields, generate
from verify_nonmatching_fsi import read_fields, difference, snapshot
from verify_sampled_output import decode


def check(path):
    counts = []
    for solid in (False, True):
        entry = path.with_name(path.stem + ("_solid" if solid else "") + ".pvtu")
        root = ET.parse(entry)
        schema = {node.attrib["Name"]: node.attrib["type"] for node in root.findall(".//PPointData/PDataArray")}
        assert schema["mesh_node_id"] == schema["algebra_node_id"] == "Int64"
        cells = 0
        pieces = root.findall(".//Piece")
        assert len(pieces) == 2
        for piece in pieces:
            assert "/g" in piece.attrib["Source"]
            points, count, arrays = decode(entry.parent / piece.attrib["Source"])
            assert len(arrays["mesh_node_id"]) == len(arrays["algebra_node_id"]) == points
            assert arrays["types"] == [10] * count
            assert all(tag == (20 if solid else 10) for tag in arrays["physical_tag"])
            assert len(arrays["velocity"]) == 3 * points
            assert len(arrays["displacement" if solid else "mesh_displacement"]) == 3 * points
            cells += count
        counts.append(cells)
    assert counts == [386, 48]
    return counts


def check_restart(runner, executable, mpiexec, case, part, reference):
    cfg = json.loads(case.read_text())
    cfg["fsi"].update(steps=2, output_interval=1)
    cfg["mesh"] = str((case.parent / cfg["mesh"]).resolve())
    cfg["fsi"]["domains"]["solid_mesh"] = str((case.parent / cfg["fsi"]["domains"]["solid_mesh"]).resolve())
    time_case = runner.work / "output-time-case.yaml"
    time_case.write_text(json.dumps(cfg))
    checkpoint = runner.work / "time-checkpoint"
    prefix = [mpiexec, "-n", 2, executable, "-case", time_case, "-partition", part]
    runner.run("checkpoint-output", prefix + ["-checkpoint", checkpoint, "-stop_after", 1,
                                               "-output", runner.work / "time-partial.vtu"])
    before = snapshot(checkpoint)
    output = runner.work / "time-restored.vtu"
    runner.run("restore-binary-series", prefix + ["-restart", checkpoint, "-vtu_format", "binary", "-output", output])
    error = difference(reference, read_fields(output, 2))
    assert error < 2e-9 and snapshot(checkpoint) == before
    entries = 0
    for series in runner.work.glob("time-restored*.pvd"):
        data = ET.parse(series).findall(".//DataSet")
        assert len(data) == 1 and abs(float(data[0].attrib["timestep"]) - .04) < 1e-14
        for item in data:
            index = series.parent / item.attrib["file"]
            for piece in ET.parse(index).findall(".//Piece"):
                assert "/g" in piece.attrib["Source"] and (index.parent / piece.attrib["Source"]).is_file()
            entries += 1
    assert entries == 2
    return dict(physical_max_difference=error, pvd_entries=entries, checkpoint_unchanged=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--output-executable", required=True, type=Path)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    runner = Runner(args.work)
    case = generate(runner.work / "case")
    part = runner.work / "partition"
    runner.run("prepare", [args.executable.resolve(), "-case", case, "-prepare", part, "-parts", 2])
    results = {}
    for binary in (False, True):
        name = "binary" if binary else "ascii"
        output = runner.work / name / "accepted.vtu"
        text = runner.run(f"consumer-io-{name}", [args.mpiexec, "-n", 2, args.output_executable.resolve(),
                          "-case", case, "-partition", part, "-output", output] + (["-binary"] if binary else []))
        assert fields(text, "projected_output") == [dict(ranks="2", binary=str(int(binary)), accepted_steps="2",
                                                         actual_io_failure="1", previous_artifacts_preserved="1", recovery="1")]
        check(output)
        results[name] = read_fields(output, 2)
    parity = difference(results["ascii"], results["binary"])
    assert parity < 2e-14, parity
    restored = check_restart(runner, args.executable.resolve(), args.mpiexec, case, part, results["ascii"])
    runner.save("passed", ranks=2, formats=["ascii", "appended_binary"], cells=[386, 48],
                physical_format_difference=parity, actual_rank_local_io_failures=2,
                old_artifacts_preserved=True, recovered_generations=True, restored=restored)
    print("Projected FSI physical output, exact metadata, format parity and real I/O recovery passed")


if __name__ == "__main__":
    main()
