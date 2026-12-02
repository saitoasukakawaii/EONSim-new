"""Four cold B416 startup windows on one node. Run only in the exclusive batch."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import statistics
import struct
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = Path("/home/shuoxing/workspace")
RUNS = WORK / "fsi-scalable-10-runs"
SOURCE = WORK / "fsi-scalable-10-code"
DATA = SOURCE / "docs/research/data"
BUILD = RUNS / "build-release-code"
ELF = BUILD / "eonsim"
RELEASE = RUNS / "candidate-release-20261201T133334Z-lckg6A"
P1 = RUNS / "c20-p1-partitions-20261201T142807Z-LqmqS8"
OPT = P1 / "startup-execution/job-747/B"
OLD = Path("/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv")
B692 = OLD / "B416-native-692"
ORIGINAL = WORK / "fsi-scalable-03-runs/B-system"
LAYOUT = ORIGINAL.parent / "B-layout"
LU = WORK / "fsi-scalable-06-final/B20-pair-608/lu"
COMMIT = "1304419f35ae7e60286daea567f578ffd2c1879e"
TREE = "5149550b15d36df764b841a1e9edbff80b393034"
LU_SHA = "1bcceada1d7f3ac2dd62e6aec0b7b2ecf97a6a62692f3239f5809463d7747fe4"
LU_STEP4 = {"tube_step4": "47e571e5d4c9a00b12c51de0557aa926b36106aa64daf948981a4ed8beaeff44",
            "tube_step4_solid": "33c4c209a2bea85b1d3ae8d1a2a2c16b87d82e9d21fb5bdf5d5e49ad2c9c063c"}
RHS_SHA = "15ed3c6c35f779f0909aafdcf03fd3b9be282743518649c7aab3c9dfa762277c"
RELEASE_SHA = "e6c91092cd62180fd3097eed5fd58886682c6db08439ce558fbdef527a1aae54"
PROVENANCE_692_SHA = "10978a7e9cdc1a493adc5c67349634aaeaf8079cc8eaaf60c45d73a0be864a74"
FROZEN_690_SHA = "26ddd3484dff6e5520f7b0b7b89cb65ed67f5a0f67e9f10db856d8bd6bddcbb1"
GUARD_SHA = "e85ae3047f76021e962be7bf88084d45c0d7715043b0189891d66bec11003380"
OPTIONS_747 = {"run.json": "e4f482cbd86009598ae5b6465e2fb7a185817a820e6814f69f80fece0d2132e1",
               "startup-qualification.json": "349af115c8f15c5a2f26152ced3ae5065a8119c44362aea2e83f3dff9c907e5d"}
INPUTS = {"case.json": "285a334707ca0068bd2fe5d518067e702efc7748fca61e84f3b5fe567774f4b6",
          "fluid.msh": "f78ceba104936313b7c4318f179bfae584461a528455a004964da4df9fcbc0d5",
          "solid.msh": "1b210d1cf4dc9f1ee0ff2a98aee1e322acc9b4607970be35f5cf224daf249029"}
RANKS = (16, 32, 64, 128)
STEPS, DT, DOFS = 4, 1 / 32, 101085
WALL = 180
GIB = 2**30
AUX_RSS = 16 * GIB
WINDOW_DISK = GIB
ARCHIVED_B_FOOTPRINT = {"747_B_four_step_apparent_bytes": 41522599, "700_B_twenty_step_apparent_bytes": 148922799,
                        "B416_32_partition_apparent_bytes": 7902042, "B416_32_layout_apparent_bytes": 3949665}
COARSE = "-rcr_bulk_monolithic_mg_coarse_telescope_"
FACTOR, MEMORY = COARSE + "pc_factor_mat_solver_type", COARSE + "mat_mumps_icntl_23"
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "GOTO_NUM_THREADS")
MPI = "/opt/software/openmpi-4.1.8-gcc-11.5.0/bin/orterun"
METRICS = "Main Stage/summary"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        result = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def verify_sha(path, expected):
    require(sha(path) == expected, f"SHA256 differs for {path}")


def load_contracts():
    for name in ("fsi-scalable-02", "fsi-scalable-05"):
        sys.path.insert(0, str(DATA / name))
    sys.path.insert(0, str(P1))
    verify_sha(P1 / "window_resources.py", GUARD_SHA)
    import paired_tube
    import scale_c
    import tube_protocol
    import window_resources
    for module, directory in ((paired_tube, DATA / "fsi-scalable-02"), (scale_c, DATA / "fsi-scalable-05"),
                              (tube_protocol, DATA / "fsi-scalable-05"), (window_resources, P1)):
        require(Path(module.__file__).resolve().parent == directory, f"Unexpected module {module.__name__}")
    return paired_tube, scale_c, tube_protocol, window_resources


def load_release(root):
    receipt_path = RELEASE / "build-receipt.json"
    verify_sha(receipt_path, RELEASE_SHA)
    build = read(receipt_path)
    require((build["job"], build["source"], build["tree"], build["qualification"]) ==
            ("719", COMMIT, TREE, "passed"), "Release receipt identity")
    verify_sha(BUILD / "build-receipt-719.json", sha(receipt_path))
    require(build["cmake_home_directory"] == str(SOURCE) and build["build_directory"] == str(BUILD),
            "CMake build binding")
    verify_sha(ELF, build["binary"])
    verify_sha(BUILD / "libeonsim_core.a", build["archive"])
    linkage = subprocess.check_output(["ldd", str(ELF)], text=True)
    (root / "eonsim.ldd").write_text(linkage)
    require(not os.getenv("LD_PRELOAD") and "not found" not in linkage, "Unexpected Release loader environment or unresolved DSO")
    normalize = lambda value: re.sub(r"\(0x[0-9a-fA-F]+\)", "(address)", value)
    require(normalize(linkage) == normalize((RELEASE / "eonsim.ldd.txt").read_text()),
            "Normalized 719 runtime linkage differs")
    for name in ("mpi", "petsc", "openblas"):
        paths = [Path(row.split()[2]).resolve() for row in linkage.splitlines()
                 if row.lstrip().startswith(f"lib{name}.so.") and "=>" in row]
        require(paths == [Path(build[f"{name}_library"])], f"Wrong linked {name}")
        verify_sha(paths[0], build[f"{name}_library_sha256"])
    git = lambda *args: subprocess.check_output(["git", *args], cwd=SOURCE, text=True).strip()
    require(git("rev-parse", "HEAD") == COMMIT and git("rev-parse", "HEAD^{tree}") == TREE, "Checkout identity")
    require(not git("status", "--porcelain"), "Checkout dirty")
    shutil.copyfile(receipt_path, root / "release-719.json")
    return build


def bounded_auxiliary(guard, folder, command, seconds, *, require_exit=True):
    """Reuse the signed process-tree guard with the partition-work RSS ceiling."""
    previous = guard.RSS_CAP
    guard.RSS_CAP = AUX_RSS
    try:
        resources = guard.run(folder, command, seconds)
    finally:
        guard.RSS_CAP = previous
    save(folder / "command.json", command)
    save(folder / "resources.json", resources)
    require(not resources["guard_error"], f"{folder.name} resource guard: {resources['guard_error']}")
    if require_exit:
        require(resources["exit_code"] == 0, f"{folder.name} exited {resources['exit_code']}")
    return resources


def layout_exporter(root, build, guard):
    source = DATA / "fsi-scalable-03/export_layout.cpp"
    require(source.is_file(), "Historical layout exporter source unavailable")
    obj, binary = root / "export_layout.o", root / "export_layout"
    compile_args, link_args = (list(args) for args in build["frozen_replay"]["compile"])
    compile_args[compile_args.index("-c") + 1] = str(source)
    compile_args[compile_args.index("-o") + 1] = str(obj)
    compile_args[compile_args.index("-MF") + 1] = str(root / "export_layout.d")
    link_args[link_args.index("replay_c.o")] = str(obj)
    link_args[link_args.index("-o") + 1] = str(binary)
    for name, command in (("layout-compile", compile_args), ("layout-link", link_args)):
        folder = root / name
        folder.mkdir()
        bounded_auxiliary(guard, folder, ["taskset", "-c", "0", *command], 55)
    save(root / "layout-exporter.json", {"source": str(source), "source_sha256": sha(source),
                                         "archive_sha256": build["archive"], "sha256": sha(binary),
                                         "commands": [compile_args, link_args]})
    return binary


def four_step_case():
    content = (ORIGINAL / "lu-refined/case.json").read_bytes()
    require(hashlib.sha256(content).hexdigest() == INPUTS["case.json"], "Changed cold deck")
    original = json.loads(content)
    require(original["fsi"]["steps"] == 20 and original["fsi"]["dt"] == DT
            and original["fsi"]["output_interval"] == STEPS, "Changed B416 schedule")
    abbreviated, count = re.subn(rb'("steps"\s*:\s*)20\b', rb'\g<1>4', content)
    original["fsi"]["steps"] = STEPS
    require(count == 1 and json.loads(abbreviated) == original, "Deck changed beyond step count")
    return abbreviated


def stage_inputs(folder, case):
    (folder / "case.json").write_bytes(case)
    for name in ("fluid.msh", "solid.msh"):
        source = ORIGINAL / "lu-refined" / name
        verify_sha(source, INPUTS[name])
        shutil.copyfile(source, folder / name)
    return {name: sha(folder / name) for name in INPUTS}


def reference_view(root, case, original_pieces, assembly):
    window_path = LU / "window.json"
    verify_sha(window_path, LU_SHA)
    window = read(window_path)
    require((window["job"], window["ranks"], window["steps"]) == ("608", 32, 20)
            and window["inputs"] == INPUTS and window["partition"] == original_pieces, "LU 608 identity")
    require(all(sha(LU / name) == value for name, value in INPUTS.items()), "LU 608 archive inputs")
    out = root / "LU608-prefix"
    out.mkdir()
    stage_inputs(out, case)
    verify_sha(LU / "solve.log", window["log_sha256"])
    accepted = re.findall(r"(?m)^fsi_step=(\d+) .*$", (LU / "solve.log").read_text())
    full_log = (LU / "solve.log").read_text().splitlines()
    require(list(map(int, accepted)) == list(range(1, 21)) and full_log.count("status=success") == 1,
            "LU 608 accepted-step markers")
    first_markers = [line for line in full_log if line.startswith("fsi_step=")][:STEPS]
    (out / "solve.log").write_text("\n".join([*first_markers, "status=success"]) + "\n")
    outputs = window["outputs"]
    for name in ("tube.csv", "tube_pressure_faces.csv"):
        verify_sha(LU / name, outputs["history"][name])
        with (LU / name).open(newline="") as raw, (out / name).open("x", newline="") as dest:
            reader = csv.DictReader(raw)
            writer = csv.DictWriter(dest, reader.fieldnames)
            writer.writeheader()
            writer.writerows(row for row in reader if 1 <= int(float(row["step"])) <= STEPS)
    assembly.history(out / "tube.csv", STEPS, DT)
    for suffix in ("", "_solid"):
        stem = "tube_step4" + suffix
        name = stem + ".pvtu"
        verify_sha(LU / name, outputs["indices"][name])
        sources = [p.attrib["Source"] for p in ET.parse(LU / name).findall("./PUnstructuredGrid/Piece")]
        require(sources == [f"{stem}_rank{i}.vtu" for i in range(32)], "LU 608 step-4 piece map")
        stamps = [sha(LU / item) for item in sources]
        require(hashlib.sha256("".join(stamps).encode()).hexdigest() == outputs["phase_hashes"][stem] == LU_STEP4[stem],
                "LU 608 step-4 physical shard bytes differ")
        for piece in [name, *sources]:
            (out / piece).symlink_to(LU / piece)
    save(root / "reference.json", {"scope": "read-only first four histories and step-4 fields",
                                   "window_sha256": LU_SHA, "archived": str(LU),
                                   "archived_solve_log_sha256": window["log_sha256"],
                                   "projected_accepted_log_sha256": sha(out / "solve.log"),
                                   "candidate_deck_sha256": sha(out / "case.json"),
                                   "phase_hashes": {k: v for k, v in outputs["phase_hashes"].items()
                                                    if k.startswith("tube_step4")}})
    return out


def options(build, original_pieces):
    for name, value in OPTIONS_747.items():
        verify_sha(OPT / name, value)
    startup = read(OPT / "run.json")
    qualify = read(OPT / "startup-qualification.json")
    require(qualify["eligible"] and startup["partition"] == original_pieces
            and startup["binary"] == build["binary"], "747 B signed options or partition")
    cmd = startup["command"]
    require(cmd[8] == str(ELF) and cmd[9:13] == ["-case", "case.json", "-partition", str(ORIGINAL / "partition")],
            "747 launch prefix differs")
    opts = cmd[13:]
    keep = {"-rcr_bulk_monolithic_mg_coarse_processes": "1", "-rcr_bulk_monolithic_mg_coarse_rows_per_rank": "0",
            "-rcr_bulk_monolithic_mg_solid_near_nullspace": "true", "-rcr_bulk_monolithic_mg_solid_rtol": "0.001",
            FACTOR: "mumps", MEMORY: "1024", "-ksp_rtol": "1e-06", "-ksp_atol": "1e-23", "-ksp_max_it": "500"}
    require(all(opts.count(key) == 1 and opts[opts.index(key)+1] == value for key, value in keep.items()),
            "747 numerical controls")
    extra = ["-fsi_assembly_report", "true", "-solver_rank_report", "true",
             "-ksp_view_rhs", "binary:outer-rhs.petsc::append"]
    require(not set(extra[::2]).intersection(opts), "Duplicate added options")
    return [*opts, *extra]


def read_layout(folder, ranks):
    mapping = {}
    for rank in range(ranks):
        with (folder / f"rows-{rank}.csv").open() as stream:
            for datum in csv.DictReader(stream):
                row = int(datum["row"])
                kind = int(datum["kind"])
                field = "RCR" if kind == 3 else datum["field"]
                key = (field, int(datum["entity"]), kind, int(datum["component"]))
                require(row not in mapping, "Duplicate PETSc owner row")
                mapping[row] = key
    require(set(mapping) == set(range(DOFS)) and len(set(mapping.values())) == DOFS, "Global DOF bijection")
    with (folder / "port.csv").open() as stream:
        ports = list(csv.DictReader(stream))
    require(len(ports) == 1, "Missing authenticated RCR port row")
    port = ports[0]
    require(int(port["rows"]) == DOFS and float(port["dt"]) == DT
            and mapping[int(port["pressure_row"])] == ("RCR", int(port["tag"]), 3, 0)
            and sum(key[0] == "RCR" for key in mapping.values()) == 1, "Unique non-nodal RCR pressure DOF")
    return [mapping[i] for i in range(DOFS)]


def rhs_vector(path):
    with path.open("rb") as stream:
        header = stream.read(8)
        require(len(header) == 8 and struct.unpack(">ii", header) == (1211214, DOFS), "PETSc first RHS object")
        raw = stream.read(8 * DOFS)
        vector = np.frombuffer(raw, dtype=">f8")
    require(vector.size == DOFS and np.isfinite(vector).all(), "Incomplete or nonfinite first RHS")
    return header + raw, vector.astype(np.float64)


def rhs_compare(folder, layout, anchor_layout, anchor_vector):
    raw, values = rhs_vector(folder / "outer-rhs.petsc")
    (folder / "first-outer-rhs.petsc").write_bytes(raw)
    actual_sha = hashlib.sha256(raw).hexdigest()
    result = {"raw_rhs_sha256": actual_sha, "raw_byte_identical": actual_sha == RHS_SHA,
              "rows": DOFS, "storage_layout_matches_archive": layout == anchor_layout,
              "canonical_comparable": set(layout) == set(anchor_layout)}
    if not result["canonical_comparable"]:
        result["reason"] = "Global DOF key sets differ"
        result["current_only"] = len(set(layout) - set(anchor_layout))
        result["reference_only"] = len(set(anchor_layout) - set(layout))
        result["current_l2"] = float(np.linalg.norm(values))
        return result
    index = {key: row for row, key in enumerate(layout)}
    projected = values[[index[key] for key in anchor_layout]]
    delta = projected - anchor_vector
    result.update(canonical_order="archived B416 PETSc rows via owner field/entity/kind/component",
                  canonical_sha256=hashlib.sha256(projected.astype(">f8").tobytes()).hexdigest(),
                  reference_l2=float(np.linalg.norm(anchor_vector)), current_l2=float(np.linalg.norm(projected)),
                  difference_l2=float(np.linalg.norm(delta)), difference_inf=float(np.max(np.abs(delta))),
                  differing_entries=int(np.count_nonzero(delta)), rcr_archived_row=anchor_layout.index(
                      next(key for key in anchor_layout if key[0] == "RCR")))
    result["difference_relative_l2"] = result["difference_l2"] / result["reference_l2"]
    return result


def make_topology():
    lines = subprocess.check_output(["lscpu", "-p=CPU,CORE,SOCKET,NODE"], text=True)
    rows = {}
    for line in lines.splitlines():
        if line and not line.startswith("#"):
            cpu, core, socket, numa = map(int, line.split(","))
            rows[cpu] = {"core": core, "socket": socket, "numa": numa}
    require(set(rows) == set(range(128)) and len({(r["core"], r["socket"]) for r in rows.values()}) == 128,
            "Unexpected physical node topology")
    return rows


def binding_proof(resources, native, topology, ranks):
    actual = resources["bindings"]
    require(set(map(int, actual)) == set(range(ranks)) and len(native) == ranks, "Incomplete live MPI bindings")
    result = {}
    seen = set()
    for rank, bound in actual.items():
        require(len(bound) == 1 and bound[0] in range(ranks), f"Invalid live CPU mask for rank {rank}")
        cpu = bound[0]
        place = topology[cpu]
        require(native[str(rank)][0] == place["socket"], f"MPI and kernel socket disagree for rank {rank}")
        result[str(rank)] = {"cpu": cpu, **place, "openmpi_socket_core_hwthread": native[str(rank)]}
        seen.add(cpu)
    require(seen == set(range(ranks)), "Rank bindings overlap")
    return result


def event_receipt(path, ranks):
    result = {}
    with path.open() as stream:
        reader = csv.DictReader(stream)
        required = {"Stage Name", "Event Name", "Rank", "Count", "Time", "Num Messages", "Message Length", "Num Reductions"}
        require(required <= set(reader.fieldnames or ()), "Unexpected PETSc event columns")
        for row in reader:
            rank = int(row["Rank"])
            values = [float(row[k]) for k in ("Count", "Time", "Num Messages", "Message Length", "Num Reductions")]
            require(0 <= rank < ranks and all(math.isfinite(v) and v >= 0 for v in values), "Invalid PETSc event")
            key = f'{row["Stage Name"]}/{row["Event Name"]}'
            event = result.setdefault(key, {})
            require(rank not in event, f"Duplicate PETSc event/rank {key}")
            event[rank] = values
    require(METRICS in result and set(result[METRICS]) == set(range(ranks)), "No all-rank PETSc summary")
    compact = {}
    for key, event in result.items():
        data = list(event.values())
        compact[key] = {"active_ranks": sum(row[0] > 0 for row in data), "rank_records": len(data),
                        "max_rank_count": max(row[0] for row in data), "max_rank_time_s": max(row[1] for row in data),
                        "median_rank_time_s": statistics.median(row[1] for row in data),
                        "rank_sum_messages": sum(row[2] for row in data), "rank_sum_message_bytes": sum(row[3] for row in data),
                        "max_rank_reductions": max(row[4] for row in data)}
    return compact


def solver_proof(lines, linear, ranks, protocol):
    solid = protocol.records(lines, "mg_solid_block ")
    coarse = protocol.records(lines, "pc_monolithic_mg prefix=rcr_bulk_ ")
    require(len(solid) == linear["corrections"] and not protocol.records(lines, "mg_solid_failure ")
            and all(r["near_null_modes"] == "6" and r["solver"] == "gmres_gamg" and float(r["rtol"]) == 1e-3
                    and int(r["rows"]) == 22995 for r in solid), "Actual six-mode structural setup or return")
    require(coarse and all(r["coarse_processes"] == "1" and r["single_precision"] == "0"
                           and r["saddle_point"] == "1" for r in coarse), "Actual coupled FP64 coarse size")
    text = "\n".join(lines)
    require("package used to perform factorization: mumps" in text, "Actual factor package view is missing")
    unused = set(re.findall(r"(?m)^Option left: name:(\S+)", text))
    require(linear["effective_options"].get(FACTOR) == "mumps" and linear["effective_options"].get(MEMORY) == "1024"
            and not unused.intersection({FACTOR, MEMORY, "-ksp_view_rhs", "-fsi_assembly_report", "-solver_rank_report"}),
            "Required diagnostics or scoped factor options unconsumed")
    counts = re.findall(r"(?m)^\s*INFOG\(18\) \(size of all MUMPS internal data allocated during factorization: value on the most memory consuming processor\):\s*(\d+)\s*$", text)
    used = [int(n) for n in counts]
    require(used and 0 < max(used) <= 1024, "Missing or over-cap measured MUMPS allocation")
    chunks = ("\n" + text).split("\nsolver_report ")[1:]
    require(len(chunks) == STEPS, "Incomplete per-step solver trees")
    reports = []
    for step, chunk in enumerate(chunks, 1):
        header, body = chunk.split("\n", 1)
        require(protocol.records(["solver_report " + header], "solver_report ")[0]["step"] == str(step),
                "Wrong per-step solver tree order")
        nodes = protocol.records(body.splitlines(), "solver_node ")
        reports.append({"step": step})
        for suffix, pc, prefix, size in (("", "telescope", COARSE[1:].removesuffix("telescope_"), ranks),
                                        ("/telescope", "lu", COARSE[1:], 1)):
            selected = [n for n in nodes if n.get("path") == "root/rcr_bulk/monolithic_coarse" + suffix]
            require(sorted(int(n["rank"]) for n in selected) == list(range(size)),
                    f"Wrong {pc} rank set at step {step}")
            rows = int(selected[0]["operator_rows"])
            require(rows > 0 and all(int(n["comm_size"]) == size and n["pc"] == pc and n["ksp"] == "preonly"
                                     and n["prefix"] == prefix and n["operator_set"] == "1" and n["pc_reason"] == "0"
                                     and int(n["ksp_reason"]) > 0 and n["last_iterations"] == "1"
                                     and int(n["operator_rows"]) == int(n["operator_columns"]) == rows for n in selected)
                    and sum(int(n["operator_local_rows"]) for n in selected) == rows
                    and sum(int(n["operator_local_columns"]) for n in selected) == rows,
                    f"Wrong {pc} solver tree or row ownership at step {step}")
            reports[-1][pc] = {"observed_ranks": size, "operator_rows": rows}
        require(reports[-1]["telescope"]["operator_rows"] == reports[-1]["lu"]["operator_rows"],
                f"Coarse parent and LU child dimensions differ at step {step}")
    return {"coarse_rows": sorted({int(row["coarsest_rows"]) for row in coarse}), "child_ranks": 1,
            "structure_near_modes": 6, "structure_rows": 22995, "factor": "mumps",
            "mumps_max_allocation_mb": max(used), "mumps_reported_allocations_mb": used, "step_trees": reports}


def arm(root, ranks, case, inputs, old_pieces, build, opts, exporter, topology, anchor_layout, anchor_rhs,
        reference, meshes, policy, contracts, status):
    _, scale, protocol, guard = contracts
    guard.RANKS = ranks
    folder = root / f"rank-{ranks}"
    folder.mkdir()
    initial = guard.measurement([], folder)
    save(folder / "arm-admission.json", initial)
    require(initial["effective_headroom_bytes"] >= guard.RSS_CAP + guard.HEADROOM
            and initial["disk_available_bytes"] >= guard.MIN_DISK + WINDOW_DISK and initial["disk_inodes_available"] >= 1024,
            "Rank arm preflight resource refusal")
    for node in (0, 1):
        (folder / f"numa{node}-before.txt").write_text(Path(f"/sys/devices/system/node/node{node}/meminfo").read_text())
    stages = folder / "prepare-input"
    stages.mkdir()
    require(stage_inputs(folder, case) == stage_inputs(stages, case) == inputs, "Partition/solve physical inputs")
    if ranks == 32:
        part, pieces = ORIGINAL / "partition", old_pieces
        status["partition_prepare_s"] = 0
    else:
        # Keep the signed scale_c preparation argv and shard contract. The outer
        # watchdog adds the host and cgroup reserve throughout preparation.
        part = stages / "partition"
        preparation = ["taskset", "-c", "0", str(ELF), "-case", "case.json", "-prepare", str(part), "-parts", str(ranks)]
        status["partition_prepare_s"] = bounded_auxiliary(guard, stages, preparation, scale.PREPARE_SECONDS)["T_job"]
        pieces = {f.name: sha(f) for f in part.iterdir() if f.is_file()}
    require(set(pieces) == {"manifest.yaml", *(f"rank_{i}.h5" for i in range(ranks))}, "Incorrect partition shard set")
    require(pieces == {f.name: sha(f) for f in part.iterdir() if f.is_file()}, "Changed partition bytes")
    manifest = dict(line.split(": ", 1) for line in (part / "manifest.yaml").read_text().splitlines())
    require(manifest == {"version":"1", "global_nodes":"19565", "global_cells":"105984", "ranks":str(ranks)},
            "Wrong exact-mesh partition shape")
    save(folder / "partition.json", {"path": str(part), "inputs": inputs, "pieces": pieces})
    launcher = [MPI, "--map-by", "core", "--bind-to", "core", "--report-bindings", "-n", str(ranks)]
    prefix = ["taskset", "-c", f"0-{ranks-1}", *launcher]
    layout_dir = folder / "global-dof-map"
    layout_dir.mkdir()
    layout_command = [*prefix, str(exporter), str(folder / "case.json"), str(part), str(layout_dir)]
    save(layout_dir / "argv.json", layout_command)
    mapping_run = bounded_auxiliary(guard, layout_dir, layout_command, 45, require_exit=False)
    try:
        require(mapping_run["exit_code"] == 0, f"Layout exporter exited {mapping_run['exit_code']}")
        current_layout = read_layout(layout_dir, ranks)
    except (ValueError, OSError) as error:
        current_layout = None
        status["rhs_mapping_failure"] = str(error)
    command = [*prefix, str(ELF), "-case", "case.json", "-partition", str(part), *opts]
    save(folder / "launch.json", {"command": command, "case": inputs, "rank_parts": str(part),
                                   "threads": {name: os.environ[name] for name in THREADS}})
    begin = time.monotonic()
    resources = guard.run(folder, command, WALL)
    save(folder / "resources.json", resources)
    save(folder / "run.json", {"command": command, "binary": build["binary"], "inputs": inputs,
                                "partition": pieces, "job": os.environ["SLURM_JOB_ID"], "ranks": ranks,
                                "steps": STEPS, "start_step": 0, "policy": policy,
                                "log_sha256": sha(folder / "solve.log"), **resources})
    save(folder / "clock.json", {"begin": begin, "end": time.monotonic(), "scope": "guarded cold executable window"})
    status.update(process_exit=resources["exit_code"], T_job=resources["T_job"], rss_peak=resources["rss_peak"],
                  guard_error=resources["guard_error"], rank_bindings_seen=len(resources["bindings"]))
    require(resources["exit_code"] == 0 and not resources["guard_error"], "Candidate solver failed or guard tripped")
    log = (folder / "solve.log").read_text()
    bindings = binding_proof(resources, scale.read_bindings(log, ranks), topology, ranks)
    save(folder / "bindings.json", {"active": ranks, "allocated": 128, "ranks": bindings})
    status["placement"] = {"active_physical_cores": ranks, "cpu_list": sorted(row["cpu"] for row in bindings.values()),
                           "socket_rank_counts": {str(i): sum(row["socket"] == i for row in bindings.values())
                                                  for i in sorted({row["socket"] for row in bindings.values()})},
                           "numa_rank_counts": {str(i): sum(row["numa"] == i for row in bindings.values())
                                                for i in sorted({row["numa"] for row in bindings.values()})}}
    line = protocol.audit_corrections(folder, STEPS, ranks, policy)
    require(line["dofs"] == DOFS and 0 <= line["max_ratio"] <= 1 and line["corrections"] > 0,
            "Original per-system calibrated residual")
    save(folder / "original-corrections.json", line)
    if current_layout is not None:
        result = rhs_compare(folder, current_layout, anchor_layout, anchor_rhs)
    else:
        raw, native_vector = rhs_vector(folder / "outer-rhs.petsc")
        (folder / "first-outer-rhs.petsc").write_bytes(raw)
        first_sha = hashlib.sha256(raw).hexdigest()
        result = {"canonical_comparable": False, "reason": status["rhs_mapping_failure"],
                  "raw_rhs_sha256": first_sha, "raw_byte_identical": first_sha == RHS_SHA,
                  "current_l2": float(np.linalg.norm(native_vector))}
    first = line["rows"][0]
    result["logged_current_rhs_l2"] = float(first["rhs_norm"])
    result["stream_matches_current_first_correction"] = (
        first["step"] == first["newton"] == "1" and
        math.isclose(result["current_l2"], result["logged_current_rhs_l2"], rel_tol=1e-14))
    save(folder / "first-rhs.json", result)
    status["first_rhs"] = result
    require(result["stream_matches_current_first_correction"], "First RHS stream and current-system first norm differ")
    if ranks == 32:
        require(result["raw_byte_identical"] and result.get("storage_layout_matches_archive"),
                "Rerun 32-rank first RHS or its original PETSc ordering changed")
    status["tree"] = solver_proof(log.splitlines(), line, ranks, protocol)
    save(folder / "solver-tree-gate.json", status["tree"])
    save(folder / "output-manifest.json", protocol.output_manifest(folder, STEPS, ranks, dt=DT, interval=STEPS))
    physics = protocol.compare_trajectories(folder, reference, STEPS, meshes, (ranks, 32), policy, dt=DT, interval=STEPS)
    save(folder / "physical-gates.json", physics)
    events = event_receipt(folder / "petsc-events.csv", ranks)
    save(folder / "events.json", events)
    assembly = [s for s in log.splitlines() if s.startswith(("fsi_assembly_plan ", "fsi_execution_plan "))]
    require(len(assembly) >= 2 and any(key.endswith("/KSPSolve") for key in events), "Assembly/KSP telemetry missing")
    rank_report = protocol.records(log.splitlines(), "solver_rank_report ")
    require(rank_report and {int(row["rank"]) for row in rank_report} == set(range(ranks)), "Missing assembly rank metrics")
    clocks = ("solve_seconds", "assembly_seconds", "ghost_seconds", "setup_seconds", "schur_setup_seconds",
              "linear_seconds", "callback_seconds", "failure_sync_seconds", "assembly_finalize_seconds")
    step_clocks = [dict(step=int(r["step"]), **{key: float(r[key]) for key in clocks}) for r in line["solver_reports"]]
    require(all(math.isfinite(row[key]) and row[key] >= 0 for row in step_clocks for key in clocks), "Invalid step clocks")
    communication = {key: events[METRICS][key] for key in ("rank_sum_messages", "rank_sum_message_bytes",
                                                         "max_rank_reductions")}
    exchange_events = {key: value for key, value in events.items()
                       if re.search(r"/(?:VecScatter|SF(?:Reduce|Bcast|Fetch)|MPI|PetscBarrier|BuildTwoSided)", key)}
    save(folder / "metrics.json", {"assembly": assembly, "assembly_rank_reports": rank_report,
                                    "event_scope": "inclusive, rank-reduced, nested",
                                    "step_clocks_rank_maxima": step_clocks,
                                    "pc_ksp_events": {key: value for key, value in events.items()
                                                     if key.split("/")[-1] in ("PCSetUp", "PCApply", "KSPSetUp", "KSPSolve")},
                                    "linear_corrections": line["rows"], "stage_communication_counts": communication,
                                    "communication_event_clocks": exchange_events,
                                    "exclusive_mpi_time_available": False})
    require(stage_inputs_check(folder) == inputs, "Run changed physical inputs")
    status.update(eligible=True, accepted_steps=STEPS, corrections=line["corrections"],
                  ksp_iterations=line["ksp_iterations"], max_original_fraction=line["max_ratio"],
                  peak_physical_gate=max(physics["physical_gates"].values()), stage_communication_counts=communication)


def stage_inputs_check(folder):
    return {name: sha(folder / name) for name in INPUTS}


def main(root):
    require(os.environ.get("SLURM_JOB_ID") and sorted(os.sched_getaffinity(0)) == list(range(128))
            and all(os.environ.get(name) == "1" for name in THREADS), "Invalid exclusive batch resources")
    contracts = load_contracts()
    tube, _, protocol, guard = contracts
    import benchmark_fsi_assembly as assembly

    admission = guard.measurement([], root)
    save(root / "disk-budget.json", {"available_bytes": admission["disk_available_bytes"], "examples": ARCHIVED_B_FOOTPRINT,
                                     "per_arm_write_allowance_bytes": WINDOW_DISK,
                                     "all_arms_write_allowance_bytes": WINDOW_DISK * len(RANKS),
                                     "ongoing_disk_reserve_bytes": guard.MIN_DISK, "memory_headroom_bytes": guard.HEADROOM,
                                     "memory_trip_bytes": guard.TRIP})
    require(admission["disk_available_bytes"] >= guard.MIN_DISK + WINDOW_DISK
            and admission["effective_headroom_bytes"] >= guard.RSS_CAP + guard.HEADROOM,
            "Host entry lacks disk or memory for any B416 arm")
    build = load_release(root)
    archive_provenance = B692 / "provenance.json"
    verify_sha(archive_provenance, PROVENANCE_692_SHA)
    original = read(archive_provenance)
    require(original["inputs"] == INPUTS and original["partition"] == str(ORIGINAL / "partition"),
            "692 physical/partition provenance")
    old_pieces = original["pieces"]
    require(old_pieces == {f.name: sha(f) for f in (ORIGINAL / "partition").iterdir() if f.is_file()},
            "692 partition hashes")
    case = four_step_case()
    reference = reference_view(root, case, old_pieces, assembly)
    inputs = stage_inputs_check(reference)
    meshes = [tube.read_mesh(reference / name) for name in ("fluid.msh", "solid.msh")]
    policy = protocol.select("CALIBRATED-v2", "fixed-1e-6")
    opts = options(build, old_pieces)
    topology = make_topology()
    helper_files = {str(Path(module.__file__).resolve()): sha(Path(module.__file__).resolve())
                    for module in (*contracts, assembly)}
    save(root / "plan.json", {"source": COMMIT, "tree": TREE, "elf_sha256": build["binary"], "launcher_ranks": RANKS,
                              "options": opts, "inputs": inputs, "archived_692_inputs": INPUTS,
                              "reference_existing_partition": old_pieces, "topology": topology,
                              "option_source_747": OPTIONS_747, "helper_sha256": helper_files,
                              "policy": policy, "wall_seconds_per_arm": WALL})
    exporter = layout_exporter(root, build, guard)
    frozen = OLD / "B416-690/B416_near_nullspace/frozen-gate.json"
    verify_sha(frozen, FROZEN_690_SHA)
    archived_layout_hashes = {p.name: sha(p) for p in sorted(LAYOUT.glob("*.csv"))}
    require(archived_layout_hashes == read(frozen)["layout_hashes"], "690 archived DOF map hashes")
    save(root / "archived-layout.json", {"path": str(LAYOUT), "csv_sha256": archived_layout_hashes,
                                         "frozen_gate_sha256": FROZEN_690_SHA})
    anchor_layout = read_layout(LAYOUT, 32)
    require(anchor_layout[-1][0] == "RCR", "Archived B416 RCR last row")
    verify_sha(ORIGINAL / "lu-refined/rhs.petsc", RHS_SHA)
    _, anchor_rhs = rhs_vector(ORIGINAL / "lu-refined/rhs.petsc")
    report = {"job": os.environ["SLURM_JOB_ID"], "scope": "B416 fixed-mesh cold four-step startup",
              "planned_ranks": RANKS, "arms": [], "scaling": {}}
    for ranks in RANKS:
        row = {"ranks": ranks, "allocated_cpus": 128, "eligible": False}
        report["arms"].append(row)
        try:
            arm(root, ranks, case, inputs, old_pieces, build, opts, exporter, topology, anchor_layout, anchor_rhs,
                reference, meshes, policy, contracts, row)
        except Exception as error:
            row["error"] = f"{type(error).__name__}: {error}"
            print(f"ranks {ranks}: {row['error']}", flush=True)
        save(root / "summary.json", report)
    anchor = next((row for row in report["arms"] if row["ranks"] == 32 and row["eligible"]), None)
    if anchor:
        for row in report["arms"]:
            if row["eligible"]:
                speed = anchor["T_job"] / row["T_job"]
                report["scaling"][str(row["ranks"])] = {"T_job": row["T_job"], "T32_over_Tp": speed,
                                                      "efficiency_relative_32": 32*speed/row["ranks"]}
    report["eligible_windows"] = sum(row["eligible"] for row in report["arms"])
    verify_sha(ELF, build["binary"])
    require(subprocess.check_output(["git", "rev-parse", "HEAD", "HEAD^{tree}"], cwd=SOURCE, text=True).splitlines()
            == [COMMIT, TREE], "Release source advanced during allocation")
    save(root / "summary.json", report)
    return int(report["eligible_windows"] != len(RANKS))


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]).resolve(strict=True)))
