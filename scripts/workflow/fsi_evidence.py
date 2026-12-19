"""Resolve qualification reuse from pinned identities and scoped receipts."""

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re


class Unavailable(ValueError):
    """Raw evidence is missing, inconsistent, or outside the registered scope."""


class Rejected(ValueError):
    """Authentic raw evidence demonstrates a failed numerical criterion."""


def require(condition, reason):
    if not condition:
        raise Unavailable(reason)


def gate(condition, reason):
    if not condition:
        raise Rejected(reason)


def object_pairs(items):
    result = dict(items)
    require(len(result) == len(items), "duplicate JSON key")
    return result


def invalid_constant(value):
    raise Unavailable(f"nonfinite JSON constant {value}")


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"),
                      object_pairs_hook=object_pairs, parse_constant=invalid_constant)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024**2), b""):
            digest.update(chunk)
    return digest.hexdigest()


def digest(value, length=64):
    return isinstance(value, str) and re.fullmatch(f"[0-9a-f]{{{length}}}", value) is not None


def contained(root, name, directory=False):
    require(isinstance(name, str) and "\\" not in name and ":" not in name, "invalid relative artifact path")
    relative = PurePosixPath(name)
    require(not relative.is_absolute() and relative.parts and relative.as_posix() == name
            and ".." not in relative.parts,
            "artifact path escapes its root")
    path = root.joinpath(*relative.parts)
    require(path.resolve(strict=True) == path and (path.is_dir() if directory else path.is_file()),
            f"expected regular artifact {name}")
    return path


IDENTITY_FIELDS = {
    "case_id", "source_sha", "relevant_source", "binary_sha256", "yaml_sha256",
    "mesh_sha256", "partition_sha256", "dependencies", "ranks", "threads", "binding",
    "solver_options", "initial_state", "first_step", "last_step", "dt", "output_protocol",
    "protocol",
}


def identity(value):
    require(isinstance(value, dict) and set(value) == IDENTITY_FIELDS, "incomplete run identity")
    require(digest(value["source_sha"], 40) and digest(value["binary_sha256"])
            and digest(value["yaml_sha256"]) and digest(value["partition_sha256"]),
            "missing source, ELF, deck or partition fingerprint")
    relevant = value["relevant_source"]
    require(digest(relevant, 40) or digest(relevant), "missing relevant-source fingerprint")
    mesh = value["mesh_sha256"]
    require(isinstance(mesh, dict) and mesh and all(digest(d) for d in mesh.values()),
            "missing mesh fingerprints")
    dependencies = value["dependencies"]
    require(isinstance(dependencies, dict) and all(dependencies.get(key) for key in
            ("petsc", "mpi", "configuration_sha256"))
            and digest(dependencies["configuration_sha256"]), "missing dependency identity")
    require(all(type(value[key]) is int and value[key] > 0 for key in
                ("ranks", "threads", "first_step", "last_step"))
            and value["last_step"] >= value["first_step"], "invalid ranks or window")
    require(type(value["dt"]) in (int, float) and 0 < value["dt"] < float("inf"), "invalid step size")
    require(all(isinstance(value[key], str) and value[key] for key in
                ("case_id", "binding", "initial_state", "output_protocol", "protocol"))
            and isinstance(value["solver_options"], list) and value["solver_options"]
            and all(isinstance(x, str) and x for x in value["solver_options"]),
            "missing controls or protocol")
    return {key: value[key] for key in IDENTITY_FIELDS - {"source_sha"}}


def scopes(value):
    require(isinstance(value, list) and value and all(isinstance(item, str) and item for item in value)
            and len(set(value)) == len(value), "missing or repeated qualification scopes")
    return set(value)


def classify(registry, request):
    """A new commit alone has no effect when relevant source and inputs are identical."""
    try:
        candidate = identity(request["identity"])
        required = scopes(request["scopes"])
        ready = request["fresh_inputs_ready"]
        require(type(ready) is bool, "fresh_inputs_ready must be an explicit boolean")
        if candidate["case_id"].startswith("official-pipe3d-"):
            require(digest(candidate["dependencies"].get("partition_tree")),
                    "unverified partition shard inventory")
        require(type(registry.get("schema", 1)) is int and registry.get("schema", 1) == 1
                and isinstance(registry["runs"], list), "unsupported registry schema")
        matches = []
        seen = set()
        for historical in registry["runs"]:
            key = historical["run_id"]
            require(isinstance(key, str) and key.strip() and key not in seen,
                    "missing or duplicate run identity")
            seen.add(key)
            archived = identity(historical["identity"])
            if archived["case_id"] == candidate["case_id"] and not archived["dependencies"].get("partition_tree"):
                # A missing job inventory must not be mistaken for a novel run.
                deps = dict(archived["dependencies"], partition_tree=candidate["dependencies"].get("partition_tree"))
                if archived | {"dependencies": deps} == candidate:
                    return dict(decision="BLOCKED", run=historical["run_id"],
                                reason="historical job lacks a shard inventory")
            if archived != candidate:
                continue
            require(historical["archive_id"] and digest(historical["manifest_sha256"])
                    and digest(historical["historical_independent_receipt_sha256"]),
                    "matching historical record lacks an original inventory or independent receipt identity")
            require(all(result in {"PASS", "FAIL", "BLOCKED", "NOT RUN"}
                        for result in historical["qualification"].values()),
                    "matching historical record has an unknown qualification status")
            if "terminal" in historical:
                terminal = historical["terminal"]
                require(isinstance(terminal, list) and len(terminal) >= 4
                        and terminal[:1] == [key] and terminal[2:4] == ["COMPLETED", "0:0"],
                        "historical scheduler receipt does not match a successful run")
            matches.append(historical)
        for historical in matches:
            if any(historical["qualification"].get(scope) == "FAIL" for scope in required):
                return dict(decision="BLOCKED", run=historical["run_id"],
                            reason="matching historical numerical failure requires diagnosis")
        for historical in matches:
            passed = {scope for scope, result in historical["qualification"].items() if result == "PASS"}
            if required <= passed:
                return dict(decision="REUSE", run=historical["run_id"],
                            reason="matching identity and prior scoped acceptance")
        for historical in matches:
            reverify = historical.get("reverify", [])
            require(isinstance(reverify, list) and all(isinstance(s, str) for s in reverify),
                    "malformed reread scope")
            passed = {s for s, state in historical["qualification"].items() if state == "PASS"}
            if required <= (passed | set(reverify)) and historical.get("raw_available") is True:
                return dict(decision="REVERIFY", run=historical["run_id"],
                            reason="matching raw originals can close the evidence gap")
        if ready and not matches:
            return dict(decision="RUN", reason="new run identity with registered inputs")
        if ready and request.get("capture_required") is True:
            return dict(decision="RUN", reason="registered inputs and explicitly required fresh capture")
        return dict(decision="BLOCKED", reason="required evidence or runnable inputs are missing")
    except (ValueError, KeyError, TypeError, AttributeError) as error:
        return dict(decision="BLOCKED", reason=str(error))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("registry", type=Path)
    parser.add_argument("requests", type=Path)
    args = parser.parse_args()
    registry = read(args.registry)
    plans = {name: classify(registry, request) for name, request in read(args.requests).items()}
    print(json.dumps(plans, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
