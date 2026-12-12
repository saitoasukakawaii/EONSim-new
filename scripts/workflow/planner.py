"""Normalize a trusted experiment specification into a deterministic batch DAG."""
from collections import defaultdict
import json
import math
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
import re
import string

from .resources import estimate, number, parallel_limit, partition_name
from .verify import validate


def _unique(pairs):
    result = {}
    for key, value in pairs:
        if not isinstance(key, str) or key in result:
            raise ValueError(f"non-string or duplicate key: {key!r}")
        result[key] = value
    return result


def load_spec(path: Path) -> dict:
    data = _load(path)
    if not isinstance(data, dict):
        raise ValueError("expected a batch object")
    return data


def _load(path: Path):
    text = path.read_text(encoding="utf-8")
    try:
        return json.loads(text, object_pairs_hook=_unique)
    except json.JSONDecodeError:
        try:
            import yaml
        except ImportError as exc:
            raise ValueError("install PyYAML for non-JSON YAML plans") from exc

    class StrictLoader(yaml.SafeLoader):
        def construct_mapping(self, node, deep=False):
            return _unique(self.construct_pairs(node, deep=deep))

    try:
        return yaml.load(text, Loader=StrictLoader)
    except yaml.YAMLError as exc:
        raise ValueError(f"invalid YAML: {exc}") from exc


def _fields(obj, allowed, label):
    if not isinstance(obj, dict) or obj.keys() - set(allowed.split()):
        raise ValueError(f"{label} expects an object with keys in [{allowed}]")
    return obj


def _slug(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,95}", value):
        raise ValueError(f"invalid identifier: {value!r}")
    return value


def _text(value):
    if not isinstance(value, str) or not value.strip() or "\x00" in value:
        raise ValueError(f"expected nonempty string: {value!r}")
    return value


def _strings(value, name):
    if not isinstance(value, list):
        raise ValueError(f"{name} must be a list")
    return [_text(s) for s in value]


def _arguments(case):
    command = _strings(case.get("command"), "command")
    if not command:
        raise ValueError("empty command")
    fields = set()
    for arg in command:
        for _, field, spec, conversion in string.Formatter().parse(arg):
            if field is not None:
                if spec or conversion or field not in {
                    "root", "work", "ranks", "threads", "checkpoint", "binary", "inputs", "python"
                }:
                    raise ValueError(f"invalid argument placeholder: {field!r}")
                fields.add(field)
    if ("checkpoint" in fields) != ("restart_from" in case):
        raise ValueError("restart_from requires {checkpoint} and vice versa")
    if "binary" in fields and "binary" not in case:
        raise ValueError("{binary} requires a binary path")
    if "pair" in case and "binary" not in fields:
        raise ValueError("timing pairs must execute the declared {binary}")


def _order_pairs(cases, records):
    groups = {}
    for case in cases:
        if "pair" not in case:
            continue
        pair = _fields(case["pair"], "group arm index signature", "pair")
        group = _slug(pair.get("group"))
        index = number(pair.get("index"), "pair index")
        arm = pair.get("arm")
        _text(pair.get("signature"))
        members = groups.setdefault(group, {})
        if arm not in ("A", "B") or (index, arm) in members:
            raise ValueError(f"{group}: duplicate or invalid arm")
        members[index, arm] = case
    for group, members in groups.items():
        n = len(members) // 2
        order = [(i, arm) for i in range(1, n + 1) for arm in ("AB" if i % 2 else "BA")]
        if n not in (1, 3, 5) or set(order) != members.keys():
            raise ValueError(f"{group}: expected 1, 3 or 5 complete AB/BA pairs")
        # Pool the histories so independent wall-time and RSS measurements
        # cannot silently put two timing arms on different resource budgets.
        pooled = [row for c in members.values() for row in records[c["id"]]]
        previous = None
        for key in order:
            case = members[key]
            records[case["id"]] = pooled
            if previous:
                if (previous["binary"] != case["binary"]
                        or previous["pair"]["signature"] != case["pair"]["signature"]):
                    raise ValueError(f"{group}: different binary or signature")
                if previous["id"] not in case["needs"]:
                    case["needs"].append(previous["id"])
            previous = case


_RESOURCE_KEYS = "nodes ranks threads mem_mb minutes exclusive"


def plan(spec: dict, inventory: dict, history: list[dict]) -> dict:
    _fields(spec, "version partition max_parallel defaults cases", "batch")
    if number(spec.get("version", 1), "version") != 1:
        raise ValueError("unsupported plan version")
    partition = partition_name(spec.get("partition"))
    if not isinstance(inventory, dict) or inventory.get("partition") != partition:
        raise ValueError("inventory partition mismatch")
    for key in ("nodes", "cpus_per_node", "mem_mb", "free_disk_mb"):
        number(inventory.get(key), key)
    if inventory.get("max_minutes") is not None:
        number(inventory["max_minutes"], "max_minutes")
    if not isinstance(history, list):
        raise ValueError("history must be a list")
    records = defaultdict(list)
    for row in history:
        if not isinstance(row, dict):
            raise ValueError("history entries must be objects")
        records[_slug(row.get("id"))].append(row)
    defaults = _fields(spec.get("defaults", {}), _RESOURCE_KEYS, "defaults")
    if not isinstance(spec.get("cases"), list) or not spec["cases"]:
        raise ValueError("cases must be a nonempty list")
    by_id = {}
    disk = 0
    for raw in spec["cases"]:
        case = dict(_fields(raw, "id command needs verify retries checkpoint restart_from resources "
                                  "pair inputs binary disk_mb expected_inputs expected_binary_sha256", "case"))
        name = _slug(case.get("id"))
        if name in by_id:
            raise ValueError(f"duplicate case: {name}")
        by_id[name] = case
        case["inputs"] = _strings(case.get("inputs", []), "inputs")
        if "expected_inputs" in case:
            required = case["expected_inputs"]
            if (not isinstance(required, dict) or not required
                    or set(required) != {Path(p).name for p in case["inputs"]}
                    or not all(isinstance(d, str) and re.fullmatch("[0-9a-f]{64}", d)
                               for d in required.values())):
                raise ValueError(f"{name}: incomplete expected input identity")
        if "binary" in case:
            _text(case["binary"])
        if "expected_binary_sha256" in case and (
                "binary" not in case or not isinstance(case["expected_binary_sha256"], str)
                or not re.fullmatch("[0-9a-f]{64}", case["expected_binary_sha256"])):
            raise ValueError(f"{name}: invalid expected binary identity")
        if "checkpoint" in case:
            checkpoint = Path(_text(case["checkpoint"]))
            if checkpoint.is_absolute() or ".." in checkpoint.parts or not checkpoint.parts:
                raise ValueError("checkpoint must stay inside the attempt directory")
        if "restart_from" in case:
            _slug(case["restart_from"])
        case["needs"] = _strings(case.get("needs", []), "needs")
        if len(set(case["needs"])) != len(case["needs"]):
            raise ValueError(f"{name}: duplicate dependency")
        _arguments(case)
        if not isinstance(case.get("verify"), dict) or not case["verify"]:
            raise ValueError(f"{name}: verification required")
        validate(case["verify"])
        case["retries"] = number(case.get("retries", 0), "retries", 0)
        if case["retries"] > 3:
            raise ValueError("retries cannot exceed three")
        case["disk_mb"] = number(case.get("disk_mb", 1024), "disk_mb")
        disk += case["disk_mb"] * (1 + case["retries"])
        requested = {**defaults, **_fields(case.get("resources", {}), _RESOURCE_KEYS, "resources")}
        if inventory.get("whole_node"):
            if requested.get("exclusive", True) is not True:
                raise ValueError("whole-node memory mode requires exclusive allocations")
            requested["exclusive"] = True
        if "pair" in case:
            if "restart_from" in case:
                raise ValueError("paired timing requires an uninterrupted window")
            if requested.get("exclusive", True) is not True:
                raise ValueError("timing pairs require exclusive allocations")
            requested["exclusive"] = True
        case["resources"] = requested
    if disk > inventory["free_disk_mb"]:
        raise ValueError(f"insufficient disk: need {disk} MiB for all attempts")
    _order_pairs(by_id.values(), records)
    group_resources = {}
    for name, case in by_id.items():
        case["resources"] = estimate(name, case["resources"], inventory, records[name])
        if "pair" in case:
            group = case["pair"]["group"]
            if group_resources.setdefault(group, case["resources"]) != case["resources"]:
                raise ValueError(f"{group}: different resources")
    for name, case in by_id.items():
        if set(case["needs"]) - by_id.keys():
            raise ValueError(f"{name}: unknown dependency")
        source = case.get("restart_from")
        if source and (source not in case["needs"] or not by_id[source].get("checkpoint")
                       or by_id[source]["resources"]["ranks"] != case["resources"]["ranks"]):
            raise ValueError(f"{name}: restart requires same-rank checkpoint from direct predecessor")
        if source:
            prior, current = by_id[source]["verify"], case["verify"]
            if current["kind"] == prior["kind"] == "fsi":
                count = prior["last_step"] - prior["first_step"] + 1
                end = prior["start_time"] + count * prior["dt"]
                # Allow rounding of the step-count product and endpoint addition.
                if (current["first_step"] != prior["last_step"] + 1 or current["dt"] != prior["dt"]
                        or not math.isfinite(end)
                        or abs(current["start_time"] - end) > 2 * math.ulp(end)):
                    raise ValueError(f"{name}: noncontiguous fixed-step FSI restart")
    try:
        order = TopologicalSorter({name: case["needs"] for name, case in by_id.items()}).static_order()
        cases = [by_id[name] for name in order]
    except CycleError as exc:
        raise ValueError(f"cyclic plan: {exc}") from exc
    limit = parallel_limit(cases, inventory, number(spec.get("max_parallel", 1), "max_parallel"))
    # Include every permitted infrastructure retry. Exclusive reservations
    # cost the entire node even for a single-rank replay.
    cpu_minutes = reserved_minutes = 0
    memory = []
    for case in cases:
        r = case["resources"]
        minutes = (1 + case["retries"]) * r["minutes"]
        cpus = r["threads"] * r["ranks"]
        cpu_minutes += cpus * minutes
        reserved_minutes += (inventory["cpus_per_node"] * r["nodes"] if r["exclusive"] else cpus) * minutes
        memory.append(r["nodes"] * r["mem_mb"])
    budget = dict(task_cpu_hours=cpu_minutes / 60, reserved_cpu_hours=reserved_minutes / 60,
                  peak_requested_mib=sum(sorted(memory, reverse=True)[:limit]), attempts_disk_mib=disk)
    return {"version": 1, "partition": partition, "inventory": inventory, "max_parallel": limit,
            "upper_bounds": budget,
            "disk_mb": disk, "cases": cases}
