"""Structural checks on independently authenticated Block PC records. No launch authority."""
import math
import re

from .examples.fsi_auto import pipe_command
from .fsi_evidence import require

SCHEMA = "fsi-block-pair/v1"
FACTORS = {
    "restart": ("-ksp_gmres_restart", "30", "60"),
    "fluid_factor": ("-fieldsplit_fluid_pc_fieldsplit_schur_fact_type", "full", "lower"),
}
UPPER = "fieldsplit_fluid_fieldsplit_pressure_upper_"
UPPER_FACTOR = ("-pc_plan_schur_approx", "nodal", "nodal_upper")
ROLES = ("control", "candidate")


def command(path, steps, factor, role):
    require(path in ("A", "B", "C") and type(steps) is int and steps in (4, 20, 80),
            "unsupported window or solver")
    require((factor in FACTORS or factor == "nodal_upper") and role in ROLES, "unknown comparison")
    opts = pipe_command(path, steps, capture=False)
    opts.extend(["-nonlinear_step_predict_newton", "0"])
    for name, (key, base, trial) in FACTORS.items():
        require(key not in opts, "duplicate factor option")
        opts.extend([key, trial if role == "candidate" and name == factor else base])
    if factor == "nodal_upper":
        key, base, trial = UPPER_FACTOR
        require(opts.count(key) == 1 and opts[opts.index(key)+1] == base, "wrong primary Schur")
        if role == "candidate":
            opts[opts.index(key)+1] = trial
        # Both arms request a private PREONLY upper. Only its inverse changes.
        opts.extend(["-"+UPPER+"ksp_type", "preonly"])
    return opts


def digest(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value) and int(value, 16)


def verify_series(plan, records, authenticate):
    """authenticate(plan, record) must check J scope and raw production receipts.

    Plan is the trusted preregistration. Commands use canonical staging placeholders.
    Trees are normalized configuration maps keyed by actual PETSc option prefix.
    """
    require(plan["schema"] == SCHEMA, "wrong schema")
    path, steps, factor = plan["path"], plan["steps"], plan["factor_id"]
    pairs = plan["pairs"]
    require(type(pairs) is int and pairs in ((3, 5) if steps == 80 else (1,))
            and len(records) == 2 * pairs, "incomplete series")
    for key in ("source_tree", "elf", "inputs", "partition", "resources", "checkpoint",
                "output", "verifier", "qualification", "environment"):
        require(digest(plan["identity"][key]), "invalid identity: " + key)
    upper = factor == "nodal_upper"
    require(upper or factor in FACTORS, "unknown factor")
    key, base, trial = UPPER_FACTOR if upper else FACTORS[factor]
    if upper:
        require(path == "A" and plan.get("ranks") == 32 and plan.get("threads") == 1
                and type(plan["threads"]) is int and type(plan["ranks"]) is int,
                "unregistered upper layout")
        for name in ("protocol", "control", "candidate"):
            require(digest(plan["identity"].get(name)), "missing upper scope")
        require(plan["identity"]["control"] != plan["identity"]["candidate"],
                "indistinguishable upper identities")
    require(plan["delta"] == [key, base, trial], "wrong registered contrast")
    seen, results = set(), []
    for i in range(pairs):
        arms = {}
        allocation = None
        end = 0
        for j, role in enumerate(ROLES if i % 2 == 0 else reversed(ROLES)):
            row = records[2*i+j]
            require(row["plan"] == plan and row["role"] == role and type(row["pair"]) is int and row["pair"] == i+1,
                    "registration or order mismatch")
            require(row["argv"] == command(path, steps, factor, role)
                    and row["unused"] == [] and row["previous"] is None
                    and row["accepted"] == steps and row["exclusive"] is True
                    and type(row["exit"]) is int and row["exit"] == 0, "invalid execution")
            require(digest(row["physical"]) and digest(row["launch"])
                    and row["launch"] not in seen, "missing evidence or duplicate launch")
            seen.add(row["launch"])
            require(authenticate(plan, row) is True, "unauthenticated evidence")
            if not j:
                allocation = row["allocation"]
            require(allocation and allocation == row["allocation"]
                    and type(row["start_ns"]) is int and type(row["exit_ns"]) is int
                    and end <= row["start_ns"] < row["exit_ns"], "allocation or overlap")
            end = row["exit_ns"]
            tree = row["tree"]
            require(tree == plan["trees"][role] and
                    {"", "fieldsplit_fluid_", "fieldsplit_solid_", "fieldsplit_mesh_",
                     "fieldsplit_fluid_fieldsplit_velocity_", "fieldsplit_fluid_fieldsplit_pressure_"}
                    <= tree.keys(), "incomplete or unexpected KSP tree")
            require(tree[""].get("ksp_type") == "fgmres" and
                    tree[""].get("ksp_pc_side") == "right" and
                    tree[""].get("ksp_norm_type") == "unpreconditioned" and
                    tree[""].get("ksp_gmres_restart") == ("60" if factor == "restart"
                                                          and role == "candidate" else "30") and
                    tree["fieldsplit_fluid_"].get("pc_fieldsplit_schur_fact_type") ==
                    ("lower" if factor == "fluid_factor" and role == "candidate" else "full"),
                    "unexpected solver configuration")
            if upper:
                leaf = tree.get(UPPER, {})
                candidate = role == "candidate"
                require(row.get("configuration") == plan["identity"][role]
                        and row.get("protocol") == plan["identity"]["protocol"]
                        and row.get("upper_distinct") is True
                        and leaf.get("ksp_type") == "preonly"
                        and leaf.get("pc_type") == ("shell" if candidate else "gamg")
                        and leaf.get("shell_name") == ("nodal_local_velocity" if candidate else None)
                        and tree["fieldsplit_fluid_fieldsplit_velocity_"].get("pc_type") == "gamg",
                        "wrong upper action or scope")
                # Preserve every other effective field, including the main velocity PC.
                normalized = {**leaf, "pc_type": "gamg"}
                normalized.pop("shell_name", None)
                tree = {**tree, UPPER: normalized}
            expected = trial if role == "candidate" else base
            prefix = "" if upper or factor == "restart" else "fieldsplit_fluid_"
            field = key[len(prefix)+1:]
            require(tree[prefix][field] == expected, "inactive factor")
            arms[role] = ({**tree, prefix: {**tree[prefix], field: base}},
                          (end-row["start_ns"])*1e-9)
        (t0, a), (t1, b) = (arms[r] for r in ROLES)
        require(t0 == t1 and math.isfinite(a+b), "extra effective change")
        results.append(dict(control=a, candidate=b, speedup=a/b, reduction=1-b/a))
    return results
