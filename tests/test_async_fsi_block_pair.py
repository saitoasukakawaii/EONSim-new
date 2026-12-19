import copy
import unittest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.workflow.fsi_block_pair import SCHEMA, command, verify_series


class BlockPair(unittest.TestCase):
    def fixture(self):
        identity = dict.fromkeys(("source_tree", "elf", "inputs", "partition", "resources",
                                  "checkpoint", "output", "verifier", "qualification", "environment"), "a"*64)
        plan = dict(schema=SCHEMA, identity=identity, path="A", steps=4, pairs=1, factor_id="restart",
                    delta=["-ksp_gmres_restart", "30", "60"], trees={})
        rows = []
        for i, role in enumerate(("control", "candidate")):
            tree = {prefix: {"ksp_type": "preonly"} for prefix in (
                "fieldsplit_fluid_", "fieldsplit_solid_", "fieldsplit_mesh_",
                "fieldsplit_fluid_fieldsplit_velocity_", "fieldsplit_fluid_fieldsplit_pressure_")}
            tree["fieldsplit_fluid_"]["pc_fieldsplit_schur_fact_type"] = "full"
            tree[""] = dict(ksp_type="fgmres", ksp_pc_side="right",
                            ksp_norm_type="unpreconditioned", ksp_gmres_restart=str(30+30*i))
            plan["trees"][role] = tree
            rows.append(dict(role=role, pair=1, plan=plan, argv=command("A", 4, "restart", role),
                             previous=None, accepted=4, exclusive=True, unused=[], exit=0,
                             physical="c"*64, launch=str(i+1)*64, start_ns=i*10, exit_ns=10+5*i,
                             allocation=12, tree=copy.deepcopy(tree)))
        return plan, rows

    def test_order_and_evidence(self):
        plan, rows = self.fixture()
        self.assertEqual(verify_series(plan, rows, lambda *_: True)[0]["speedup"], 2.)
        with self.assertRaises(ValueError):
            verify_series(plan, rows, lambda *_: False)
        for change in (dict(exit=1), dict(launch="1"*64), dict(physical=""),
                       dict(start_ns=9), dict(previous="part"), dict(role="control"),
                       dict(unused=["-ksp_gmres_restart"]), dict(allocation=13),
                       dict(argv=rows[0]["argv"]), dict(tree=rows[0]["tree"])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                verify_series(plan, [rows[0], {**rows[1], **change}], lambda *_: True)

    def test_distinct_upper_only(self):
        plan, rows = self.fixture()
        plan.update(factor_id="nodal_upper", ranks=32, threads=1,
                    delta=["-pc_plan_schur_approx", "nodal", "nodal_upper"])
        plan["identity"].update(protocol="b"*64, control="c"*64, candidate="d"*64)
        prefix = "fieldsplit_fluid_fieldsplit_pressure_upper_"
        for i, row in enumerate(rows):
            role = row["role"]
            tree = plan["trees"][role]
            tree[""].update(ksp_gmres_restart="30", pc_plan_schur_approx=plan["delta"][1+i])
            tree["fieldsplit_fluid_fieldsplit_velocity_"]["pc_type"] = "gamg"
            tree[prefix] = dict(ksp_type="preonly", pc_type="gamg")
            if i:
                tree[prefix].update(pc_type="shell", shell_name="nodal_local_velocity")
            row.update(tree=copy.deepcopy(tree), argv=command("A", 4, "nodal_upper", role),
                       upper_distinct=True, protocol="b"*64, configuration=plan["identity"][role])
        self.assertEqual(len(verify_series(plan, rows, lambda *_: True)), 1)
        self.assertEqual(sum(a != b for a, b in zip(rows[0]["argv"], rows[1]["argv"])), 1)
        for bad in (dict(upper_distinct=False), dict(configuration="c"*64),
                    dict(protocol="e"*64), dict(pair=True)):
            with self.assertRaises(ValueError):
                verify_series(plan, [rows[0], {**rows[1], **bad}], lambda *_: True)
        for tree in (plan["trees"]["candidate"], rows[1]["tree"]):
            tree[prefix]["shell_name"] = "unknown"
        with self.assertRaises(ValueError):
            verify_series(plan, rows, lambda *_: True)

    def test_wrong_prefix(self):
        plan, rows = self.fixture()
        for tree in (plan["trees"]["candidate"], rows[1]["tree"]):
            tree["fieldsplit_structure_"] = tree.pop("fieldsplit_solid_")
        with self.assertRaises(ValueError):
            verify_series(plan, rows, lambda *_: True)


if __name__ == "__main__":
    unittest.main()
