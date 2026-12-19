"""Offline ASYNC-01..03 checks. No solver or live Slurm credentials needed."""
from argparse import Namespace
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.workflow.common import ROOT, input_digest
from scripts.workflow.examples.fsi_restart_probe import audited_partition
from scripts.workflow.fsi_evidence import classify
from scripts.workflow.examples.fsi_auto import generate, registered
from scripts.workflow.planner import load_spec, plan
from scripts.workflow.resources import probe
from scripts.workflow.scheduler import account, submit


def task(name, **overrides):
    return {"id": name, "command": ["{python}", "driver.py", "{ranks}"],
            "verify": {"kind": "csv", "path": "metrics.csv", "rows": 1,
                       "max_abs": {"residual": 1.0e-8}}, **overrides}


def timing(index, arm):
    return task(f"{index}{arm}", binary="build/release/eonsim", command=["{binary}", arm],
                pair={"group": "pc", "signature": "pipe", "index": index, "arm": arm})


class PowerCapture(unittest.TestCase):
    def setUp(self):
        from scripts.workflow.examples import fsi_power_capture as power
        self.power = power
        self.registry = json.loads(power.REGISTRY.read_text(encoding="utf-8"))
        self.release, = [r["identity"] for r in self.registry["runs"] if r["run_id"] == "941_0"]

    def build(self):
        decisions = self.power.requests(self.registry, self.release, "d" * 40)
        return self.power.capture_plan(decisions, "exe", ["case.yaml"], {"case.yaml": "a"*64}, "debug")

    def test_no_timing_or_qualification_from_signed_operands(self):
        inv = dict(partition="debug", cpus_per_node=128, nodes=1, mem_mb=49152,
                   max_minutes=30, free_disk_mb=6144, whole_node="node01")
        batch = plan(self.build(), inv, [])
        self.assertEqual(batch["max_parallel"], 1)
        self.assertEqual(batch["upper_bounds"]["attempts_disk_mib"], 1536)
        direct, iterative = batch["cases"]
        self.assertIn("superlu_dist", direct["command"])
        self.assertNotIn("-nonlinear_true_residual", direct["command"])
        self.assertIn("nodal", iterative["command"])
        for c in batch["cases"]:
            self.assertNotIn("pair", c)
            self.assertNotIn("scope", c["verify"])
            self.assertFalse(c["needs"])
            self.assertEqual(c["expected_binary_sha256"], self.release["binary_sha256"])
            for flag in ("-stop_after", "-fsi_power_audit_step"):
                self.assertEqual(c["command"][c["command"].index(flag) + 1], "1")

    def test_no_rerun_of_registered_scope_or_failed_attempt(self):
        decisions = self.power.requests(self.registry, self.release, "f" * 40)
        for case, state in [("power-r-01", "PASS"), ("power-a-01", "FAIL")]:
            row = dict(identity=decisions[case]["request"]["identity"], run_id=case, archive_id=case,
                       manifest_sha256="1"*64, historical_independent_receipt_sha256="2"*64,
                       qualification={self.power.SCOPE: state})
            self.registry["runs"].append(row)
            if state == "PASS":
                self.assertEqual([c["id"] for c in self.build()["cases"]], ["power-a-01"])
        self.assertIsNone(self.build())

    def test_official_power_clock_and_missing_ranks(self):
        from scripts.workflow import fsi_power_capture as audit
        audit.check_clock(dict(step="1", **audit.CLOCK), "step")
        for name in ("step", "time", "accepted_dt", "evaluation_time"):
            with self.assertRaises(ValueError):
                audit.check_clock({**audit.CLOCK, "step": "1", name: "0"}, "step")
        with TemporaryDirectory() as tmp, self.assertRaisesRegex(ValueError, "32 step-1"):
            audit.verify_power(Path(tmp), ROOT)
        reader = ROOT / "docs/research/data/fsi-qual-01/replay_power.py"
        self.assertEqual(hashlib.sha256(reader.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                         audit.READER)


class Planner(unittest.TestCase):
    def setUp(self):
        self.inv = dict(partition="debug", cpus_per_node=16, nodes=2, mem_mb=16384,
                        max_minutes=90, free_disk_mb=16384)

    def make(self, *cases, history=None, **spec):
        return plan({"partition": "debug", "cases": list(cases), **spec}, self.inv, history or [])

    def test_expected_binary_must_match_before_sealing_plan(self):
        from scripts.workflow.__main__ import prepare
        for bad in (dict(expected_binary_sha256="a"*64),
                    dict(binary="exe", expected_binary_sha256="not-a-digest")):
            with self.assertRaisesRegex(ValueError, "binary identity"):
                self.make(task("probe", **bad))
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            inventory, spec = root / "inv.json", root / "spec.json"
            inventory.write_text(json.dumps(self.inv))
            case = task("probe", binary=sys.executable, expected_binary_sha256="0"*64,
                        command=["{binary}", "driver.py", "{ranks}"])
            spec.write_text(json.dumps(dict(partition="debug", cases=[case])))
            with self.assertRaisesRegex(ValueError, "executable differs"):
                prepare(root / "batch", spec, inventory, None)
            self.assertFalse((root / "batch/jobs.json").exists())

    def test_loader(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "batch.yaml"
            path.write_text('{"version":1}')
            self.assertEqual(load_spec(path), {"version": 1})
            for invalid in ('[]', 'null', '{"x":1, "x":2}', "x: 1\nx: 2", '!!python/object:foo {}'):
                path.write_text(invalid)
                with self.assertRaises(ValueError):
                    load_spec(path)

    def test_probe(self):
        rows = ("n1|128|128000|1-01:00:00|allocated\nn2|64|64000|04:00:00|idle\n"
                "n3|8|12000|00:30:00|drained\nn1|128|128000|1-01:00:00|allocated")
        with patch("subprocess.check_output", return_value=rows) as sb:
            inv = probe("debug", Path("unused"))
            self.assertIn("debug", sb.call_args.args[0])
            self.assertEqual((inv["nodes"], inv["cpus_per_node"], inv["mem_mb"],
                              inv["max_minutes"]), (2, 64, 64000, 240))
            with self.assertRaises(ValueError):
                probe("debug,other", Path("unused"))
            sb.assert_called_once()

    def test_topological_restart_and_budget(self):
        seed = task("seed", checkpoint="restart/state.h5", retries=2)
        follow = task("follow", needs=["seed"], restart_from="seed",
                      command=["{python}", "resume.py", "{checkpoint}"])
        result = self.make(follow, seed)
        self.assertEqual([c["id"] for c in result["cases"]], ["seed", "follow"])
        self.assertEqual(result["disk_mb"], 4096)
        self.assertEqual(result["max_parallel"], 1)
        for patch_data in ({"needs": []}, {"resources": {"ranks": 3}},
                           {"command": ["solver"]}):
            with self.assertRaises(ValueError):
                self.make(seed, {**follow, **patch_data})

    def test_exclusive_whole_node_budget_preserves_case_memory(self):
        with patch('subprocess.check_output', return_value='node01|128|1|infinite|idle\n'), \
                patch('socket.gethostname', return_value='node01.site'), \
                patch('scripts.workflow.resources.available_memory_mib', return_value=64000):
            with self.assertRaises(ValueError):
                probe('debug', Path('.'), 64001)
            inv = probe('debug', Path('.'), 48000)
        self.assertEqual((inv['mem_mb'], inv['slurm_mem_mb'], inv['host_available_mb']), (48000, 1, 64000))
        cfg = dict(partition='debug', max_parallel=2, defaults=dict(mem_mb=256), cases=[task('a'), task('b')])
        result = plan(cfg, dict(inv, free_disk_mb=4096), [])
        self.assertEqual(result['max_parallel'], 1)
        self.assertEqual(result["upper_bounds"], dict(
            task_cpu_hours=2, reserved_cpu_hours=256, peak_requested_mib=256, attempts_disk_mib=2048))
        resource = result['cases'][0]['resources']
        self.assertEqual(resource['mem_mb'], 256)
        self.assertTrue(resource['exclusive'])
        with patch('subprocess.run') as sbatch:
            sbatch.return_value.stdout = '37\n'
            self.assertEqual(submit(Path('/batch'), 'name', 'sha', result, resource, 2, 1), '37')
            argv = sbatch.call_args.args[0]
            for flag in ('--mem=0', '--exclusive', '--nodelist=node01', '--array=0-1%1'):
                self.assertIn(flag, argv)

    def test_legacy_slurm_keeps_element_status_and_rss(self):
        rows = ("938_[1-2]|PENDING|0:0|None assigned||0|token\n"
                "938_0|FAILED|1:0|node01||3|token\n"
                "938_0.batch|COMPLETED|0:0|node01|11.2M|3|batch\n"
                "938_1|COMPLETED|0:0|node01||2|token\n")
        with patch("subprocess.check_output", return_value=rows) as query:
            data = account(["938_0", "938_1", "938_2"])
        args = query.call_args.args[0]
        self.assertNotIn("--array", args)
        self.assertEqual(args[args.index("-j") + 1], "938")
        self.assertEqual(set(data), {"938_0", "938_1"})
        self.assertEqual(data["938_0"]["state"], "FAILED")
        self.assertEqual(data["938_0"]["max_rss_mb"], 12)
        self.assertEqual(data["938_1"]["state"], "COMPLETED")

    def test_history(self):
        samples = [dict(id="a", ranks=r, elapsed_s=t, max_rss_mb=100, status=status)
                   for r, t, status in ((2, 200, "PASS"), (4, 85, "PASS"), (4, 120, "PASS"),
                                        (8, 10, "FAIL"), (20, 5, "PASS"))]
        resource = self.make(task("a"), history=samples)["cases"][0]["resources"]
        self.assertEqual(resource, dict(nodes=1, ranks=4, threads=1, mem_mb=500, minutes=3,
                                        exclusive=False))
        fixed = self.make(task("a"), history=samples, defaults={"minutes": 70, "ranks": 1})
        self.assertEqual(fixed["cases"][0]["resources"]["minutes"], 70)

    def test_history_without_rss_and_infeasible_ranks(self):
        rows = [dict(id="a", status="PASS", ranks=4, elapsed_s=60, allocation_s=120),
                dict(id="a", status="PASS", ranks=8, elapsed_s=50, max_rss_mb=3000)]
        res = self.make(task("a"), history=rows)["cases"][0]["resources"]
        self.assertEqual((res["ranks"], res["mem_mb"], res["minutes"]), (4, 8192, 3))

    def test_pooled_pair_history(self):
        rows = [dict(id="1A", status="PASS", ranks=2, elapsed_s=100, max_rss_mb=400),
                dict(id="1B", status="PASS", ranks=2, elapsed_s=200, max_rss_mb=200)]
        cases = self.make(timing(1, "A"), timing(1, "B"), history=rows)["cases"]
        self.assertEqual(cases[0]["resources"], cases[1]["resources"])
        self.assertEqual(cases[0]["resources"]["minutes"], 5)
        self.assertEqual(cases[0]["resources"]["mem_mb"], 1000)

    def test_fixed_step_continuity(self):
        base = dict(kind="fsi", path="pipe.csv", first_step=1, last_step=3,
                    dt=0.1, start_time=0, max_power=1.e-7, max_residual=1.e-8)
        a = task("a", checkpoint="checkpoint", verify=base)
        b = task("b", needs=["a"], restart_from="a", command=["solver", "{checkpoint}"],
                 verify=dict(base, first_step=4, last_step=8, start_time=0.3))
        self.make(a, b)
        for key, value in (("dt", 0.2), ("first_step", 5), ("start_time", 0.32)):
            with self.assertRaises(ValueError):
                self.make(a, dict(b, verify={**b["verify"], key: value}))

    def test_array_cap(self):
        cases = [task(str(i)) for i in range(10)]
        for req, limit in ((dict(ranks=4, threads=2, mem_mb=500), 4),
                           (dict(mem_mb=12000), 2), (dict(nodes=2, exclusive=True), 1)):
            with self.subTest(req=req):
                self.assertEqual(self.make(*cases, max_parallel=10, defaults=req)["max_parallel"],
                                 limit)

    def test_invalid_plans(self):
        for raw in ([task("a"), task("a")], [task("x", needs=["no"])],
                    [task("a", needs=["b"]), task("b", needs=["a"])],
                    [task("../bad")], [task("a", retries=4)], [task("a", retries=True)],
                    [task("a", command=["{root.__class__}"])],
                    [task("a", checkpoint="../escape")], [task("a", verify={})],
                    [task("a", resources={"ranks": 9, "threads": 2})],
                    [task("a", resources={"minutes": 91})],
                    [task("a", resources={"mem_mb": 20000})],
                    [task("a", retries=1, disk_mb=9000)], [task("a", prio=3)]):
            with self.subTest(raw=raw), self.assertRaises(ValueError):
                self.make(*raw)

    def test_pair_order(self):
        pairs = [timing(i, arm) for i in (3, 2, 1) for arm in "BA"]
        result = self.make(*pairs)
        self.assertEqual([c["id"] for c in result["cases"]],
                         ["1A", "1B", "2B", "2A", "3A", "3B"])
        self.assertTrue(all(c["resources"]["exclusive"] for c in result["cases"]))
        for invalid in (pairs[:-1], pairs[2:], [{**pairs[0], "binary": "other"}, *pairs[1:]]):
            with self.assertRaises(ValueError):
                self.make(*invalid)


class OfficialPipePlan(unittest.TestCase):
    def settings(self, experiment, **overrides):
        settings = dict(experiment=experiment, directory=Path('inputs'), binary='/opt/eonsim',
                        partition='debug', mem_mb=32768, minutes=60, disk_mb=100,
                        max_parallel=1, verifier_input=[], retries=1, pairs=3, steps=80,
                        decision=[('R', 'REUSE'), ('A', 'REVERIFY'), ('B', 'RUN'), ('C', 'BLOCKED')],
                        verifier={'kind': 'external', 'command': [
                            '{python}', '{root}/scripts/workflow/fsi_external.py', '{work}', '{verdict}',
                            '--repo', '{root}', '--spec', '{inputs}/@arm@-@solver_arm@-@run@.json']})
        if experiment == "prediction":
            settings["decision"] = [("A", "RUN"), ("B", "RUN")]
        return Namespace(**(settings | overrides))

    def render(self, experiment, **overrides):
        return generate(self.settings(experiment, **overrides))

    def registration(self, experiment="qualification"):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        registry = ROOT / "docs/research/data/fsi-auto-01-12/registry.json"
        history = json.loads(registry.read_text(encoding="utf-8"))
        requests = {r["identity"]["case_id"].split("-")[-1]: dict(
            identity=r["identity"], scopes=["native_nine_fields"], fresh_inputs_ready=False)
            for r in history["runs"] if r["identity"]["protocol"] == "FSI-QUAL-01"}
        args = self.settings(experiment, registry=registry, requests=root / "requests.json",
                             decisions=root / "decisions.json")
        return args, requests

    def test_existing_restart_probes_are_reused_only_for_configuration(self):
        args, _ = self.registration()
        registry = json.loads(args.registry.read_text(encoding="utf-8"))
        probes = [r for r in registry["runs"] if r["identity"]["protocol"] == "FSI-AUTO-10 probe"]
        self.assertEqual(len(probes), 3)
        for probe in probes:
            request = dict(identity=dict(probe["identity"], source_sha="e" * 40),
                           scopes=["effective_restart"], fresh_inputs_ready=True)
            verdict = classify(registry, request)
            self.assertEqual((verdict["decision"], verdict["run"]), ("REUSE", probe["run_id"]))
            request["scopes"] = ["native_nine_fields"]
            self.assertEqual(classify(registry, request)["decision"], "BLOCKED")

    def test_partition_change_after_inventory_cannot_redefine_expected_tree(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            for name in ["manifest.yaml"] + [f"rank_{i}.h5" for i in range(32)]:
                (path / name).write_bytes(name.encode())
            expected = input_digest(path)
            manifest = input_digest(path / "manifest.yaml")
            roster = "".join(f"{input_digest(p)}  ./{p.name}\n" for p in sorted(path.iterdir()))
            inventory = hashlib.sha256(roster.encode()).hexdigest()

            def swap_after_read(p):
                digest = input_digest(p)
                if p.name == "rank_0.h5":
                    p.write_bytes(b"changed")
                return digest

            with patch("scripts.workflow.examples.fsi_restart_probe.input_digest", swap_after_read):
                self.assertEqual(audited_partition(path, inventory, manifest), expected)
            self.assertNotEqual(input_digest(path), expected)
            with self.assertRaisesRegex(ValueError, "audited inventory"):
                audited_partition(path, inventory, manifest)

    def test_historical_no_run_keeps_scoped_decisions(self):
        args, requests = self.registration()
        requests["C"]["scopes"] = ["native_original_endpoints"]
        requests["R"]["scopes"] = ["every_correction_independent_weak_form"]
        args.requests.write_text(json.dumps(requests), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "no RUN"):
            registered(args)
        results = json.loads(args.decisions.read_text(encoding="utf-8"))
        self.assertTrue(all(row["decision"] == "BLOCKED" for row in results.values()))

    def test_rejects_cross_arm_before_classification_or_receipt(self):
        args, requests = self.registration()
        for scopes in (["native_nine_fields"], ["native_original_endpoints"], ["mass_balance"]):
            with self.subTest(scopes=scopes):
                wrong = deepcopy(requests)
                wrong["B"] = dict(wrong["A"], scopes=scopes)
                args.requests.write_text(json.dumps(wrong), encoding="utf-8")
                with patch("scripts.workflow.fsi_evidence.classify") as classify:
                    with self.assertRaisesRegex(ValueError, "B: registered arm"):
                        registered(args)
                    classify.assert_not_called()
                self.assertFalse(args.decisions.exists())

    def test_rejects_relabelled_operator_and_wrong_window(self):
        args, requests = self.registration()
        for other in ("A", "C"):
            wrong = deepcopy(requests)
            wrong["B"]["identity"]["solver_options"] = requests[other]["identity"]["solver_options"]
            args.requests.write_text(json.dumps(wrong), encoding="utf-8")
            with self.subTest(other=other), self.assertRaisesRegex(ValueError, "B: registered solver"):
                registered(args)
            self.assertFalse(args.decisions.exists())
        requests["A"]["identity"]["last_step"] = 4
        args.requests.write_text(json.dumps(requests), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "A: registered arm or window"):
            registered(args)
        self.assertFalse(args.decisions.exists())

    def test_prediction_legs_require_explicit_distinct_predictor_values(self):
        args, history = self.registration("prediction")
        requests = {leg: deepcopy(history["A"]) for leg in "AB"}
        requests["A"]["identity"]["solver_options"] += ["-nonlinear_step_predict_newton", "0"]
        for bad in ([], ["-nonlinear_step_predict_newton", "0"],
                    ["-nonlinear_step_predict_newton", "0", "-nonlinear_step_predict_newton", "1"]):
            requests["B"]["identity"]["solver_options"] = history["A"]["identity"]["solver_options"] + bad
            args.requests.write_text(json.dumps(requests), encoding="utf-8")
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "B:"):
                registered(args)
            self.assertFalse(args.decisions.exists())

    def test_mixed_registration_checks_run_before_publishing(self):
        args, requests = self.registration()
        direct = self.render("qualification", decision=[
            (arm, "RUN" if arm == "R" else "REUSE") for arm in "RABC"])["cases"][0]["command"]
        options = direct[direct.index("-checkpoint") + 2:]
        requests["R"]["fresh_inputs_ready"] = True
        requests["R"]["identity"]["dependencies"]["partition_tree"] = "d"*64
        requests["R"]["identity"].update(solver_options=options, binary_sha256="d"*64,
                                         yaml_sha256="d"*64, partition_sha256="d"*64,
                                         mesh_sha256={k: "d"*64 for k in ("lumen.msh", "wall.msh")})
        args.requests.write_text(json.dumps(requests), encoding="utf-8")
        with patch("scripts.workflow.examples.fsi_auto.sha256", return_value="e"*64):
            with self.assertRaisesRegex(ValueError, "R: registered inputs"):
                registered(args)
        self.assertFalse(args.decisions.exists())
        with patch("scripts.workflow.examples.fsi_auto.sha256", return_value="d"*64), \
                patch("scripts.workflow.examples.fsi_auto.input_digest", return_value="d"*64):
            with self.assertRaisesRegex(ValueError, "pre-registered pipe mass"):
                registered(args)
            args.decisions = args.decisions.with_suffix(".fixture")
            with patch.dict("scripts.workflow.fsi_limits.MASS_LIMITS", {("FSI-QUAL-01", "d"*64, 1e-4):
                    dict(mass_interval_abs=1., stage_flux_abs=1., sweep_abs=1.)}):
                cases = registered(args)["cases"]
        self.assertEqual([c["id"] for c in cases], ["pipe-r-01", "pipe-r-04", "pipe-r-20", "pipe-r-80"])
        self.assertEqual(cases[0]["command"], direct)

    def test_direct_arm_keeps_capture_without_flexible_krylov_guard(self):
        cases = self.render("qualification", decision=[(arm, "RUN") for arm in "RABC"])["cases"]
        for item in cases:
            arm = item["id"].split("-")[1].upper()
            cmd = item["command"]
            self.assertIn(f"/{arm}-{arm}-", item["verify"]["command"][-1])
            self.assertIn("-linear_evidence_prefix", cmd)
            self.assertIn("-linear_report", cmd)
            if arm == "R":
                self.assertEqual(cmd[cmd.index("-ksp_type") + 1], "preonly")
                self.assertEqual(cmd[cmd.index("-pc_factor_mat_solver_type") + 1], "superlu_dist")
                self.assertNotIn("-nonlinear_true_residual", cmd)
            else:
                self.assertEqual(cmd[cmd.index("-nonlinear_true_residual") + 1], "true")

    def test_registered_input_lock_must_cover_every_file(self):
        case = task("probe", inputs=["a", "b"], expected_inputs={"a": "a"*64})
        inv = dict(partition="debug", nodes=1, cpus_per_node=64, mem_mb=65536,
                   free_disk_mb=4096, max_minutes=120)
        with self.assertRaisesRegex(ValueError, "incomplete expected input"):
            plan(dict(partition="debug", cases=[case]), inv, [])

    def test_diagnostic_cannot_release_production(self):
        for experiment in ("qualification", "prediction"):
            settings = self.settings(experiment)
            settings.verifier["command"].extend(["--profile", "four_vec"])
            with self.assertRaisesRegex(ValueError, "pinned pipe verifier"):
                generate(settings)

    def test_qualification_only_runs_new_work(self):
        spec = self.render('qualification')
        inventory = dict(partition='debug', nodes=1, cpus_per_node=64,
                         mem_mb=65536, free_disk_mb=4096, max_minutes=120)
        cases = plan(spec, inventory, [])['cases']
        self.assertEqual([item['id'] for item in cases], ['pipe-b-01', 'pipe-b-04', 'pipe-b-20', 'pipe-b-80'])
        self.assertEqual([item.get('restart_from') for item in cases], [None, 'pipe-b-01', 'pipe-b-04', 'pipe-b-20'])
        self.assertEqual([(c["verify"]["scope"]["first"], c["verify"]["scope"]["last"]) for c in cases],
                         [(1, 1), (2, 4), (5, 20), (21, 80)])
        for item in cases:
            self.assertIn('-fsi_matrix_free', item['command'])
            self.assertNotIn('-fsi_reduced_pc', item['command'])
            self.assertIn('-linear_evidence_prefix', item['command'])
            self.assertEqual(item['command'][item['command'].index('-fsi_power_audit_step') + 1], '-1')
        with self.assertRaisesRegex(ValueError, 'no RUN'):
            self.render('qualification', decision=[(arm, 'REUSE') for arm in 'RABC'])

    def test_formal_pairs_use_continuous_cold_start_and_lightweight_metrics(self):
        spec = self.render('prediction')
        inventory = dict(partition='debug', nodes=1, cpus_per_node=64,
                         mem_mb=65536, free_disk_mb=4096, max_minutes=120)
        cases = plan(spec, inventory, [])['cases']
        self.assertEqual([item['pair']['arm'] for item in cases], list('ABBAAB'))
        for item, prediction in zip(cases, '011001'):
            self.assertTrue(item['resources']['exclusive'])
            self.assertIn(f"/{item['pair']['arm']}-A-", item["verify"]["command"][-1])
            self.assertNotIn('-fsi_matrix_free', item['command'])
            self.assertEqual(item['command'][-2:], ['-nonlinear_step_predict_newton', prediction])
            self.assertEqual(item["verify"]["scope"], dict(profile="pipe_timing", first=1, last=80, case=item["id"]))
            self.assertNotIn('-restart', item['command'])
            self.assertNotIn('-linear_evidence_prefix', item['command'])
            self.assertIn('-log_view', item['command'])
        with self.assertRaisesRegex(ValueError, 'two RUN'):
            self.render('prediction', decision=[('A', 'REUSE'), ('B', 'RUN')])
        with self.assertRaisesRegex(ValueError, 'formal 80-step'):
            self.render('prediction', pairs=1)


if __name__ == "__main__":
    unittest.main()
