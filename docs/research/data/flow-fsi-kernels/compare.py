"""Single-core paired kernel, preconditioner and end-to-end flow/FSI measurements.

Use the exported builds described in docs/development/FLOW_FSI_PERFORMANCE.md.
This script is limited to the generated cases below, with one MPI rank per run.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[4]
CASES = {"tet": 8, "hex": 8, "hybrid": 8, "transient": 5, "rigid": 4, "elastic": 5, "neo": 4}
COMMON = ["-solver_report", "-linear_report", "-pc_type", "lu", "-pc_factor_mat_solver_type", "mumps"]
DIRECT = ["-ksp_type", "preonly"]
FLEXIBLE = ["-ksp_type", "fgmres", "-ksp_norm_type", "unpreconditioned",
            "-ksp_rtol", "1e-11", "-ksp_atol", "1e-14", "-nonlinear_true_residual"]
REUSE = FLEXIBLE + ["-nonlinear_adaptive_pc", "-nonlinear_pc_max_reuse", "4"]
FLAGS = {"base": DIRECT, "new": DIRECT, "base_reuse": REUSE, "new_reuse": REUSE,
         "fresh": FLEXIBLE, "uncached": DIRECT + ["-fluid_geometry_cache_mb", "0"],
         "native_probe": REUSE + ["-nonlinear_pc_aij_probe", "false"]}


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def execute(command, path):
    start = time.perf_counter()
    run = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         cwd=path.parent, timeout=180)
    elapsed = time.perf_counter() - start
    path.write_text(run.stdout)
    if run.returncode or "status=success" not in run.stdout or "step_retry=" in run.stdout:
        raise RuntimeError(f"Failed or retried: {path}\n{run.stdout[-1200:]}")
    return elapsed, run.stdout


def make_case(folder, case, executable):
    folder.mkdir()
    n = CASES[case]
    dual = case in ("elastic", "neo")
    fsi = dual or case == "rigid"
    cfg = dict(mesh="mesh.msh", output="solution.vtu",
               solver=dict(relative_tolerance=1e-10, absolute_tolerance=1e-12, maximum_iterations=30))
    if dual:
        generate = module("domains", "cases/fsi/generate_domains.py").generate
        cfg = json.loads(generate(folder, n).read_text())
        if case == "neo":
            cfg["fsi"].update(material="neo_hookean", pressure=2)
        cells = 12*n**3+3
    elif fsi:
        module("cube", "cases/poisson/generate_mesh.py").write_mesh(folder/cfg["mesh"], n)
        cfg["fsi"] = dict(dt=.02, steps=5, mass=2, stiffness=5, damping=.3, pressure=1, density=1, viscosity=1)
        cells = 6*n**3
    else:
        write = module("mechanics", "cases/mechanics/generate.py").write_mesh
        cells = sum(write(folder/cfg["mesh"], "hex" if case == "transient" else case, n).values())
        cfg["fluid"] = dict(mode="steady", density=1, viscosity=1, pressure_drop=1)
        if case == "transient":
            cfg["fluid"].update(mode="transient", dt=.03125, steps=5, ramp_time=.0625)
    path = folder/"input.json"
    path.write_text(json.dumps(cfg, indent=2)+"\n")
    options = ["-case", str(path)]
    if fsi:
        parts = folder/"parts"
        execute([executable, *options, "-prepare", parts, "-parts", "1"], folder/"partition.log")
        options += ["-partition", str(parts), "-fsi_coo", "-fsi_assembly_report"]
    else:
        options += ["-fluid_element_report"]
    mesh = {p.name: sha(p) for p in folder.glob("*.msh")}
    return options, dict(input=cfg, cells=cells, fsi=fsi, dual=dual, mesh_sha256=mesh,
                         steps=cfg["fsi" if fsi else "fluid"].get("steps", 1))


def read_fields(out, dual):
    signature, values = {}, {}
    for domain in ("fluid", "solid") if dual else ("fluid",):
        path = out if domain == "fluid" else out.with_name(out.stem+"_solid.vtu")
        piece = ET.parse(path).find(".//Piece")
        count = int(piece.get("NumberOfPoints"))
        require(count > 0, "Empty field")
        signature[domain] = [a.text.split() for a in piece.findall("./Cells/DataArray")]
        for a in piece.findall("./Points/DataArray")+piece.findall("./PointData/DataArray"):
            name = domain+"/"+a.get("Name", "coordinates")
            width = int(a.get("NumberOfComponents", 1))
            if a.get("type", "").lower().startswith(("int", "uint")):
                signature[name] = a.text.split()
                continue
            field = list(map(float, a.text.split()))
            require(len(field)==width*count and all(map(math.isfinite, field)), name)
            values[name] = field
    require(len(values) >= 3, "Missing fields")
    return signature, values


def records(text, prefix):
    return [dict(re.findall(r"(\w+)=([^\s]+)", line)) for line in text.splitlines() if line.startswith(prefix)]


def parse(text, profile, spec, mode, timed=True):
    fsi = spec["fsi"]
    marker = "fsi_step" if fsi else "fluid_step"
    steps = records(text, marker+"=")
    reports = records(text, "solver_report ")
    corrections = records(text, "linear_residual ")
    require([int(s[marker]) for s in steps]==list(range(1, spec["steps"]+1)), "Step history")
    require(len(reports)==len(steps), "Missing solve")
    require(all(r["ksp"]==FLAGS[mode][1] and r["pc"]=="lu" and int(r["ranks"])==1 and
                min(int(r["snes_reason"]), int(r["ksp_reason"]))>0 and int(r["true_residual_rejections"])==0
                for r in reports), "Solver configuration or convergence")
    require(sum(int(r["linear_completed"]) for r in reports)==len(corrections)>0, "Linear corrections")
    for c in corrections:
        norm, rhs = float(c["norm"]), float(c["rhs_norm"])
        require(math.isfinite(rhs) and norm<=max(1e-14,1e-11*rhs), f"Linear residual {c}")
    history = [{k:float(v) for k,v in step.items()} for step in steps]
    if fsi:
        for step in history:
            require(max(abs(step[k]) for k in ("body_balance","power_balance")) < 2e-9, "Interface balance")
            require(min(step["endpoint_min_fluid_j"],step["endpoint_min_solid_j"])>0, "Endpoint geometry")
    else:
        final, = records(text, "inlet_flow=")
        history[-1].update({k:float(final[k]) for k in ("velocity_l2_error","divergence_l2","pressure_drop","inlet_flow","outlet_flow")})
    require(all(math.isfinite(v) for s in history for v in s.values()), "Non-finite diagnostics")
    with profile.open() as file:
        events = {r["Event Name"]:r for r in csv.DictReader(file) if r["Stage Name"]=="Main Stage" and r["Rank"]=="0"}
    times = {}
    if timed:
        perf, = records(text, "physics_seconds=")
        times["physics"] = float(perf["physics_seconds"])
        require(times["physics"]>0, "Missing outer solve timing")
    for key in ("linear", "assembly", "solve", "setup", "finalize"):
        times[key] = sum(float(r[key+"_seconds"]) for r in reports)
    times["monitor"] = sum(float(r["pc_monitor_seconds_rank0"]) for r in reports)
    counters = {k:sum(int(r[k]) for r in reports) for k in
                ("linear_iterations","jacobian_assemblies","pc_refreshes","pc_reuses","pc_matrix_probes")}
    counters["newton"] = sum(int(s["snes_iterations"]) for s in steps)
    counters["dofs"] = int(reports[0]["dofs"])
    counters["factorizations"] = int(events["MatLUFactorNum"]["Count"])
    for k in ("PCSetUp", "PCApply", "MatLUFactorNum"):
        times[k] = float(events[k]["Time"])
    if "reuse" in mode or mode=="native_probe":
        require(counters["factorizations"]==counters["pc_refreshes"], "Factorization count")
    if fsi:
        for k in ("FSIFluidRes", "FSIFluidAleJac", "FSISolidRes", "FSISolidJac"):
            times[k] = float(events[k]["Time"])
        times["element"] = sum(times[k] for k in ("FSIFluidRes", "FSIFluidAleJac", "FSISolidRes", "FSISolidJac"))
        times["tangent"] = times["FSIFluidAleJac"]+times["FSISolidJac"]
        require(int(records(text,"fsi_assembly_plan ")[0]["cells"])==spec["cells"], "FSI cell count")
    else:
        details = records(text,"fluid_element_report ")
        require(len(details)==len(steps) and all(int(d["local_cells"])==spec["cells"] for d in details), "Fluid cell count")
        times["element"] = sum(float(d["kernel_seconds"]) for d in details)
        for key in ("geometry_cached_cells","geometry_rules","geometry_bytes"):
            counters[key] = int(details[0].get(key, 0))
    require(all(math.isfinite(t) and t>=0 for t in times.values()) and
            min(times[k] for k in ("element","assembly","solve","linear"))>0, "Timing")
    return times, counters, history, max(float(c["norm"]) for c in corrections)


def compare(a,b):
    require(a[0]==b[0] and a[1].keys()==b[1].keys(),"Mesh or field identity changed")
    return {k:max(abs(x-y) for x,y in zip(v,b[1][k],strict=True)) for k,v in a[1].items()}


def study(args, case):
    folder=args.work/case
    options,spec=make_case(folder,case,args.base)
    modes=["base","new","base_reuse","new_reuse","fresh"]
    if case in ("hex","hybrid","transient"):
        modes.append("uncached")
    if case in ("transient","elastic"):
        modes.append("native_probe")
    if args.quick:
        modes=list(dict.fromkeys(["base",*args.quick]))
    runs=[]
    clean_delta={}
    clean_vs_base={}
    for index in range(-1,args.pairs):
        order = modes[index//2%len(modes):]+modes[:index//2%len(modes)]
        if index%2:
            order.reverse()
        fields, observed = {}, {}
        for mode in order:
            stem=folder/f"{mode}-{index}"
            path=stem.with_suffix(".vtu")
            profile=stem.with_suffix(".csv")
            binary=args.base if mode.startswith("base") else args.new
            command = [binary,*options,"-output",path,*COMMON,*FLAGS[mode],"-log_view",f":{profile}:ascii_csv"]
            elapsed, text=execute(command,stem.with_suffix(".log"))
            times,counters,history,maxnorm=parse(text,profile,spec,mode)
            times["wall"]=elapsed
            fields[mode]=read_fields(path,spec["dual"])
            observed[mode]=dict(pair=index,mode=mode,times=times,counts=counters,steps=history,max_linear_norm=maxnorm)
        for mode,row in observed.items():
            delta=compare(fields["base"],fields[mode])
            require(max(delta.values())<2e-9, f"{case} {mode} field mismatch: {delta}")
            steps=row["steps"]
            reference=observed["base"]["steps"]
            for old,new in zip(reference,steps,strict=True):
                require(old.keys()==new.keys() and old["time"]==new["time"], "Time or diagnostic identity changed")
            diff={key:max(abs(x[key]-y[key]) for x,y in zip(reference,steps)) for key in steps[-1]
                  if key in steps[0] and key!="snes_iterations"}
            diff.update({key:abs(steps[-1][key]-reference[-1][key]) for key in steps[-1] if key not in diff and key!="snes_iterations"})
            require(max(diff.values())<2e-9, f"{case} {mode} diagnostics changed: {diff}")
            row.update(field_delta=delta,diagnostic_delta=diff)
            runs.append(row)
        if "uncached" in modes:
            require(max(compare(fields["new"],fields["uncached"]).values())==0,"Geometry cache discrepancy")
        if "native_probe" in modes:
            require(max(compare(fields["new_reuse"],fields["native_probe"]).values())==0,
                    "PC monitoring discrepancy")
            require(observed["native_probe"]["counts"]==observed["new_reuse"]["counts"],"PC decisions differ")
        if index==0 and args.clean_base and args.clean_new:
            clean={}
            for mode,exe in (("base",args.clean_base),("new",args.clean_new),("new_reuse",args.clean_new)):
                if mode not in modes:
                    continue
                path=folder/(mode+"-clean.vtu")
                profile=path.with_suffix(".csv")
                _, text=execute([exe,*options,"-output",path,*COMMON,*FLAGS[mode],
                                 "-log_view",f":{profile}:ascii_csv"],path.with_suffix(".log"))
                _, counts, _, _=parse(text,profile,spec,mode,timed=False)
                require(counts==observed[mode]["counts"],"Instrumentation changed solver decisions")
                clean[mode]=read_fields(path,spec["dual"])
                clean_delta[mode]=compare(fields[mode],clean[mode])
                clean_vs_base[mode]=compare(clean["base"],clean[mode])
                require(max(clean_vs_base[mode].values())<2e-9,"Production field mismatch")
                # Keep an exact comparison for both direct solves. Record
                # FGMRES roundoff explicitly, including in the unmodified builds.
                difference=max(clean_delta[mode].values())
                require(difference==0 if mode!="new_reuse" else difference<1e-13,
                        f"Clean/timed field mismatch in {mode}: {difference}")
    summary={}
    for mode in modes:
        samples=[r for r in runs if r["mode"]==mode and r["pair"]>=0]
        med={k:median(row["times"][k] for row in samples)*1000 for k in samples[0]["times"]}
        summary[mode]=dict(ms=med,counts=samples[0]["counts"],
                           stable_counts=all(r["counts"]==samples[0]["counts"] for r in samples),
                           max_field=max(max(r["field_delta"].values()) for r in samples),
                           max_diagnostic=max(max(r["diagnostic_delta"].values()) for r in samples),
                           max_linear_norm=max(r["max_linear_norm"] for r in samples),
                           last=samples[0]["steps"][-1])
    (folder/"runs.json").write_text(json.dumps(runs,allow_nan=False))
    return dict(**spec,modes=summary,clean_delta=clean_delta,clean_vs_base=clean_vs_base)


def main():
    p=argparse.ArgumentParser()
    for key in ("base","new","work","clean-base","clean-new"):
        p.add_argument("--"+key,type=Path,required=not key.startswith("clean"))
    p.add_argument("--cpu",type=int,default=2)
    p.add_argument("--pairs",type=int,default=8)
    p.add_argument("--cases",nargs="+",choices=CASES,default=list(CASES))
    p.add_argument("--quick",nargs="+",choices=FLAGS)
    args=p.parse_args()
    if args.pairs<1:
        p.error("Positive pair count required")
    for key in ("base","new","clean_base","clean_new"):
        value=getattr(args,key)
        if value:
            setattr(args,key,value.resolve(strict=True))
    args.work=args.work.resolve()
    args.work.mkdir(parents=True,exist_ok=False)
    os.sched_setaffinity(0,{args.cpu})
    os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    output=dict(cpu=args.cpu,pairs=args.pairs,flags=FLAGS,common=COMMON,binaries={
        k:sha(v) for k,v in vars(args).items() if k in ("base","new","clean_base","clean_new") and v},cases={})
    problems={}
    for case in args.cases:
        try:
            row=study(args,case)
            output["cases"][case]=row
            (args.work/"summary.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
            print(case, {m:[round(r["ms"][k],3) for k in ("element","linear","physics")] for m,r in row["modes"].items()},flush=True)
        except Exception as e:
            problems[case]=repr(e)
            print("Error",case,repr(e),flush=True)
    if problems:
        raise RuntimeError(str(problems))


if __name__=="__main__":
    main()
