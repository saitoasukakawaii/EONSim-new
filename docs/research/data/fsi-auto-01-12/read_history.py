"""Summarize checksummed original predictor logs and historical screening receipts."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
from statistics import median


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def logs(lines, start):
    return [dict(word.split("=",1) for word in line.split() if "=" in word)
            for line in lines if line.startswith(start)]


def seconds(stamp):
    result = 0
    for item in stamp.split(":"):
        result = result*60+float(item)
    return result


def predictor(root):
    index = root/"compact.sha256"
    mf = dict(line.split(maxsplit=1)[::-1] for line in index.read_text().splitlines())
    sources, pairs = {}, []
    def file(path):
        digest = sha(path)
        key = path.relative_to(root).as_posix()
        if digest != mf[key]:
            raise ValueError(key)
        sources[key] = digest
        return path
    for i in range(1,4):
        parent=root/f"outputs/pair-{i:02}"
        order=read_json(file(parent/"order.json"))
        row=dict(index=i, order=order, legs={})
        for leg in order:
            d=parent/leg
            lines=file(d/"solver.stdout").read_text().splitlines()
            reports=logs(lines,"solver_report ")
            corrections=logs(lines,"linear_residual ")
            rank_reports=logs(lines,"solver_rank_report ")
            with file(d/"eonsim_pipe3d.csv").open() as f:
                endpoints=list(csv.DictReader(f))
            if ([int(e["step"]) for e in endpoints]!=list(range(1,81)) or len(reports)!=80
                    or len(corrections)!=240 or file(d/"run.exit").read_text().strip()!="0"):
                raise ValueError(d)
            profile=file(d/"petsc-profile.txt").read_text()
            pc=re.search(r"(?m)^PCApply\s+(\d+)\s+\S+\s+(\S+)",profile)
            reductions=re.search(r"(?m)^MPI Reductions:\s+(\S+)",profile)
            wall=re.search(r"Elapsed \(wall clock\) time .*?: (.+)",file(d/"time.log").read_text())
            checked=[]
            for j,report in enumerate(reports):
                rhs=float(report.get("predict_rhs_norm",-1))
                trial=float(report.get("predict_candidate_norm",-1))
                projected=int(report["recycle_projections"])
                if projected and not (0<=trial<rhs and projected==1):
                    raise ValueError(f"{d}: predictor norm gate")
                if leg=="B" and report["predict_newton"]!="1":
                    raise ValueError(f"{d}: missing predictor")
                # Zero guess at unseeded or declined corrections has initial residual ||b||.
                first_rhs=float(corrections[3*j]["rhs_norm"])
                if int(corrections[3*j]["solve"])!=1 or (rhs>=0 and first_rhs!=rhs):
                    raise ValueError(f"{d}: correction index")
                checked.append(dict(step=j+1,rhs=first_rhs,trial=trial if trial>=0 else None,
                                    initial=trial if projected else first_rhs,applied=bool(projected),
                                    attempted=(rhs>=0)))
            row["legs"][leg]=dict(source=file(d/"source.commit").read_text().strip(),
                elf=file(d/"eonsim.sha256").read_text().split()[0], launch=file(d/"launch-command.txt").read_text().strip(),
                newton=sum(int(x["snes_iterations"]) for x in endpoints),
                krylov=sum(int(x["linear_iterations"]) for x in reports),
                peak_rank_bytes=max(int(x["peak_rss_bytes"]) for x in rank_reports),
                logged_predictor_policy_seconds_rank0=sum(float(x["recycle_seconds_rank0"]) for x in reports),
                pc_apply_count=int(pc[1]), pc_apply_seconds_rank_max=float(pc[2]),
                mpi_reductions_profile=float(reductions[1]), launcher_seconds=seconds(wall[1]),
                attempts=sum(x["attempted"] for x in checked), applied=sum(x["applied"] for x in checked),
                selected_first_newton_initial_residuals=checked,
                worst_logged_linear_ratio=max(float(c["norm"])/max(1e-12,1e-8*float(c["rhs_norm"])) for c in corrections))
        row["speedup_A_over_B"]=row["legs"]["A"]["launcher_seconds"]/row["legs"]["B"]["launcher_seconds"]
        pairs.append(row)
    speed=[row["speedup_A_over_B"] for row in pairs]
    return dict(job=894,compact_manifest_sha256=sha(index),files=sources,pairs=pairs,
                median_speedup=median(speed),range_speedup=[min(speed),max(speed)])


def main():
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("independent",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    pred=predictor(args.archive/"894-final-compact")
    screening={}
    for job in (912,928):
        d=next(args.archive.glob(f"pipe3d-screen-{job}.*"))
        receipt=d/"screen-summary.json"
        screening[str(job)]=dict(path=str(receipt),sha256=sha(receipt),result=read_json(receipt))
    original=args.archive/"screen-879-numerical/879-numerical-screen.json"
    screening["879"]=dict(path=str(original),sha256=sha(original),result=read_json(original))
    local=args.independent/"115-integrated-three-pair-signature.json"
    nodal=read_json(local)
    out=dict(predictor=pred,screens=screening,integrated_nodal=dict(signed_receipt=str(local),
             sha256=sha(local),pairs=nodal["pairs"],source=nodal["source"],elf=nodal["executable_sha256"]))
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
