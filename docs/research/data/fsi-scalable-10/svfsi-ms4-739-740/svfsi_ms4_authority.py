"""Fourth native mesh solve only. Prepare locally, run later in a designated allocation."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile

PIN = "7bdb74cdd517310d6bf32c0bb7d42072aeac8658"
MAIN = "f47b554b64ae489643f1916fbc391ebc195cddc065c6888871ffb917816b7166"
SNAP = "0f4caae6a841c0df607cbef076111042029bfc3eed137da640c9f0fb4a0d8796"
RANKS = (21, 23, 24)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def prepare(main, out):
    if sha(main) != MAIN:
        raise ValueError("unrecognized MAIN.f")
    text = main.read_text()
    def insert(anchor, new):
        nonlocal text
        if text.count(anchor) != 1:
            raise ValueError(anchor)
        text = text.replace(anchor, new)
    decl = "      LOGICAL l1, l2, l3"
    insert(decl, "      INTEGER(KIND=IKIND), SAVE :: msCalls=0\n" + decl)
    comm = "            IF (.NOT.eq(cEq)%assmTLS) CALL COMMU(R)"
    active = "            IF (eq(cEq)%phys.EQ.phys_mesh.AND.msCalls.EQ.4)\n"
    def probe(phase):
        return active + f"     2         CALL msReadR('{phase}')"
    insert(comm, "            IF (eq(cEq)%phys.EQ.phys_mesh) msCalls=msCalls+1\n" +
           probe("pre") + "\n" + comm + "\n" + probe("post"))
    solve = "            CALL LSSOLVE(eq(cEq), incL, res)"
    insert(solve, probe("entry") + "\n" + solve)
    end = "      END PROGRAM MAIN"
    insert(end, """      CONTAINS

      SUBROUTINE msReadR(phase)
      USE ISO_FORTRAN_ENV, ONLY: int64
      CHARACTER(*), INTENT(IN) :: phase
      INTEGER(KIND=IKIND) rank, app, nativeRow, req, j, nPeer
      INTEGER(KIND=IKIND) peer(2), fid, axis
      CHARACTER(64) name

      rank=lhs%commu%task
      IF (rank.NE.21.AND.rank.NE.23.AND.rank.NE.24) RETURN
      IF (COUNT(ltg.EQ.7591).NE.1.OR.SIZE(R,1).NE.3)
     2   ERROR STOP 'unexpected MS4 trace topology'
      app=FINDLOC(ltg,7591,DIM=1)
      nativeRow=lhs%map(app)
      nPeer=0
      DO req=1,lhs%nReq
         DO j=1,lhs%cS(req)%n
            IF (lhs%cS(req)%ptr(j).NE.nativeRow) CYCLE
            nPeer=nPeer+1
            IF (nPeer.GT.2) ERROR STOP 'unexpected MS4 peer'
            peer(nPeer)=lhs%cS(req)%iP-1
         END DO
      END DO
      IF (nPeer.NE.2) ERROR STOP 'missing MS4 peer'
      WRITE(name,'("ms4-7591-",I3.3,"-",A,".txt")') rank,phase
      OPEN(NEWUNIT=fid,FILE=name,STATUS='NEW',ACTION='WRITE')
      WRITE(fid,'(11(I0,1X),3(Z16.16,1X))') cTS,cEq,eq(cEq)%itr,
     2  msCalls,rank,app,nativeRow,lhs%mynNo,
     3  MERGE(1,0,eq(cEq)%assmTLS),peer,
     4  (TRANSFER(R(axis,app),0_int64),axis=1,3)
      CLOSE(fid)
      END SUBROUTINE msReadR
""" + end)
    with out.open("x", newline="\n") as f:
        f.write(text)


def bits(values):
    return [struct.unpack(">Q", struct.pack(">d", v))[0] for v in values]


def numbers(words):
    return [struct.unpack(">d", struct.pack(">Q", w))[0] for w in words]


def original(cap, rec, rank):
    p = cap / f"ms-4-{rank:03}.raw"
    if sha(p) != rec["artifacts"][p.name]:
        raise ValueError(p)
    with p.open("rb") as f:
        n, _, nz, owned, dof = struct.unpack("<5i", f.read(20))
        ids = struct.unpack(f"<{n}i", f.read(4*n))
        perm = struct.unpack(f"<{n}i", f.read(4*n))
        if ids.count(7591) != 1 or dof != 3:
            raise ValueError("snapshot topology")
        local = ids.index(7591)
        f.seek(4*(n+1+nz) + 8*dof*(n+local), 1)
        return (local+1, perm[local], owned), list(struct.unpack("<3Q", f.read(24)))


def assess(folder, cap):
    snap = cap / "ms-snapshot.json"
    if sha(snap) != SNAP:
        raise ValueError("unrecognized capture")
    rec = json.loads(snap.read_text())
    phases = ("pre","post","entry")
    required = {f"ms4-7591-{r:03}-{p}.txt" for r in RANKS for p in phases}
    if {f.name for f in folder.glob("ms4-7591-*.txt")} != required:
        raise ValueError("missing or extra MS4 trace files")
    words, peers = {}, {}
    identity = None
    for r in RANKS:
        shape, saved = original(cap, rec, r)
        for phase in phases:
            data = (folder/f"ms4-7591-{r:03}-{phase}.txt").read_text().split()
            meta = list(map(int, data[:11]))
            if len(data)!=14 or meta[3:9] != [4,r,*shape,0] or set(meta[9:]) != set(RANKS)-{r}:
                raise ValueError((r,phase,"native mapping, peers, or COMMU branch"))
            if (shape[1]<=shape[2]) != (r==24):
                raise ValueError("owner mismatch")
            if identity is None:
                identity = meta[:4]
            if meta[:4]!=identity or (r in peers and peers[r]!=meta[9:]):
                raise ValueError("equation identity or peer sequence differs")
            peers[r] = meta[9:]
            words[r,phase] = [int(v,16) for v in data[11:]]
            if not all(map(math.isfinite, numbers(words[r,phase]))):
                raise ValueError("nonfinite trace")
        if words[r,"entry"] != saved:
            raise ValueError((r,"MAIN entry differs from capture 527 at LS"))
    report = {}
    for r in RANKS:
        v = numbers(words[r,"pre"])
        for p in peers[r]:
            v = [x+y for x,y in zip(v,numbers(words[p,"pre"]))]
        report[r] = dict(peer_order=peers[r],rounded_sum_matches_post_xyz=[
            x==y for x,y in zip(bits(v),words[r,"post"])],post_matches_entry_xyz=[
            x==y for x,y in zip(words[r,"post"],words[r,"entry"])],
            words={p:[f"{w:016x}" for w in words[r,p]] for p in phases})
    gaps = {p:[len({words[r,p][i] for r in RANKS})>1 for i in range(3)]
            for p in ("post","entry")}
    first = []
    for i in range(3):
        if gaps["post"][i]:
            first.append("COMMU output")
        elif gaps["entry"][i]:
            first.append("between COMMU and LSSOLVE")
        else:
            first.append("no assembled replica difference observed")
    return dict(step_equation_iteration_mesh_call=identity,ranks=report,
                cross_rank_bit_disagreement_xyz=gaps,first_observed_assembled_gap_xyz=first)


def run():
    job = os.environ["SLURM_JOB_ID"]
    cpus = sorted(os.sched_getaffinity(0))
    if (job=="727" or os.environ.get("SLURM_NTASKS")!="32" or
            os.environ.get("SLURM_JOB_NUM_NODES")!="1" or len(cpus)<32):
        raise RuntimeError("requires separate post-727 one-node 32-task allocation")
    os.sched_setaffinity(0,cpus[:32])
    w = Path.home()/"workspace"
    src = Path.home()/"software/svFSI/svFSI"
    cap = w/"fsi-scalable-05-native-ms/observe-527"
    data = w/"fsi-scalable-08-runs/analysis-d5fdcb6/docs/research/data"
    repo = data.parents[2]
    sys.path[:0] = list(map(str,[data/"fsi-scalable-02",repo/"scripts",repo/"tests",
           repo/"cases/fsi",data/"fsi-pressure-faces-2026-11-24",data/"fsi-smooth-load-2026-11-24"]))
    os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    mpi = "/opt/software/openmpi-4.1.8-gcc-11.5.0"
    os.environ["PATH"] = mpi+"/bin:"+os.environ["PATH"]
    os.environ["LD_LIBRARY_PATH"] = mpi+"/lib:"+os.environ.get("LD_LIBRARY_PATH","")
    from paired_tube import run as bounded
    if sha(cap/"ms-snapshot.json")!=SNAP or subprocess.check_output(
            ["git","rev-parse","HEAD"],cwd=src,text=True).strip()!=PIN:
        raise ValueError("source or capture revision mismatch")
    for name, h in {
            "svFSI/LS.f":"a899d50de4b0398a936c9e1ea20e886f37e4aaffafc8f782f034e4efb05910af",
            "svFSI/ALLFUN.f":"fa0ce3a8f79fe69214ef240edf8d3f55ce45ee59554df237e624e0733ec6af15",
            "svFSILS/INCOMMU.f":"3b8baf1d6db0bcb3176c1130d4c37b5a1baa44904e537dab90caf3eab40a2375",
    }.items():
        if sha(src/"Code/Source"/name)!=h:
            raise ValueError(name)
    rec = json.loads((cap/"ms-snapshot.json").read_text())
    build = src/"build/svFSI-build/Source/svFSI"
    target = build/"CMakeFiles/svFSI.dir"
    config = rec["build"]
    for p,key in [(target/"link.txt","link_description"),(target/"flags.make","compiler_flags"),
                  (cap/"LS.f.o","object"),(Path(config["command"][0]),"compiler"),
                  (cap/"svFSI-observe","observed_binary")]:
        if sha(p)!=config[key]:
            raise ValueError(p)
    stage = Path(tempfile.mkdtemp(prefix=f"svfsi-ms4-authority-{job}-",dir=w/"fsi-scalable-10-runs"))
    print(stage,flush=True)
    os.environ["TMPDIR"]=str(stage)
    shutil.copyfile(__file__,stage/"handoff.py")
    prepare(src/"Code/Source/svFSI/MAIN.f",stage/"MAIN.f")
    link = shlex.split((target/"link.txt").read_text())
    link[link.index("CMakeFiles/svFSI.dir/LS.f.o")] = str(cap/"LS.f.o")
    dest = link.index("-o")+1
    link[dest] = str(stage/"control")
    subprocess.run(link,cwd=build,check=True)
    if sha(stage/"control")!=config["observed_binary"]:
        raise ValueError("unmodified relink differs from capture 527")
    cmd = config["command"].copy()
    cmd[cmd.index("-c")+1] = str(stage/"MAIN.f")
    cmd[cmd.index("-o")+1] = str(stage/"MAIN.f.o")
    subprocess.run(cmd,cwd=build,check=True)
    link[link.index("CMakeFiles/svFSI.dir/MAIN.f.o")] = str(stage/"MAIN.f.o")
    link[dest] = str(stage/"observer")
    subprocess.run(link,cwd=build,check=True)
    for name,h in rec["inputs"].items():
        if sha(cap/name)!=h:
            raise ValueError(name)
        shutil.copyfile(cap/name,stage/name)
    launch = rec["command"].copy()
    launch[-2] = str(stage/"observer")
    receipt = dict(job=job,original=SNAP,source=sha(stage/"MAIN.f"),binary=sha(stage/"observer"),
                   compile=cmd,link=link)
    bounded(stage,launch,receipt,360,8*2**30)
    for name,h in rec["artifacts"].items():
        if sha(stage/name)!=h:
            raise ValueError(("diverged from capture 527",name))
    result=assess(stage,cap)
    (stage/"authority.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest="action",required=True)
    prep=sub.add_parser("prepare")
    prep.add_argument("main",type=Path)
    prep.add_argument("out",type=Path)
    sub.add_parser("run")
    args=cli.parse_args()
    if args.action=="run":
        run()
    else:
        prepare(args.main,args.out)
