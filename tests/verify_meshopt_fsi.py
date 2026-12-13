"""Real monolithic FSI trajectory, exact action and restart with weighted tensor ALE."""
import json
import math
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"cases/fsi"))
from generate_domains import generate

exe, mpiexec = map(str, sys.argv[1:3])

def run(args, fail=None):
    result=subprocess.run(list(map(str,args)),capture_output=True,text=True,timeout=100)
    out=result.stdout+result.stderr
    if fail:
        assert result.returncode and fail in out, out
    else:
        assert not result.returncode and "status=success" in out, out
    return out

def fields(path,ranks):
    result={}
    for solid in (False,True):
        for rank in range(ranks):
            name=path.stem+("_solid" if solid else "")+(f"_rank{rank}" if ranks>1 else "")+".vtu"
            tree=ET.parse(path.with_name(name))
            field={v.attrib["Name"]:v.text.split() for v in tree.findall(".//PointData/DataArray")}
            for i,id_ in enumerate(field["mesh_node_id"]):
                if int(field["owner"][i])!=rank:continue
                name="displacement" if solid else "mesh_displacement"
                vals=field["velocity"][3*i:3*i+3]+field[name][3*i:3*i+3]
                if not solid:vals+=field["pressure"][i:i+1]
                result[solid,int(id_)]=list(map(float,vals))
    return result

def compare(a,b):
    assert a.keys()==b.keys()
    error=max(abs(x-y) for k in a for x,y in zip(a[k],b[k]))
    assert math.isfinite(error) and error<5e-9,error

with tempfile.TemporaryDirectory(prefix="meshopt-fsi-") as tmp:
    root=Path(tmp);case=generate(root)
    cfg=json.loads(case.read_text())
    cfg["fsi"].update(steps=3,mesh_diffusion_power=.5,
                      mesh_diffusion_tensor=[[2,.2,0],[.2,1.5,.1],[0,.1,1]])
    case.write_text(json.dumps(cfg))
    paths=[]
    for ranks in (1,2):
        part=root/f"part{ranks}"
        run([exe,"-case",case,"-prepare",part,"-parts",ranks])
        prefix=([mpiexec,"-n",ranks] if ranks>1 else [])+[exe,"-case",case,"-partition",part]
        out=root/f"assembled{ranks}.vtu"
        text=run(prefix+["-output",out]);assert text.count("fsi_step=")==3
        paths.append(fields(out,ranks))
        action=root/f"action{ranks}.vtu"
        run(prefix+["-fsi_matrix_free","-fsi_partial_assembly","-output",action])
        compare(paths[-1],fields(action,ranks))
        if ranks==2:
            check=root/"checkpoint"
            run(prefix+["-stop_after",1,"-checkpoint",check,"-output",root/"partial.vtu"])
            resume=root/"resumed.vtu"
            run(prefix+["-restart",check,"-output",resume])
            compare(paths[-1],fields(resume,ranks))
    compare(*paths)
    bad=root/"bad.yaml"
    cfg["fsi"]["mesh_diffusion_tensor"][0][0]=-1
    bad.write_text(json.dumps(cfg))
    run([exe,"-case",bad],fail="SPD")
print("Monolithic FSI tensor mesh residual/action, rank and restart comparison passed")
