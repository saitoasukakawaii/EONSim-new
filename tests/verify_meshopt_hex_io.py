"""Native curved geometry transport: independent identity, roundtrip and rejection oracle."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

exe = str(Path(sys.argv[1]).resolve())


def run(args, failure=None):
    p = subprocess.run([exe, *map(str, args)], capture_output=True, text=True, timeout=90)
    if failure is None:
        assert p.returncode == 0, p.stdout + p.stderr
    else:
        assert p.returncode != 0 and failure in p.stderr, p.stdout + p.stderr


def topology(path):
    nodes = [(11,0,0,0),(23,1,0,0),(37,1,1,0),(49,0,1,0),
             (61,0,0,1),(73,1,0,1),(89,1,1,1),(101,0,1,1)]
    faces = [(11,49,37,23),(61,73,89,101),(11,23,73,61),
             (23,37,89,73),(37,49,101,89),(49,11,61,101)]
    lines = ["$MeshFormat","2.2 0 8","$EndMeshFormat","$Nodes","8"]
    lines += [" ".join(map(str,row)) for row in nodes]
    lines += ["$EndNodes","$Elements","7"]
    lines += [f"{i+101} 3 2 {i+1} {i+1} "+" ".join(map(str,face)) for i,face in enumerate(faces)]
    lines += ["901 5 2 10 10 "+" ".join(str(n[0]) for n in nodes),"$EndElements"]
    path.write_text("\n".join(lines)+"\n")


def read(path):
    rows = path.read_text().splitlines()
    assert rows[0] == "EONHEX 1" and rows[-1] == "end"
    n = int(rows[2].split()[1])
    records = [r.split() for r in rows[3:3+n]]
    assert all(len(r) == 22 for r in records)
    return rows, records, rows[3+n:]


with tempfile.TemporaryDirectory(prefix="eonhex-oracle-") as folder:
    root = Path(folder)
    source = root/"cube.msh"
    topology(source)
    for degree in (2,3):
        initial = root/f"initial{degree}"
        prefix = ["--topology",source,"--degree",degree]
        run([*prefix,"--initialize-only","--output",initial])
        deck = initial/"geometry.eonhex"
        rows, records, connectivity = read(deck)
        assert len(records) == (degree+1)**3
        assert sum(r[1]=="3" for r in records) == (degree-1)**3
        assert (initial/"topology.msh").read_bytes() == source.read_bytes()
        damaged = [r.copy() for r in records]
        center = next(i for i,r in enumerate(damaged) if r[1]=="3")
        damaged[center][-3] = str(float(damaged[center][-3])+.025)
        damaged[center][-2] = str(float(damaged[center][-2])-.015)
        input_ = root/f"curved{degree}.eonhex"
        input_.write_text("\n".join(rows[:3]+[" ".join(r) for r in damaged]+connectivity)+"\n")
        result = root/f"optimized{degree}"
        run([*prefix,"--geometry-in",input_,"--matrix-free",int(degree==3),"--output",result])
        _, optimized, output_cells = read(result/"geometry.eonhex")
        assert output_cells == connectivity
        for before, after, regular in zip(damaged,optimized,records):
            assert before[:-3] == after[:-3] == regular[:-3]
            if before[1]!="3":
                assert before[-3:] == after[-3:]
            assert max(abs(float(a)-float(b)) for a,b in zip(after[-3:],regular[-3:])) < 2e-7
        report = json.loads((result/"report.json").read_text())
        assert report["degree"]==degree and report["energy_after"]<report["energy_before"]
        assert report["after"]["certified_minimum"]>0
        assert abs(report["after"]["volume"]-1)<1e-12
        # A saved curved geometry is importable without projection/reordering.
        again = root/f"again{degree}"
        run([*prefix,"--geometry-in",result/"geometry.eonhex","--output",again])
        _, reread, _ = read(again/"geometry.eonhex")
        assert all(a[:-3]==b[:-3] for a,b in zip(optimized,reread))
        # Negative tests fail before any output directory is published.
        corrupt = rows.copy()
        cell_start = next(i for i,line in enumerate(corrupt) if line.startswith("cells "))
        bad = corrupt[cell_start+1].split();bad[1]="999"
        corrupt[cell_start+1]=" ".join(bad)
        bad_path=root/f"bad{degree}.eonhex";bad_path.write_text("\n".join(corrupt)+"\n")
        bad_out=root/f"rejected{degree}"
        run([*prefix,"--geometry-in",bad_path,"--output",bad_out],"physical tag mismatch")
        assert not bad_out.exists()
        corrupt = rows.copy();corrupt[4]=corrupt[3]
        bad_path.write_text("\n".join(corrupt)+"\n")
        run([*prefix,"--geometry-in",bad_path,"--output",bad_out],"identity mismatch")
        assert not bad_out.exists()
        bad_path.write_text(deck.read_text()+"extra\n")
        run([*prefix,"--geometry-in",bad_path,"--output",bad_out],"trailing")
        assert not bad_out.exists()
print("EONHEX Q2/Q3 curved geometry transport oracle passed")
