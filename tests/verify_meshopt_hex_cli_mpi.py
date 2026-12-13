"""Independent Q2/Q3 CLI transport oracle on a partitioned Hex8 strip."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

exe, mpi = map(lambda value: str(Path(value).resolve()), sys.argv[1:3])


def run(args, parallel=False, failure=None):
    command = ([mpi, "-n", "2"] if parallel else []) + [exe, *map(str, args)]
    p = subprocess.run(command, capture_output=True, text=True, timeout=120)
    if failure is None:
        assert p.returncode == 0, p.stdout + p.stderr
    else:
        assert p.returncode != 0 and failure in p.stderr, p.stdout + p.stderr


def fixture(path):
    # Four Hex8 cells, non-contiguous vertex and element IDs, two materials.
    # All exterior Quad4 faces are explicit; the material interface is not
    # an exterior face. Construct exterior faces by incidence, not location.
    def node(i, j, k):
        return 101 + 17 * (i + 5 * (j + 2*k))

    points = [(node(i,j,k), i,j,k) for k in range(2) for j in range(2) for i in range(5)]
    cells = []
    faces = {}
    local_faces = ((0,3,2,1),(4,5,6,7),(0,1,5,4),
                   (1,2,6,5),(2,3,7,6),(3,0,4,7))
    for i in range(4):
        cell = (node(i,0,0),node(i+1,0,0),node(i+1,1,0),node(i,1,0),
                node(i,0,1),node(i+1,0,1),node(i+1,1,1),node(i,1,1))
        cells.append((1009+800*i, 5, 2, 10 if i<2 else 20, 10 if i<2 else 20, *cell))
        for indices in local_faces:
            face = tuple(cell[a] for a in indices)
            key = tuple(sorted(face))
            faces.setdefault(key, []).append(face)
    boundary = [(8001+31*i,3,2,1,1,*face[0])
                for i,face in enumerate(faces.values()) if len(face)==1]
    elements = boundary + cells
    lines = ["$MeshFormat","2.2 0 8","$EndMeshFormat","$Nodes",str(len(points))]
    lines += [" ".join(map(str,row)) for row in points]
    lines += ["$EndNodes","$Elements",str(len(elements))]
    lines += [" ".join(map(str,row)) for row in elements]
    lines += ["$EndElements"]
    path.write_text("\n".join(lines)+"\n")


def deck(path):
    rows = path.read_text().splitlines()
    assert rows[0]=="EONHEX 1" and rows[-1]=="end"
    n = int(rows[2].split()[1])
    records = [r.split() for r in rows[3:3+n]]
    assert len(records)==n and all(len(r)==22 for r in records)
    return rows[:3], records, rows[3+n:]


def xyz(record):
    return tuple(map(float, record[-3:]))


def support(record):
    # EONHEX exact Qp topology: positive reduced Q1 weights paired
    # with original vertex IDs. Avoid classifying a Q3 boundary node
    # by rounded interpolated floating-point coordinates.
    vertices = []
    for raw, weight in zip(record[3:11], record[11:19]):
        if int(weight):
            index, rem = divmod(int(raw)-101, 17)
            assert rem==0 and 0<=index<20
            vertices.append((index%5, (index//5)%2, index//10))
    assert vertices
    return vertices


def exterior(record):
    nodes = support(record)
    return any(all(p[d]==side for p in nodes)
               for d, sides in enumerate(((0,4),(0,1),(0,1))) for side in sides)


def locked(record):
    return exterior(record) or all(p[0]==2 for p in support(record))


with tempfile.TemporaryDirectory(prefix="eonhex-mpi-cli-") as folder:
    root = Path(folder)
    topology = root/"strip.msh"
    fixture(topology)
    for degree in (2,3):
        prefix = ["--topology",topology,"--degree",degree]
        initial = root/f"initial-{degree}"
        run([*prefix,"--initialize-only","--output",initial])
        head, original, connectivity = deck(initial/"geometry.eonhex")
        assert len(original)==(4*degree+1)*(degree+1)**2
        curved = [row.copy() for row in original]
        # Move free interior entities, including those on nonmaterial shared
        # faces; preserve a separate, deliberately curved material face.
        changed = 0
        for row, before in zip(curved,original):
            x,y,z = xyz(before)
            if not exterior(before):
                row[-2] = repr(y+.014*math.sin(2*x+y))
                row[-1] = repr(z+.011*math.sin(x+2*z))
                changed += 1
        assert changed>0 and any(xyz(a)!=xyz(b) and locked(b) for a,b in zip(curved,original))
        input_ = root/f"curved-{degree}.eonhex"
        input_.write_text("\n".join(head+[" ".join(row) for row in curved]+connectivity)+"\n")
        serial, distributed = root/f"serial-{degree}", root/f"mpi-{degree}"
        partition = root/f"parts-{degree}"
        args = [*prefix,"--geometry-in",input_,"--matrix-free",int(degree==3)]
        run([*args,"--output",serial])
        run([*args,"--output",distributed,"--partition-dir",partition],parallel=True)
        assert partition.is_dir()
        _, one, c1 = deck(serial/"geometry.eonhex")
        _, two, c2 = deck(distributed/"geometry.eonhex")
        assert c1==c2==connectivity
        assert len(one)==len(two)==len(curved)
        assert (distributed/"topology.msh").read_bytes()==topology.read_bytes()
        motion = 0.
        for before, regular, a, b in zip(curved,original,one,two):
            assert before[:-3]==a[:-3]==b[:-3]
            if locked(regular):
                assert xyz(before)==xyz(a)==xyz(b)
            motion = max(motion, *(abs(p-q) for p,q in zip(xyz(before),xyz(b))))
            assert max(abs(p-q) for p,q in zip(xyz(a),xyz(b)))<2e-7
        assert motion>1e-6
        a,b = [json.loads((p/"report.json").read_text()) for p in (serial,distributed)]
        assert a["ranks"]==1 and b["ranks"]==2
        assert a["degree"]==b["degree"]==degree and a["cells"]==b["cells"]==4
        assert b["nodes"]==len(original)
        assert b["energy_after"]<=b["energy_before"]+1e-12
        assert abs(a["energy_after"]-b["energy_after"])<1e-9
        assert b["after"]["certified_minimum"]>0
        assert abs(b["before"]["volume"]-4)<1e-10, (degree,b["before"])
        assert abs(b["after"]["volume"]-4)<1e-10, (degree,b["after"])
        assert abs(a["after"]["volume"]-b["after"]["volume"])<1e-10
        # Distributed results remain native, serial-readable geometry.
        reread = root/f"readback-{degree}"
        run([*prefix,"--geometry-in",distributed/"geometry.eonhex","--output",reread])
        _, reread_records, reread_cells = deck(reread/"geometry.eonhex")
        assert reread_cells==connectivity
        assert [r[:-3] for r in reread_records]==[r[:-3] for r in two]

        rejected = root/f"rejected-{degree}"
        run([*args,"--output",rejected],parallel=True,failure="requires --partition-dir")
        assert not rejected.exists()
        run([*args,"--output",rejected,"--partition-dir",partition],
            parallel=True,failure="partition directory must be new")
        assert not rejected.exists()
        run([*args,"--output",rejected,"--partition-dir",rejected],
            parallel=True,failure="distinct and disjoint")
        assert not rejected.exists()
        bad = root/f"bad-{degree}.eonhex"
        bad.write_text(input_.read_text()+"extra\n")
        bad_parts = root/f"bad-parts-{degree}"
        run([*prefix,"--geometry-in",bad,"--output",rejected,"--partition-dir",bad_parts],
            parallel=True,failure="trailing EONHEX records")
        assert not rejected.exists() and not bad_parts.exists()
        assert not Path(str(rejected)+".tmp").exists()
print("EONHEX distributed Q2/Q3 CLI transport and rejection oracle passed")
