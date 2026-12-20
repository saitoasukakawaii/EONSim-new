"""Adapt Astra's directional test to the archived inlet patch fixtures."""
import json
from pathlib import Path
import sys

test, fixtures, rows, owners, out = map(Path, sys.argv[1:])
original = test.read_text()
node_map = json.loads(owners.read_text())["nodes"]
root = out.parent


def terms(path):
    values = {}
    for line in path.read_text().splitlines():
        cols = line.split()
        if len(cols) >= 8 and cols[0] == "ROW" and cols[3] == "grad_div":
            values[int(cols[2])] = [float(x) for x in cols[4:7]]
    return values


def cell_function(cell):
    fixture = fixtures / f"{cell}.tet"
    lines = fixture.read_text().splitlines()
    nodes = [int(line.split()[0]) for line in lines[1:5]]
    face_rows = [line.split() for line in lines[5:] if line.strip()]
    inlet = [[nodes.index(int(node)) for node in row[1:4]] for row in face_rows if row[0] == "1"]
    interface = [node for node in nodes if 20 in node_map[str(node)]["region_tags"]]
    source = original[original.index("void verify_cell("):original.index("\n}\n\nint main")]
    source = source.replace("void verify_cell(", f"void verify_cell_{cell}(")
    source = source.replace("cell==103000&&faces==1", f"cell=={cell}&&faces=={len(face_rows)}")
    source = source.replace("{674,1185,697,11097}", "{" + ",".join(map(str, nodes)) + "}")
    face_list = "{" + ",".join("{" + ",".join(map(str, f)) + "}" for f in inlet) + "}"
    source = source.replace("data.inlet_faces={{0,1,2}}", f"data.inlet_faces={face_list}")
    condition = " || ".join(f"nodes[a]=={node}" for node in interface) or "false"
    source = source.replace("nodes[a]==697?", f"({condition})?")
    start = source.index("    const double sv[4][3]")
    stop = source.index("    double max_delta_error", start)
    declarations = []
    for name, kind in (("sv", "svfsi"), ("eon", "eon-volume")):
        values = terms(rows / f"{cell}.{kind}.txt")
        mapped = ["{" + ",".join(repr(x) for x in values[node]) + "}" for node in nodes]
        declarations.append(f"    const double {name}[4][3]={{" + ",".join(mapped) + "};\n")
    record = '''
        if(c<3) {
            auto& errors=patch_error[nodes[a]];
            errors[c]+=diff-expected;
        }
'''
    return (source[:start] + "".join(declarations) + source[stop:]).replace(
        "        if(c>=3)", record + "        if(c>=3)"
    )


out.write_text(
    "#include <map>\n"
    + original[:original.index("void verify_cell(")]
    + "std::map<int,std::array<double,3>> patch_error;\n"
    + "\n".join(cell_function(cell) for cell in (102956, 114365))
    + """
}
int main(int argc,char** argv) {
    try {
        require(argc==3,"Expected both inlet patch Tet4 fixtures");
        verify_cell_102956(argv[1]);
        verify_cell_114365(argv[2]);
        double maximum=0;
        for(const auto& [node,components]:patch_error)
            for(double error:components) maximum=std::max(maximum,std::abs(error));
        require(patch_error.size()==5 && maximum<4e-11,"Inlet patch node assembly mismatch");
        std::cout << "patch_102956_114365_max_node_delta_error=" << maximum << '\\n';
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\\n'; return 1;}
}
"""
)
