"""Instrument only main.cpp in a disposable git archive export, for single-rank timing."""
import sys
from pathlib import Path

root = Path(sys.argv[1]).resolve()
if (root / ".git").exists() or root == Path(__file__).resolve().parents[4]:
    raise SystemExit("Use a fresh, unversioned git archive export")
source = root / "src/main.cpp"
text = source.read_text()
if "physics_seconds=" in text:
    raise SystemExit("Already instrumented")
for model in ("fluid", "fsi"):
    anchor = f"const auto {model}=eonsim::solve_{model}(PETSC_COMM_WORLD,mesh,config);"
    if text.count(anchor) != 1:
        raise SystemExit("Missing unique solver call")
    text = text.replace(anchor, "const double start_physics=MPI_Wtime();\n                " + anchor +
                        '\n                const double elapsed_physics=MPI_Wtime()-start_physics;' +
                        '\n                if(rank==0) std::cout<<std::setprecision(17)<<"physics_seconds="<<elapsed_physics<<"\\n";')
source.write_text(text)
