"""Plot one physical field's error and optional probe histories from a comparison report."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("field")
    parser.add_argument("output", type=Path, help="new SVG, PDF, or PNG")
    parser.add_argument("--reference-label", help="legend label, defaults to the reference run ID")
    parser.add_argument("--candidate-label", help="legend label, defaults to the candidate run ID")
    args = parser.parse_args()
    if args.output.suffix.lower() not in {".svg", ".pdf", ".png"}:
        parser.error("output must end in .svg, .pdf, or .png")
    report = json.loads(args.report.read_text(encoding="utf-8"))
    field = report["fields"].get(args.field, {})
    if field.get("representation") != "nodal_p1":
        parser.error("field must be a comparable nodal P1 field")
    time = report["times"]
    time_unit = report["registration"]["time_unit"]
    unit = field["unit"]
    probes = field.get("probes", [])
    reference = args.reference_label or report["inputs"]["reference"]["run_id"]
    candidate = args.candidate_label or report["inputs"]["candidate"]["run_id"]
    fig, axes = plt.subplots(2 + len(probes), 1, sharex=True,
                             figsize=(8, 2.35 * (2 + len(probes))), layout="constrained")
    fig.suptitle(args.field.replace("_", " ").capitalize())
    for key, label in (("rms", "RMS"), ("maximum_absolute_error", "Maximum")):
        axes[0].plot(time, [row[key] for row in field["series"]], label=label)
    axes[0].set_ylabel(f"Absolute error [{unit}]")
    axes[0].legend()
    axes[1].plot(time, [row["relative_l2"] for row in field["series"]], color="tab:purple")
    axes[1].set_ylabel("Relative L2 error")
    colors = ("tab:blue", "tab:orange", "tab:green")
    for ax, probe in zip(axes[2:], probes):
        for c, component in enumerate(field["components"]):
            for role, label, style in (("reference", reference, "-"), ("candidate", candidate, "--")):
                ax.plot(time, [row[role][c] for row in probe["series"]], color=colors[c],
                        linestyle=style, label=f"{label} {component}")
        ax.set_title(probe["name"], loc="left")
        ax.set_ylabel(f"Value [{unit}]")
        ax.legend(ncol=len(field["components"]), fontsize="small")
    for ax in axes:
        ax.grid(alpha=.22)
    axes[-1].set_xlabel(f"Physical time [{time_unit}]")
    with args.output.open("xb") as output:
        fig.savefig(output, format=args.output.suffix[1:].lower(), dpi=180)


if __name__ == "__main__":
    main()
