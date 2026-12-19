"""Verify the streamed evidence, export paired metrics and render pipe_3D figures."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.tri import Triangulation
import numpy as np


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "EONSim-pipe3d-next/docs/research/data/fsi-benchmark-01"
FINAL_827 = ARCHIVE / "next-run-receipts/startup-full80-final"
ARCHIVED_NORMS = {
    "796": (ARCHIVE / "772-vs-796-fields.json", "284c7b7054c5f63c90bbe3d78cff9716cc0c659a7a94c8a189ebbc5dd5e7734e"),
    "827": (FINAL_827 / "comparison.json", "2742b672c1aa23c008a27ab6ef1ec5fac26627d7ec116ca748ae8b3aa3e0c61b"),
}
FIELDS = {
    "fluid_velocity": "Fluid velocity", "fluid_pressure": "Fluid pressure", "wall_velocity": "Solid velocity",
    "wall_displacement": "Solid displacement", "ale_displacement": "ALE displacement",
    "interface_motion": "Interface displacement",
}
REF_STYLES = {
    "772": ("svFSI 772", "#212a34", "-", 2.2),
    "796": ("796 historical BE startup", "#bd5923", "--", 1.55),
    "827": ("827 historical svFSI path", "#447e91", ":", 2.0),
    "845": ("845 default BE control", "#a12345", "-", 1.2),
    "848": ("848 corrected candidate", "#218454", "-.", 2.0),
    "candidate": ("Corrected a82ca9d", "#218454", "-.", 2.0),
}
SECTIONS = (1, 5, 9)


def read_json(data):
    return json.loads(data)


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def manifest_entries(path):
    return {name.removeprefix("./"): digest for digest, name in
            (line.split(maxsplit=1) for line in path.read_text(encoding="utf-8").splitlines() if line.strip())}


def match_native_manifest(inputs, prefix, manifest, only_volumes=False):
    prefix = str(prefix).rstrip("/") + "/"
    entries = manifest_entries(manifest)
    names = {path[len(prefix):]: row["sha256"] for path, row in inputs.items() if path.startswith(prefix)}
    verified = 0
    for name, digest in names.items():
        if only_volumes and not name.startswith("result_"):
            continue
        if name not in entries and not only_volumes:
            continue
        if entries[name] != digest:
            raise ValueError(f"Native file hash disagrees with {manifest}: {name}")
        verified += 1
    if not verified:
        raise ValueError(f"No comparable paths for manifest {manifest}")
    return verified


def load_bundles(paths):
    source, runs, receipt, geometry, pressure, hashes = {}, {}, {}, {}, {}, {}
    for path in paths:
        payload = path.read_bytes()
        receipt[path.name] = {"sha256": sha(payload), "bytes": len(payload)}
        with ZipFile(io.BytesIO(payload)) as archive:
            current = read_json(archive.read("observables.json"))
            for key in ("official_case", "sv_output", "dt", "rho_infinity_772", "domains", "faces", "sections"):
                if key in source and current[key] != source[key]:
                    raise ValueError(f"Bundles disagree on {key}")
                source[key] = current[key]
            for name, row in current["runs"].items():
                if name == "848":
                    name = "candidate"
                    for record in row["rows"]:
                        record.setdefault("job", "848")
                    row["spec"]["label"] = name
                    for seg in row["spec"]["segments"]:
                        seg.setdefault("job", 848)
                if name not in runs:
                    runs[name] = row
                else:
                    existing = runs[name]
                    merged = {r["step"]: r for r in existing["rows"]}
                    for new in row["rows"]:
                        if new["step"] in merged and merged[new["step"]] != new:
                            raise ValueError(f"{name} step {new['step']} differs across bundles")
                        merged[new["step"]] = new
                    if "spec" in row and row["spec"]["commit"] != existing["spec"]["commit"]:
                        raise ValueError(f"{name}: mixed build IDs")
                    existing["rows"] = [merged[n] for n in sorted(merged)]
                    for key in ("gmsh_boundary_tags", "stage_receipts"):
                        existing.setdefault(key, {}).update(row.get(key, {}))
                    existing["spec"]["segments"].extend(row["spec"]["segments"])
                    norms = set(existing["spec"]["norm_steps"]) | set(row["spec"]["norm_steps"])
                    existing["spec"]["norm_steps"] = sorted(norms)
            for name, row in read_json(archive.read("native-inputs.json")).items():
                if hashes.setdefault(name, row) != row:
                    raise ValueError(f"Native input changed across bundles: {name}")
            for name in (n for n in archive.namelist() if n.endswith(".npz")):
                with np.load(io.BytesIO(archive.read(name)), allow_pickle=False) as arrays:
                    label = "candidate" if name == "section-848.npz" else name[8:-4]
                    dest = geometry if name == "section-mesh.npz" else pressure.setdefault(label, {})
                    for key in arrays.files:
                        if key in dest and not np.array_equal(dest[key], arrays[key]):
                            raise ValueError(f"Spatial array differs across bundles: {key}")
                        dest[key] = arrays[key]
    return source, runs, receipt, geometry, pressure, hashes


def export_metrics(runs, out):
    metrics, provenance = {}, {}
    for label, run in runs.items():
        if label == "772":
            continue
        metrics[label] = {}
        archived = None
        if label in ARCHIVED_NORMS:
            path, expected = ARCHIVED_NORMS[label]
            payload = path.read_bytes()
            if sha(payload) != expected:
                raise ValueError(f"Historical comparison receipt differs: {path}")
            archived = read_json(payload)
            if (archived["inputs"]["candidate"]["run_id"] != f"node01-slurm-{label}"
                    or archived["inputs"]["reference"]["run_id"] != "node01-slurm-772"
                    or len(archived["times"]) != 80):
                raise ValueError(f"{path}: unexpected historical comparison provenance or schedule")
            provenance[label] = dict(path=str(path), sha256=expected, native_anchor_steps=[],
                                     max_scaled_difference=0., different_peak_node_ids=[])
        for row in run["rows"]:
            step = row["step"]
            direct = row.get("vs_772")
            if archived:
                np.testing.assert_allclose(row["time"], archived["times"][step - 1], rtol=0, atol=1e-14)
                history = {key: dict(archived["fields"][key]["series"][step - 1]) for key in FIELDS}
                for item in history.values():
                    item["absolute_rms"] = item.pop("rms")
                    item.pop("relative_l2_status")
                metrics[label][step] = (row["time"], "historical archived; native spot-check" if direct
                                        else "historical archived", history)
                if direct:
                    provenance[label]["native_anchor_steps"].append(step)
                    for key, values in direct.items():
                        for metric in ("absolute_l2", "absolute_rms", "relative_l2", "reference_l2", "maximum_absolute_error"):
                            old, new = history[key][metric], values[metric]
                            np.testing.assert_allclose(new, old, atol=1e-13, rtol=1e-10, err_msg=f"{label} step {step} {key} {metric}")
                            relative = abs(new - old) / max(abs(old), 1e-30)
                            p = provenance[label]
                            p["max_scaled_difference"] = max(p["max_scaled_difference"], relative)
                        if history[key]["maximum_node_id"] != values["maximum_node_id"]:
                            provenance[label]["different_peak_node_ids"].append([step, key, history[key]["maximum_node_id"],
                                                                                values["maximum_node_id"]])
            elif direct:
                metrics[label][step] = (row["time"], "native reanalysis", direct)
    with (out / "six-field-errors.csv").open("w", newline="", encoding="utf-8") as file:
        props = ("candidate_series", "candidate_job", "reference_job", "step", "time", "field", "origin", "absolute_l2", "reference_l2",
                 "relative_l2", "absolute_rms", "maximum_absolute_error", "maximum_node_id")
        writer = csv.DictWriter(file, props)
        writer.writeheader()
        for label, steps in metrics.items():
            jobs = {r["step"]: r.get("job", label) for r in runs[label]["rows"]}
            for step, (time, origin, fields) in steps.items():
                for field, values in fields.items():
                    writer.writerow(dict(candidate_series=label, candidate_job=jobs[step], reference_job="772", step=step,
                                         time=time, field=field, origin=origin, **values))
    return metrics, provenance


def check_reference_summary(runs, inputs, source):
    results = {}
    if "772" in runs:
        ref = runs["772"]["rows"]
        if len(ref) != 80:
            raise ValueError("The native reference trajectory requires 80 accepted endpoints")
        baseline = ARCHIVE / "baseline-772-raw-outputs.sha256"
        manifest = manifest_entries(baseline)
        prefix = "07-fsi/ale/03-pipe_3D/32-procs/"
        sv_dir = Path(source["sv_output"])
        count = 0
        for name, expected in manifest.items():
            if not name.startswith(prefix):
                continue
            rel = name[len(prefix):]
            key = (str(sv_dir / rel)).replace("\\", "/")
            if key in inputs:
                if inputs[key]["sha256"] != expected:
                    raise ValueError(f"772 native hash changed: {rel}")
                count += 1
        if count != 83:
            raise ValueError(f"Expected 83 svFSI hashes for 80 VTU, solver history and two boundary logs, found {count}")
        results["772_native_manifest_entries_matched"] = count
        previous = read_json((HERE.parent / "section-pressure-772.json").read_bytes())
        for section in previous["sections"]:
            z = str(round(section["Z"]))
            native = {row["step"]: row["sections"][z]["area_mean"] for row in ref}
            pairs = [(p, native[round(t / source["dt"])]) for t, p in zip(previous["time"], section["mean_pressure"])]
            old, new = np.asarray(pairs).T
            np.testing.assert_allclose(old, new, rtol=1e-10, atol=1e-9)
        results["772_independent_section_max_abs_difference"] = max(
            abs(section["crosscheck_difference"]) for row in ref for section in row["sections"].values())
    if "827" in runs:
        prefix = runs["827"]["spec"]["segments"][0]["path"]
        results["827_native_manifest_entries_matched"] = match_native_manifest(
            inputs, prefix, FINAL_827 / "startup-full80-raw.sha256")
    return results


def physical_summary(runs, source):
    """Summarize sampled pressure timing and the exact endpoint mesh-sweep check."""
    result = {}
    for label, run in runs.items():
        rows = run["rows"]
        volumes = [r["volumes"]["lumen"]["current"] for r in rows]
        previous_volume = source["domains"]["lumen"]["measure"] if rows[0]["step"] == 1 else None
        sweep_defects, continuity_defects = [], []
        for row, volume in zip(rows, volumes):
            surfaces = [f for name, f in row["faces"].items() if name.startswith("lumen_")]
            if previous_volume is not None and all("interval_mesh_sweep" in f for f in surfaces):
                change = volume - previous_volume
                sweep_defects.append(abs(change - sum(f["interval_mesh_sweep"] for f in surfaces)))
                continuity_defects.append(abs(change + sum(f["interval_relative_fluid_volume"] for f in surfaces)))
            previous_volume = volume
        timing = {}
        for z in SECTIONS:
            value = lambda row: row["sections"][str(z)]["area_mean"]
            peak = max(rows, key=value)
            first_above = {}
            for threshold in (100, 1000):
                crossing = next((row for row in rows if value(row) >= threshold), None)
                first_above[str(threshold)] = {"step": crossing["step"], "time": crossing["time"]} if crossing else None
            timing[str(z)] = dict(sampled_peak=value(peak), peak_step=peak["step"], peak_time=peak["time"],
                                  first_sample_at_or_above=first_above)
        result[label] = dict(steps=[rows[0]["step"], rows[-1]["step"]],
                             maximum_mesh_sweep_defect=max(sweep_defects, default=None),
                             maximum_reconstructed_continuity_defect=max(continuity_defects, default=None),
                             reference_section_pressure_timing=timing)
    return result


def settings():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#b4bdc5", "axes.titleweight": "bold",
                         "grid.alpha": 0.24, "axes.facecolor": "#fcfdfe", "figure.facecolor": "white",
                         "savefig.dpi": 175, "axes.axisbelow": True})


def style(label):
    return REF_STYLES.get(label, (f"{label} candidate", "#426249", "-.", 1.8))


def timed_line(ax, label, time, values):
    title, color, ls, width = style(label)
    ax.plot(time, values, color=color, ls=ls, lw=width,
            marker="o" if len(time) == 1 else None, markersize=5, zorder=5 if len(time) == 1 else 2, label=title)


def set_heading(fig, axis, title):
    height = fig.get_figheight()
    fig.get_layout_engine().set(rect=(0, 0, 1, 1 - 0.60 / height))
    handles, names = axis.get_legend_handles_labels()
    fig.legend(handles, names, loc="upper center", bbox_to_anchor=(0.5, 1 - 0.30 / height),
               ncols=min(5, len(names)), frameon=False)
    fig.suptitle(title, x=0.04, y=1 - 0.05 / height, ha="left", fontsize=15, fontweight="bold")


def native_time_axis(axes, end):
    ticks = np.linspace(0, end, 5)
    for ax in axes:
        ax.set_xlim(0, end)
        ax.set_xticks(ticks, [f"{t:.7g}" for t in ticks])
        ax.set_xlabel("Time (native units)")


def history_figure(out, runs, panels, name, title, columns, end):
    rows = (len(panels) + columns - 1) // columns
    fig, axes = plt.subplots(rows, columns, figsize=(4.2 * columns, 2.55 * rows + 0.85),
                             layout="constrained", sharex=True, squeeze=False)
    for ax, (heading, unit, values) in zip(axes.flat, panels):
        for label, run in runs.items():
            records = run["rows"]
            timed_line(ax, label, [r["time"] for r in records], [values(r) for r in records])
        ax.set_title(heading, loc="left", fontsize=11)
        ax.set_ylabel(unit)
        ax.grid()
    native_time_axis(axes[-1, :], end)
    set_heading(fig, axes[0, 0], title)
    fig.savefig(out / name)
    plt.close(fig)


def figures(out, runs, source, metrics, mesh, pressure):
    settings()
    end = 80 * source["dt"]
    history_figure(out, runs, [(f"Z = {z}", "Native pressure", lambda row, z=z: row["sections"][str(z)]["area_mean"])
                               for z in SECTIONS], "pressure-history.png", "Pipe_3D · Pressure on three reference sections", 3, end)
    original_volume = source["domains"]["lumen"]["measure"]
    history_figure(out, runs, [
        ("Inlet, inward positive", "Native volume / time", lambda r: -r["faces"]["lumen_inlet"]["outward_velocity_flux"]),
        ("Outlet, outward positive", "Native volume / time", lambda r: r["faces"]["lumen_outlet"]["outward_velocity_flux"]),
        ("Lumen-side interface, outward", "Native volume / time", lambda r: r["faces"]["lumen_wall"]["outward_velocity_flux"]),
        ("Lumen volume change", "Native volume", lambda r: r["volumes"]["lumen"]["current"] - original_volume),
        ("Solid maximum displacement", "Native length", lambda r: r["wall_displacement_max"]),
        ("Interface maximum displacement", "Native length", lambda r: r["interface"]["wall_displacement_max"]),
    ], "flow-volume-motion.png", "Pipe_3D · Reconstructed flow and deformation", 3, end)
    history_figure(out, runs, [(heading, "Native pressure", lambda row, name=name: row["faces"][name]["current_area_pressure_mean"])
                               for heading, name in (("Inlet cap", "lumen_inlet"), ("Outlet cap", "lumen_outlet"),
                                                     ("Lumen-side interface", "lumen_wall"))],
                   "surface-pressure.png", "Pipe_3D · Pressure on current surfaces", 3, end)
    if "772" in runs:
        reference = {row["step"]: row for row in runs["772"]["rows"]}
        comparisons = {label: run for label, run in runs.items() if label != "772"}
        history_figure(out, comparisons, [
            (f"Z = {z}", "Native pressure", lambda row, z=z: row["sections"][str(z)]["area_mean"]
             - reference[row["step"]]["sections"][str(z)]["area_mean"])
            for z in SECTIONS
        ], "pressure-difference-history.png", "Pipe_3D · Section pressure difference from svFSI 772", 3, end)
        startup = {label: dict(run, rows=[row for row in run["rows"] if row["step"] <= 4])
                   for label, run in runs.items()}
        history_figure(out, startup, [
            (f"Z = {z}", "Native pressure", lambda row, z=z: row["sections"][str(z)]["area_mean"])
            for z in SECTIONS
        ], "pressure-startup.png", "Pipe_3D · Section pressure over the first four steps", 3, 4 * source["dt"])
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.1), layout="constrained", sharex=True)
    for (key, title), ax in zip(FIELDS.items(), axes.flat):
        for label, times in metrics.items():
            if times:
                timed_line(ax, label, [v[0] for v in times.values()],
                           [100 * v[2][key]["relative_l2"] if v[2][key]["relative_l2"] else np.nan for v in times.values()])
        ax.set_yscale("log")
        ax.set_title(title, loc="left", fontsize=11)
        ax.set_ylabel("Relative L2 (%)")
        ax.grid(which="major")
    native_time_axis(axes[-1, :], end)
    set_heading(fig, axes[0, 0], "Six consistent-mass errors against svFSI 772")
    fig.savefig(out / "six-field-relative-errors.png")
    plt.close(fig)
    if "772" in pressure:
        pressure = {label: pressure[label] for label in runs if label in pressure}
        for step in sorted({int(name[1:4]) for name in pressure["772"]}):
            spatial_figure(out, pressure, mesh, step, source["dt"], difference=False)
            spatial_figure(out, pressure, mesh, step, source["dt"], difference=True)
            candidates = {label: p for label, p in pressure.items() if label not in ("796", "827", "845")}
            spatial_figure(out, candidates, mesh, step, source["dt"], difference=True, candidate_only=True)


def spatial_figure(out, pressure, mesh, step, dt, difference, candidate_only=False):
    key = f"p{step:03d}_z"
    labels = [label for label, values in pressure.items() if key + "1" in values and (not difference or label != "772")]
    if not labels:
        return
    cols, rows = 3, len(labels)
    fig, axes = plt.subplots(rows, cols, figsize=(8.05, 1.72 * rows + 1.05), squeeze=False, layout="constrained")
    for j, z in enumerate(SECTIONS):
        xy = mesh[f"xy_z{z}"]
        tri = Triangulation(*xy.T, triangles=mesh[f"triangles_z{z}"])
        reference = pressure["772"][key + str(z)]
        values = [pressure[label][key + str(z)] - reference if difference else pressure[label][key + str(z)]
                  for label in labels]
        if difference:
            magnitude = max(max(abs(p)) for p in values)
            norm = TwoSlopeNorm(0, vmin=-magnitude, vmax=magnitude) if magnitude else Normalize(-1, 1)
            cmap = "RdBu_r"
        else:
            norm = Normalize(vmin=min(p.min() for p in values), vmax=max(p.max() for p in values))
            cmap = "viridis"
        for i, (label, p) in enumerate(zip(labels, values)):
            ax = axes[i, j]
            im = ax.tripcolor(tri, p, shading="gouraud", cmap=cmap, norm=norm, rasterized=True)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.spines[:].set_visible(False)
            if i == 0:
                ax.set_title(f"Z = {z}")
            if j == 0:
                ax.set_ylabel(style(label)[0], fontsize=9)
        bar = fig.colorbar(im, ax=axes[:, j], orientation="horizontal", shrink=.74, pad=.02)
        bar.locator = matplotlib.ticker.MaxNLocator(nbins=4)
        formatter = matplotlib.ticker.ScalarFormatter(useMathText=True)
        formatter.set_powerlimits((-2, 4))
        bar.formatter = formatter
        bar.update_ticks()
        bar.set_label("Native pressure", fontsize=9)
    caption = "Pressure difference from 772" if difference else "Pressure"
    fig.suptitle(f"{caption} · Step {step} · t = {step*dt:g} (native time)", fontsize=12,
                 x=0.04, ha="left", fontweight="bold")
    prefix = "candidate-delta" if candidate_only else "delta" if difference else "map"
    file = f"pressure-{prefix}-step{step:03d}.png"
    fig.savefig(out / file)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundles", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, default=HERE / "results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    source, runs, receipt, geometry, pressure, fingerprints = load_bundles(args.bundles)
    ordered = {label: runs[label] for label in ("772", "796", "827", "845") if label in runs}
    ordered.update({label: run for label, run in runs.items() if label not in ordered})
    if "candidate" in ordered:
        steps = [row["step"] for row in ordered["candidate"]["rows"]]
        if steps != list(range(1, max(steps) + 1)):
            raise ValueError(f"Candidate packet chain has missing steps: {steps}")
    metrics, archived = export_metrics(ordered, args.output)
    checks = check_reference_summary(ordered, fingerprints, source)
    dump(args.output / "observables.json", dict(**source, runs=ordered))
    dump(args.output / "physical-summary.json", physical_summary(ordered, source))
    dump(args.output / "provenance.json", dict(bundles=receipt, historical_norms=archived, checks=checks,
                                               native_inputs_count=len(fingerprints)))
    figures(args.output, ordered, source, metrics, geometry, pressure)
    print(json.dumps({"runs": {label: len(run["rows"]) for label, run in ordered.items()},
                      "pairs": {label: len(rows) for label, rows in metrics.items()},
                      "checks": checks}, ensure_ascii=False))


if __name__ == "__main__":
    main()
