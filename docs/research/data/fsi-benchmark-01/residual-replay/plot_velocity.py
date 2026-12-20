"""Plot the validated 772/827 spatial receipt without rereading solver output."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = json.loads(args.receipt.read_text(encoding="utf-8"))
    rows = report["rows"]
    steps = np.array([r["step"] for r in rows])
    if not report["full_official_window"] or not np.array_equal(steps, np.arange(1, 81)):
        raise ValueError("expected all 80 common endpoints")
    if report["closure"]["status"] != "PASS":
        raise ValueError("missing spatial integration closure")
    share = "fraction_of_global_squared_l2_error"
    regional = 100 * np.array([[group[share] for group in row["region"]] for row in rows])
    axial = 100 * np.array([[group[share] for group in row["axial_bin"]] for row in rows])
    for table in (regional, axial):
        np.testing.assert_allclose(table.sum(axis=1), 100, atol=1e-8, rtol=0)
    colors = {"inlet": "#216da6", "interface": "#e69643", "outlet": "#9b539a", "interior": "#5fa492"}
    fig, axes = plt.subplots(3, 1, figsize=(9, 8.5), sharex=True, layout="constrained",
                             gridspec_kw={"height_ratios": [1, 1, 1.25]})
    ax, regions, length = axes
    ax2 = ax.twinx()
    rms, = ax.plot(steps, [r["full"]["rms"] for r in rows], color="#253a52", label="Absolute RMS")
    relative, = ax2.plot(steps, [100*r["full"]["relative_l2"] for r in rows],
                         color="#b64f32", linestyle="--", label="Relative L2")
    ax.set(ylabel="RMS (native velocity units)", title="Whole-lumen velocity error")
    ax2.set_ylabel("Relative L2 (%)")
    for axis in (ax, ax2):
        axis.set_ylim(bottom=0)
        axis.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.legend(handles=[rms, relative], loc="lower right", frameon=False)
    labels = report["region_order"]
    regions.stackplot(steps, regional.T, labels=[name.capitalize() for name in labels],
                      colors=[colors[name] for name in labels])
    regions.set(ylabel="Share (%)", ylim=(0, 100), title="Contribution to squared velocity error by region")
    regions.legend(loc="upper left", frameon=True, ncols=4, fontsize=9)
    img = length.pcolormesh(np.arange(.5, 81), report["axial_bin_edges"], axial.T, cmap="viridis",
                            shading="flat", vmin=0)
    length.set(xlabel="Common endpoint (one step = 0.0001 native time units)",
               ylabel="Axial position / pipe length", title="Contribution by axial bin (inlet at 0)")
    fig.colorbar(img, ax=length, label="Share (%)", pad=.015)
    length.set_xticks([1, 8, 20, 30, 40, 50, 60, 70, 80])
    ax.set_xlim(.5, 80.5)
    fig.suptitle("Official ALE pipe_3D  ·  svFSI 772 and EONSim 827", fontsize=15)
    fig.savefig(args.output, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
