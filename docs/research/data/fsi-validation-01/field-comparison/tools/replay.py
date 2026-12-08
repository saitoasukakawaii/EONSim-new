"""Regenerate the comparison plots using only the compact offline inputs."""

import argparse
import csv
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from report import figures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=Path("replayed-figures"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with ZipFile(args.archive) as bundle:
        fail = bundle.testzip()
        if fail:
            raise ValueError(f"ZIP CRC check failed: {fail}")
        source = json.loads(bundle.read("observables.json"))
        runs = source.pop("runs")
        metrics = {}
        for r in csv.DictReader(io.StringIO(bundle.read("six-field-errors.csv").decode("utf-8"))):
            first = metrics.setdefault(r["candidate_series"], {})
            _, _, fields = first.setdefault(int(r["step"]), (float(r["time"]), r["origin"], {}))
            fields[r["field"]] = {"relative_l2": float(r["relative_l2"]) if r["relative_l2"] else None}
        pressure = {}
        for name in bundle.namelist():
            if not (name.startswith("section-") and name.endswith(".npz")):
                continue
            with np.load(io.BytesIO(bundle.read(name)), allow_pickle=False) as items:
                pressure[name[8:-4]] = {key: items[key] for key in items.files}
    geometry = pressure.pop("mesh")
    figures(args.output, runs, source, metrics, geometry, pressure)


if __name__ == "__main__":
    main()
