"""Rebuild the exploratory camera-feature archive from the committed optical kernels."""
import argparse
from pathlib import Path

import numpy as np

from polscatter.data import read_config, read_rows
from polscatter.shape_observations import channel_names, observations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("survey", type=Path)
    parser.add_argument("--out", type=Path, help="Default: SURVEY/referenced.npz")
    args = parser.parse_args()
    source = args.survey
    target = args.out or source / "referenced.npz"
    if target.exists():
        parser.error(f"Choose a new output path: {target}")
    cfg = read_config(source / "design.json")["shapes"]
    cases = read_config(source / "cases.json")
    samples = read_rows(source / "samples.csv")
    columns = cfg["column_per_um2"]
    camera = cfg["camera_design"]
    repeats = camera["noise_replicates"] + 1
    channels = channel_names(cfg["ring_edges_water_deg"])
    with np.load(source / "mueller.npz", allow_pickle=False) as optics:
        nm, kernels = optics["kernel_nm"], optics["kernels_um2"]
    if len(cases) != len(kernels) or len(samples) != len(cases) * len(columns) * repeats:
        raise ValueError("Geometry and sample metadata do not match the optical kernels.")
    panel = np.empty((len(samples), len(nm), len(channels)))
    row = 0
    for i, (case, kernel) in enumerate(zip(cases, kernels)):
        for j, column in enumerate(columns):
            for replicate in range(repeats):
                sample = samples[row]
                if (any(sample[k] != case[k] for k in ("parent", "template", "label", "shape"))
                        or int(sample["replicate"]) != replicate or float(sample["column"]) != column):
                    raise ValueError(f"Sample metadata are out of order at row {row}.")
                rng = np.random.default_rng([cfg["seed"], i, j, replicate]) if replicate else None
                panel[row] = observations(kernel, column, camera, rng)
                row += 1
    with target.open("xb") as stream:
        np.savez_compressed(stream, X=panel, nm=nm, channels=channels, sample=np.arange(len(samples)),
                            parent=[s["parent"] for s in samples], label=[s["label"] for s in samples],
                            schema="shape-reference-v1")
    print(target)


if __name__ == "__main__":
    main()
