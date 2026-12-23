"""Summarise the Dryad calibration runs for Fig. S5 and Table S6.

Usage: python3 summarise_calibration.py /path/to/calibration_sensitivity [output_dir]

fig_s5.csv reports clock probabilities and target ages relative to the true age.
table_s6.csv reports root ages and substitution rates scaled by 100.
"""
import argparse
import csv
import math
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np


CLOCKS = ("Strict", "UCLN", "ACLN")
SETTINGS = ("reference", "mild", "strong", "omit")
COLUMNS = (
    "Sample", "mrca.date-backward(CalibrationTarget)", "psi.height", "clockRate",
    "D.hierSVS.pStrict", "D.hierSVS.pRelaxUC", "D.hierSVS.pRelaxAC",
)
ESTIMATES = ("bma_mean", "bma_low", "bma_high", "map_mean", "map_low", "map_high")


def true_target_age(dataset):
    """The reference lognormal median is the simulated target age (Note 6)."""
    xml = dataset / "reference" / f"{dataset.name}__reference__chain1.xml"
    log_age = ET.parse(xml).findtext(".//parameter[@id='targetCalibrationDensity.M']")
    return math.exp(float(log_age))


def read_chain(path, last_sample):
    with path.open() as f:
        header = f.readline().rstrip().split("\t")
        data = np.loadtxt(f, delimiter="\t", usecols=[header.index(c) for c in COLUMNS])
    if not np.array_equal(data[:, 0], np.arange(0, last_sample + 1, 1000)):
        raise ValueError(f"Unexpected sample sequence in {path}")
    draws = data[data[:, 0] > 1_000_000, 1:]
    weights = draws[:, 3:]
    totals = weights.sum(axis=1)
    if not np.isfinite(draws).all() or (weights < 0).any() or (abs(totals - 1) > 2e-6).any():
        raise ValueError(f"Invalid draws or clock probabilities in {path}")
    weights /= totals[:, None]
    return draws


def summary(values, weights):
    """Posterior mean and shortest interval containing 95% of the mass."""
    keep = weights > 0
    x, w = values[keep], weights[keep]
    order = np.argsort(x, kind="stable")
    x, first = np.unique(x[order], return_index=True)
    w = np.add.reduceat(w[order], first)
    w /= w.sum()
    mean = np.dot(w, x)

    cdf = np.r_[0.0, np.cumsum(w)]
    cdf[-1] = 1.0
    left = np.flatnonzero(cdf[:-1] <= 0.05 + 1e-12)
    right = np.searchsorted(cdf, np.minimum(cdf[left] + 0.95, 1.0)) - 1
    best = np.argmin(x[right] - x[left])
    return mean, x[left[best]], x[right[best]]


def estimates(values, map_weights, scale=1.0):
    bma = summary(values, np.ones_like(values))
    conditional = summary(values, map_weights)
    return [v * scale for v in (*bma, *conditional)]


def summarise(root, out):
    figure = []
    table = {"root_age": [], "rate_x100": []}
    for clock in CLOCKS:
        dataset = root / ("strict_001" if clock == "Strict" else f"{clock}_001")
        true_age = true_target_age(dataset)
        last_sample = 150_000_000 if clock == "UCLN" else 20_000_000
        for setting in SETTINGS:
            prefix = f"{dataset.name}__{setting}__chain"
            paths = [dataset / setting / f"{prefix}{i}.log" for i in range(1, 5)]
            draws = np.vstack([read_chain(path, last_sample) for path in paths])
            target_age, root_age, rate = draws[:, :3].T
            responsibilities = draws[:, 3:]
            probabilities = responsibilities.mean(axis=0)
            model = np.argmax(probabilities)
            weights = responsibilities[:, model]
            ratios = estimates(target_age, weights, 1 / true_age)
            figure.append([clock, setting, *probabilities, CLOCKS[model], *ratios])
            if clock == "UCLN":
                for name, values, scale in (("root_age", root_age, 1), ("rate_x100", rate, 100)):
                    row = estimates(values, weights, scale)
                    table[name].append([name, setting, CLOCKS[model], *row])

    out.mkdir(parents=True, exist_ok=True)
    with (out / "fig_s5.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["generating_clock", "calibration", "p_strict", "p_ucln", "p_acln",
                         "map_clock", *ESTIMATES])
        writer.writerows(figure)
    with (out / "table_s6.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["parameter", "calibration", "map_clock", *ESTIMATES])
        for rows in table.values():
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("calibration_sensitivity", type=Path)
    parser.add_argument("output_dir", type=Path, nargs="?", default=Path.cwd())
    args = parser.parse_args()
    summarise(args.calibration_sensitivity, args.output_dir)
