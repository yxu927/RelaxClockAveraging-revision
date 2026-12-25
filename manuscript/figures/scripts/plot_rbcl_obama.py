import argparse
import csv
import math
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.ticker as mticker
import numpy as np
from matplotlib import rc_context, rcParams, rcdefaults
from matplotlib.figure import Figure


HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "rbcL_OBAMA.tsv"
X_CLOCK = "UCLN"
Y_CLOCK = "ACLN"
QUANTITY = "branch-rate multiplier"


def load_branches():
    with DATA.open(encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    rows.sort(key=lambda r: (r["branch_type"], -float(r["posterior_frequency"]), r["clade_key"]))
    if len(rows) != 52 or len({r["clade_key"] for r in rows}) != 52:
        raise ValueError("Expected 52 distinct retained branches.")
    x = np.array([float(r["ucln_mean_multiplier"]) for r in rows])
    y = np.array([float(r["acln_mean_multiplier"]) for r in rows])
    frequency = np.array([float(r["posterior_frequency"]) for r in rows])
    if not np.all(np.isfinite([x, y])) or min(x.min(), y.min()) <= 0:
        raise ValueError("Branch-rate multipliers must be finite and positive.")
    if not np.all((frequency >= 0.5) & (frequency <= 1)):
        raise ValueError("Expected posterior branch frequencies between 0.5 and 1.")
    return x, y, frequency


@rc_context()
def plot(output):
    rcdefaults()
    rcParams["text.kerning_factor"] = 6
    x, y, frequency = load_branches()
    log2_ratio = np.log2(y / x)

    lo = min(x.min(), y.min())
    hi = max(x.max(), y.max())
    pad = math.exp(0.06 * (math.log(hi) - math.log(lo)))
    lo_plot = lo / pad
    hi_plot = hi * pad

    max_abs = max(abs(log2_ratio.min()), abs(log2_ratio.max()))
    if max_abs == 0:
        max_abs = 0.01
    norm = mcolors.TwoSlopeNorm(vmin=-max_abs, vcenter=0.0, vmax=max_abs)

    fig = Figure(figsize=(5.3, 5.0))
    ax = fig.subplots()
    sizes = 18 + 55 * frequency

    sc = ax.scatter(
        x, y,
        s=sizes,
        c=log2_ratio,
        cmap="coolwarm",
        norm=norm,
        alpha=0.88,
        edgecolors="black",
        linewidths=0.35,
    )

    ax.plot([lo_plot, hi_plot], [lo_plot, hi_plot], "--", linewidth=1.1, color="0.35")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo_plot, hi_plot)
    ax.set_ylim(lo_plot, hi_plot)
    ax.set_aspect("equal", adjustable="box")

    ticks = [0.25, 0.5, 1.0, 2.0, 4.0]
    ax.set_xticks([t for t in ticks if lo_plot <= t <= hi_plot])
    ax.set_yticks([t for t in ticks if lo_plot <= t <= hi_plot])
    ax.xaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    # Newer Matplotlib labels minor log ticks on short axes; keep them unlabelled.
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.yaxis.set_minor_formatter(mticker.NullFormatter())

    ax.set_xlabel(f"{X_CLOCK}-conditioned mean\n{QUANTITY}")
    ax.set_ylabel(f"{Y_CLOCK}-conditioned mean", labelpad=15.190625,
                  y=0.5 - 0.00875 / 230.9296)
    ax.annotate(QUANTITY, (0, 0.5), xycoords="axes fraction",
                xytext=(-35.34375, 0), textcoords="offset points",
                rotation=90, ha="center", va="baseline", rotation_mode="anchor")

    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label(rf"$\log_2$({Y_CLOCK} / {X_CLOCK})", y=0.5 - 0.025879 / 315.88)

    ax.grid(True, which="major", alpha=0.25)
    ax.grid(True, which="minor", alpha=0.10)

    width, height = fig.get_size_inches() * 72
    fig.subplots_adjust(left=65.819 / width, right=354.481 / width,
                        bottom=33.32 / height, top=1 - 10.8 / height)
    fig.savefig(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Reproduce rbcL OBAMA Figure 2 with Matplotlib 3.10.9."
    )
    parser.add_argument(
        "output", nargs="?", type=Path,
        default=HERE.parent / "rbcL_OBAMA_UC_vs_AC_branch_rates.pdf",
        help="Output path (default: the manuscript figures directory).",
    )
    plot(parser.parse_args().output)
