"""Draw figures/nsandmixture.pdf from the DENV-4 summary CSVs in data/."""
import csv
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from style import AQUA, BLUE, GRID, INK, INK2, ORANGE, YELLOW, plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = Path(__file__).parent
CLOCKS = [("strict", "Strict"), ("ucln", "UCLN"), ("acln", "ACLN")]
NS = [((30, 5000), "NS 30 / 5,000", BLUE), ((1600, 20000), "NS 1,600 / 20,000", ORANGE),
      ((1600, 50000), "NS 1,600 / 50,000", AQUA)]
MIX = ("Mixture", YELLOW)


def rows(name):
    with open(HERE / "data" / name) as fh:
        return list(csv.DictReader(fh))


ns, mix = rows("denv4_nested_sampling.csv"), rows("denv4_mixture_runs.csv")
rng = np.random.default_rng(1)  # fixed jitter


def values(prefix, clock, setting=None):
    if setting is None:
        return np.array([float(r[f"{prefix}_{clock}"]) for r in mix])
    return np.array([float(r[f"{prefix}_{clock}"]) for r in ns
                     if (int(r["particles"]), int(r["subchain_length"])) == setting])


def draw(ax, x, v, colour, width):
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    iqr = q3 - q1
    lo, hi = v[v >= q1 - 1.5 * iqr].min(), v[v <= q3 + 1.5 * iqr].max()
    ax.add_patch(plt.Rectangle((x - width / 2, q1), width, q3 - q1, fc=colour, alpha=0.22, ec="none"))
    ax.add_patch(plt.Rectangle((x - width / 2, q1), width, q3 - q1, fc="none", ec=colour, lw=1))
    ax.plot([x - width / 2, x + width / 2], [med, med], color=colour, lw=2, solid_capstyle="butt")
    for a, b in ((lo, q1), (q3, hi)):
        ax.plot([x, x], [a, b], color=colour, lw=1)
    ax.scatter(x + rng.uniform(-0.3, 0.3, len(v)) * width, v, s=7, color=colour, alpha=0.7, lw=0, zorder=3)
    m, sd = v.mean(), v.std(ddof=1)
    ax.errorbar(x, m, yerr=sd, fmt="D", ms=4.5, color=INK, mfc="white", mew=1, elinewidth=1,
                capsize=2, zorder=4)


def panel(ax, prefix, series, ylabel):
    n, width = len(series), 0.8 / len(series) * 0.62
    for g, (clock, _) in enumerate(CLOCKS):
        for k, (setting, _, colour) in enumerate(series):
            draw(ax, g + (k - (n - 1) / 2) * 0.8 / n, values(prefix, clock, setting), colour, width)
    ax.set_xticks(range(len(CLOCKS)), [c[1] for c in CLOCKS], fontsize=10, color=INK)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, len(CLOCKS) - 0.4)
    ax.set_ylabel(ylabel)
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def legend(ax, series, **kw):
    handles = [Patch(fc=c, alpha=0.5, ec=c, label=l) for _, l, c in series]
    handles.append(Line2D([], [], marker="D", ms=4.5, color=INK, mfc="white", lw=1, label="Mean ± SD"))
    ax.legend(handles=handles, fontsize=8, **kw)


fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 8.0))
series_a = NS + [(None, MIX[0], MIX[1])]
panel(a, "p", series_a, "Posterior model probability")
a.axhline(1 / 3, color=INK2, lw=0.8, ls="--", zorder=1)
a.text(len(CLOCKS) - 0.42, 1 / 3 + 0.012, "equal prior, 1/3", ha="right", va="bottom", fontsize=8, color=INK2)
a.set_ylim(-0.03, 1.03)
legend(a, series_a, loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=5, columnspacing=1.2, handlelength=1.6)
panel(b, "logz", NS, "NS log marginal likelihood estimate")
for ax, tag in ((a, "A"), (b, "B")):
    ax.text(-0.11, 1.0, tag, transform=ax.transAxes, fontsize=14, fontweight="bold", va="bottom")
fig.tight_layout(h_pad=2.0)
fig.savefig(HERE.parent / "nsandmixture.pdf")
print("wrote", HERE.parent / "nsandmixture.pdf")
