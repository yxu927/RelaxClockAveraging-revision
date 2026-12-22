"""Draw figures/H3N2.pdf from data/h3n2_summary.csv and data/h3n2_reference.csv."""
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).parent))
from style import BLUE, GRID, INK, RED, plt
from matplotlib.lines import Line2D

HERE = Path(__file__).parent
LABEL = {"strict": "strict clock", "ucln": "UCLN", "acln": "ACLN"}


def rows(name):
    with open(HERE / "data" / name) as fh:
        return list(csv.DictReader(fh))


def interval(ax, y, r, scale, colour, marker):
    lo, mid, hi = (float(r[k]) * scale for k in ("hpd95_lower", "median", "hpd95_upper"))
    ax.plot([lo, hi], [y, y], color=colour, lw=2, solid_capstyle="butt")
    for x in (lo, hi):
        ax.plot([x, x], [y - 0.16, y + 0.16], color=colour, lw=2)
    ax.plot(mid, y, marker=marker, ms=8, color=colour, mec="white", mew=1.2, zorder=3)


def panel(ax, entries, scale, xlabel):
    for y, (label, r, colour, marker) in enumerate(entries):
        interval(ax, y, r, scale, colour, marker)
    ax.set_yticks(range(len(entries)), [e[0] for e in entries])
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.set_ylim(len(entries) - 0.5, -0.5)
    ax.set_xlabel(xlabel)
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)


study, ref = rows("h3n2_summary.csv"), {r["quantity"]: r for r in rows("h3n2_reference.csv")}
by = {(r["quantity"], r["condition"]): r for r in study}

fig, (top, bottom) = plt.subplots(2, 1, figsize=(7.2, 3.9), height_ratios=[4, 2])
panel(top,
      [("Vaughan et al. (2014), n = 980", ref["rate"], BLUE, "s")]
      + [(f"This study, {LABEL[c]}", by[("rate", c)], RED, "o") for c in ("strict", "ucln", "acln")],
      1e3, r"Overall substitution rate ($\times10^{-3}$ substitutions site$^{-1}$ year$^{-1}$)")
panel(bottom,
      [("Vaughan et al. (2014), n = 980", ref["root_age"], BLUE, "s"),
       ("This study, model-averaged", by[("root_age", "model_averaged")], RED, "o")],
      1.0, "Root age (years before 2006.175)")
fig.legend(handles=[
    Line2D([], [], color=BLUE, marker="s", ms=7, lw=2, label="Published analysis, 980 sequences"),
    Line2D([], [], color=RED, marker="o", ms=7, lw=2, label="This study, 245 sequences"),
    Line2D([], [], color="none", label="Median and 95% HPD interval"),
], loc="lower center", ncol=3, fontsize=8, handlelength=2.4, columnspacing=1.6)
fig.tight_layout(rect=(0, 0.06, 1, 1), h_pad=1.6)
fig.savefig(HERE.parent / "H3N2.pdf")
print("wrote", HERE.parent / "H3N2.pdf")
