"""Shared figure style."""
import matplotlib

matplotlib.use("pdf")
import matplotlib.pyplot as plt

INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
BLUE, ORANGE, AQUA, YELLOW, RED = "#257de0", "#f47230", "#00b894", "#f2a600", "#ec4647"

plt.rcParams.update({
    "pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 9,
    "text.color": INK, "axes.labelcolor": INK2, "axes.edgecolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False,
})
