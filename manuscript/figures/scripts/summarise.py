"""Summarise the DENV-4 and H3N2 analyses into the small CSV files in data/.

Usage:  python3 summarise.py /path/to/mixture_data/real

The input is the `real/` directory of https://github.com/yxu927/mixture_data.
The plotting scripts read only the CSV files written here, so the figures can
be rebuilt without the raw logs.
"""
import csv
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from mcmclog import BURNIN, hpd, read_traces_from_zip, weighted_median

OUT = Path(__file__).parent / "data"
CLOCKS = ("strict", "ucln", "acln")
RESP = {"strict": r"pStrict$", "ucln": r"pRelaxUC$", "acln": r"pRelaxAC$"}


def write(name, header, rows):
    with open(OUT / name, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print(f"wrote {name} ({len(rows)} rows)")


def denv4_mixture(real):
    rows = []
    for name, tr in read_traces_from_zip(real / "D4/mixture/mixture_log.zip"):
        run = int(re.search(r"(\d+)\.log$", name).group(1))
        rows.append([run, len(tr)] + [f"{tr.col(RESP[c]).mean():.6f}" for c in CLOCKS])
    rows.sort()
    write("denv4_mixture_runs.csv", ["run", "n_samples"] + [f"p_{c}" for c in CLOCKS], rows)


def read_xlsx_sheet(path, sheet_name):
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
    with zipfile.ZipFile(path) as z:
        strings = ["".join(t.text or "" for t in si.iter(ns + "t"))
                   for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheets = list(ET.fromstring(z.read("xl/workbook.xml")).iter(ns + "sheet"))
        index = [s.get("name") for s in sheets].index(sheet_name) + 1
        root = ET.fromstring(z.read(f"xl/worksheets/sheet{index}.xml"))
    table = []
    for row in root.iter(ns + "row"):
        cells = {}
        for c in row.iter(ns + "c"):
            v = c.find(ns + "v")
            if v is not None:
                col = re.match("[A-Z]+", c.get("r")).group(0)
                cells[col] = strings[int(v.text)] if c.get("t") == "s" else v.text
        table.append(cells)
    header = table[0]
    return [{header[k]: v for k, v in r.items() if k in header} for r in table[1:]]


def denv4_nested_sampling(real):
    rows = []
    for r in read_xlsx_sheet(real / "D4/NS/ns_clock.xlsx", "logZ_wide"):
        logz = np.array([float(r["marginal_likelihood_" + k]) for k in ("strict", "ucln", "auto")])
        p = np.exp(logz - logz.max())
        p /= p.sum()  # equal prior model probabilities
        rows.append([int(r["particles"]), int(r["subchain_length"]), int(r["run_idx"])]
                    + [f"{v:.4f}" for v in logz] + [f"{v:.6f}" for v in p])
    rows.sort()
    write("denv4_nested_sampling.csv",
          ["particles", "subchain_length", "run"] + [f"logz_{c}" for c in CLOCKS]
          + [f"p_{c}" for c in CLOCKS], rows)


def h3n2(real):
    (name, tr), = read_traces_from_zip(real / "H3N2/H3N2_245.log.zip")
    rate, age = tr.col(r"^clockRate$"), tr.col(r"^treeHeight")
    rows = []
    for c in CLOCKS:
        w = tr.col(RESP[c])
        lo, hi = hpd(rate, w)
        rows.append(["rate", c, f"{w.mean():.4f}", f"{weighted_median(rate, w):.6e}", f"{lo:.6e}", f"{hi:.6e}"])
    for quantity, x in (("rate", rate), ("root_age", age)):
        lo, hi = hpd(x)
        rows.append([quantity, "model_averaged", "", f"{np.median(x):.6e}", f"{lo:.6e}", f"{hi:.6e}"])
    write("h3n2_summary.csv",
          ["quantity", "condition", "posterior_model_probability", "median", "hpd95_lower", "hpd95_upper"], rows)


if __name__ == "__main__":
    real = Path(sys.argv[1])
    print(f"burn-in fraction: {BURNIN}")
    denv4_mixture(real)
    denv4_nested_sampling(real)
    h3n2(real)
