"""Minimal helpers for BEAST 2 trace logs (no dependencies beyond numpy)."""
import io
import re
import zipfile

import numpy as np

BURNIN = 0.10  # fraction of each run discarded as burn-in

_SKIP = re.compile(r"(rates?|r|branchRates?|uRates|acRates|rawRates?)[.\[]")


class Trace:
    def __init__(self, columns, values):
        self.columns, self.values = columns, values

    def __len__(self):
        return len(self.values)

    def col(self, pattern):
        """Return the single column whose name matches the regular expression."""
        hits = [i for i, c in enumerate(self.columns) if re.search(pattern, c)]
        if len(hits) != 1:
            raise KeyError(f"{pattern!r} matched {[self.columns[i] for i in hits]}")
        return self.values[:, hits[0]]


def read_trace(lines, burnin=BURNIN):
    """Parse a tab-separated BEAST log, dropping per-branch rate columns."""
    columns, keep, rows = None, None, []
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if columns is None:
            keep = [i for i, c in enumerate(fields) if c and not _SKIP.match(c)]
            columns = [fields[i] for i in keep]
            continue
        try:
            rows.append([float(fields[i]) for i in keep])
        except (ValueError, IndexError):
            continue  # truncated final line
    values = np.array(rows)
    return Trace(columns, values[int(len(values) * burnin):])


def read_trace_file(path, burnin=BURNIN):
    with open(path) as fh:
        return read_trace(fh, burnin)


def read_traces_from_zip(path, burnin=BURNIN):
    """Yield (member name, Trace) for every .log file in a zip archive."""
    with zipfile.ZipFile(path) as z:
        for name in sorted(z.namelist()):
            if name.endswith(".log") and "__MACOSX" not in name:
                with z.open(name) as fh:
                    yield name, read_trace(io.TextIOWrapper(fh), burnin)


def hpd(x, weights=None, mass=0.95):
    """Shortest interval containing `mass` of the (optionally weighted) sample."""
    x = np.asarray(x, float)
    order = np.argsort(x)
    x = x[order]
    w = np.ones(len(x)) if weights is None else np.asarray(weights, float)[order]
    upper = np.cumsum(w) / w.sum()
    lower = np.concatenate([[0.0], upper[:-1]])
    best, j = (np.inf, x[0], x[-1]), 0
    for i in range(len(x)):
        while j < len(x) - 1 and upper[j] - lower[i] < mass:
            j += 1
        if upper[j] - lower[i] >= mass and x[j] - x[i] < best[0]:
            best = (x[j] - x[i], x[i], x[j])
    return best[1], best[2]


def weighted_median(x, weights):
    x = np.asarray(x, float)
    order = np.argsort(x)
    cum = np.cumsum(np.asarray(weights, float)[order])
    return x[order][np.searchsorted(cum, 0.5 * cum[-1])]
