# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
"""Frequency-magnitude distributions of several cases on several geometries.

    python3 examples/nz_alpine/fmd_comparison.py out.png geometry1 sweep_dir1 [geometry2 sweep_dir2 ...]
        [--cases v0000,v0001,v0002] [--mmin 5]

One panel per geometry (underscores in its name stand for spaces), one line
per case: the cumulative rate of events of magnitude M and larger (all
events after a burn-in of 10 percent of each run, aftershocks included),
median over realizations, with the 5-95 percent range as a band; a
Gutenberg-Richter line with b = 1 through the median of the first case at
M 5.5 for reference. Case names are taken from the sweep spec next to the
sweep directory (<sweep_dir>.json, as written by run_on_geometry.sh); the
legend gives b (below width saturation) and the largest magnitude, median
over realizations.
"""
import glob
import json
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
warnings.filterwarnings("ignore")

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from stochseis import Catalog  # noqa: E402
from stochseis import analysis as an  # noqa: E402

COLORS = ["C0", "C2", "C3", "C1", "C4", "C5"]


def case_names(sweep_dir, vecs):
    spec = sweep_dir.rstrip("/") + ".json"
    names = {}
    if os.path.exists(spec):
        cn = json.load(open(spec)).get("case_names", [])
        names = {f"v{i:04d}": n for i, n in enumerate(cn)}
    return [names.get(v, v).replace("_", " ") for v in vecs]


def main():
    argv = sys.argv[1:]
    vecs, mmin, rest = ["v0000", "v0001", "v0002"], 5.0, []
    k = 0
    while k < len(argv):
        if argv[k] == "--cases":
            vecs = argv[k + 1].split(",")
            k += 2
        elif argv[k] == "--mmin":
            mmin = float(argv[k + 1])
            k += 2
        else:
            rest.append(argv[k])
            k += 1
    out, pairs = rest[0], list(zip(rest[1::2], rest[2::2]))
    mag = np.arange(mmin, 8.71, 0.05)
    fig, axs = plt.subplots(1, len(pairs), figsize=(6.2 * len(pairs), 5.2), squeeze=False, sharey=True)
    for j, (geo, d) in enumerate(pairs):
        ax = axs[0, j]
        names = case_names(d, vecs)
        ref = None
        for i, (v, name) in enumerate(zip(vecs, names)):
            files = sorted(glob.glob(os.path.join(d, f"cat_{v}_s*.npz")))
            if not files:
                continue
            curves, bs, mx = [], [], []
            for p in files:
                cat = Catalog.load(p)
                t0 = 0.1 * cat.duration
                m = cat.events["mag"][cat.events["t"] >= t0]
                curves.append(np.array([np.sum(m >= x) for x in mag]) / (cat.duration - t0))
                bs.append(an.b_value_regimes(cat).get("b_fault_below_sat", np.nan))
                mx.append(m.max())
            C = np.array(curves)
            med = np.median(C, 0)
            lo, hi = np.percentile(C, 5, 0), np.percentile(C, 95, 0)
            c = COLORS[i % len(COLORS)]
            ax.fill_between(mag, np.where(lo > 0, lo, np.nan), np.where(hi > 0, hi, np.nan), color=c, alpha=0.2,
                            lw=0)
            ax.semilogy(mag, np.where(med > 0, med, np.nan), color=c, lw=2,
                        label=f"{name}: b {np.nanmedian(bs):.2f}, max M {np.median(mx):.2f} ({len(files)} runs)")
            if ref is None:
                ref = med[np.argmin(np.abs(mag - 5.5))]
        if ref:
            ax.semilogy(mag, ref * 10 ** (-(mag - 5.5)), "k:", lw=1, label="b = 1")
        ax.set(xlabel="magnitude", title=geo.replace("_", " "))
        if j == 0:
            ax.set_ylabel("rate of events >= M [1/yr]")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8, loc="lower left")
    fig.suptitle("frequency-magnitude distributions (lines: median over realizations; bands: 5-95 %)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    print("wrote", out)


if __name__ == "__main__":
    main()
