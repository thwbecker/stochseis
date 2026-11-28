# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
"""Read exported stochseis catalogs and recompute the intercomparison statistics.

    python3 read_example.py export/planar [--mw-min 7] [--site-slip 1] [--pass-km 35]

Needs only numpy. For every <name>_events.csv in the directory (one per
realization) it applies the conventions of the intercomparison figures:
burn-in of the first 10 percent of the run (duration from <name>_info.txt),
events with Mw > mw_min, site records of events with slip >= site_slip at
the site (no merging of close events). It prints, per realization and as
the median over realizations, the mean recurrence interval (RI), its
coefficient of variation (CV) and the mean single-event displacement (SED)
at each site, and the passing ratios at the boundaries listed in the info
file, pooled over realizations: a rupture reaches a boundary when its
extent, from the side of its hypocentre, comes within 5 km of it, and
passes when it extends pass_km beyond.

These numbers equal those in the *_metrics.md tables of the figures, and
the event tables hold everything the figures use (times, magnitudes,
extents, hypocentres and site slips), so all figures can be redrawn from
them.
"""
import glob
import os
import sys

import numpy as np

SITES = ("south", "central", "north")


def read_info(path):
    info = {"sites": {}, "boundaries": {}}
    with open(path) as fh:
        for line in fh:
            w = line.split()
            if not w:
                continue
            if w[0] == "duration_yr" and len(w) == 2:     # not the "duration_yr = ..." parameter line
                info["duration"] = float(w[1])
            elif w[0] == "site_along_strike_km":
                info["sites"][w[1]] = float(w[2])
            elif w[0] == "boundary_along_strike_km":
                info["boundaries"][w[1]] = float(w[2])
    return info


def main():
    argv = sys.argv[1:]
    mw_min, site_slip, pass_km, zone_km = 7.0, 1.0, 35.0, 10.0
    d = None
    k = 0
    while k < len(argv):
        if argv[k] == "--mw-min":
            mw_min = float(argv[k + 1])
            k += 2
        elif argv[k] == "--site-slip":
            site_slip = float(argv[k + 1])
            k += 2
        elif argv[k] == "--pass-km":
            pass_km = float(argv[k + 1])
            k += 2
        else:
            d = argv[k]
            k += 1
    files = sorted(glob.glob(os.path.join(d, "*_events.csv")))
    if not files:
        sys.exit(f"no *_events.csv in {d}")
    per = {n: [] for n in SITES}
    counts = {}
    for f in files:
        info = read_info(f.replace("_events.csv", "_info.txt"))
        ev = np.genfromtxt(f, delimiter=",", names=True)
        ev = np.atleast_1d(ev)
        ev = ev[(ev["t_yr"] >= 0.1 * info["duration"]) & (ev["Mw"] > mw_min)]
        line = [os.path.basename(f).replace("_events.csv", "")]
        for n in SITES:
            rec = ev[ev[f"slip_{n}_m"] >= site_slip]
            t = np.sort(rec["t_yr"])
            dt = np.diff(t)
            ri = dt.mean() if len(dt) else np.nan
            cv = dt.std(ddof=1) / dt.mean() if len(dt) > 1 else np.nan
            sed = rec[f"slip_{n}_m"].mean() if len(rec) else np.nan
            per[n].append((ri, cv, sed))
            line.append(f"{n} {ri:.0f} / {cv:.2f} / {sed:.1f}")
        print("  ".join(line))
        for b, sb in info["boundaries"].items():
            south = ev["hypo_along_strike_km"] < sb
            reach_s = south & (ev["end_km"] >= sb - 0.5 * zone_km)
            reach_n = ~south & (ev["start_km"] <= sb + 0.5 * zone_km)
            c = counts.setdefault(b, np.zeros(4, int))
            c += [reach_s.sum(), (reach_s & (ev["end_km"] >= sb + pass_km)).sum(),
                  reach_n.sum(), (reach_n & (ev["start_km"] <= sb - pass_km)).sum()]
    print("median over realizations (RI [yr] / CV / SED [m]):")
    for n in SITES:
        a = np.array(per[n], float)
        print(f"  {n}: {np.nanmedian(a[:, 0]):.0f} / {np.nanmedian(a[:, 1]):.2f} / {np.nanmedian(a[:, 2]):.1f}")
    print(f"passing ratios ({pass_km:g} km beyond), pooled over realizations, ratio (number reaching):")
    for b, c in counts.items():
        rs = c[1] / c[0] if c[0] else np.nan
        rn = c[3] / c[2] if c[2] else np.nan
        print(f"  boundary {b}: from the south {rs:.2f} ({c[0]}), from the north {rn:.2f} ({c[2]})")


if __name__ == "__main__":
    main()
