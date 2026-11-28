# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pick a posterior vector whose regularity at one site matches the observation.

    python3 examples/nz_alpine/select_vector.py posterior_dir [--site central] [--cv 0.23] [--tol 0.05]
        [--threshold 1]

Reads posterior_dir/sweep_summary.json (a posterior ensemble of the
calibration campaign), scores every vector as the calibration does
(abc_scoring.score: RI, CV and SED at the three sites and the b-value;
north site at 1 m; Bath gap not constrained) and prints, on standard
output, the design vector ("v0003") with the lowest misfit among those
whose mean CV at the chosen site lies within tol of the target. If none
does, the vector with the closest CV is printed and a warning goes to
standard error. Site statistics are taken at the given detection
threshold (falling back to 2 m if the summaries do not have it).

Used by make_intercomparison_figures.sh for the planar row, whose
best-ranked vector is more regular than the observations (central CV
about 0.15 against 0.23).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from abc_scoring import load_summary, score  # noqa: E402


def main():
    argv = sys.argv[1:]
    opt = dict(site="central", cv=0.23, tol=0.05, threshold=1.0)
    d = None
    k = 0
    while k < len(argv):
        a = argv[k]
        if a in ("--site",):
            opt["site"] = argv[k + 1]
            k += 2
        elif a in ("--cv", "--tol", "--threshold"):
            opt[a[2:]] = float(argv[k + 1])
            k += 2
        else:
            d = a
            k += 1
    if d is None:
        sys.exit(__doc__)
    path = os.path.join(d, "sweep_summary.json")
    if not os.path.exists(path):
        sys.exit(f"no {path}")
    rows = load_summary(path)
    th = opt["threshold"]
    if not any(f"site_{opt['site']}_cv_th{th:g}" in r for r in rows):
        th = 2.0
    scored = score(rows, th, True, site_thresholds={"north": 1.0}, bath_sigma=1.0)
    cand = [x for x in scored if np.isfinite(x["detail"][opt["site"]][1])
            and abs(x["detail"][opt["site"]][1] - opt["cv"]) <= opt["tol"]]
    if cand:
        best = min(cand, key=lambda x: x["misfit"])
    else:
        best = min(scored, key=lambda x: abs(x["detail"][opt["site"]][1] - opt["cv"]))
        print(f"warning: no vector within {opt['tol']:g} of CV {opt['cv']:g} at the {opt['site']} site; "
              f"taking the closest", file=sys.stderr)
    rank = [x["key"] for x in scored].index(best["key"]) + 1
    ri, cv, sed = best["detail"][opt["site"]]
    print(f"selected v{int(best['key']):04d}: rank {rank} of {len(scored)} by misfit ({best['misfit']:.2f}); "
          f"{opt['site']} RI {ri:.0f} yr, CV {cv:.2f}, SED {sed:.1f} m (threshold {th:g} m)", file=sys.stderr)
    print(f"v{int(best['key']):04d}")


if __name__ == "__main__":
    main()
