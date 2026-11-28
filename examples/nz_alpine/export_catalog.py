# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
"""Export stochseis catalogs as plain tables for exchange with other models.

    python3 examples/nz_alpine/export_catalog.py outdir catalog1.npz [catalog2.npz ...]
        [--mw-min 7] [--extent-slip 0.1] [--patch-slip] [--boundary NAME=x_km,y_km ...]

For each catalog writes, into outdir:

  <name>_events.csv   one row per grown rupture with Mw >= mw_min (after no burn-in; the
                      column t_yr allows any cut): event id, time [yr], Mw, M0 [N m],
                      hypocentre x, y [m NZTM], depth [m] and along-strike position [km from
                      the southern end], along-strike start and end of
                      the patches with slip >= extent_slip [km from the southern end],
                      rupture length [km], area [km^2], mean and maximum slip [m],
                      triggering parent (-1: background), and slip [m] on the surface patch
                      nearest each paleoseismic site
  <name>_patches.csv  (with --patch-slip) patch id, x, y, depth [m], along-strike and down-dip
                      position [km], area [m^2], long-term slip rate [mm/yr]
  <name>_slip.csv     (with --patch-slip) event id, patch id, slip [m] for every slipping patch
                      of the exported events
  <name>_info.txt     geometry, duration, the along-strike positions of the sites and of the
                      boundaries (default A: Jacksons, B: Springs Junction), parameters, and the
                      definitions above

Slip is given on the stochseis patch grid (1 or 2 km squares resampled
from the provided meshes), not on the original mesh triangles; the patch
table gives the coordinates needed to map it.
"""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
warnings.filterwarnings("ignore")

from stochseis import Catalog  # noqa: E402
from stochseis.sites import load_sites, site_patch  # noqa: E402

DATA = os.path.join(HERE, "..", "..", "data", "nz_alpine")
SEC_PER_YR = 365.25 * 86400.0


def parse(argv):
    opt = dict(mw_min=7.0, extent_slip=0.1, patch_slip=False,
               boundaries={"A": (1256.296, 5112.205), "B": (1535.290, 5310.465)})
    rest = []
    k = 1
    while k < len(argv):
        a = argv[k]
        if a in ("--mw-min", "--extent-slip"):
            opt[a[2:].replace("-", "_")] = float(argv[k + 1])
            k += 2
        elif a == "--patch-slip":
            opt["patch_slip"] = True
            k += 1
        elif a == "--boundary":
            name, xy = argv[k + 1].split("=")
            if not opt.get("_user_boundaries"):
                opt["boundaries"], opt["_user_boundaries"] = {}, True
            opt["boundaries"][name] = tuple(float(v) for v in xy.split(","))
            k += 2
        else:
            rest.append(a)
            k += 1
    return rest[0], rest[1:], opt


def export(path, outdir, opt, sites):
    cat = Catalog.load(path)
    f = cat.fault
    ev = cat.events
    name = os.path.splitext(os.path.basename(path))[0]
    spatch = {s["name"]: site_patch(f, s["x_nztm_m"], s["y_nztm_m"])[0] for s in sites}
    s_min = f.s.min()
    ev_rows, slip_rows = [], []
    for k, e in enumerate(cat.slip_event):
        if ev["kind"][e] != 1 or ev["mag"][e] < opt["mw_min"]:
            continue
        a, b = cat.slip_ptr[k], cat.slip_ptr[k + 1]
        idx, val = cat.slip_idx[a:b], cat.slip_val[a:b]
        ext = idx[val >= opt["extent_slip"]]
        if len(ext) == 0:
            continue
        lookup = dict(zip(idx.tolist(), val.tolist()))
        h = ev["nuc"][e]
        s0, s1 = (f.s[ext].min() - s_min) / 1e3, (f.s[ext].max() - s_min) / 1e3
        row = [e, ev["t"][e], ev["mag"][e], ev["m0"][e], f.x[h], f.y[h], f.depth[h], (f.s[h] - s_min) / 1e3, s0, s1,
               s1 - s0,
               ev["area"][e] / 1e6, ev["dmean"][e], ev["dmax"][e], ev["parent"][e]]
        row += [lookup.get(spatch[s["name"]], 0.0) for s in sites]
        ev_rows.append(row)
        if opt["patch_slip"]:
            slip_rows += [(e, i, v) for i, v in zip(idx.tolist(), val.tolist())]
    cols = ["event", "t_yr", "Mw", "M0_Nm", "hypo_x_m", "hypo_y_m", "hypo_depth_m", "hypo_along_strike_km",
            "start_km", "end_km",
            "length_km", "area_km2", "mean_slip_m", "max_slip_m", "parent"] + [f"slip_{s['name']}_m" for s in sites]
    fmt = ["%d", "%.3f", "%.3f", "%.4e", "%.1f", "%.1f", "%.1f", "%.2f", "%.2f", "%.2f", "%.2f", "%.2f", "%.3f",
           "%.3f",
           "%d"] + ["%.3f"] * len(sites)
    np.savetxt(os.path.join(outdir, f"{name}_events.csv"), np.array(ev_rows, float).reshape(-1, len(cols)),
               delimiter=",", header=",".join(cols), comments="", fmt=fmt)
    if opt["patch_slip"]:
        rate = getattr(f, "slip_rate", np.full(len(f.s), np.nan))
        rate_mm = rate * SEC_PER_YR * 1e3 if np.nanmax(rate) < 1e-6 else rate * 1e3
        P = np.column_stack([np.arange(len(f.s)), f.x, f.y, f.depth, (f.s - s_min) / 1e3, f.zd / 1e3, f.area,
                             rate_mm])
        np.savetxt(os.path.join(outdir, f"{name}_patches.csv"), P, delimiter=",", comments="",
                   header="patch,x_m,y_m,depth_m,along_strike_km,down_dip_km,area_m2,slip_rate_mm_yr",
                   fmt=["%d", "%.1f", "%.1f", "%.1f", "%.3f", "%.3f", "%.1f", "%.3f"])
        np.savetxt(os.path.join(outdir, f"{name}_slip.csv"), np.array(slip_rows, float).reshape(-1, 3),
                   delimiter=",", header="event,patch,slip_m", comments="", fmt=["%d", "%d", "%.3f"])
    p = cat.params
    with open(os.path.join(outdir, f"{name}_info.txt"), "w") as fh:
        fh.write(f"stochseis catalog {os.path.basename(path)}\n")
        fh.write(f"geometry: {getattr(p, 'geometry_file', '')}, patch size {getattr(p, 'patch_km', '')} km, "
                 f"{len(f.s)} patches, length {(f.s.max() - s_min) / 1e3:.0f} km\n")
        fh.write(f"duration {cat.duration:.0f} yr, {len(ev_rows)} events with Mw >= {opt['mw_min']:g} exported "
                 f"(no burn-in removed)\n")
        fh.write(f"rupture extent: patches with slip >= {opt['extent_slip']:g} m; hypocentre: nucleation patch; "
                 "site slip: surface patch nearest each site\n")
        fh.write("sites: " + ", ".join(f"{s['name']} (patch {spatch[s['name']]})" for s in sites) + "\n")
        for s in sites:
            fh.write(f"site_along_strike_km {s['name']} {(f.s[spatch[s['name']]] - s_min) / 1e3:.2f}\n")
        for b, (x, y) in opt["boundaries"].items():
            ib = site_patch(f, x * 1e3, y * 1e3)[0]
            fh.write(f"boundary_along_strike_km {b} {(f.s[ib] - s_min) / 1e3:.2f} (NZTM {x:.1f}, {y:.1f} km)\n")
        fh.write(f"duration_yr {cat.duration:.1f}\n")
        fh.write("parameters:\n")
        for k2, v in sorted(vars(p).items()):
            fh.write(f"  {k2} = {v}\n")
    return name, len(ev_rows)


def main():
    outdir, files, opt = parse(sys.argv)
    os.makedirs(outdir, exist_ok=True)
    sites = load_sites(os.path.join(DATA, "paleo_sites.csv"))
    for path in files:
        name, n = export(path, outdir, opt, sites)
        print(f"{name}: {n} events")


if __name__ == "__main__":
    main()
