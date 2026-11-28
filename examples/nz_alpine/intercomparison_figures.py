# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
"""The analyses of the simulator intercomparison, applied to stochseis catalogs.

    python3 examples/nz_alpine/intercomparison_figures.py out_prefix label1 dir1[:filter] [label2 ...]
        [--mw-min 7] [--site-slip 1] [--extent-slip 0.1] [--merge 0] [--window 10000]
        [--boundary NAME=x_km,y_km ...] [--zone-km 10] [--pass-km 35,70] [--title text]
        [--horizon 50] [--elapsed 309]

Each case (a directory of catalogs, one design vector dir:v0001, or one
realization dir:v0001_s5) takes the place of one simulation code; where
the physics-based models have one catalog, a case has several
realizations, and the figures show their spread.

Conventions (those of the intercomparison poster, AGU 2026):

* events: grown ruptures with Mw > mw_min (7), after a burn-in of 10
  percent of each run;
* site records: events with slip >= site_slip (1 m) on the surface patch
  nearest each paleoseismic site; no merging of close events unless
  --merge is given;
* rupture extent: along-strike range of the patches with slip >=
  extent_slip (0.1 m); hypocentre: nucleation patch;
* passing: a rupture reaches a boundary when its extent, from the side of
  its hypocentre, comes within zone_km / 2 of the boundary, and passes it
  when it extends pass_km (35 or 70 km) beyond; the passing ratio is
  passes / reaches, separately for ruptures from the south and from the
  north. The default boundaries A and B are the segment ends at Jacksons
  and at Springs Junction, an assumption to be checked against the
  organisers' definitions (positions are given as NZTM points and
  projected on each fault, so they apply to any geometry).

Outputs
  (figure files are numbered as in the intercomparison poster; <name> is the last part of out_prefix)
  fig6_<name>_magnitudes.png      Mw of the events recorded at each site
  fig7_<name>_extent.png          along-strike extent through time, last window yr of the first
                                  realization, hypocentres coloured by depth
  fig8_<name>_passing.png         passing ratios at the boundaries
  fig9_<name>_intervals.png       intervals at each site against the paleoseismic RI
  fig10_<name>_displacements.png  displacements at each site against the paleoseismic SED
  extra_<name>_conditional.png    probability of the next recorded event at each site within horizon
                               years, given the time elapsed since the last one (from the pooled
                               intervals; grey: normal renewal model with the paleoseismic RI and sd;
                               vertical line: elapsed, default 309 yr since 1717, to be checked per site)
  <prefix>_metrics.md / .csv   per case: site statistics, magnitudes, rupture lengths, passing
                               ratios, co-rupture (median and 5-95 % over realizations)
"""
import glob
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
warnings.filterwarnings("ignore")

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from stochseis import Catalog  # noqa: E402
from stochseis.sites import load_sites, site_patch, site_records  # noqa: E402

DATA = os.path.join(HERE, "..", "..", "data", "nz_alpine")
SITES = ("south", "central", "north")
SITE_COLORS = {"south": "C0", "central": "C1", "north": "C2"}
CASE_COLORS = ["C0", "C3", "C2", "C1", "C4", "C5", "C6", "C7"]
DEFAULT_BOUNDARIES = {"A": (1256.296, 5112.205), "B": (1535.290, 5310.465)}   # Jacksons, Springs Junction [km NZTM]


def parse(argv):
    opt = dict(mw_min=7.0, site_slip=1.0, extent_slip=0.1, merge=0.0, window=10000.0, zone_km=10.0,
               horizon=50.0, elapsed=309.0,
               pass_km=[35.0, 70.0], boundaries={}, title="")
    rest = []
    k = 1
    while k < len(argv):
        a = argv[k]
        if a in ("--mw-min", "--site-slip", "--extent-slip", "--merge", "--window", "--zone-km", "--horizon",
                 "--elapsed"):
            opt[a[2:].replace("-", "_")] = float(argv[k + 1])
            k += 2
        elif a == "--pass-km":
            opt["pass_km"] = [float(v) for v in argv[k + 1].split(",")]
            k += 2
        elif a == "--boundary":
            name, xy = argv[k + 1].split("=")
            x, y = (float(v) for v in xy.split(","))
            opt["boundaries"][name] = (x, y)
            k += 2
        elif a == "--title":
            opt["title"] = argv[k + 1]
            k += 2
        else:
            rest.append(a)
            k += 1
    if not opt["boundaries"]:
        opt["boundaries"] = dict(DEFAULT_BOUNDARIES)
    return rest[0], list(zip(rest[1::2], rest[2::2])), opt


def case_files(spec):
    d, _, v = spec.partition(":")
    if "_s" in v:
        return sorted(glob.glob(os.path.join(d, f"cat_{v}.npz")))
    pat = f"cat_{v}_s*.npz" if v else "cat_v*_s*.npz"
    return sorted(glob.glob(os.path.join(d, pat)))


def rupture_table(cat, opt):
    """Grown ruptures with Mw > mw_min after burn-in: time, Mw, extent (s0, s1) [m], hypocentre s and depth."""
    ev = cat.events
    f = cat.fault
    t0 = 0.1 * cat.duration
    rows = []
    for k, e in enumerate(cat.slip_event):
        if ev["kind"][e] != 1 or ev["mag"][e] <= opt["mw_min"] or ev["t"][e] < t0:
            continue
        a, b = cat.slip_ptr[k], cat.slip_ptr[k + 1]
        idx = cat.slip_idx[a:b][cat.slip_val[a:b] >= opt["extent_slip"]]
        if len(idx) == 0:
            continue
        h = ev["nuc"][e]
        rows.append((e, ev["t"][e], ev["mag"][e], f.s[idx].min(), f.s[idx].max(), f.s[h], f.depth[h]))
    dt = [("e", int), ("t", float), ("mag", float), ("s0", float), ("s1", float), ("sh", float), ("zh", float)]
    return np.array(rows, dtype=dt)


def passing(rup, s_b, zone, dists):
    """Counts of ruptures reaching and passing a boundary at s_b, from the south and from the north."""
    out = {}
    south = rup["sh"] < s_b
    reach_s = south & (rup["s1"] >= s_b - 0.5 * zone)
    reach_n = ~south & (rup["s0"] <= s_b + 0.5 * zone)
    for D in dists:
        out[("south", D)] = (int(reach_s.sum()), int((reach_s & (rup["s1"] >= s_b + D)).sum()))
        out[("north", D)] = (int(reach_n.sum()), int((reach_n & (rup["s0"] <= s_b - D)).sum()))
    return out


def run_stats(path, sites, opt):
    cat = Catalog.load(path)
    f = cat.fault
    t0 = 0.1 * cat.duration
    rup = rupture_table(cat, opt)
    big = set(rup["e"].tolist())
    mag_of = dict(zip(rup["e"].tolist(), rup["mag"].tolist()))
    rec = site_records(cat, sites, threshold=opt["site_slip"], t_start=t0, merge_yr=opt["merge"])
    out = dict(years=cat.duration - t0, duration=cat.duration, rup=rup, sites={}, site_s={})
    for s in sites:
        n = s["name"]
        r = rec[n]
        keep = np.array([e in big for e in r["events"]], bool)
        t, sed, evs = r["times"][keep], r["sed"][keep], r["events"][keep]
        dtt = np.diff(t)
        out["sites"][n] = dict(times=t, sed=sed, events=evs, intervals=dtt,
                               mags=np.array([mag_of[e] for e in evs]),
                               ri=dtt.mean() if len(dtt) else np.nan,
                               cv=dtt.std(ddof=1) / dtt.mean() if len(dtt) > 1 else np.nan,
                               sed_mean=sed.mean() if len(sed) else np.nan)
        out["site_s"][n] = f.s[r["patch"]]
    out["boundary_s"] = {b: f.s[site_patch(f, x * 1e3, y * 1e3)[0]] for b, (x, y) in opt["boundaries"].items()}
    out["passing"] = {b: passing(rup, sb, opt["zone_km"] * 1e3, [d * 1e3 for d in opt["pass_km"]])
                      for b, sb in out["boundary_s"].items()}
    c = set(out["sites"]["central"]["events"].tolist())
    so = set(out["sites"]["south"]["events"].tolist())
    out["corupture_cs"] = len(c & so) / len(c) if c else np.nan
    out["length_km"] = (rup["s1"] - rup["s0"]) / 1e3
    out["fault_length_km"] = (f.s.max() - f.s.min()) / 1e3
    return out


def conditional_probability(intervals, tgrid, horizon):
    """P(interval < t + horizon | interval >= t) from a sample of intervals."""
    iv = np.sort(np.asarray(intervals, float))
    out = np.full(len(tgrid), np.nan)
    for k, t in enumerate(tgrid):
        n_at_risk = np.sum(iv >= t)
        if n_at_risk >= 5:
            out[k] = np.sum((iv >= t) & (iv < t + horizon)) / n_at_risk
    return out


def normal_conditional(mu, sd, tgrid, horizon):
    from math import erf, sqrt
    F = np.vectorize(lambda x: 0.5 * (1 + erf((x - mu) / (sd * sqrt(2)))))
    surv = 1 - F(tgrid)
    return np.where(surv > 1e-6, (F(tgrid + horizon) - F(tgrid)) / np.maximum(surv, 1e-12), np.nan)


FIGNUM = {"magnitudes": "fig6", "extent": "fig7", "passing": "fig8", "intervals": "fig9",
          "displacements": "fig10", "conditional": "extra"}


def figure_path(out_prefix, kind):
    """<dir>/fig6_<name>_magnitudes.png etc., numbered as in the intercomparison poster."""
    d, name = os.path.split(out_prefix)
    return os.path.join(d, f"{FIGNUM[kind]}_{name}_{kind}.png")


def fmt(x):
    """Plain number: no decimals from 10 on, otherwise two."""
    return f"{x:.0f}" if abs(x) >= 10 else f"{x:.2f}"


def pct(v, q):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return np.percentile(v, q) if len(v) else np.nan


def main():
    out_prefix, pairs, opt = parse(sys.argv)
    sites = [s for s in load_sites(os.path.join(DATA, "paleo_sites.csv")) if s["name"] in SITES]
    sites.sort(key=lambda s: SITES.index(s["name"]))
    obs = {s["name"]: s for s in sites}
    cases = []
    for label, spec in pairs:
        files = case_files(spec)
        if not files:
            sys.exit(f"no catalogs for {spec}")
        label = label.replace("_", " ")       # underscores stand for spaces (labels pass through shell word lists)
        cases.append((label, [run_stats(p, sites, opt) for p in files]))
        print(f"{label}: {len(files)} realizations")
    nc = len(cases)
    conv = (f"Mw > {opt['mw_min']:g}; site slip >= {opt['site_slip']:g} m"
            + (f"; events closer than {opt['merge']:g} yr merged" if opt["merge"] > 0 else ""))
    ttl = (opt["title"] + ": " if opt["title"] else "")

    def site_grid(key, bins, xlabel, fname, fig_title, obs_fn):
        fig, axs = plt.subplots(nc, 3, figsize=(12, 1.7 * nc + 1.2), squeeze=False, sharex="col")
        for i, (label, runs) in enumerate(cases):
            for j, n in enumerate(SITES):
                ax = axs[i, j]
                v = np.concatenate([r["sites"][n][key] for r in runs])
                c = CASE_COLORS[i % len(CASE_COLORS)]
                if len(v):
                    ax.hist(v, bins=bins, density=True, color=c, alpha=0.6)
                obs_fn(ax, n)
                ax.set_ylim(0, 1.4 * ax.get_ylim()[1])              # room above everything for the statistics box
                per = np.mean([len(r["sites"][n][key]) * 10000.0 / r["years"] for r in runs])
                ax.text(0.98, 0.92, f"n = {len(v)} ({per:.0f} per 10 kyr)" + (
                    f"\nmean {fmt(v.mean())}, sd {fmt(v.std(ddof=1))}" if len(v) > 1 else ""),
                        transform=ax.transAxes, ha="right", va="top", fontsize=7,
                        bbox=dict(facecolor="white", alpha=0.75, lw=0, pad=1))
                ax.set_yticks([])
                if j == 0:
                    ax.set_ylabel(label.replace(", ", ",\n"), fontsize=9, color=c)
                if i == 0:
                    ax.set_title(n)
                if i == nc - 1:
                    ax.set_xlabel(xlabel)
        pooled = "all realizations pooled" if any(len(runs) > 1 for _, runs in cases) else "one realization per case"
        fig.suptitle(f"{ttl}{fig_title}\n({conv}; {pooled})", fontsize=10)
        fig.tight_layout()
        fig.savefig(figure_path(out_prefix, fname), dpi=120)
        plt.close(fig)

    def no_obs(ax, n):
        return None

    def obs_ri(ax, n):
        s = obs[n]
        x = np.linspace(0, 1200, 400)
        ax.fill_between(x, 0, np.exp(-0.5 * ((x - s["ri_yr"]) / s["ri_sigma_yr"]) ** 2)
                        / (s["ri_sigma_yr"] * np.sqrt(2 * np.pi)), color="0.5", alpha=0.35, lw=0)
        ax.axvline(s["ri_yr"], color="k", lw=1)

    def obs_sed(ax, n):
        s = obs[n]
        ax.axvspan(s["sed_min_m"], s["sed_max_m"], color="0.5", alpha=0.3, lw=0)
        ax.axvline(s["sed_mean_m"], color="k", lw=1)

    site_grid("mags", np.arange(7.0, 8.71, 0.1), "Mw", "magnitudes",
              "magnitudes of the events recorded at each site", no_obs)
    site_grid("intervals", np.arange(0, 1201, 25), "inter-event time [yr]", "intervals",
              "inter-event times at each site (grey: paleoseismic RI, mean and sd)", obs_ri)
    site_grid("sed", np.arange(0, 16.01, 0.5), "single-event displacement [m]", "displacements",
              "single-event displacement at each site (grey: paleoseismic range, line: mean)", obs_sed)

    # conditional probability of the next site event
    tgrid = np.arange(0, 801, 10.0)
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.5), squeeze=False)
    for j, n in enumerate(SITES):
        ax = axs[0, j]
        s = obs[n]
        ax.plot(tgrid, normal_conditional(s["ri_yr"], s["ri_sigma_yr"], tgrid, opt["horizon"]), color="0.5",
                lw=4, alpha=0.5, label="paleoseismic RI and sd (normal)")
        for i, (label, runs) in enumerate(cases):
            iv = np.concatenate([r["sites"][n]["intervals"] for r in runs])
            ax.plot(tgrid, conditional_probability(iv, tgrid, opt["horizon"]), color=CASE_COLORS[i % 8], label=label)
        ax.axvline(opt["elapsed"], color="k", ls=":", lw=1)
        ax.set(xlabel="time since the last event at the site [yr]", ylim=(0, 1), xlim=(0, tgrid[-1]),
               ylabel=f"P(next event within {opt['horizon']:g} yr)" if j == 0 else "", title=n)
        if j == 0:
            ax.legend(fontsize=7)
    fig.suptitle(f"{ttl}conditional probability of the next recorded event ({conv}); dotted: "
                 f"{opt['elapsed']:g} yr elapsed", fontsize=10)
    fig.tight_layout()
    fig.savefig(figure_path(out_prefix, "conditional"), dpi=120)
    plt.close(fig)

    # rupture extent through time: last window years of the first realization of each case
    fig, axs = plt.subplots(1, nc, figsize=(3.6 * nc + 1.0, 6.5), squeeze=False, sharey=True)
    for i, (label, runs) in enumerate(cases):
        ax = axs[0, i]
        r = runs[0]
        rup = r["rup"]
        tstart = max(0.0, r["duration"] - opt["window"])        # the whole run if it is shorter
        sel = rup["t"] >= tstart
        tt = (rup["t"][sel] - tstart) / 1e3
        ax.vlines(tt, rup["s0"][sel] / 1e3, rup["s1"][sel] / 1e3, color="0.4", lw=0.8)
        sc = ax.scatter(tt, rup["sh"][sel] / 1e3, c=rup["zh"][sel] / 1e3, cmap="viridis_r", s=12, zorder=3,
                        vmin=0, vmax=20)
        for n, sv in r["site_s"].items():
            ax.axhline(sv / 1e3, color=SITE_COLORS[n], ls="--", lw=1)
        for b, sv in r["boundary_s"].items():
            ax.axhspan((sv - 0.5e3 * opt["zone_km"]) / 1e3, (sv + 0.5e3 * opt["zone_km"]) / 1e3, color="0.85",
                       zorder=0)
            ax.text(0.015, sv / 1e3, b, fontsize=9, va="center", fontweight="bold",
                    transform=ax.get_yaxis_transform())                  # x in axes units, y in data units
        ax.set_xlim(0, (r["duration"] - tstart) / 1e3)
        ax.set(xlabel="time [kyr]")
        ax.set_title(f"{label}\n{sel.sum()} events Mw > {opt['mw_min']:g}", fontsize=10)
        if i == 0:
            ax.set_ylabel("along-strike distance from the southern end [km]")
    fig.colorbar(sc, ax=axs[0, -1], label="hypocentre depth [km]")
    fig.suptitle(f"{ttl}rupture extent through time (slip >= {opt['extent_slip']:g} m; Mw > {opt['mw_min']:g})\n"
                 f"last {opt['window'] / 1e3:g} kyr of one realization; dashed: sites (blue south, orange central, "
                 f"green north); grey: boundaries", fontsize=10, y=1.06)
    fig.savefig(figure_path(out_prefix, "extent"), dpi=120, bbox_inches="tight")
    plt.close(fig)

    # passing ratios
    bnames = list(opt["boundaries"])
    fig, axs = plt.subplots(len(bnames), 1, figsize=(2.2 * nc + 5, 3.0 * len(bnames)), squeeze=False)
    combos = [(d, D) for D in opt["pass_km"] for d in ("south", "north")]
    width = 0.8 / len(combos)
    for ib, b in enumerate(bnames):
        ax = axs[ib, 0]
        for k, (d, D) in enumerate(combos):
            for i, (label, runs) in enumerate(cases):
                ratios = [r["passing"][b][(d, D * 1e3)][1] / r["passing"][b][(d, D * 1e3)][0]
                          for r in runs if r["passing"][b][(d, D * 1e3)][0] > 0]
                tot = np.sum([r["passing"][b][(d, D * 1e3)] for r in runs], axis=0)
                x = i + (k - (len(combos) - 1) / 2) * width
                if tot[0] > 0:
                    pooled = tot[1] / tot[0]
                    ax.bar(x, pooled, width, color=CASE_COLORS[i % len(CASE_COLORS)],
                           alpha=1.0 if d == "south" else 0.5, hatch="" if D == opt["pass_km"][0] else "//",
                           edgecolor="k", lw=0.5)
                    if len(ratios) > 1:
                        ax.plot([x, x], [pct(ratios, 5), pct(ratios, 95)], color="k", lw=1)
                    ax.text(x, -0.09, f"{tot[0]}", ha="center", fontsize=8)
                else:
                    ax.text(x, -0.09, "0", ha="center", fontsize=8)
                    ax.text(x, 0.04, "n/a", ha="center", fontsize=7, rotation=90, color="0.4")
        ax.set_xticks(range(nc))
        ax.set_xticklabels([c[0] for c in cases])
        ax.set_ylim(-0.14, 1.05)
        ax.set_ylabel("passing ratio")
        ax.set_title(f"boundary {b}", fontsize=10)
        if ib == 0:
            from matplotlib.patches import Patch
            handles = [Patch(facecolor="0.3", edgecolor="k", label=f"from the south, {opt['pass_km'][0]:g} km"),
                       Patch(facecolor="0.75", edgecolor="k", label=f"from the north, {opt['pass_km'][0]:g} km"),
                       Patch(facecolor="0.3", edgecolor="k", hatch="//", label=f"from the south, {opt['pass_km'][-1]:g} km"),
                       Patch(facecolor="0.75", edgecolor="k", hatch="//", label=f"from the north, {opt['pass_km'][-1]:g} km")]
            ax.legend(handles=handles, fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.suptitle(f"{ttl}passing ratio (ruptures that pass / reach a boundary; Mw > {opt['mw_min']:g})\n"
                 "whiskers: 5-95 % over realizations; numbers below bars: ruptures reaching the boundary",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(figure_path(out_prefix, "passing"), dpi=120)
    plt.close(fig)

    # metrics table
    rows = []
    for label, runs in cases:
        row = dict(case=label, realizations=len(runs), years=sum(r["years"] for r in runs))
        for n in SITES:
            row[f"{n}_RI"] = pct([r["sites"][n]["ri"] for r in runs], 50)
            row[f"{n}_CV"] = pct([r["sites"][n]["cv"] for r in runs], 50)
            row[f"{n}_SED"] = pct([r["sites"][n]["sed_mean"] for r in runs], 50)
            m = np.concatenate([r["sites"][n]["mags"] for r in runs])
            row[f"{n}_Mw"] = np.median(m) if len(m) else np.nan
        L = np.concatenate([r["length_km"] for r in runs])
        F = runs[0]["fault_length_km"]
        row["length_median_km"] = np.median(L) if len(L) else np.nan
        row["full_length_fraction"] = np.mean(L >= 0.9 * F) if len(L) else np.nan
        row["rate_Mw_per_10kyr"] = np.mean([len(r["rup"]) * 1e4 / r["years"] for r in runs])
        row["corupture_central_south"] = pct([r["corupture_cs"] for r in runs], 50)
        for n in SITES:
            iv = np.concatenate([r["sites"][n]["intervals"] for r in runs])
            row[f"{n}_P{opt['horizon']:g}_at_{opt['elapsed']:g}"] = float(
                conditional_probability(iv, [opt["elapsed"]], opt["horizon"])[0])
            row[f"{n}_longer_than_{opt['elapsed']:g}"] = float(np.mean(iv >= opt["elapsed"])) if len(iv) else np.nan
        for b in bnames:
            for d, D in combos:
                tot = np.sum([r["passing"][b][(d, D * 1e3)] for r in runs], axis=0)
                row[f"pass_{b}_{d}_{D:g}km"] = tot[1] / tot[0] if tot[0] else np.nan
                row[f"reach_{b}_{d}_{D:g}km"] = int(tot[0])
        rows.append(row)
    keys = list(rows[0])
    with open(out_prefix + "_metrics.csv", "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(f"{r[k]:.4g}" if isinstance(r[k], (float, np.floating)) else str(r[k]) for k in keys)
                     + "\n")
    with open(out_prefix + "_metrics.md", "w") as fh:
        fh.write(f"{conv}; rupture extent from slip >= {opt['extent_slip']:g} m. Conditional probability: of a "
                 f"recorded event within {opt['horizon']:g} yr after {opt['elapsed']:g} yr without one, from the "
                 "pooled intervals ('-': fewer than 5 intervals that long). Site values: median over "
                 "realizations (RI, CV, SED) and median Mw of the recorded events. Passing ratios pooled over "
                 "realizations, with the number of ruptures reaching the boundary in brackets; boundaries "
                 + ", ".join(f"{b} at NZTM ({x:.1f}, {y:.1f}) km" for b, (x, y)
                                                        in opt["boundaries"].items())
                 + f", zone {opt['zone_km']:g} km.\n\n")
        fh.write("| case | " + " | ".join(f"{n} RI / CV / SED / Mw" for n in SITES)
                 + f" | Mw > {opt['mw_min']:g} per 10 kyr | median length [km] | full length | central also south | "
                 + f"intervals > {opt['elapsed']:g} yr S / C / N | P({opt['horizon']:g} yr) after {opt['elapsed']:g} yr S / C / N | "
                 + " | ".join(f"pass {b} from S / N ({D:g} km)" for b in bnames for D in opt["pass_km"]) + " |\n")
        fh.write("|" + "---|" * (5 + 5 + len(bnames) * len(opt["pass_km"])) + "\n")
        pkey = f"_P{opt['horizon']:g}_at_{opt['elapsed']:g}"
        lkey = f"_longer_than_{opt['elapsed']:g}"
        for r in rows:
            cells = [f"{r[n + '_RI']:.0f} / {r[n + '_CV']:.2f} / {r[n + '_SED']:.1f} / {r[n + '_Mw']:.2f}"
                     for n in SITES]
            cells += [f"{r['rate_Mw_per_10kyr']:.0f}", f"{r['length_median_km']:.0f}",
                      f"{r['full_length_fraction']:.2f}", f"{r['corupture_central_south']:.2f}",
                      " / ".join(f"{r[n + lkey]:.2f}" for n in SITES),
                      " / ".join("-" if not np.isfinite(r[n + pkey]) else f"{r[n + pkey]:.2f}" for n in SITES)]
            cells += [" / ".join(f"{r[f'pass_{b}_{d}_{D:g}km']:.2f} ({r[f'reach_{b}_{d}_{D:g}km']})"
                                 for d in ("south", "north"))
                      for b in bnames for D in opt["pass_km"]]
            fh.write(f"| {r['case']} | " + " | ".join(cells) + " |\n")
        fh.write("| observed | " + " | ".join(
            f"{obs[n]['ri_yr']:.0f} / {obs[n]['ri_sigma_yr'] / obs[n]['ri_yr']:.2f} / {obs[n]['sed_mean_m']:.1f} / -"
            for n in SITES) + " |" + " |" * (6 + len(bnames) * len(opt["pass_km"])) + "\n")
    print("wrote", ", ".join(figure_path(out_prefix, k) for k in FIGNUM) + f", {out_prefix}_metrics.md")


if __name__ == "__main__":
    main()
