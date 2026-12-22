# stochseis: a stochastic baseline for the Alpine Fault simulator intercomparison

Thorsten Becker (Jackson School of Geosciences, The University of Texas
at Austin; thwbecker@post.harvard.edu). Code and analysis written by Claude (Anthropic) with
Thorsten Becker; repository: https://github.com/thwbecker/stochseis
(GNU GPL v3 or later).

## 1. What stochseis is

stochseis generates long earthquake catalogs with slip distributions on
a prescribed fault from a few rules, without friction, stress transfer
or dynamics:

* the fault accumulates slip deficit at the prescribed slip rates;
  earthquakes release it, and released moment balances loaded moment;
* ruptures nucleate preferentially where the accumulated deficit is
  high;
* a rupture grows outward from its hypocentre and stops at random below
  a threshold size (Gutenberg-Richter) and, above it, only where the
  fault does not carry enough deficit to continue;
* slip is crack-shaped, scaled by stress drop, with roughness, and capped
  patch by patch at the local deficit;
* aftershocks follow an ETAS process.

It is meant as a null model: a model tuned to the same paleoseismic
constraints as the physics-based simulators, with no physics. Behaviour
it reproduces does not by itself require the physics of a simulator;
behaviour it cannot reproduce is where the simulators show something.

## 2. How the rows were produced

* **Geometries:** the two geometries of the intercomparison, fully planar
  and dip transition (the segmented-transition mesh, segments of constant
  dip joined by short transition zones), resampled onto 2 km patches;
  segment slip rates as provided.
* **Calibration:** approximate Bayesian computation against the mean
  recurrence interval (RI), its coefficient of variation (CV) and the
  single-event displacement (SED) at the three paleoseismic sites, and
  the b-value of the frequency-magnitude distribution; 100 parameter
  vectors per geometry, the best 20 rerun as posterior ensembles. The
  calibration was run on the planar mesh and on a variable-dip mesh with
  the same segment dips as the dip-transition mesh; the dip-transition
  rows use the parameters calibrated on the variable-dip mesh unchanged.
  The geometry change makes no difference beyond sampling, as expected
  for a model in which geometry enters only through slip rates and slip
  amplitude: the reference model gives site CVs of 0.21 at the south and central sites on both
  meshes (50 realizations on the variable-dip mesh, 20 on the
  dip-transition mesh), with the same recurrence intervals within 5 yr.
* **Rows:**
  * *dip transition*: the best-ranked vector of a calibration that favours
    regular site records (stress drop 9.8 MPa, b = 1.07, ETAS branching
    ratio 0.13, area threshold of the size rule 488 km^2, strong
    preference of nucleation for high deficit);
  * *planar*: from the same calibration, the vector with the lowest
    misfit among those whose central-site CV is within 0.05 of the
    observed 0.23; the choice is recorded in `selection.txt`. The
    selected vector, which also has the lowest misfit of all planar
    vectors, has a central CV of 0.19, close to the dip-transition model
    (0.18), but a more regular south site (0.14 against 0.22);
  * *dip transition, round 5*: the best vector of a broader calibration that
    does not favour regularity (closer to Gutenberg-Richter statistics, Bath
    gap about 1.4, site CVs about 0.35 at both the south and central
    sites). It brackets the first.
  * All parameters are listed in the `*_info.txt` files of the exported
    catalogs.
* **Catalog length:** 5 realizations of 20,000 yr per row (20 per control
  case), analysed after a 2,000 yr burn-in. Figures labelled "all
  realizations" pool the five (90,000 yr); those labelled "one
  realization" use one (18,000 yr), comparable to a single catalog of a
  simulator.
* **Conventions** (those of the intercomparison figures): events of
  Mw > 7; site records of events with at least 1 m of slip at the
  surface patch nearest each site, no merging of close events; rupture
  extent from patches with at least 0.1 m of slip; hypocentre at the
  nucleation patch.
* **Boundaries A and B:** taken as the segment ends at Jacksons (NZTM
  1256.3, 5112.2 km) and Springs Junction (1535.3, 5310.5 km), with a
  10 km zone; a rupture "reaches" a boundary when it extends, from the
  side of its hypocentre, to within 5 km of it, and "passes" when it
  extends 35 or 70 km beyond. Please tell us if your definitions differ;
  the figures can be redrawn in minutes.

## 3. Figures (`figures/`)

Rows to insert in the intercomparison figures, numbered as on the
poster:

| file | intercomparison figure |
|---|---|
| `fig6_*_magnitudes.png` | Fig. 6: magnitudes of the events recorded at each site |
| `fig7_*_extent.png` | Fig. 7: along-strike rupture extent through time, hypocentres coloured by depth |
| `fig8_*_passing.png` | Fig. 8: passing ratios at boundaries A and B, by direction, 35 and 70 km |
| `fig9_*_intervals.png` | Fig. 9: inter-event times at each site against the paleoseismic RI |
| `fig10_*_displacements.png` | Fig. 10: single-event displacements at each site against the paleoseismic SED |
| `extra_*_conditional.png` | (additional) probability of the next event within 50 yr given the time since the last one |
| `extra_controls_fmd.png` | (additional) frequency-magnitude distributions of the three control cases, planar and dip-transition geometry |
| `*_metrics.md` | all numbers below |

The `*` is `stochseis` (rows, all realizations), `stochseis_single`
(rows, one realization) or `controls` (control figures).

The control figures (`fig*_controls_*`) show, on the dip-transition geometry, what two of the model's
controls do: scale-free rupture sizes (ruptures stop at random at all
sizes) and barriers at the segment boundaries, against the calibrated
reference.

## 4. Results (all realizations; one-realization values in `figures/stochseis_single_metrics.md`)

| | planar | dip transition | dip transition, round 5 | observed |
|---|---|---|---|---|
| RI / CV / SED, south | 263 yr / 0.14 / 7.1 m | 265 yr / 0.22 / 7.0 m | 288 yr / 0.35 / 7.3 m | 268 yr / 0.40 / 7.5 m |
| RI / CV / SED, central | 257 yr / 0.19 / 6.9 m | 269 yr / 0.18 / 7.0 m | 288 yr / 0.35 / 7.2 m | 249 yr / 0.23 / 7.1 m |
| RI / CV / SED, north | 479 yr / 0.33 / 4.4 m | 445 yr / 0.32 / 4.2 m | 397 yr / 0.34 / 3.7 m | 413 yr / 0.25 / 4.0 m |
| median Mw of events recorded at the sites | 8.27 to 8.29 | 8.24 to 8.25 | 8.24 to 8.27 | |
| Mw > 7 events per 10,000 yr | 41 | 53 | 95 | |
| median rupture length (Mw > 7) | 544 km | 552 km | 40 km | |
| central-site events also rupturing the south site | 0.99 | 0.99 | 0.91 | |
| passing at A, from the south / north (35 km; ruptures reaching) | 0.99 (175) / 0.99 (171) | 0.97 (189) / 0.97 (154) | 0.83 (160) / 0.87 (198) | |
| passing at B, from the south / north (35 km; ruptures reaching) | 0.41 (288) / 0.88 (16) | 0.61 (308) / 0.80 (5) | 0.65 (280) / 0.83 (23) | |
| intervals longer than 309 yr, south / central / north | 0.01 / 0.01 / 0.74 | 0.21 / 0.22 / 0.77 | 0.41 / 0.41 / 0.75 | |
| P(event within 50 yr) after 309 yr, south / central / north | - / 0.80 / 0.04 | 0.99 / 0.99 / 0.24 | 0.42 / 0.39 / 0.22 | |

'-': fewer than 5 intervals that long. Pooled over 5 realizations of
18,000 yr after burn-in (90,000 yr per row).

* **Paleoseismic fit.** RI, CV and SED at the sites were all calibration
  targets, so agreement is not a test. The regular rows (planar, dip transition) are
  close to the central record (CV 0.18 to 0.19 against 0.23) and more
  regular than the south record (0.14 to 0.22 against 0.40); the round-5
  row is the reverse (0.35 at both sites). The difference between the
  two observed CVs is only 1.1 to 1.7 standard errors.
* **Shared rupture.** In all three rows the south and central sites share
  nearly all large ruptures (0.91 to 0.99 of central-site events also
  rupture the south site). Paleoseismic reconstructions find rupture
  through the boundary between the South Westland and Central sections in
  45 to 48 percent of the last 19 to 20 earthquakes (Howarth et al.,
  2021, doi:10.1038/s41561-021-00721-4, and later work). The definitions
  differ, but the gap is far beyond sampling error: this is the clearest
  mismatch of the stochastic model.
* **Ruptures.** The events recorded at the sites are almost all long,
  through-going ruptures of Mw 8.2 to 8.3 (median length about 550 km in
  the regular rows). The round-5 row adds many partial ruptures (median
  length of Mw > 7 events 40 km, almost twice the rate of Mw > 7 events), but
  the events recorded at the sites are still mostly the long ones.
* **Boundaries.** Boundary A stops almost no ruptures in the regular rows
  (0.97 to 0.99 pass) and about 15 percent in the round-5 row. Boundary
  B stops 35 to 60 percent of the ruptures arriving from the south. Few
  ruptures reach B from the north (5 to 23 in 90,000 yr, none in one of
  the single 18,000 yr realizations), so those ratios are not
  constrained.
* **Conditional probability.** The probability of an event in the next
  50 yr after 309 yr without one (the time since 1717) separates the rows
  most: 0.99 at the south and central sites for the regular
  dip-transition model, 0.39 to 0.42 for the round-5 model; in the planar
  model almost no interval at the south site is that long. Models with
  the same mean recurrence interval differ strongly in this
  hazard-relevant quantity.
* **Controls** (dip transition, 20 realizations each). With scale-free
  sizes, Mw > 7 ruptures are short (median 36 km) and four times as
  frequent, sites are irregular (CV 0.41 to 0.42), and boundary A passes
  about 60 percent. With barriers at the segment boundaries, ruptures are
  bounded by segments (none spans the fault), the south and central sites
  decouple (0.22 shared) but both become irregular (0.36 and 0.34), the
  north site is rarely reached by Mw > 7 ruptures with 1 m of slip (RI
  about 1,900 yr), and passing at A from the south falls to 0.16.

## 5. Limitations

* No time-dependent output: events have final slip and a rupture
  duration, but no moment-rate functions, slip-rate histories or stress
  evolution, and there is no aseismic slip.
* Slip is on the stochseis 2 km patch grid, not on the triangles of the
  provided meshes; the patch table of the export gives the coordinates
  needed to map it.
* Catalogs contain aftershocks and events down to about M5; the
  comparison uses Mw > 7 only.
* One parameter vector per geometry is shown; the ensemble of all models
  consistent with the constraints (in the repository) spans a range
  around it, for example site CVs of about 0.18 to 0.35.

## 6. Data

The data behind every figure: for each row and each control case, the
event tables of all realizations (every Mw >= 7 rupture with time,
magnitude, hypocentre, along-strike extent, slip at the three sites), and
for each row the full slip distributions of the first realization with
the patch geometry, in one directory per row (`planar/`, `dip_transition/`,
`dip_transition_round_5/`) and per control case (`controls/`). `README.md`
describes the files and the conventions; `read_example.py` (numpy only)
recomputes the site statistics and passing ratios of the tables above
from the exported files, e.g. `python3 read_example.py dip_transition`. The
burn-in (first 10 percent of each run) is not removed in the export.

## 7. Suggested comparison

Because recurrence intervals and displacements were tuned in every model,
we suggest comparing the emergent statistics (magnitudes at the sites,
rupture lengths, passing ratios, hypocentre locations, conditional
probabilities, and above all the fraction of large earthquakes that
rupture the South Westland and Central sections together, which is
observed and was not a tuning target here), and judging each simulator's value
against the range of the stochastic ensemble computed for a catalog of
the same length. A value inside that range does not distinguish the
simulator from a model without physics; a value outside it is what its
physics adds. We can compute these ranges for any statistic and catalog
length you choose.

## 8. Assumptions

1. Boundaries A and B at the segment ends at Jacksons and Springs
   Junction, with a 10 km zone (section 2); other positions can be used.
2. Catalog exchange in the plain tables of section 6; other formats can
   be written.
