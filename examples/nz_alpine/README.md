# Alpine Fault, New Zealand: stochastic baseline for the simulator comparison

This example applies stochseis to a long fault with prescribed geometry,
segment slip rates and paleoseismic constraints: the Alpine Fault
simulator intercomparison (August 2025 setup). It shows how the model's
parameters shape the behaviour of a 760 km fault, and what the model
predicts once it is tuned to the paleoseismic records. The model class
and the general lessons are described in the top-level `README.md`. The
detailed development record (calibration rounds 1 to 7) is in the git
history of `docs/alpine.md` (removed 5 November 2026).

## 1. Setup

* **Geometries** (`data/nz_alpine/`, STL meshes in km NZTM, not in the
  repository): planar (755 km, dip 50 degrees, 20 km deep), variable dip
  (761 km; 80 degrees in the south, 50 in the centre, 55 to 85 in the
  north) and segmented transition (segments of constant dip with the
  same dips, joined by short transition zones of up to about 10 km), resampled onto
  1 km ("fine") or 2 km ("coarse") patches. The intercomparison uses two
  of them: the planar one ("fully planar") and the segmented-transition
  one ("dip transition"); see section 5.
* **Slip rates** (`data/nz_alpine/segments.csv`): 27 mm/yr in the south
  and centre, decreasing northward to 15, 5.5 and 4.9 mm/yr, blended over
  10 km at the segment boundaries.
* **Paleoseismic sites** (`data/nz_alpine/paleo_sites.csv`):

  | site | events | RI [yr] | CV | SED [m] (range) |
  |---|---|---|---|---|
  | south | 13 | 268 | 0.40 | 7.5 (7.0 to 8.0) |
  | central | 14 | 249 | 0.23 | 7.1 (4.5 to 8.5) |
  | north | 4 | 413 | 0.25 | 4.0 (1.0 to 9.4) |

* **Observation model** (`stochseis/sites.py`): an event is recorded at a
  site if its slip on the nearest surface patch reaches 2 m (1 m at the
  north site, whose record includes events of about 1 m); events closer
  than 30 yr are merged, as a paleoseismic record cannot separate them.

![Slip rates, sites and large ruptures through time](results/r7/figures/sites_coarse_spacetime.png)

*Left: slip rate along the fault and the three sites. Right: M >= 7
ruptures over 10,000 yr of a calibrated run (bars: along-strike extent;
dots: hypocentres).*

## 2. Model class used here

Deficit-capped crack slip (`slip_mode = "local_cap"`), the hybrid size
rule (scale-free size hazard below `hazard_max_area_km2`, arrest by the
fault state above it), deficit-weighted nucleation, weak ETAS
clustering and the dip correction of crack amplitudes. Three other model
classes were tried and rejected on the constraints: crack slip set by
stress drop alone (site CV stays near 0.4 and above, north intervals too
long), slip equal to the local deficit (magnitude decouples from rupture
size, b of about 0), and strong clustering (branching ratio above about
0.3: irregular sites).

## 3. How the parameters shape a long fault

Realization sets vary one control at a time around a reference
calibration (`realization_sets.json`; variable-dip geometry, 2 km
patches, 50 realizations of 20,000 yr per case):

| set | control | cases |
|---|---|---|
| A | nucleation clock (exponent) | 3, 6, 12.3 (reference) |
| B | size rule (area threshold) | 100, 488 (reference), 2000 km^2 |
| C | quenched strength heterogeneity (50 km correlation) | ln-sigma 0 (reference), 0.5, 1.0 |
| D | barriers at the segment boundaries (passage control) | strength factor 1 (reference), 3, 10 |

![Nucleation clock: seismicity statistics](results/sets/figures/A_clock_ensemble_p1_seismicity.png)

*Set A. The nucleation clock changes only the timing: the
frequency-magnitude distribution, Omori decay and Bath gap (1.33 to 1.37)
are the same in all cases, while whole-fault M >= 7.5 recurrence goes
from CV 0.21 (reference) to 0.37 (soft clock) and mean intervals from 268
to 306 yr.*

![Size rule: seismicity statistics](results/sets/figures/B_size_ensemble_p1_seismicity.png)

*Set B. The size rule changes everything together: the
frequency-magnitude distribution (a plateau from M6.5 in the
characteristic case, near Gutenberg-Richter to M7.5 in the scale-free
case), aftershock productivity, the Bath gap (2.16, 1.34, 1.13) and
whole-fault recurrence (CV 0.30, 0.21, 0.76; the scale-free case has
many pairs of large events in short succession).*

![Strength heterogeneity: site recurrence and rupture sizes](results/sets/figures/C_barriers_ensemble_p2.png)

*Set C. Quenched barriers at 50 km scale make sites moderately less
regular (record-length CVs up to 0.28 to 0.29) and shorten north
intervals (318 to 342 yr), with fewer full-length ruptures; they do not
give the south and central sites different regularity.*

![Segment-boundary barriers: site recurrence and rupture sizes](results/sets/figures/D_boundaries_ensemble_p2.png)

*Set D. Barriers at the segment boundaries (the analogue of a jump or
passage probability on this single-strand fault; the Jacksons boundary
lies between the south and central sites) decouple the sites: the
fraction of central-site M >= 7.5 events that also rupture the south
site falls from 1.00 to 0.73 (factor 3) and 0.21 (factor 10), and
full-length ruptures disappear. But both sites become less regular
together (record-length CVs: south 0.26 and 0.36, central 0.29 and 0.34),
the north site becomes very irregular (0.50 to 0.53) with long intervals
(about 490 to 570 yr), and whole-fault recurrence becomes irregular (CV
0.50 and 0.78). Decoupling removes the regularizing effect of long
ruptures everywhere at once, so it does not produce a regular central
next to a less regular south record.*

![What each control does, sets A to D](results/sets/figures/controls.png)

*All four sets in one figure: each statistic against the cases of each
set, median and 5 to 95 percent over realizations (dashed: observed).
Record-length window CVs at the three sites, central RI and SED, b, the
excess of M >= 7.5 events, Bath gap, whole-fault M >= 7.5 CV, the
fraction of M >= 7.5 events spanning all three sites, and the fraction
of central-site M >= 7.5 events also rupturing the south site.*

The same picture emerges from the 900 parameter vectors of the
calibration rounds 5 to 7 (`parameter_effects.py`; standardized
regression coefficients, metric standard deviations per parameter
standard deviation; `results/sets/parameter_effects.md`):

* site CV is raised mostly by the area threshold of the size rule (+0.60
  to +0.63 at the south and central sites) and the arrest scale (+0.25 to
  +0.52);
* mean intervals and displacements are set by stress drop (+0.57 to
  +0.70), the nucleation clock (-0.34 to -0.63) and the initiation rate
  (-0.24 to -0.33);
* co-rupture of the south and central sites is controlled by the arrest
  scale (-0.82);
* the Bath gap falls with the branching ratio (-0.41), b (-0.35) and the
  area threshold (-0.52); the excess of large events falls with the area
  threshold (-0.69);
* slip roughness and stress-drop scatter have no effect above 0.1.

![Parameter effects pooled over the calibration rounds](results/sets/figures/parameter_effects.png)

Other findings on this fault, from the calibration rounds:

* Geometry and resolution make no difference in this model, in which
  geometry enters only through slip rates and slip amplitude; this says
  nothing about the role of geometry on the fault. The three geometries
  give the same site statistics, event statistics and co-rupture within sampling
  error, and 1 and 2 km patches agree within 10 yr, 0.02 in CV and 0.2 m
  (`results/full_campaign/`).
* Large ruptures fall into two populations, shorter than about 60 km
  (up to M7.4) and through-going 400 to 700 km (M7.9 to 8.4); the events
  recorded at the sites are almost all of the second kind.
* Hypocentres concentrate at the base of the fault, where the deficit
  left by tapering crack slip accumulates; nothing in the rules places
  them there.
* Site records are slip-predictable: displacement correlates with the
  preceding interval (0.55 to 0.86 depending on the calibration) and
  little with the following one. This follows from capping slip at the
  accumulated deficit and is not an independent prediction.
* The mean interval at the north site depends strongly on the detection
  threshold (depending on the calibration, 400 to 460 yr at 0.5 to 1 m,
  460 to 550 yr at 2 m, 750 to 850 yr at 4 m).

### 3.1 Typical sequences of contrasting cases

The panels below follow the layout used to compare the physics-based
models of the intercomparison: displacement, magnitude and interval
distributions at the three sites, the frequency-magnitude distribution,
hypocentre depths, rupture area against magnitude, and the site
statistics against the observations. Each page compares three cases
(variable-dip geometry, 2 km patches, 4 realizations of 20,000 yr per
case; `run_test.sh` redraws them from the 50-realization sets).
"Ensemble" curves and bands are over all realizations of a case; "best"
markers and curves show one realization of each case.

![Size rule: reference, characteristic, scale-free](results/cases/cases_size_statistics.png)

*Size rule. Characteristic sizes (area threshold 100 km^2): few moderate
events (a plateau from about M6.5), shorter intervals at the south and
central sites (about 220 yr) with smaller displacements (about 6 m), and
the strongest concentration of hypocentres at the base of the fault.
Scale-free sizes (2000 km^2): near Gutenberg-Richter statistics to M7.5,
broad interval distributions (CV about 0.40 at all sites), and longer,
more threshold-dependent north intervals (about 510 yr at 2 m). The
reference lies between them, with the most regular records (CV 0.18 to
0.19 at the south and central sites).*

![Space-time history of large ruptures, size rule](results/cases/cases_size_spacetime.png)

*M >= 7 ruptures over 10,000 yr of one realization per case (bars:
along-strike extent; dots: hypocentres, coloured by magnitude).*

![Clock and boundaries: reference, soft clock, strong segment-boundary barriers](results/cases/cases_timing_statistics.png)

*Nucleation clock and segment-boundary barriers. The soft clock
(exponent 3) keeps the size distribution of the reference but makes
intervals longer and more variable (about 300 yr, CV about 0.35) and
displacements larger (about 8 m). Strong barriers (factor 10) give
segment-bounded ruptures: the south and central sites record mostly
different events, both with CV about 0.34, and the north site has long,
irregular intervals (about 690 yr, CV 0.52).*

![Space-time history of large ruptures, clock and boundaries](results/cases/cases_timing_spacetime.png)

*Through-going ruptures in the reference and soft-clock cases; shorter,
more frequent, segment-bounded large ruptures with barriers at the
segment boundaries.*

## 4. The model tuned to the paleoseismic constraints

### 4.1 Calibration

Approximate Bayesian computation over the five configurations
(`run_full_campaign.sh`): 100 parameter vectors per round drawn from
priors, scored by the misfit of RI, CV and SED at the sites and the
b-value; the best 20 rerun as posterior ensembles. The accepted
parameter distributions are close to the priors: the site records select
the model class, not one parameter vector. Two calibrations are kept:

* **Reference (round 5,** `abc5_planar_l1.json`, `results/full_campaign/`):
  site envelope (fine configurations, 2 m, merged at 30 yr) south 261 yr /
  CV 0.37 / 6.8 m, central 269 / 0.35 / 6.9, north 546 / 0.37 / 4.8
  (about 440 to 490 yr at 1 m); Gutenberg-Richter to M7 with an excess of
  M7.3 to 8.0 events, Bath gap 1.43 to 1.47, whole-fault M >= 7.5 events
  every 171 to 177 yr (CV 0.63 to 0.65).
* **Regular sites (round 7,** `abc7_regularity.json`, `results/r7/`):
  area thresholds 50 to 500 km^2 and sharper nucleation clocks; best
  vector south 262 yr / 0.24 / 7.0 m, central 264 / 0.23 / 7.0, north
  417 / 0.32 / 4.1, at the cost of a characteristic size distribution
  (Gutenberg-Richter to about M6.8, then a plateau) and weak triggering.

A sensitivity round with stronger triggering (round 6, `abc6_bath.json`,
`results/r6/`) brings the Bath gap to about 1.0 but makes sites
irregular (CV 0.41 to 0.45) and lowers acceptance: regular sites and a
Bath gap of 1.2 are in tension in this model class.

![Site statistics of the reference calibration, three geometries](results/full_campaign/figures/sites_fine_statistics.png)

*Reference calibration, fine configurations: site displacement, magnitude
and interval distributions, frequency-magnitude distribution, hypocentre
depths, area-magnitude scaling, and the site statistics against the
observations.*

### 4.2 Matching records of the observed length

The observed CVs come from records of 4 to 14 events, and records of that
length drawn from the model are more regular than long runs (window CVs
about 0.07 lower). `record_match.py` therefore samples synthetic records
the way the real ones were collected (the last 13, 14 and 4 events at
the south, central and north sites before a common end time, every 100
yr) and counts how often they match the observed RI and CV at all three
sites at once (RI within two standard errors of the observed mean, CV
within two approximate standard errors). Mean match fraction per case
(50 realizations each):

| case | match | case | match | case | match | case | match |
|---|---|---|---|---|---|---|---|
| A soft clock | 1.5 % | B characteristic | 13 % | C reference | 16 % | D reference | 15 % |
| A medium clock | 8.5 % | B reference | 15 % | C weak barriers | 17 % | D boundaries x3 | 1.5 % |
| A reference | 16 % | B scale-free | 1.1 % | C strong barriers | 13 % | D boundaries x10 | 3.5 % |

![Record matching, set A](results/sets/figures/A_clock_ensemble_p4.png)

*Set A: RI and CV of synthetic records of the observed length at each
site, with the observations and their matching boxes (top), and the
fraction of record sets that match (bottom).*

* For scale: an ideal model with the observed interval and CV at each
  site and independent sites would match in about 71 percent of record
  sets (lognormal intervals). The best cases, at 16 to 17 percent, are
  consistent with the records but far from an ideal description.
* Mean intervals are easy to match once the budget is calibrated; CV
  discriminates between the cases.
* Regular models match the central record more often than the south one;
  irregular models do the reverse. The difference between the two observed
  CVs is itself only 1.1 to 1.7 standard errors, and published values for
  the southern record range from 0.33 to 0.44, so this is weak evidence
  against any case.
* Shared rupture is the stronger test, and was not used in the
  calibration. In paleoseismic reconstructions of the last 19 to 20
  earthquakes, 45 to 48 percent ruptured through the boundary between the
  South Westland and Central sections (Howarth et al., 2021, and later
  work; references in `docs/design.md`). Of the M >= 7.5 events that
  rupture the south or the central site, those rupturing both are 100
  percent in the reference case, 63 percent with barriers of factor 3
  and 12 percent with factor 10. The definitions differ (site slip here,
  dated evidence there), but the reference is far outside the sampling
  error of 20 events and factor 3 is within it. That case fails the joint
  match at the north site (7 percent), where a barrier was also placed.
* The best-matching record sets of the reference case are close to the
  observations in every number (south 238 yr / 0.35, central 254 / 0.24,
  north 443 / 0.26; observed 268 / 0.40, 249 / 0.23, 413 / 0.25).

### 4.3 Predictions for the model comparison

`predictions.py` pools all cases and weights every realization by the
fraction of its records that match the constraints, so model classes
contribute in proportion to how well they fit; the weighted ranges are
the behaviour to be expected from purely stochastic models consistent
with the paleoseismic records (sets A to D, 12 cases, 600 realizations,
effective sample size 261; `results/sets/predictions.md`). The reference,
characteristic and strength-barrier cases carry 10 to 14 percent of the
weight each, the medium clock 7 percent, and the soft clock, scale-free
sizes and segment-boundary barriers 1 to 3 percent.

| quantity | constraint-weighted median [5-95 %] | all realizations |
|---|---|---|
| RI south [yr] | 261 [219-283] | 264 [220-305] |
| RI central [yr] | 263 [223-282] | 263 [223-303] |
| RI north [yr] | 408 [310-486] | 420 [310-596] |
| CV south | 0.24 [0.19-0.35] | 0.25 [0.18-0.44] |
| CV central | 0.23 [0.18-0.32] | 0.26 [0.18-0.43] |
| CV north | 0.31 [0.25-0.44] | 0.33 [0.25-0.62] |
| SED central [m] | 6.98 [5.93-7.48] | 6.95 [5.94-8.06] |
| whole-fault M >= 7.5 mean interval [yr] | 262 [164-283] | 260 [107-305] |
| whole-fault M >= 7.5 CV | 0.24 [0.18-0.58] | 0.29 [0.18-0.79] |
| maximum magnitude | 8.33 [8.27-8.45] | 8.33 [8.20-8.45] |
| b below saturation | 1.10 [1.07-1.20] | 1.09 [1.05-1.19] |
| M >= 7.5 excess over b = 1 | 1.76 [1.41-8.53] | 1.70 [0.70-8.41] |
| Bath gap (M >= 6) | 1.33 [1.25-2.15] | 1.32 [1.14-2.14] |
| fraction of M >= 7.5 rupturing all three sites | 0.62 [0.08-0.75] | 0.61 [0.00-0.79] |
| M >= 7.5 at the central site also at the south site | 1.00 [0.72-1.00] | 0.99 [0.21-1.00] |

![Constraint-weighted predictions](results/sets/figures/predictions.png)

*Weighted distributions of each predicted quantity, stacked by case.*

Weighting by the constraints mainly removes the irregular cases (soft
clock, scale-free sizes) and narrows the upper tails of CV and
whole-fault irregularity. The constrained stochastic baseline predicts
regular large ruptures (whole-fault M >= 7.5 CV about 0.25), maximum
magnitudes of about 8.3, a moderate excess of large events over
Gutenberg-Richter, Bath gaps of 1.3 and more, and large ruptures that
mostly span the south and central sites together. The last of these
disagrees with the observed fraction of shared ruptures (section 4.2),
which was not a constraint; the predictions inherit that mismatch.

## 5. The analyses of the intercomparison, applied to stochseis

`intercomparison_figures.py` applies the analyses used to compare the
physics-based models of the intercomparison to stochseis catalogs, with
the same conventions: events of Mw > 7, site records of events with at
least 1 m of slip at the site (no merging of close events), rupture
extent from slip of at least 0.1 m, hypocentres at the nucleation patch.
Each case takes the place of one code; where a code has one catalog, a
case has several realizations, so the figures pool them and the passing
ratios carry 5 to 95 percent ranges. One addition: the conditional
probability of the next event at each site given the time since the
last one.

**Geometries and models.** The two geometries of the intercomparison are
the fully planar mesh and the dip-transition mesh (the segmented-transition
mesh: segments of constant dip joined by short transition zones). The
calibration and the realization sets of sections 3 and 4 used the planar
and the variable-dip mesh; `run_dip_transition.sh` reruns the models
shown here on the dip-transition mesh with their parameters unchanged
(`rerun_on_geometry.py` takes them from existing catalogs;
`run_on_geometry.sh` does the same for any mesh). stochseis is shown as
one code with three rows, and three control cases:

| row or case | model | realizations of 20,000 yr |
|---|---|---|
| planar | round-7 vector with the lowest misfit among those whose central-site CV is within 0.05 of the observed 0.23 (`select_vector.py`) | 5 |
| dip transition | best round-7 vector, the reference model of section 3 | 5 |
| dip transition, round 5 | best round-5 vector: less regular, closer to Gutenberg-Richter; brackets the regular calibration | 5 |
| controls: reference, scale-free sizes, segment-boundary barriers | as in section 3, on the dip-transition mesh | 20 each |

**Making everything.** `make_intercomparison_figures.sh` writes, into
`results/intercomparison/`, the figures numbered as on the intercomparison
poster (`fig6_<set>_magnitudes.png`, `fig7_<set>_extent.png`,
`fig8_<set>_passing.png`, `fig9_<set>_intervals.png`,
`fig10_<set>_displacements.png`, and `extra_<set>_conditional.png`; set:
`stochseis` for the rows with all realizations pooled, `stochseis_single`
with one realization per row, `controls`), the metrics tables
(`<set>_metrics.md`), `selection.txt` (which vector each row uses) and
`extra_controls_fmd.png` (frequency-magnitude distributions of the control
cases on both geometries). With `yes` as fourth argument it also builds
the package for the organisers, `export/` and the same folder as
`stochseis_intercomparison.tar.gz`: the figures, the data behind them
(event tables of all realizations, full slip of one realization per row),
a README, `read_example.py` (recomputes the statistics from the tables)
and `NOTE_for_organisers.md` (model, rows, conventions, results,
limitations). The figures and the package are not stored in the
repository; the note is.

**Results** (rows, all realizations pooled, 90,000 yr each; 28 November
2026):

| | planar | dip transition | dip transition, round 5 | observed |
|---|---|---|---|---|
| RI / CV / SED, south | 263 yr / 0.14 / 7.1 m | 265 yr / 0.22 / 7.0 m | 288 yr / 0.35 / 7.3 m | 268 yr / 0.40 / 7.5 m |
| RI / CV / SED, central | 257 yr / 0.19 / 6.9 m | 269 yr / 0.18 / 7.0 m | 288 yr / 0.35 / 7.2 m | 249 yr / 0.23 / 7.1 m |
| RI / CV / SED, north | 479 yr / 0.33 / 4.4 m | 445 yr / 0.32 / 4.2 m | 397 yr / 0.34 / 3.7 m | 413 yr / 0.25 / 4.0 m |
| Mw > 7 events per 10,000 yr | 41 | 53 | 95 | |
| median rupture length (Mw > 7) | 544 km | 552 km | 40 km | |
| central-site events also rupturing the south site | 0.99 | 0.99 | 0.91 | |
| passing at A, from the south / north (35 km; ruptures reaching) | 0.99 (175) / 0.99 (171) | 0.97 (189) / 0.97 (154) | 0.83 (160) / 0.87 (198) | |
| passing at B, from the south / north (35 km; ruptures reaching) | 0.41 (288) / 0.88 (16) | 0.61 (308) / 0.80 (5) | 0.65 (280) / 0.83 (23) | |
| P(event within 50 yr) after 309 yr, south / central / north | - / 0.80 / 0.04 | 0.99 / 0.99 / 0.24 | 0.42 / 0.39 / 0.22 | |

* The geometry change makes no difference beyond sampling, as expected
  for a model in which geometry enters only through slip rates and slip
  amplitude: the reference model gives site CVs of 0.21 at the south and central sites on the
  variable-dip mesh (50 realizations) and on the dip-transition mesh (20
  realizations).
* The regular rows are close to the central record and more regular than
  the south record; the round-5 row is the reverse. The south and
  central sites share 91 to 99 percent of their large ruptures in every
  row, against 45 to 48 percent of earthquakes in the paleoseismic record
  (definitions differ, section 4.2).
* Boundary A stops almost nothing in the regular rows; boundary B stops
  35 to 60 percent of the ruptures arriving from the south. Few ruptures
  reach B from the north (5 to 23 in 90,000 yr), so those ratios are not
  constrained.
* The conditional probability of an event within 50 yr after 309 yr
  without one separates the rows most (0.99 against about 0.4 at the
  south and central sites); '-' marks fewer than 5 intervals that long.
* Controls on the dip-transition mesh: scale-free sizes give short
  (median 36 km), four times more frequent Mw > 7 ruptures and irregular
  sites (CV 0.41 to 0.42); segment-boundary barriers confine ruptures to
  segments, decouple the south and central sites (0.22 shared) while
  making both irregular (0.36 and 0.34), and leave the north site almost
  unreached.

Boundaries A and B are taken as the segment ends at Jacksons and Springs
Junction (`--boundary` changes them), an assumption; the positions used
for the physics-based models may differ.

**Illustration.** The figures stored here are from an earlier test, not
from the runs above: five contrasting cases (reference, characteristic,
scale-free, soft clock, segment-boundary barriers) on a planar geometry
reconstructed from the paleoseismic sites (a 755 km plane dipping 50
degrees to 20 km depth; the same 4,901 patches at 2 km as the provided
planar mesh), 2 realizations of 20,000 yr per case, drawn with an earlier
version of the figure script (files `planar_*`).

![Rupture extent through time](results/intercomparison/planar_extent.png)

*Rupture extent through time (one realization per case, last 10 kyr):
through-going ruptures in the reference, characteristic and soft-clock
cases, many partial ruptures with scale-free sizes, segment-bounded
ruptures with barriers at the segment boundaries.*

![Passing ratios at boundaries A and B](results/intercomparison/planar_passing.png)

*Passing ratios. Boundary A (Jacksons) passes 94 to 100 percent of the
ruptures that reach it in the reference, characteristic and soft-clock
cases, about 60 percent with scale-free sizes, and 16 percent of those
coming from the north with segment-boundary barriers. Boundary B (Springs
Junction, close to the north site on this geometry) passes a third to a
half of the ruptures from the south (0.33 to 0.57); few ruptures reach it
from the north (the numbers under the bars), so those ratios are poorly
constrained.*

![Conditional probability of the next site event](results/intercomparison/planar_conditional.png)

*Probability of the next recorded event within 50 yr, given the time
since the last one. Grey: a normal renewal model with the paleoseismic
mean and standard deviation. With the same mean intervals, the regular
cases are far more time-predictable than the observed spread implies:
at the south and central sites the probability rises from near 0 to 1
within about 100 yr. The dotted line marks 309 yr (since 1717; whether
that was the last event at each site is to be checked).*

From the same test: site magnitudes ([figure](results/intercomparison/planar_magnitudes.png)),
site intervals ([figure](results/intercomparison/planar_intervals.png)),
displacements ([figure](results/intercomparison/planar_displacements.png))
and the metrics of all five cases
([`planar_metrics.md`](results/intercomparison/planar_metrics.md)).

**Exchanging catalogs.** `export_catalog.py` writes stochseis catalogs as
plain tables for other groups: one row per Mw >= 7 rupture (time, Mw,
moment, hypocentre in NZTM and depth, along-strike start and end, length,
area, mean and maximum slip, triggering parent, slip at each site), and
with `--patch-slip` the full slip distributions (event, patch, slip) with
a patch table (NZTM coordinates, depth, along-strike and down-dip
position, area, slip rate). Slip is on the stochseis patch grid, not on
the triangles of the provided meshes; the patch table gives what is
needed to map it. `intercomparison_export_README.md` (copied into the
package as `README.md`) describes every column, and
`intercomparison_read_example.py` (in the package as `read_example.py`,
numpy only) recomputes the site statistics and passing ratios from the
tables.

**Assessing differences between the models.** Recurrence intervals and
displacements were tuned in every model, so their agreement says little.
More informative comparisons:

1. *Place each code inside the stochastic range.* For each emergent
   statistic (site magnitudes, rupture lengths, passing ratios, co-rupture
   of sites, hypocentre locations), compare a code's value with the
   constraint-weighted distribution of the stochastic ensemble. A value
   inside it does not distinguish that code from a model without physics;
   a value outside it is what the code's physics adds.
2. *Compare at equal catalog length.* Statistics from one 10,000 to
   20,000 yr catalog carry sampling noise. Draw windows of each code's run
   length from the stochastic realizations to obtain the spread expected
   from sampling alone; differences between codes smaller than that
   spread are not resolved (the passing ratios from the north at B are an
   example).
3. *Measure distances between distributions.* For each statistic, a
   distance between distributions (for example Kolmogorov-Smirnov or
   Wasserstein) between every pair of codes, against the distance between
   two realizations of the same stochastic case, gives a matrix of which
   codes differ beyond sampling, and a grouping of codes by behaviour.
4. *Compare conditional and state-dependent statistics.* Whether passing
   at a boundary depends on the time since the far side last ruptured,
   how long after a partial rupture the adjacent segment follows, and
   where hypocentres sit relative to the dip change are the statistics
   most directly set by the physics (stress state and transfer) and least
   by the tuning.
5. *Compare forecasts.* The conditional probability of the next event at
   each site, given the time since the last one, differs between models
   with the same mean interval and is the quantity that matters for
   hazard; the time elapsed since 1717 makes it concrete.

## 6. Open points for the comparison with physics-based simulators

A simulator demonstrates something beyond this baseline if it matches the
paleoseismic records together with:

* rupture through the boundary between the South Westland and Central
  sections in about half of the large earthquakes, without a barrier put
  in by hand (section 4.2);
* regular sites with near-Gutenberg-Richter statistics and standard
  aftershock sequences (here, regular sites come with characteristic
  sizes and weak triggering);
* a mechanism for the controls this model imposes: the nucleation clock,
  the size rule and the deficit cap on slip.

Statistics a simulator can be checked against: hypocentres near the base
of the seismogenic zone and the ranges in section 4.3.

## 7. Running

From the repository root, with the meshes in `data/nz_alpine/`:

    # set D, the control summary, pooled predictions and parameter effects (results/sets)
    examples/nz_alpine/run_test.sh $NR_CPUS alpine_sets 50 20000 alpine_full alpine_r6 alpine_r7

    # the realization sets A to D from scratch (about 12 core-hours) and their figure pages
    examples/nz_alpine/run_realization_sets.sh $NR_CPUS alpine_sets 50 20000

    # a calibration campaign (ABC, posterior ensembles, summaries, figures)
    examples/nz_alpine/run_full_campaign.sh $NR_CPUS alpine_r7 100 3 10000 20 5 20000 \
        "planar_coarse variable_dip_coarse" examples/nz_alpine/abc7_regularity.json

    # the intercomparison package: models on the dip-transition mesh (about 2 to 3 core-hours), then
    # poster rows, control figures, data, note and tar file (into results/intercomparison)
    examples/nz_alpine/run_dip_transition.sh $NR_CPUS alpine_dip_transition
    # the control cases on the planar mesh as well, for the frequency-magnitude comparison (about 1 core-hour)
    examples/nz_alpine/run_on_geometry.sh $NR_CPUS alpine_planar data/nz_alpine/alpine_planar_1km_26Jan.stl 40 controls
    examples/nz_alpine/make_intercomparison_figures.sh alpine_r7 alpine_sets examples/nz_alpine/results/intercomparison yes

    # the same analyses for any other choice of cases
    python3 examples/nz_alpine/intercomparison_figures.py out/prefix label dir[:vNNNN[_sS]] ... --title "..."

    # quick end-to-end checks (minutes)
    examples/nz_alpine/run_realization_sets.sh 1 alpine_sets_smoke 2 3000 A_clock
    examples/nz_alpine/run_full_campaign.sh 1 alpine_smoke 2 1 800 1 1 1000

Specs: `abc5_planar_l1.json` (reference calibration), `abc6_bath.json`,
`abc7_regularity.json`, `campaign_configs.json` (geometry and patch size
per configuration), `realization_sets.json` (sets A to D).

Scripts:

* campaign: `run_full_campaign.sh`, `make_campaign_specs.py`,
  `abc_scoring.py` (shared scoring), `abc_accept.py`,
  `make_posterior_spec.py`, `campaign_summary.py`;
* realization sets: `run_realization_sets.sh`,
  `make_realization_specs.py`;
* figure pages: `overview_figures.py` (page 1: seismicity statistics and
  recurrence), `nz_page.py` (page 2: site records in record-length
  windows, rupture patterns and sizes), `site_analysis.py` (page 3:
  intercomparison panels), `intercomparison_figures.py` (the analyses
  of the intercomparison with its conventions; all of them at once with
  `make_intercomparison_figures.sh`; `select_vector.py` picks a posterior
  vector by site CV; `run_on_geometry.sh`, `run_dip_transition.sh` and
  `rerun_on_geometry.py` rerun models on another geometry;
  `fmd_comparison.py` compares frequency-magnitude distributions of cases
  across geometries), `export_catalog.py`
  (plain tables for exchange), `record_match.py` (page 4: matching records
  of the observed length), `spectrum_figures.py` (cases side by side);
* synthesis: `control_summary.py`, `predictions.py`,
  `parameter_effects.py` (parameter effects pooled over ABC rounds),
  `decompose_site_cv.py` (sources of site variability in one catalog).

A case is given to the figure scripts as a directory of catalogs, one
design vector of it (`dir:v0001`) or one realization (`dir:v0001_s5`).

Results kept in `results/`: `full_campaign/` (round 5, five
configurations, with `merge30/` tables), `r6/`, `r7/`, `sets/` (realization
sets: page-2, page-3 and page-4 tables, predictions, figures), `cases/`
(site and seismicity panels of contrasting cases).
