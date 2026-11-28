# stochseis: a stochastic baseline for the Alpine Fault simulator intercomparison

Thorsten Becker (Jackson School of Geosciences, The University of Texas
at Austin). Code and analysis written by Claude (Anthropic) with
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
  rows use the parameters calibrated on the variable-dip mesh unchanged
  (in our tests, site and event statistics on the variable-dip and the
  dip-transition meshes agreed within sampling error).
* **Rows:**
  * *dip transition*: the best-ranked vector of a calibration that favours
    regular site records (stress drop 9.8 MPa, b = 1.07, ETAS branching
    ratio 0.13, area threshold of the size rule 488 km^2, strong
    preference of nucleation for high deficit);
  * *planar*: from the same calibration, the vector with the lowest
    misfit among those whose central-site CV is within 0.05 of the
    observed 0.23; the choice is recorded in `selection.txt`. The planar
    geometry gives more regular records than the non-planar one for this
    model class: the selected vector, which also has the lowest misfit of
    all planar vectors, still has a central CV of 0.19 and a south CV of
    0.14;
  * *dip transition, round 5*: the best vector of a broader calibration that
    does not favour regularity (closer to Gutenberg-Richter statistics, Bath
    gap about 1.4, site CVs about 0.35 at both the south and central
    sites). It brackets the first: the stochastic model can match the
    regular central record or the less regular south record, but not
    both, because the two sites share nearly all large ruptures.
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

Rows to insert in the intercomparison figures (`stochseis_*`: all
realizations; `stochseis_single_*`: one realization):

| file | intercomparison figure |
|---|---|
| `*_magnitudes.png` | magnitudes of the events recorded at each site |
| `*_extent.png` | along-strike rupture extent through time, hypocentres coloured by depth |
| `*_passing.png` | passing ratios at boundaries A and B, by direction, 35 and 70 km |
| `*_intervals.png` | inter-event times at each site against the paleoseismic RI |
| `*_displacements.png` | single-event displacements at each site against the paleoseismic SED |
| `*_conditional.png` | (additional) probability of the next event within 50 yr given the time since the last one |
| `*_metrics.md` | all numbers below |

`controls_*` shows, on the dip-transition geometry, what two of the model's
controls do: scale-free rupture sizes (ruptures stop at random at all
sizes) and barriers at the segment boundaries, against the calibrated
reference.

## 4. Results (all realizations; one-realization values in `stochseis_single_metrics.md`)

To be completed from `stochseis_metrics.md` once the dip-transition runs
are done (TBD).

| | planar | dip transition | dip transition, round 5 | observed |
|---|---|---|---|---|
| RI / CV / SED, south | 263 yr / 0.14 / 7.1 m | TBD | TBD | 268 yr / 0.40 / 7.5 m |
| RI / CV / SED, central | 257 yr / 0.19 / 6.9 m | TBD | TBD | 249 yr / 0.23 / 7.1 m |
| RI / CV / SED, north | 479 yr / 0.33 / 4.4 m | TBD | TBD | 413 yr / 0.25 / 4.0 m |
| median Mw of events recorded at the sites | 8.27 to 8.29 | TBD | TBD | |
| Mw > 7 events per 10,000 yr | 41 | TBD | TBD | |
| median rupture length (Mw > 7) | 544 km | TBD | TBD | |
| central-site events also rupturing the south site | 0.99 | TBD | TBD | |
| passing at A, from the south / north (35 km; ruptures reaching) | 0.99 (175) / 0.99 (171) | TBD | TBD | |
| passing at B, from the south / north (35 km; ruptures reaching) | 0.41 (288) / 0.88 (16) | TBD | TBD | |
| intervals longer than 309 yr, south / central / north | 0.01 / 0.01 / 0.74 | TBD | TBD | |
| P(event within 50 yr) after 309 yr, south / central / north | - / 0.80 / 0.04 | TBD | TBD | |

'-': fewer than 5 intervals that long.

Observations: TBD.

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
rupture lengths, passing ratios, co-rupture of sites, hypocentre
locations, conditional probabilities), and judging each simulator's value
against the range of the stochastic ensemble computed for a catalog of
the same length. A value inside that range does not distinguish the
simulator from a model without physics; a value outside it is what its
physics adds. We can compute these ranges for any statistic and catalog
length you choose.

## 8. Questions for the organisers

1. The positions and zone widths of boundaries A and B.
2. A preferred exchange format for catalogs, if different from section 6.
