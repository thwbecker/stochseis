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

* **Geometries:** the provided planar and non-planar (variable-dip) meshes,
  resampled onto 2 km patches; segment slip rates as provided.
* **Calibration:** approximate Bayesian computation against the mean
  recurrence interval (RI), its coefficient of variation (CV) and the
  single-event displacement (SED) at the three paleoseismic sites, and
  the b-value of the frequency-magnitude distribution; 100 parameter
  vectors per geometry, the best 20 rerun as posterior ensembles.
* **Rows:**
  * *non-planar*: the best-ranked vector of a calibration that favours
    regular site records (stress drop 9.8 MPa, b = 1.07, ETAS branching
    ratio 0.13, area threshold of the size rule 488 km^2, strong
    preference of nucleation for high deficit);
  * *planar*: from the same calibration, the vector with the lowest
    misfit among those whose central-site CV is within 0.05 of the
    observed 0.23 (the best-ranked planar vector is more regular than the
    records, central CV about 0.15); the choice is recorded in
    `selection.txt`;
  * *non-planar, round 5*: the best vector of a broader calibration that
    does not favour regularity (closer to Gutenberg-Richter statistics, Bath
    gap about 1.4, site CVs about 0.35 at both the south and central
    sites). It brackets the first: the stochastic model can match the
    regular central record or the less regular south record, but not
    both, because the two sites share nearly all large ruptures.
  * All parameters are listed in the `*_info.txt` files of the exported
    catalogs.
* **Catalog length:** 5 realizations of 20,000 yr per geometry, analysed
  after a 2,000 yr burn-in. Rows labelled "all realizations" pool the
  five (90,000 yr); rows labelled "one realization" use one (18,000 yr),
  comparable to a single catalog of a simulator.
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

## 3. Figures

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

`controls_*` shows, on the non-planar geometry, what two of the model's
controls do: scale-free rupture sizes (ruptures stop at random at all
sizes) and barriers at the segment boundaries, against the calibrated
reference.

## 4. Results (all realizations; one-realization values in `stochseis_single_metrics.md`)

The non-planar column is final; the planar and round-5 columns are to
be completed from `stochseis_metrics.md` of the current figures (marked
TBD).

| | planar | non-planar | non-planar, round 5 | observed |
|---|---|---|---|---|
| RI / CV / SED, south | TBD | 264 yr / 0.24 / 7.0 m | TBD | 268 yr / 0.40 / 7.5 m |
| RI / CV / SED, central | TBD | 270 yr / 0.23 / 7.1 m | TBD | 249 yr / 0.23 / 7.1 m |
| RI / CV / SED, north | TBD | 407 yr / 0.32 / 4.0 m | TBD | 413 yr / 0.25 / 4.0 m |
| median Mw of events recorded at the sites | TBD | 8.24 to 8.26 | TBD | |
| Mw > 7 events per 10,000 yr | TBD | 56 | TBD | |
| median rupture length (Mw > 7) | TBD | 537 km | TBD | |
| central-site events also rupturing the south site | TBD | 0.97 | TBD | |
| passing at A, from the south / north (35 km) | TBD | 0.98 / 0.95 | TBD | |
| passing at B, from the south / north (35 km) | TBD | 0.53 / 0.50 | TBD | |
| P(event within 50 yr) after 309 yr, south / central / north | TBD | 0.96 / 0.97 / 0.25 | TBD | |

* RI and SED match by construction. CV is not imposed site by site; the
  non-planar model matches the central record (0.23) and is more regular
  than the south record (0.24 against 0.40), as is every model we have
  tested: in our ensembles the south and central sites share nearly all
  large ruptures, which makes their records equally regular. The round-5
  row shows the other side of this trade-off.
* The events recorded at the sites are almost all long, through-going
  ruptures of Mw 8.2 to 8.3. Boundary A stops almost nothing; boundary B
  stops about half of the ruptures arriving from the south (0.53). Few
  ruptures reach B from the north (see the counts in the passing figure
  and the metrics), so those ratios are poorly constrained; in a single
  18,000 yr realization there may be none.
* The calibrated model is strongly time-predictable: at the south and
  central sites only 22 percent of intervals exceed 309 yr (the time
  since 1717), and the conditional probability of an event in the next
  50 yr after 309 yr is 0.96 to 0.97. Models with the same mean RI can
  differ strongly here.
* Controls (non-planar): with scale-free sizes, ruptures are short
  (median 36 km), Mw > 7 events four times as frequent, sites irregular
  (CV 0.43 to 0.44), and boundary A passes about 60 percent; with
  barriers at the segment boundaries, ruptures are bounded by segments,
  the south and central sites decouple (0.21 shared) but become
  irregular, and the north site is rarely reached by Mw > 7 ruptures with
  1 m of slip (RI about 1,800 yr).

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

## 6. Exported catalogs (`export/`)

Per catalog: `*_events.csv`, one row per Mw >= 7 rupture: event id,
time [yr], Mw, M0 [N m], hypocentre x, y [m, NZTM] and depth [m],
along-strike start and end of the patches with slip >= 0.1 m [km from
the southern end], length [km], area [km^2], mean and maximum slip [m],
ETAS parent (-1: background event), slip [m] at the south, central and
north sites. `*_patches.csv`: patch id, x, y, depth [m], along-strike and
down-dip position [km], area [m^2], slip rate [mm/yr]. `*_slip.csv`:
event id, patch id, slip [m] for every slipping patch of the exported
events. `*_info.txt`: geometry, duration, definitions and all model
parameters. No burn-in has been removed in the export.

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
2. Which mesh is the "non-planar" geometry of the comparison: we used the
   variable-dip mesh; a segmented-transition mesh with abrupt dip changes
   at the segment ends was also provided.
3. A preferred exchange format for catalogs, if different from section 6.
