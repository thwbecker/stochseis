# stochseis

A stochastic earthquake-sequence generator for faults and fault systems,
intended as a baseline against which physics-based earthquake cycle
simulators can be measured. It produces long synthetic catalogs with
slip distributions from a few rules and a slip budget, without friction,
stress transfer or dynamics. When such a model, tuned to the same
constraints, reproduces an observation, that observation does not by
itself require the physics of a simulator; where it fails, the
simulator has something to show.

## Authorship

The code, tests and documentation in this repository were written by
Claude (Anthropic's AI model, Claude Opus 5.5) in a chat session with
Thorsten Becker (UT Austin), who specified the scientific goals, made the
modelling decisions and reviewed the results. The code has been tested
as described below but has not been reviewed line by line by a human;
please treat results accordingly. References in `docs/design.md` were
written from memory and have not all been checked against the
literature. Copyright and license: see the end of this file.

## Philosophy

* **A null hypothesis for simulators.** Physics-based earthquake cycle
  simulators produce long catalogs from friction, stress transfer and
  dynamics. stochseis asks how much of what they produce follows from
  simpler ingredients: a slip budget, a rule for where ruptures start, a
  rule for where they stop, and clustering. Features that the stochastic
  model reproduces once it is tuned to the same constraints do not by
  themselves demonstrate the physics; features it cannot reproduce are
  where simulators show something.
* **Few rules, few parameters.** The rules are generic: they describe any
  fault, use no site-specific features, and are described by as few
  parameters as possible. A mismatch with an observation is a result, not
  a reason to add a rule. Where two formulations give the same result, the one with
  fewer parameters and the faster run is kept.
* **Same constraints, same observation model.** Models are compared with
  data the way the data were collected: synthetic paleoseismic records
  use a detection threshold, merge events too close to separate, and
  have the length of the real records.
* **Ensembles, not single runs.** Every statement is checked over many
  realizations; single catalogs are used only as illustrations.
* **A range, not a best fit.** The constraints select a class of models
  rather than one parameter vector; predictions are therefore given as
  the range of behaviour of all models consistent with the constraints,
  weighted by how well they match.

## What the code does

A fault (planar, segmented, or a triangulated surface such as the
Alpine Fault meshes) is divided into patches of 1 to 2 km. On it:

* **Loading and state.** Every patch accumulates slip deficit at its
  long-term slip rate; earthquakes release it. The deficit is the state
  of the fault, and the budget closes: over long runs released moment
  equals loaded moment.
* **Nucleation.** Background earthquakes start at a rate set by the
  budget, preferentially where the deficit is high; the exponent of that
  dependence (`nucleation_exponent`) acts as a renewal clock, from
  Poisson-like to strongly time-predictable.
* **Clustering.** Each event triggers aftershocks (ETAS, Omori decay,
  productivity scaling with magnitude, `branching_ratio`).
* **Rupture growth and arrest.** A rupture grows outward from its
  hypocentre over neighbouring patches. At each step it may stop: by a
  scale-free size hazard (Gutenberg-Richter, `b_value`), and wherever the
  fault is not ready, i.e. where the deficit is small compared with the
  slip the growing rupture would need (`arrest_scale`). With the hybrid
  size rule (`hazard_max_area_km2`), ruptures larger than a threshold
  area stop only where the fault is not ready. Optional quenched
  structure: a strength field, barriers at segment boundaries, and a
  persistent hierarchy of nested patches.
* **Slip.** Each rupture receives a crack-shaped slip distribution set by
  its stress drop, with self-affine roughness, optionally capped patch by
  patch at the local deficit (`slip_mode = "local_cap"`); a dip
  correction accounts for dipping faults.
* **Outputs.** Catalogs with event times, magnitudes, geometry and slip
  distributions, and analysis tools for frequency-magnitude statistics,
  aftershock statistics (Omori, Bath), recurrence at points and on the
  whole fault, synthetic paleoseismic records, and comparisons with
  observations.

`docs/design.md` gives the rules and their justification in detail.

## What we have learned

Results come from the single fault (`examples/single_fault/`, 10
realizations of 10,000 yr per case) and the Alpine Fault
(`examples/nz_alpine/`, 50 realizations of 20,000 yr per case and 900
calibration runs). `docs/design.md`, sections 1.1 and 1.2, gives the
evidence rule by rule.

**Three simple rules carry most of the content:** a slip budget; ruptures
that stop at random while small and only where the fault is not ready once
large; and self-similar triggering.

1. **What is put in.** Gutenberg-Richter comes from the random stopping
   rule and Omori decay from the triggering kernel. Both are inputs;
   ruptures stopped only by the fault state give characteristic sizes
   instead, with or without quenched heterogeneity. Reproducing them is
   not evidence for the model.
2. **What follows.**
   * Displacement divided by recurrence interval equals the slip rate,
     with no free parameter; the three Alpine Fault records satisfy this
     within about 5 percent.
   * Bath's law emerges from Gutenberg-Richter and triggering, as
     Helmstetter and Sornette (2003) showed; the mean gap depends on the
     branching ratio (1.43 to 1.01 for 0.2 to 0.8), and is larger, about 2,
     for ruptures that span an isolated fault.
   * Foreshocks occur above chance from the same triggering.
   * Large events become characteristic when they stop only at fault that
     is not ready, and quasi-periodic when they fill the fault (M >= 7
     events with the defaults: CV 0.38 on a 100 km fault, 0.82 on a 200 km
     one).
3. **What controls regularity.** The crossover size of the stopping rule,
   how strongly nucleation favours accumulated deficit, and clustering.
   The second acts mainly on timing (CV at points 0.63 to 0.51 on the
   single fault, with b, Bath gap and size distribution unchanged). At
   points on a long fault, a CV well below 0.4 also needed slip limited by
   the local deficit.
4. **Regular records and a standard Bath gap are hard to combine** in this
   model: the regular Alpine calibrations have mean gaps of 1.3 and more.
   Part of this is structural for a single isolated fault.
5. **Alpine Fault: consistent, but a partial match.** Ten parameters were
   varied against ten numbers. The regular models match all three records
   at once in about 16 percent of synthetic record sets, irregular ones in
   about 1 percent; an ideal model with the observed intervals and CVs
   would pass the same test in about 71 percent.
6. **Alpine Fault: the clearest mismatch is shared rupture.** In
   paleoseismic reconstructions, 45 to 48 percent of the last 19 to 20
   earthquakes ruptured through the boundary between the South Westland
   and Central sections (Howarth et al., 2021, and later work). In the
   reference model every M >= 7.5 event that ruptures one of the two sites
   ruptures both. Barriers of moderate strength (factor 3) at all segment
   boundaries bring this to 63 percent, within sampling error of the
   observations, but the barriers are put in by hand and the north record
   is then not matched. They are a sensitivity test, not part of the
   baseline. Regular sites together with rupture through that boundary
   about half the time is something the baseline does not produce, and
   therefore where physics-based simulators can show their value.
7. **What should not be concluded.** The difference between the regular
   central (CV 0.23) and less regular south (0.40) record is 1.1 to 1.7
   standard errors, too weak to reject a model. Results do not depend on
   fault geometry because geometry enters the model only through slip
   rates and slip amplitude, not because it is unimportant for the fault.
   Slip-predictable records follow directly from capping slip at the
   deficit. That a rupture's final size is not set at nucleation is an
   assumption of the growth rule.

The ingredients are known as point processes: stress release models
(Vere-Jones, 1978), long-term fault memory (Neely et al., 2022), and their
combination with short-term triggering (Schoenberg and Bolt, 2000).
stochseis adds finite ruptures with slip on a fault surface.

## Examples

* `examples/single_fault/`: a single planar strike-slip fault; how a few
  parameters change Gutenberg-Richter statistics, Omori decay, Bath's
  law and recurrence, with spreads from several realizations and example
  slip distributions; the development experiments E1 to E23.
* `examples/nz_alpine/`: the Alpine Fault, New Zealand (three mesh
  geometries, segment slip rates, three paleoseismic sites); how the
  parameters, including barriers at segment boundaries, change the
  behaviour of a long fault, the model tuned to the paleoseismic
  constraints of the simulator comparison, with predictions, and the
  analyses of that comparison applied to stochseis on its two geometries
  (fully planar and dip transition), with a package of figures, data and
  a note for its organisers.
* Planned: UCERF3 fault sections (a network of connected faults), and
  later a fault system represented only probabilistically
  (`docs/networks.md`).

Each example folder has a `README.md` with the results and figures and a
`run_test.sh` that reproduces them.

## Requirements and installation

Python 3.10 or later, numpy (1.22 or later), scipy (1.10 or later),
matplotlib; pytest for the tests; optionally cutde for the half-space
checks in `examples/checks/`. No compiled code.

    python3 -m pip install --user -e ".[test]"     # or set PYTHONPATH to the repository root
    python3 -m pytest tests                          # 52 tests, about a minute

    # one run with defaults, 1500 years, seed 3, and its figures
    python3 -m stochseis.cli run - cat.npz --set duration_yr=1500 seed=3 --summary cat.json
    python3 -m stochseis.cli analyze cat.npz --plots plots/

    # a sweep (parameters and seeds from a JSON spec) on four processes
    python3 -m stochseis.cli sweep examples/single_fault/specs/parameter_overview.json sweep_out --nproc 4

From Python:

```python
from stochseis import Params, run
from stochseis import analysis, plots

cat = run(Params(duration_yr=1000, seed=1))
m = analysis.summary_metrics(cat)        # dict of scalar diagnostics
plots.summary_figure(cat, "summary.png")
cat.save("cat.npz")
```

A 1500-year catalog on a 200 x 15 km fault at 1 km patches (about
160,000 events above M3) takes under a minute on one core. Sweeps run
their members as independent processes; they can be interrupted and
restarted.

## Layout

```
stochseis/          the package
  params.py         all parameters, JSON I/O
  geometry.py       fault patch graph, planar and segmented builders, segment slip rates
  mesh.py           triangulated surfaces (STL) to patch grids
  stiffness.py      spectral static stiffness, crack solutions
  dipcorr.py        dip and rake correction of crack amplitudes
  randomfield.py    von Karman random fields
  hierarchy.py      persistent hierarchical patch structure
  slip.py           slip distribution of a rupture
  rupture.py        growth, admission and arrest
  state.py          slip deficit and stress
  etas.py           aftershock times, locations, productivity
  simulator.py      event-driven simulation and budget calibration
  catalog.py        catalog container and file format
  sites.py          synthetic paleoseismic records
  analysis.py       statistics
  plots.py          figures
  cli.py            run / analyze / sweep
tests/              pytest suite
docs/               design, parameters, analysis, development log, network design
examples/
  quickstart.py
  checks/           half-space comparison and dip-correction table
  single_fault/     README, run_test.sh, overview spec and figures, experiments E1-E23
  nz_alpine/        README, run_test.sh, scripts, specs, results
data/nz_alpine/     Alpine Fault inputs (sites, segments; meshes not included)
```

## Documentation

* `docs/design.md`: core assumptions, the rules, parameter provenance,
  known limitations and references.
* `docs/parameters.md`: every parameter with its default and role.
* `docs/analysis.md`: the statistics and figures.
* `docs/experiments.md`: the development log of the single-fault
  experiments (E1 to E23), with settings, results and the specs that
  reproduce them.
* `docs/networks.md`: design for 3-D geometries, fault networks, UCERF3
  and probabilistic networks.
* `HANDOFF.md`: decisions and their reasons, rejected alternatives, open
  issues; `ROADMAP.md`: next steps.

## Output

`Catalog.save` writes one `.npz` file with the event table (time,
magnitude, moment, centroid, extent, mean and maximum slip, stress drop,
rupture duration and speed, arrest code, ETAS parent and generation),
the slip distributions of events above `store_slip_min_mag`, the fault
geometry, the released slip per patch, the parameters and run metadata.
`Catalog.load` restores it.

## Copyright and license

Copyright (C) 2026 Thorsten Becker (thwbecker@post.harvard.edu).

The code, tests and documentation were written by Claude, an AI model
developed by Anthropic (Claude Opus 5.5), working with Thorsten Becker
(Jackson School of Geosciences, The University of Texas at Austin), who
directed the work. As an AI model cannot hold copyright, the copyright is
held by Thorsten Becker; Claude's authorship is acknowledged here and in
the header of each source file.

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the
Free Software Foundation, either version 3 of the License, or (at your
option) any later version.

This program is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
Public License for more details.

You should have received a copy of the GNU General Public License along
with this program (`LICENSE`). If not, see <https://www.gnu.org/licenses/>.

The Alpine Fault inputs in `data/nz_alpine/` were provided by the
organisers of the simulator intercomparison and are subject to their
terms; they are not covered by this license.
