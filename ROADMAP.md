# Roadmap

State as of 21 December 2026. Earlier steps (budget-control regime,
deficit-weighted nucleation, stress state, moment-length scaling, the
Alpine calibration rounds) are complete and documented in
`docs/experiments.md` and `examples/nz_alpine/README.md`; their history is
in git.

## Done

1. Single-fault parameter overview (`examples/single_fault/run_test.sh`;
   branching ratio, nucleation clock, size rule; 10 realizations of
   10,000 yr per case; 5 November 2026).
2. Alpine realization sets A to D, control summary, pooled
   constraint-weighted predictions, parameter effects over the ABC rounds
   (`examples/nz_alpine/run_test.sh`; 5 November 2026).
3. Intercomparison package (late November to early December 2026): models
   rerun on the dip-transition mesh, poster figures fig6 to fig10 with
   the poster's conventions, conditional probabilities,
   frequency-magnitude comparison on both geometries, data export, note
   for the organisers, tar file
   (`examples/nz_alpine/make_intercomparison_figures.sh`).

## Next

* Alpine Fault: a barrier at one segment boundary only (between the South
  Westland and Central sections), tested against the observed fraction of
  shared ruptures as well as the site records.
* A minimal model: slip budget, b, crossover size of the stopping rule,
  one displacement scale, branching ratio; does it do as well as the
  ten-parameter calibration?

4. UCERF3 (`examples/ucerf3/`): multi-section fault container with
   connections (`docs/networks.md` stage N2), UCERF3 subsection loader and
   connection rules (N3), calibration against UCERF3 regional and
   section participation rates; see HANDOFF section 6.1.
5. Fault systems represented only probabilistically (N5): a network
   generator for sections and connections constrained by a regional
   loading rate, networks sampled along with parameters; see HANDOFF
   section 6.2.

## Also pending

6. E23 (`docs/experiments.md`): sweep of the hierarchical patch option on
   the single fault (barrier and nucleation exponents, radius range,
   nesting; at least 3000 yr burn-in).
7. Intercomparison analysis: comparing the physics-based models with the
   stochastic ranges on metrics not tied to the tuned recurrence
   intervals; boundary positions other than the assumed ones if needed.
8. Alpine-Hope geometry (needs the Hope mesh; follows from N2); the L2
   half-space operator (cutde, N4) for accurate dip effects and stress
   transfer between sections.

## Housekeeping

* Line-by-line review of the code by a human; check the references in
  `docs/design.md` against the literature.
