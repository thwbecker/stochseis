# stochseis catalogs for the Alpine Fault intercomparison

The data behind the figures in `figures/` (explained in
`NOTE_for_organisers.md`). Code: https://github.com/thwbecker/stochseis
(GNU GPL v3 or later).

## Layout

    NOTE_for_organisers.md  what the model is, the rows, conventions, results, limitations
    README.md               this file
    figures/                all figures (*.png), metrics tables (*_metrics.md, .csv),
                            selection.txt (which calibration vector each row uses)
    planar/                 data of the planar row (one directory per row or case)
    dip_transition/
    dip_transition_round_5/
    controls/reference/     data of the cases of the control figures (event tables only)
    controls/scale_free/
    controls/boundaries/
    read_example.py         recomputes the site statistics and passing ratios

Each directory holds one set of files per realization (`cat_vNNNN_sS`,
vector NNNN of the calibration, seed S); the figures pool all
realizations of a directory.

## Files per realization

* `<name>_events.csv`: one row per rupture with Mw >= 7 over the whole
  run (no burn-in removed):
  `event` (id), `t_yr` (time), `Mw`, `M0_Nm` (seismic moment),
  `hypo_x_m`, `hypo_y_m` (hypocentre, NZTM), `hypo_depth_m`,
  `hypo_along_strike_km` (km from the southern end of the fault),
  `start_km`, `end_km`, `length_km` (along-strike extent of the patches
  with at least 0.1 m of slip), `area_km2`, `mean_slip_m`, `max_slip_m`,
  `parent` (id of the triggering event in the ETAS cascade; -1 for a
  background event), `slip_south_m`, `slip_central_m`, `slip_north_m`
  (slip on the surface patch nearest each paleoseismic site).
* `<name>_info.txt`: geometry, duration (`duration_yr`), the along-strike
  positions of the sites (`site_along_strike_km`) and of boundaries A and
  B (`boundary_along_strike_km`), definitions, and all model parameters.
* With full slip (first realization of each row only):
  `<name>_patches.csv` (patch id, x, y, depth [m], along-strike and
  down-dip position [km], area [m^2], slip rate [mm/yr]) and
  `<name>_slip.csv` (event id, patch id, slip [m] for every slipping
  patch). Slip is on the stochseis 2 km patch grid, not on the triangles
  of the provided meshes.

## Reproducing the figures

The conventions of the figures: discard the first 10 percent of each run
(burn-in); keep events with Mw > 7; a site records an event when
`slip_<site>_m` >= 1 m (no merging of close events); boundary passing as
described in `NOTE_for_organisers.md` (section 2). `read_example.py`
applies them and prints the site recurrence statistics and passing
ratios, which equal the tables in `figures/*_metrics.md`:

    python3 read_example.py dip_transition

The magnitudes, rupture extents, hypocentres, intervals and displacements
in the figures all come from the event tables.
