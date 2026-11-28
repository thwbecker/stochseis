#!/bin/bash
# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
#
# The models of the intercomparison figures on the dip-transition geometry (the
# segmented-transition mesh): rows (best round-7 and round-5 vectors) and
# control cases (reference, scale-free sizes, segment-boundary barriers), with
# calibrated parameters unchanged. A wrapper around run_on_geometry.sh.
#
# usage: examples/nz_alpine/run_dip_transition.sh [ncpu] [outdir] [n_rows] [n_controls] [duration_yr] [r7_dir] [r5_dir] [sets_dir] [mesh]
# defaults: $NR_CPUS alpine_dip_transition 5 20 20000 alpine_r7 alpine_full alpine_sets
#           data/nz_alpine/Alpine_full_segmented_transition_05km_d20.stl
#
ncpu=${1-$NR_CPUS}
outdir=${2-alpine_dip_transition}
n_rows=${3-5}
n_controls=${4-20}
duration=${5-20000}
r7=${6-alpine_r7}
r5=${7-alpine_full}
sets=${8-alpine_sets}
geom=${9-data/nz_alpine/Alpine_full_segmented_transition_05km_d20.stl}

bash examples/nz_alpine/run_on_geometry.sh "$ncpu" "$outdir" "$geom" 10 "rows controls" "$n_rows" "$n_controls" \
    "$duration" "$r7" "$r5" "$sets"
