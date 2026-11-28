#!/bin/bash
# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Rerun the models of the intercomparison figures on the dip-transition
# geometry of the intercomparison (the segmented-transition mesh,
# data/nz_alpine/Alpine_full_segmented_transition_05km_d20.stl), with their
# calibrated parameters unchanged (rerun_on_geometry.py reads them from the
# existing catalogs). Run from the repository root.
#
#   <outdir>/rows      v0000 dip transition: best round-7 vector (calibrated on the
#                            variable-dip mesh; the reference model)
#                      v0001 dip transition, round 5: best round-5 vector (bracket)
#                      n_rows realizations each
#   <outdir>/controls  v0000 reference, v0001 scale-free sizes, v0002 segment-boundary
#                      barriers (from the realization sets), n_controls realizations each
#
# Then make the figures and the package with make_intercomparison_figures.sh,
# which uses <outdir> when it exists. Restartable.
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

here=examples/nz_alpine
if [ -z "$ncpu" ]
then
    echo "$0: give the number of CPUs as first argument or set NR_CPUS" >&2
    exit 1
fi
if [ ! -e "$geom" ]
then
    echo "$0: missing $geom" >&2
    exit 1
fi

first_catalog() {
    ls "$1"/cat_${2}_s*.npz 2>/dev/null | sort -V | head -1
}

mkdir -p "$outdir"
c_r7=$(first_catalog "$r7/posterior_variable_dip_coarse" v0000)
c_r5=$(first_catalog "$r5/posterior_variable_dip_coarse" v0000)
c_ref=$(first_catalog "$sets/A_clock" v0002)
c_sf=$(first_catalog "$sets/B_size" v0002)
c_bd=$(first_catalog "$sets/D_boundaries" v0002)
for c in "$c_r7" "$c_r5" "$c_ref" "$c_sf" "$c_bd"
do
    if [ -z "$c" ]
    then
        echo "$0: a source catalog is missing (check $r7, $r5, $sets)" >&2
        exit 1
    fi
done

python3 $here/rerun_on_geometry.py "$outdir/rows.json" --geometry "$geom" --patch-km 2 \
    --segment-max-dist-km 10 --n-seeds "$n_rows" --seed0 1 --duration "$duration" \
    dip_transition "$c_r7" dip_transition_round_5 "$c_r5" || exit 1
python3 $here/rerun_on_geometry.py "$outdir/controls.json" --geometry "$geom" --patch-km 2 \
    --segment-max-dist-km 10 --n-seeds "$n_controls" --seed0 101 --duration "$duration" \
    reference "$c_ref" scale_free "$c_sf" boundaries "$c_bd" || exit 1

echo "=== rows"
python3 -m stochseis.cli sweep "$outdir/rows.json" "$outdir/rows" --nproc "$ncpu" || exit 1
echo "=== controls"
python3 -m stochseis.cli sweep "$outdir/controls.json" "$outdir/controls" --nproc "$ncpu" || exit 1
echo "done: catalogs in $outdir/rows and $outdir/controls"
