#!/bin/bash
# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Rerun the models of the intercomparison figures on a given geometry, with
# their calibrated parameters unchanged (rerun_on_geometry.py reads them from
# the existing catalogs). Run from the repository root.
#
#   <outdir>/rows      v0000 best round-7 vector (the reference model)
#                      v0001 best round-5 vector (bracket); n_rows realizations each
#   <outdir>/controls  v0000 reference, v0001 scale-free sizes, v0002 segment-boundary
#                      barriers (from the realization sets); n_controls realizations each
#
# parts selects what to run ("rows", "controls" or both). Restartable.
#
# Examples:
#   dip transition (the intercomparison's non-planar geometry; also run_dip_transition.sh):
#     run_on_geometry.sh $NR_CPUS alpine_dip_transition data/nz_alpine/Alpine_full_segmented_transition_05km_d20.stl 10
#   planar, control cases only (segment slip rates need a 40 km matching distance there):
#     run_on_geometry.sh $NR_CPUS alpine_planar data/nz_alpine/alpine_planar_1km_26Jan.stl 40 controls
#
# usage: examples/nz_alpine/run_on_geometry.sh ncpu outdir mesh [segment_max_dist_km] [parts] [n_rows] [n_controls] [duration_yr] [r7_dir] [r5_dir] [sets_dir]
# defaults for the optional arguments: 10 "rows controls" 5 20 20000 alpine_r7 alpine_full alpine_sets
#
ncpu=${1-$NR_CPUS}
outdir=${2-""}
geom=${3-""}
segdist=${4-10}
parts=${5-"rows controls"}
n_rows=${6-5}
n_controls=${7-20}
duration=${8-20000}
r7=${9-alpine_r7}
r5=${10-alpine_full}
sets=${11-alpine_sets}

here=examples/nz_alpine
if [ -z "$ncpu" ] || [ -z "$outdir" ] || [ -z "$geom" ]
then
    echo "usage: $0 ncpu outdir mesh [segment_max_dist_km] [parts] [n_rows] [n_controls] [duration_yr] [r7_dir] [r5_dir] [sets_dir]" >&2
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
for part in $parts
do
    if [ "$part" = rows ]
    then
        c1=$(first_catalog "$r7/posterior_variable_dip_coarse" v0000)
        c2=$(first_catalog "$r5/posterior_variable_dip_coarse" v0000)
        if [ -z "$c1" ] || [ -z "$c2" ]
        then
            echo "$0: source catalogs for the rows missing (check $r7, $r5)" >&2
            exit 1
        fi
        python3 $here/rerun_on_geometry.py "$outdir/rows.json" --geometry "$geom" --patch-km 2 \
            --segment-max-dist-km "$segdist" --n-seeds "$n_rows" --seed0 1 --duration "$duration" \
            reference "$c1" round_5 "$c2" || exit 1
    elif [ "$part" = controls ]
    then
        c1=$(first_catalog "$sets/A_clock" v0002)
        c2=$(first_catalog "$sets/B_size" v0002)
        c3=$(first_catalog "$sets/D_boundaries" v0002)
        if [ -z "$c1" ] || [ -z "$c2" ] || [ -z "$c3" ]
        then
            echo "$0: source catalogs for the controls missing (check $sets)" >&2
            exit 1
        fi
        python3 $here/rerun_on_geometry.py "$outdir/controls.json" --geometry "$geom" --patch-km 2 \
            --segment-max-dist-km "$segdist" --n-seeds "$n_controls" --seed0 101 --duration "$duration" \
            reference "$c1" scale_free "$c2" boundaries "$c3" || exit 1
    else
        echo "$0: unknown part $part (rows or controls)" >&2
        exit 1
    fi
    echo "=== $part on $geom"
    python3 -m stochseis.cli sweep "$outdir/$part.json" "$outdir/$part" --nproc "$ncpu" || exit 1
done
echo "done: catalogs in $outdir/{$(echo $parts | tr ' ' ',')}"
