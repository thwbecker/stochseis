#!/bin/bash
# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
#
# All figures of the intercomparison analyses for stochseis, from existing
# catalogs, in one call (examples/nz_alpine/README.md, section 5). Run from the
# repository root.
#
#   1. poster rows: stochseis as one code, the calibrated reference model (best
#      round-7 vector) on the planar and the non-planar (variable-dip)
#      geometry, as the rows to insert in the poster figures:
#        <outdir>/stochseis_*         all realizations of each geometry pooled
#        <outdir>/stochseis_single_*  one realization per geometry (comparable
#                                     to the single catalog of a code)
#   2. extra figures: what the stochastic controls do (variable-dip geometry,
#      reference, scale-free sizes, segment-boundary barriers):
#        <outdir>/controls_*
#   3. with export=yes: event tables and slip of one realization per geometry
#      for the organisers (<outdir>/export/)
#
# Each prefix gets _magnitudes.png (poster Fig. 6), _extent.png (Fig. 7),
# _passing.png (Fig. 8), _intervals.png (Fig. 9), _displacements.png (Fig. 10),
# _conditional.png and _metrics.md / .csv.
#
# usage: examples/nz_alpine/make_intercomparison_figures.sh [r7_dir] [sets_dir] [outdir] [export] [boundaries]
# defaults:                                                 alpine_r7 alpine_sets examples/nz_alpine/results/intercomparison no ""
#
# boundaries: optional, e.g. "--boundary A=1256.3,5112.2 --boundary B=1535.3,5310.5"
# (NZTM km); default: segment ends at Jacksons and Springs Junction.
#
r7=${1-alpine_r7}
sets=${2-alpine_sets}
outdir=${3-examples/nz_alpine/results/intercomparison}
export_catalogs=${4-no}
boundaries=${5-""}

here=examples/nz_alpine
fig=$here/intercomparison_figures.py
mkdir -p "$outdir"

# first realization of a vector in a catalog directory, as dir:vNNNN_sS (empty if none)
first_realization() {
    local d=$1
    local v=$2
    local f
    f=$(ls "$d"/cat_${v}_s*.npz 2>/dev/null | sort -V | head -1)
    if [ -n "$f" ]
    then
        f=$(basename "$f" .npz)
        echo "$d:${f#cat_}"
    fi
}

planar=$r7/posterior_planar_coarse
nonplanar=$r7/posterior_variable_dip_coarse

# 1. poster rows
if [ -d "$planar" ] && [ -d "$nonplanar" ]
then
    echo "=== poster rows, all realizations"
    python3 $fig "$outdir/stochseis" \
        planar "$planar:v0000" non-planar "$nonplanar:v0000" \
        --title "stochseis (calibrated reference model, all realizations)" $boundaries || exit 1
    echo "=== poster rows, one realization per geometry"
    python3 $fig "$outdir/stochseis_single" \
        planar "$(first_realization "$planar" v0000)" non-planar "$(first_realization "$nonplanar" v0000)" \
        --title "stochseis (calibrated reference model, one realization)" $boundaries || exit 1
else
    echo "skipping poster rows: $planar or $nonplanar not found"
fi

# 2. extra figures: the controls
if [ -d "$sets/A_clock" ] && [ -d "$sets/B_size" ] && [ -d "$sets/D_boundaries" ]
then
    echo "=== effect of the controls"
    python3 $fig "$outdir/controls" \
        reference "$sets/A_clock:v0002" scale_free "$sets/B_size:v0002" boundaries "$sets/D_boundaries:v0002" \
        --title "stochseis: size rule and segment-boundary barriers (variable-dip geometry)" $boundaries || exit 1
else
    echo "skipping control figures: realization sets not found in $sets"
fi

# 3. catalogs for the organisers
if [ "$export_catalogs" = yes ]
then
    echo "=== export"
    mkdir -p "$outdir/export/planar" "$outdir/export/non-planar"
    for pair in "planar:$planar" "non-planar:$nonplanar"
    do
        name=${pair%%:*}
        d=${pair#*:}
        f=$(ls "$d"/cat_v0000_s*.npz 2>/dev/null | sort -V | head -1)
        if [ -n "$f" ]
        then
            python3 $here/export_catalog.py "$outdir/export/$name" "$f" --patch-slip || exit 1
        fi
    done
fi

echo "done: figures in $outdir (stochseis_*, stochseis_single_*, controls_*)"
