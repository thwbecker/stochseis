#!/bin/bash
# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
#
# All figures of the intercomparison analyses for stochseis, from existing
# catalogs, in one call (examples/nz_alpine/README.md, section 5). Run from the
# repository root.
#
#   1. poster rows: stochseis as one code, three rows to insert in the poster
#      figures:
#        planar       the round-7 posterior vector with the lowest misfit among
#                     those whose central-site CV is within 0.05 of the observed
#                     0.23 (select_vector.py; the best-ranked planar vector is
#                     more regular than observed)
#        non-planar   the best round-7 vector of the variable-dip geometry (the
#                     reference model of the realization sets)
#        non-planar, round 5   the best round-5 vector (variable dip, 2 km): a
#                     less regular model closer to Gutenberg-Richter, bracketing
#                     the regular calibration
#      the choice is written to <outdir>/selection.txt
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
# usage: examples/nz_alpine/make_intercomparison_figures.sh [r7_dir] [sets_dir] [outdir] [export] [boundaries] [r5_dir]
# defaults:                                                 alpine_r7 alpine_sets examples/nz_alpine/results/intercomparison no "" alpine_full
#
# boundaries: optional, e.g. "--boundary A=1256.3,5112.2 --boundary B=1535.3,5310.5"
# (NZTM km); default: segment ends at Jacksons and Springs Junction.
#
r7=${1-alpine_r7}
sets=${2-alpine_sets}
outdir=${3-examples/nz_alpine/results/intercomparison}
export_catalogs=${4-no}
boundaries=${5-""}
r5=${6-alpine_full}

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
bracket=$r5/posterior_variable_dip_coarse

# 1. poster rows
if [ -d "$planar" ] && [ -d "$nonplanar" ]
then
    pv=$(python3 $here/select_vector.py "$planar" 2> "$outdir/selection.tmp")
    if [ -z "$pv" ]
    then
        pv=v0000
        echo "selection failed; using v0000" >> "$outdir/selection.tmp"
    fi
    echo "planar row ($planar): $(cat "$outdir/selection.tmp")" > "$outdir/selection.txt"
    rm -f "$outdir/selection.tmp"
    echo "non-planar row: $nonplanar:v0000 (best round-7 vector)" >> "$outdir/selection.txt"
    rows_all="planar $planar:$pv non-planar $nonplanar:v0000"
    rows_one="planar $(first_realization "$planar" $pv) non-planar $(first_realization "$nonplanar" v0000)"
    if [ -d "$bracket" ]
    then
        rows_all="$rows_all non-planar,_round_5 $bracket:v0000"
        rows_one="$rows_one non-planar,_round_5 $(first_realization "$bracket" v0000)"
        echo "bracket row: $bracket:v0000 (best round-5 vector)" >> "$outdir/selection.txt"
    else
        echo "no bracket row: $bracket not found" >> "$outdir/selection.txt"
    fi
    cat "$outdir/selection.txt"
    echo "=== poster rows, all realizations"
    python3 $fig "$outdir/stochseis" $rows_all \
        --title "stochseis (calibrated models, all realizations)" $boundaries || exit 1
    echo "=== poster rows, one realization per row"
    python3 $fig "$outdir/stochseis_single" $rows_one \
        --title "stochseis (calibrated models, one realization)" $boundaries || exit 1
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
        v=v0000
        if [ "$name" = planar ] && [ -n "$pv" ]
        then
            v=$pv
        fi
        f=$(ls "$d"/cat_${v}_s*.npz 2>/dev/null | sort -V | head -1)
        if [ -n "$f" ]
        then
            python3 $here/export_catalog.py "$outdir/export/$name" "$f" --patch-slip || exit 1
        fi
    done
fi

echo "done: figures in $outdir (stochseis_*, stochseis_single_*, controls_*)"
