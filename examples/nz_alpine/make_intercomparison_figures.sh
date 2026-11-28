#!/bin/bash
# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
#
# All figures of the intercomparison analyses for stochseis, the data behind
# them and one package to send, from existing catalogs (examples/nz_alpine/
# README.md, section 5). Run from the repository root.
#
# Geometries: the two of the intercomparison, fully planar and dip transition
# (the segmented-transition mesh). The dip-transition catalogs come from
# run_dip_transition.sh (<dip_dir>); if that directory does not exist, the
# variable-dip catalogs of the calibration are used instead and labelled so.
#
#   1. poster rows (stochseis as one code), written as <outdir>/stochseis_* (all
#      realizations pooled) and <outdir>/stochseis_single_* (one realization per row):
#        planar                   round-7 vector with the lowest misfit among those
#                                 whose central-site CV is within 0.05 of the observed
#                                 0.23 (select_vector.py)
#        dip transition           best round-7 vector (the reference model)
#        dip transition, round 5  best round-5 vector: a less regular model closer to
#                                 Gutenberg-Richter, bracketing the regular calibration
#      the choice is written to <outdir>/selection.txt
#   2. extra figures, what the stochastic controls do (reference, scale-free sizes,
#      segment-boundary barriers): <outdir>/controls_*
#   3. with export=yes, the complete package in <outdir>/export/ (NOTE_for_organisers.md,
#      figures/, one data directory per row and control case, README.md,
#      read_example.py) and the same folder as one file to send:
#        <outdir>/stochseis_intercomparison.tar.gz
#
# Figure files are numbered as on the intercomparison poster, followed by the row set
# (stochseis, stochseis_single, controls) and the content: fig6_<set>_magnitudes.png,
# fig7_<set>_extent.png, fig8_<set>_passing.png, fig9_<set>_intervals.png,
# fig10_<set>_displacements.png, and extra_<set>_conditional.png (not on the poster);
# numbers in <set>_metrics.md / .csv.
#
#   4. if the control cases have been run on the planar geometry as well
#      (run_on_geometry.sh ... <planar_dir> <planar mesh> 40 controls), the
#      frequency-magnitude distributions of the three cases on both geometries:
#        <outdir>/extra_controls_fmd.png   (dip transition only if planar is missing)
#
# usage: examples/nz_alpine/make_intercomparison_figures.sh [r7_dir] [sets_dir] [outdir] [export] [boundaries] [r5_dir] [dip_dir] [planar_dir]
# defaults: alpine_r7 alpine_sets examples/nz_alpine/results/intercomparison no "" alpine_full alpine_dip_transition alpine_planar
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
dip=${7-alpine_dip_transition}
planar_runs=${8-alpine_planar}

here=examples/nz_alpine
fig=$here/intercomparison_figures.py
mkdir -p "$outdir"
# figure files of earlier versions of this script (named <set>_<content>.png)
for set in stochseis stochseis_single controls
do
    for kind in magnitudes extent passing intervals displacements conditional
    do
        rm -f "$outdir/${set}_${kind}.png"
    done
done

# first realization of a vector in a catalog directory, as dir:vNNNN_sS (empty if none)
first_realization() {
    local f
    f=$(ls "$1"/cat_${2}_s*.npz 2>/dev/null | sort -V | head -1)
    if [ -n "$f" ]
    then
        f=$(basename "$f" .npz)
        echo "$1:${f#cat_}"
    fi
}

# rows and control cases: label directory vector (label: underscores stand for spaces)
planar=$r7/posterior_planar_coarse
if [ -d "$dip/rows" ] && [ -d "$dip/controls" ]
then
    geo="dip transition"
    rows2="dip_transition $dip/rows v0000"
    rows3="dip_transition,_round_5 $dip/rows v0001"
    controls="reference $dip/controls v0000 scale_free $dip/controls v0001 boundaries $dip/controls v0002"
else
    geo="variable dip"
    echo "no dip-transition runs in $dip (run_dip_transition.sh): using the variable-dip catalogs"
    rows2="variable_dip $r7/posterior_variable_dip_coarse v0000"
    rows3="variable_dip,_round_5 $r5/posterior_variable_dip_coarse v0000"
    controls="reference $sets/A_clock v0002 scale_free $sets/B_size v0002 boundaries $sets/D_boundaries v0002"
fi

# 1. poster rows
if [ ! -d "$planar" ]
then
    echo "$0: missing $planar" >&2
    exit 1
fi
pv=$(python3 $here/select_vector.py "$planar" 2> "$outdir/selection.tmp")
if [ -z "$pv" ]
then
    pv=v0000
    echo "selection failed; using v0000" >> "$outdir/selection.tmp"
fi
echo "planar row ($planar): $(cat "$outdir/selection.tmp")" > "$outdir/selection.txt"
rm -f "$outdir/selection.tmp"
rows="planar $planar $pv $rows2 $rows3"
set -- $rows
rows_all=""
rows_one=""
while [ $# -ge 3 ]
do
    if ls "$2"/cat_${3}_s*.npz > /dev/null 2>&1
    then
        rows_all="$rows_all $1 $2:$3"
        rows_one="$rows_one $1 $(first_realization "$2" "$3")"
        echo "row ${1//_/ }: $2:$3" >> "$outdir/selection.txt"
    else
        echo "row ${1//_/ }: no catalogs in $2 for $3, omitted" >> "$outdir/selection.txt"
    fi
    shift 3
done
cat "$outdir/selection.txt"
echo "=== poster rows, all realizations"
python3 $fig "$outdir/stochseis" $rows_all \
    --title "stochseis (planar and $geo geometries, all realizations)" $boundaries || exit 1
echo "=== poster rows, one realization per row"
python3 $fig "$outdir/stochseis_single" $rows_one \
    --title "stochseis (planar and $geo geometries, one realization)" $boundaries || exit 1

# 2. extra figures: the controls
set -- $controls
cases=""
while [ $# -ge 3 ]
do
    if ls "$2"/cat_${3}_s*.npz > /dev/null 2>&1
    then
        cases="$cases $1 $2:$3"
    fi
    shift 3
done
if [ -n "$cases" ]
then
    echo "=== effect of the controls"
    python3 $fig "$outdir/controls" $cases \
        --title "stochseis: size rule and segment-boundary barriers ($geo geometry)" $boundaries || exit 1
fi

# frequency-magnitude distributions of the control cases, one panel per geometry
fmd_pairs=""
if [ -d "$planar_runs/controls" ]
then
    fmd_pairs="planar $planar_runs/controls"
fi
if [ -d "$dip/controls" ]
then
    fmd_pairs="$fmd_pairs dip_transition $dip/controls"
fi
if [ -n "$fmd_pairs" ]
then
    echo "=== frequency-magnitude distributions of the control cases"
    python3 $here/fmd_comparison.py "$outdir/extra_controls_fmd.png" $fmd_pairs || exit 1
fi

# 3. the package for the organisers
if [ "$export_catalogs" = yes ]
then
    echo "=== export"
    ex=$outdir/export
    rm -rf "$ex"
    mkdir -p "$ex/figures"
    # event tables of all realizations of a row or case; with "full", slip of the first one too
    export_set() {
        local files
        files=$(ls "$2"/cat_${3}_s*.npz 2>/dev/null | sort -V)
        if [ -z "$files" ]
        then
            return
        fi
        mkdir -p "$ex/$1"
        python3 $here/export_catalog.py "$ex/$1" $files $boundaries > /dev/null || exit 1
        if [ "$4" = full ]
        then
            python3 $here/export_catalog.py "$ex/$1" $(echo "$files" | head -1) --patch-slip $boundaries \
                > /dev/null || exit 1
        fi
        echo "$1: $(echo "$files" | wc -w) realizations"
    }
    set -- $rows
    while [ $# -ge 3 ]
    do
        export_set "${1//,/}" "$2" "$3" full
        shift 3
    done
    set -- $controls
    while [ $# -ge 3 ]
    do
        export_set "controls/$1" "$2" "$3"
        shift 3
    done
    cp $here/intercomparison_export_README.md "$ex/README.md"
    cp $here/intercomparison_read_example.py "$ex/read_example.py"
    cp $here/results/intercomparison/NOTE_for_organisers.md "$ex/"
    for f in "$outdir"/fig*_stochseis*.png "$outdir"/fig*_controls_*.png "$outdir"/extra_*.png \
             "$outdir"/stochseis_*metrics.* \
             "$outdir"/controls_metrics.* "$outdir"/selection.txt
    do
        if [ -e "$f" ]
        then
            cp "$f" "$ex/figures/"
        fi
    done
    echo "=== tar file"
    stage=$outdir/stochseis_intercomparison
    rm -rf "$stage"
    cp -r "$ex" "$stage"
    tar czf "$outdir/stochseis_intercomparison.tar.gz" -C "$outdir" stochseis_intercomparison
    rm -rf "$stage"
    echo "wrote $outdir/stochseis_intercomparison.tar.gz ($(du -h "$outdir/stochseis_intercomparison.tar.gz" | cut -f1))"
fi
echo "done: figures in $outdir (fig6_* to fig10_*, extra_*; sets stochseis, stochseis_single, controls)"
