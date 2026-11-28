# Copyright (C) 2026 Thorsten Becker. Written by Claude (Anthropic) with Thorsten Becker.
# SPDX-License-Identifier: GPL-3.0-or-later
"""Write a sweep spec that reruns the models of existing catalogs on another geometry.

    python3 examples/nz_alpine/rerun_on_geometry.py out_spec.json --geometry mesh.stl
        [--patch-km 2] [--segment-max-dist-km 10] [--n-seeds 5] [--seed0 1] [--duration 20000]
        label1 catalog1.npz [label2 catalog2.npz ...]

Each catalog contributes its complete parameter set (stored in the
catalog) as one design vector, with the geometry file, patch size and
segment matching distance replaced and the run length set; nothing else
changes, so the models are the calibrated ones, moved to the new geometry.
The spec has design "list" (vector i = catalog i) and n_seeds seeds from
seed0. Also writes <out_spec without .json>_cases.txt with one
"label vNNNN" line per model, for the figure scripts.

Used by run_dip_transition.sh to move the intercomparison rows and the
control cases from the variable-dip mesh, on which they were calibrated,
to the dip-transition (segmented-transition) mesh of the intercomparison.
"""
import json
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))

from stochseis import Catalog  # noqa: E402

RUN_KEYS = ("seed",)


def main():
    argv = sys.argv[1:]
    opt = dict(geometry=None, patch_km=2.0, segment_max_dist_km=10.0, n_seeds=5, seed0=1, duration=20000.0)
    rest = []
    k = 0
    while k < len(argv):
        a = argv[k]
        if a == "--geometry":
            opt["geometry"] = argv[k + 1]
            k += 2
        elif a in ("--patch-km", "--segment-max-dist-km", "--duration"):
            opt[a[2:].replace("-", "_")] = float(argv[k + 1])
            k += 2
        elif a in ("--n-seeds", "--seed0"):
            opt[a[2:].replace("-", "_")] = int(argv[k + 1])
            k += 2
        else:
            rest.append(a)
            k += 1
    if not rest or opt["geometry"] is None or len(rest) % 2 != 1:
        sys.exit(__doc__)
    out = rest[0]
    pairs = list(zip(rest[1::2], rest[2::2]))
    if not os.path.exists(opt["geometry"]):
        sys.exit(f"missing geometry file {opt['geometry']}")
    vectors, labels = [], []
    for label, path in pairs:
        p = Catalog.load(path).params.as_dict()
        for key in RUN_KEYS:
            p.pop(key, None)
        p.update(geometry_file=opt["geometry"], patch_km=opt["patch_km"],
                 segment_max_dist_km=opt["segment_max_dist_km"], duration_yr=opt["duration"])
        vectors.append(p)
        labels.append(label)
        print(f"{label}: parameters from {path}")
    spec = {"_comment": f"Models of {', '.join(p for _, p in pairs)} rerun on {opt['geometry']} "
                        f"({opt['patch_km']:g} km patches), parameters otherwise unchanged.",
            "design": "list", "base": {}, "vectors": vectors, "case_names": labels,
            "seeds": list(range(opt["seed0"], opt["seed0"] + opt["n_seeds"])), "mmain": 6.0}
    with open(out, "w") as fh:
        json.dump(spec, fh, indent=1)
    with open(out[:-5] + "_cases.txt" if out.endswith(".json") else out + "_cases.txt", "w") as fh:
        for i, lab in enumerate(labels):
            fh.write(f"{lab} v{i:04d}\n")
    print(f"wrote {out}: {len(vectors)} models x {opt['n_seeds']} seeds")


if __name__ == "__main__":
    main()
