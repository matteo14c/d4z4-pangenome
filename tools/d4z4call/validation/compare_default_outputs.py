#!/usr/bin/env python3
"""0.3.0 leaves every 0.2.0 output unchanged: compare a 0.3.0 run with a 0.2.0 run of the same assemblies.

Per assembly: copies.tsv, arrays.tsv, array_membership.tsv, upstream_probe_loci.tsv, contig_lengths.tsv (bytes).
Combined: arrays.tsv and every file of solve/ and solve/solve_out/ (bytes); placed_ends.tsv cell by cell after the
0.3.0 window columns (d4z4call.window.PLACED_COLS) are removed, as
text ('NA' and integer formatting compared as written).
Usage: python compare_default_outputs.py <run_030> <run_020> <out.tsv>   (run dirs of the per-assembly runs are found
through <run>/assemblies/<label>, symlinks followed)"""
import filecmp, os, sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from d4z4call import window  # noqa: E402

N, O, OUT = sys.argv[1:4]
rows = []
for lab in sorted(os.listdir(os.path.join(N, "assemblies"))):
    for f in ("copies.tsv", "arrays.tsv", "array_membership.tsv", "upstream_probe_loci.tsv", "contig_lengths.tsv"):
        a, b = os.path.join(N, "assemblies", lab, f), os.path.join(O, "assemblies", lab, f)
        rows.append(dict(item=f"{lab}/{f}", identical=filecmp.cmp(a, b, shallow=False)))
rows.append(dict(item="arrays.tsv", identical=filecmp.cmp(os.path.join(N, "arrays.tsv"), os.path.join(O, "arrays.tsv"), shallow=False)))
for sub in ("solve", os.path.join("solve", "solve_out")):
    for f in sorted(os.listdir(os.path.join(O, sub))):
        p = os.path.join(O, sub, f)
        if os.path.isfile(p) and not f.endswith(".log"):
            rows.append(dict(item=f"{sub}/{f}", identical=filecmp.cmp(os.path.join(N, sub, f), p, shallow=False)))
a = pd.read_csv(os.path.join(N, "placed_ends.tsv"), sep="\t", dtype=str, keep_default_na=False)   # cell text as written
b = pd.read_csv(os.path.join(O, "placed_ends.tsv"), sep="\t", dtype=str, keep_default_na=False)
added = [c for c in a.columns if c not in b.columns]
rows.append(dict(item=f"placed_ends.tsv without the window columns ({len(b)} rows, {len(b.columns)} columns)",
                 identical=bool(a.drop(columns=added).equals(b) and added == window.PLACED_COLS)))
R = pd.DataFrame(rows); R.to_csv(OUT, sep="\t", index=False)
print(f"{int(R.identical.sum())}/{len(R)} identical"); print(R[~R.identical].to_string(index=False))
sys.exit(0 if R.identical.all() else 1)
