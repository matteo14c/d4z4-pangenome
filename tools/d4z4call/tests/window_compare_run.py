#!/usr/bin/env python3
"""Compare the window outputs of a d4z4call run (from FASTA) with the census tables, restricted to the run's labels.

  R1 assemblies/*/window_markers.tsv  vs  locus_markers_941_2026-11-03_impl1.tsv (every column)
  R2 window_names.tsv                 vs  labels_per_end_2026-11-03_impl1.tsv (every column the port produces)
  R3 window_names.tsv                 vs  Data_S14_labels_per_end.tsv (every column the port produces)
  R4 window_names.tsv                 vs  the census port on the current (2026-12-03) tables, every column
                                          (tests/window_census.py --state current --write-port), if given
  R5 placed_ends.tsv window columns   vs  window_names.tsv
Usage: python tests/window_compare_run.py <run dir> <out.tsv> [census_port_current.tsv]
A cell is identical when the text is equal or both are numbers of equal value (a TSV round trip writes 1 / 1.0).
"""
import os, sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from window_census import T1, T2, T3, compare  # noqa: E402

RUN, OUT = sys.argv[1], sys.argv[2]
PORT = sys.argv[3] if len(sys.argv) > 3 else None
labels = sorted(os.listdir(os.path.join(RUN, "assemblies")))
rows, ex = [], []
LM = pd.concat([pd.read_csv(os.path.join(RUN, "assemblies", l, "window_markers.tsv"), sep="\t", dtype=str) for l in labels])
t1 = pd.read_csv(T1, sep="\t", dtype=str)
t1 = t1[t1.locus_id.map(lambda x: any(x.startswith(l + "_") for l in labels))]
compare(LM, t1, "locus_id", [c for c in t1.columns if c != "locus_id"], "R1 window markers vs locus_markers_941", rows, ex)
WN = pd.read_csv(os.path.join(RUN, "window_names.tsv"), sep="\t", dtype=str)
t2 = pd.read_csv(T2, sep="\t", dtype=str); t2 = t2[t2.lab.isin(labels)]; t2["end_id"] = t2.lab + "|" + t2.locus
compare(WN, t2, "end_id", [c for c in t2.columns if c in WN.columns and c not in ("end_id", "lab", "locus")], "R2 window_names vs impl1", rows, ex)
t3 = pd.read_csv(T3, sep="\t", dtype=str); t3 = t3[(t3.individual + "_" + t3.haplotype).isin(labels)]
compare(WN, t3, "end_id", [c for c in t3.columns if c in WN.columns and c != "end_id"], "R3 window_names vs Data S14", rows, ex)
if PORT:
    t4 = pd.read_csv(PORT, sep="\t", dtype=str); t4 = t4[t4.lab.isin(labels)]
    compare(WN, t4, "end_id", [c for c in t4.columns if c != "end_id"], "R4 window_names vs census port (current tables)", rows, ex)
PE = pd.read_csv(os.path.join(RUN, "placed_ends.tsv"), sep="\t", dtype=str); PE["end_id"] = PE.lab + "|" + PE.placement
compare(PE, WN, "end_id", ["window_class", "window_reading", "pattern_id", "p10", "scorability", "name_class", "name_by_rule",
                           "name_note", "structure_class", "distal_variant", "sslp_size", "D4F104S1"], "R5 placed_ends vs window_names", rows, ex)
R = pd.DataFrame(rows); R.to_csv(OUT, sep="\t", index=False)
pd.DataFrame(ex, columns=["target", "column", "key", "published", "port"]).to_csv(OUT.replace(".tsv", "_mismatches.tsv"), sep="\t", index=False)
print(R.groupby("target")[["compared", "identical", "differing"]].sum().to_string())
print(R[R.differing > 0].to_string(index=False))
