"""Taxonomy v3 calls of every catalogue copy against the project's v3 classification.
Usage: python tests/test_classify_catalogue_v3.py <reference_dir>
Reads the published raw catalogue (variant lists) and phase0_taxonomy_v3_2026-10-27/human_phase0_classification.tsv."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd
from d4z4call.classify import Classifier
REF = sys.argv[1] if len(sys.argv) > 1 else "reference"
CAT = "/home/mchiara/frg2/d4z4/workflow/results/phase0_2026-08-12/human_pangenome_raw/human_phase0_raw_catalogue.tsv"
V3 = "/home/mchiara/frg2/d4z4_private/workflow/results/phase0_taxonomy_v3_2026-10-27/human_phase0_classification.tsv"
E = pd.read_csv(CAT, sep="\t", usecols=["element_id", "ref_start", "ref_end", "variant_list"], dtype=str, keep_default_na=False)
P = pd.read_csv(V3, sep="\t", dtype=str, keep_default_na=False)
T = pd.DataFrame(Classifier(REF, "v3").classify(E.to_dict("records")))
m = T.merge(P, on="element_id", how="outer", indicator=True)
print("join", m._merge.value_counts().to_dict())
b = m[m._merge == "both"]; bad = 0
for a, p in [("lineage", "phase0_lineage"), ("sublineage", "phase0_sublineage"), ("classification_basis", "phase0_classification_basis"),
             ("conditional_sublineage_assignments", "phase0_conditional_sublineage_assignments"), ("unique_hierarchical_call", "phase0_unique_hierarchical_call")]:
    d = (b[a].replace("", "NA") != b[p].replace("", "NA")).sum(); bad += d
    print(f"{a}: {len(b) - d}/{len(b)} identical; mismatching {d}")
sys.exit(1 if bad or (m._merge != "both").any() else 0)
