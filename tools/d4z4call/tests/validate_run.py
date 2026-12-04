#!/usr/bin/env python3
"""Compare a d4z4call run on HPRC haplotypes with the published outputs, stage by stage.

Usage: python tests/validate_run.py <combined run dir> <out.tsv>
Every comparison is restricted to the labels of the run. Writes one row per check with the number of
items compared, identical, and the first differing items.
"""
import glob, json, os, sys
import pandas as pd

D = "/home/mchiara/frg2/d4z4/workflow/results"
P = "/home/mchiara/frg2/d4z4_private"
LM = f"{P}/workflow/results/archetypes/n_scan/N050/calibrated_lineage_models"
RUN, OUT = sys.argv[1], sys.argv[2]
labels = sorted(os.listdir(os.path.join(RUN, "assemblies")))
rows = []


def shared(mine, ref, key, skip=()):
    """every column present in both tables, except the keys and the columns named in skip"""
    return [c for c in mine.columns if c in ref.columns and c not in key and c not in skip]


def check(stage, what, mine, ref, key, cols):
    m = mine.merge(ref, on=key, how="outer", suffixes=("", "_ref"), indicator=True)
    j = m._merge.value_counts().to_dict()
    rows.append(dict(stage=stage, check=f"{what}: rows", compared=len(m), identical=int(j.get("both", 0)),
                     only_run=int(j.get("left_only", 0)), only_published=int(j.get("right_only", 0)),
                     examples="; ".join(str(tuple(r)) for r in m[m._merge != "both"][key].head(3).itertuples(index=False))))
    b = m[m._merge == "both"]
    for c in cols:
        x, y = b[c], b[c + "_ref"]
        same = (x.astype(str) == y.astype(str)) | (x.isna() & y.isna())
        if x.dtype == bool or y.dtype == bool:
            same |= x.astype(str).str.lower() == y.astype(str).str.lower()
        else:
            xn, yn = pd.to_numeric(x, errors="coerce"), pd.to_numeric(y, errors="coerce")
            same |= (xn.astype(float) - yn.astype(float)).abs().lt(1e-6)
        bad = b[~same]
        rows.append(dict(stage=stage, check=f"{what}: {c}", compared=len(b), identical=int(same.sum()), only_run=0, only_published=0,
                         examples="; ".join(f"{tuple(r[k] for k in key)}: {r[c]} vs {r[c + '_ref']}" for _, r in bad.head(3).iterrows())))


E = pd.concat([pd.read_csv(os.path.join(RUN, "assemblies", l, "copies.tsv"), sep="\t", dtype={"variant_list": str}, keep_default_na=False)
               for l in labels], ignore_index=True)
# 1. elements and their coordinates (element_id encodes label, index, contig, start, end, strand)
K = pd.read_csv(f"{D}/phase0_2026-08-12/human_pangenome_raw/human_phase0_terminal_probe_integrated.tsv", sep="\t", low_memory=False,
                usecols=["element_id", "label", "contig", "start", "end", "length", "genomic_strand", "ref_start", "ref_end",
                         "phase0_lineage", "phase0_sublineage", "phase0_classification_basis", "qA_present", "qB_present", "variant_list",
                         "plam_present", "plam_repeat_rel_start", "plam_repeat_rel_end", "plam_polyA_valid", "plam_polyA_motif", "plam_polyA_pos"],
                dtype={"variant_list": str}, keep_default_na=False)
K = K[K.label.isin(labels)]
check("1 BLAST + extraction", "elements", E[["element_id", "length", "ref_start", "ref_end"]], K[["element_id", "length", "ref_start", "ref_end"]],
      ["element_id"], ["length", "ref_start", "ref_end"])
check("1 BLAST + extraction", "terminal probes", E[["element_id", "qA_present", "qB_present"]], K[["element_id", "qA_present", "qB_present"]],
      ["element_id"], ["qA_present", "qB_present"])
PC = ["plam_present", "plam_repeat_rel_start", "plam_repeat_rel_end", "plam_polyA_valid", "plam_polyA_motif", "plam_polyA_pos"]
if "plam_polyA_valid" in E.columns:
    check("1 BLAST + extraction", "pLAM PAS", E[["element_id"] + PC], K[["element_id"] + PC], ["element_id"], PC)
# 2. NUCmer marker profiles
check("2 NUCmer genotyping", "marker profiles", E[["element_id", "variant_list"]], K[["element_id", "variant_list"]], ["element_id"], ["variant_list"])
# 3. lineage calls (taxonomy v3) against the taxonomy v3 core calls (core copies; the published v3 table
#    holds no call outside the core)
TAX = json.load(open(os.path.join(RUN, "run.json"))).get("taxonomy", "v3")
if TAX != "v3":
    raise SystemExit(f"run.json records taxonomy {TAX}; this version validates taxonomy v3 only")
V3 = pd.read_csv(f"{LM}/taxonomy_v3_2026-10-27/two_pass_empirical_classifier/core_repeat_calls.tsv", sep="\t",
                 usecols=["element_id", "assigned_lineages", "conditional_sublineage_assignments"], dtype=str)
V3 = V3[V3.element_id.isin(set(E.element_id))].rename(columns={"assigned_lineages": "lineage"})
check("3 classifier v3", "core copies", E[E.classification_basis == "frozen_empirical_two_pass_core"][["element_id", "lineage", "conditional_sublineage_assignments"]],
      V3, ["element_id"], ["lineage", "conditional_sublineage_assignments"])
# 4. catalog arrays (the published catalog array table carries the taxonomy v3 dominant lineage)
A = pd.read_csv(os.path.join(RUN, "arrays.tsv"), sep="\t")
AR = pd.read_csv(f"{P}/_stage_/pop230_2026-10-30/root/figures/figure3/pillar2/plot_data/pillar2_cluster_class.tsv", sep="\t")
AR = AR[AR.label.isin(labels)].rename(columns={"array_start": "start", "array_end": "end", "n_repeat_units": "n_copies", "class_t050": "architecture",
                                                "dominant_major_lineage": "dominant_lineage"})
acols = ["end", "n_copies", "architecture", "frac_abutting", "intervening_bp"] + (["dominant_lineage"] if TAX == "v3" else [])
check("4 arrays", "catalog arrays", A[["label", "contig", "start"] + acols], AR[["label", "contig", "start"] + acols], ["label", "contig", "start"], acols)
# 5. upstream probe loci
PL = pd.read_csv(os.path.join(RUN, "solve", "upstream_probe_loci.tsv"), sep="\t")
PC = pd.read_csv(f"{D}/upstream_probe_catalog/upstream_probe_catalog.tsv", sep="\t"); PC = PC[PC.assembly.isin(labels)]
check("5 upstream probe", "probe loci", PL[["contig", "start", "end", "strand", "pident", "merged_coverage", "number_of_hsps"]],
      PC[["contig", "start", "end", "strand", "pident", "merged_coverage", "number_of_hsps"]], ["contig", "start", "end", "strand"],
      ["pident", "merged_coverage", "number_of_hsps"])
# 6. terminal layer
I = f"{P}/workflow/results/allele_reconstruction/inputs"
TA = pd.read_csv(os.path.join(RUN, "solve", "all_terminal_arrays.tsv"), sep="\t")
TAf = pd.read_csv(f"{I}/all_terminal_arrays_463hap.tsv", sep="\t"); TAf = TAf[TAf.lab.isin(labels)]
check("6 terminal layer", "terminal arrays", TA, TAf, ["local_array_id"], shared(TA, TAf, ["local_array_id"]))
X = pd.read_csv(os.path.join(RUN, "solve", "terminal_contigs_telomere_models.tsv"), sep="\t")
Xf = pd.read_csv(f"{I}/terminal_contigs_telomere_models.tsv", sep="\t"); Xf = Xf[Xf.lab.isin(labels)]
check("6 terminal layer", "terminal contigs", X, Xf, ["contig"], shared(X, Xf, ["contig"]))
# 7. solve
SO = f"{P}/workflow/results/allele_reconstruction/solve_out"
S = pd.read_csv(os.path.join(RUN, "solve", "solve_out", "solved_ends.tsv"), sep="\t")
Sf = pd.read_csv(f"{SO}/solved_ends.tsv", sep="\t"); Sf = Sf[Sf.lab.isin(labels)]
check("7 solve", "placed ends", S, Sf, ["lab", "contigs"], shared(S, Sf, ["lab", "contigs"]))
# distal type and pLAM PAS per placed end, against the 4q35 slots of the allele reconstruction section
PE = pd.read_csv(os.path.join(RUN, "placed_ends.tsv"), sep="\t")
PE = PE[PE.placement == "4q35"].assign(individual=lambda d: d.lab.str.rsplit("_", n=1).str[0], haplotype=lambda d: d.lab.str.rsplit("_", n=1).str[1])
FC = pd.read_csv(f"{P}/workflow/results/allele_reconstruction/section/fshd_compatibility_4q35.tsv", sep="\t")
FC = FC[(FC.individual + "_" + FC.haplotype).isin(labels) & FC.contigs.notna()]
check("7 solve", "4q35 ends: distal type and pLAM PAS", PE[["individual", "haplotype", "contigs", "distal_type", "pas"]],
      FC[["individual", "haplotype", "contigs", "distal_type", "pas"]], ["individual", "haplotype", "contigs"], ["distal_type", "pas"])
H = pd.read_csv(os.path.join(RUN, "solve", "solve_out", "haplotype_status.tsv"), sep="\t")
Hf = pd.read_csv(f"{SO}/haplotype_status.tsv", sep="\t"); Hf = Hf[Hf.lab.isin(labels)]
check("7 solve", "haplotype status", H, Hf, ["lab"], shared(H, Hf, ["lab"]))
U = pd.read_csv(os.path.join(RUN, "solve", "solve_out", "unsolved_material.tsv"), sep="\t")
Uf = pd.read_csv(f"{SO}/unsolved_material.tsv", sep="\t"); Uf = Uf[Uf.lab.isin(labels)]
check("7 solve", "unsolved material", U, Uf, ["lab", "contig"], shared(U, Uf, ["lab", "contig"]))

R = pd.DataFrame(rows)
R["all_identical"] = (R.identical == R.compared) & (R.only_run == 0) & (R.only_published == 0)
R.to_csv(OUT, sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(R[["stage", "check", "compared", "identical", "only_run", "only_published", "all_identical"]].to_string(index=False))
print("\nnot identical:")
print(R[~R.all_identical][["check", "examples"]].to_string(index=False))
