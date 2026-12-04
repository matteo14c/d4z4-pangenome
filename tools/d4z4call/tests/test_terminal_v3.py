"""Terminal layer + solve driven by the tool's own taxonomy v3 calls, against the published
reconstruction. Classifies every published catalogue copy with v3 (frozen calls for core copies,
presence-only projection outside the core), rebuilds the solve inputs and runs the vendored solver;
compares every solve input and output with the published tables (every shared column) and writes
the differing rows to <outdir>/v3_vs_published_all_fields.tsv.
Usage: python tests/test_terminal_v3.py <outdir> <reference bundle>"""
import glob, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd
from d4z4call import terminal
from d4z4call.classify import Classifier
D = "/home/mchiara/frg2/d4z4/workflow/results"; P_ = "/home/mchiara/frg2/d4z4_private"
I = f"{P_}/workflow/results/allele_reconstruction/inputs"; SO = f"{P_}/workflow/results/allele_reconstruction/solve_out"
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
E = pd.read_csv(f"{D}/phase0_2026-08-12/human_pangenome_raw/human_phase0_terminal_probe_integrated.tsv", sep="\t", low_memory=False,
                usecols=["element_id", "sample_id", "haplotype", "label", "contig", "start", "end", "length", "genomic_strand",
                         "ref_start", "ref_end", "variant_list", "qA_present", "qB_present"],
                dtype={"sample_id": str, "haplotype": str, "variant_list": str}, keep_default_na=False)
C3 = Classifier(sys.argv[2], "v3")
res = pd.DataFrame(C3.classify(E[["element_id", "ref_start", "ref_end", "variant_list"]].to_dict("records")))
E = E.merge(res[["element_id", "lineage", "sublineage", "classification_basis"]], on="element_id")
print("catalogue copies", len(E), "| L01", int((E.lineage == "L01").sum()))
Ev3 = E
P = pd.read_csv(f"{D}/upstream_probe_catalog/upstream_probe_catalog.tsv", sep="\t")
clen = {}
for f in glob.glob(f"{D}/fai/*.fai"):
    x = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1]); clen.update(dict(zip(x[0], x[1])))
Xf = pd.read_csv(f"{I}/terminal_contigs_telomere_models.tsv", sep="\t")
A = terminal.terminal_arrays(terminal.majority_vote(Ev3), Ev3, P, clen)
Af = pd.read_csv(f"{I}/all_terminal_arrays_463hap.tsv", sep="\t")
m = A.merge(Af, on="local_array_id", how="outer", suffixes=("_v3", "_pub"), indicator=True)
print("terminal arrays: v3", len(A), "published", len(Af), m._merge.value_counts().to_dict())
b = m[m._merge == "both"]


def num(v):
    try:
        f = float(v); return str(int(f)) if f == int(f) else repr(f)
    except (TypeError, ValueError):
        return "" if v in (None, "NA", "nan") or (isinstance(v, float) and v != v) else str(v)


def field_diffs(mine, ref, key, skip=(), tag=""):
    """rows of mine/ref (joined on key) that differ in any shared column; numbers compared as numbers"""
    cols = [c for c in mine.columns if c in ref.columns and c not in key and c not in skip]
    j = mine.astype(str).merge(ref.astype(str), on=key, how="outer", suffixes=("_v3", "_pub"), indicator=True)
    out = []
    for _, r in j.iterrows():
        if r._merge != "both":
            out.append(dict(table=tag, key="|".join(str(r[k]) for k in key), changes=f"only in {r._merge}")); continue
        d = [f"{c} {r[c + '_pub']}->{r[c + '_v3']}" for c in cols if num(r[c + "_v3"]) != num(r[c + "_pub"])]
        if d: out.append(dict(table=tag, key="|".join(str(r[k]) for k in key), changes="; ".join(d)))
    print(f"{tag}: {len(j)} rows, {len(cols)} shared columns compared, rows that differ: {len(out)}")
    return out


changes = field_diffs(A, Af, ["local_array_id"], ("plam_polyA_valid_repeat_count", "plam_polyA_valid_element_ids"), "all_terminal_arrays")
U = terminal.full_units(A, Ev3); C = terminal.alleles_by_contig(A, clen)
X = terminal.telomere_table(A, U, C, P, {})
for c in ["telomere_bp_distal_end", "telomere_bp_proximal_end", "telomere_offset_bp_distal_end", "telomere_offset_bp_proximal_end"]:
    X[c] = X.contig.map(Xf.set_index("contig")[c])
X = terminal.telomere_models(X)
tmp = tempfile.mkdtemp(dir=OUT)
for n, df in dict(A=A, C=C, X=X).items(): df.to_csv(f"{tmp}/{n}.tsv", sep="\t", index=False)
V = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "d4z4call", "vendored")
LEM = f"{D}/upstream_probe_catalog/lemmers_annotation/lemmers_locus_genotypes.tsv"
RAW = f"{D}/phase0_2026-08-12/human_pangenome_raw/human_phase0_raw_catalogue.tsv"
TPI = f"{D}/phase0_2026-08-12/human_pangenome_raw/human_phase0_terminal_probe_integrated.tsv"
env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
subprocess.run([sys.executable, f"{V}/count_unit_layers.py", f"{tmp}/A.tsv", TPI, LEM, f"{tmp}/U.tsv"], check=True, env=env, capture_output=True)
r = subprocess.run([sys.executable, f"{V}/solve_haplotypes.py", f"{tmp}/X.tsv", f"{tmp}/C.tsv", f"{tmp}/A.tsv", f"{tmp}/U.tsv", LEM, RAW,
                    f"{I}/acrocentric_10q26type_ends.tsv", f"{tmp}/solve_out"], env=env, capture_output=True, text=True)
print("solver exit", r.returncode, r.stderr[-500:])
for f in ["solved_ends.tsv", "unsolved_material.tsv", "haplotype_status.tsv", "contig_classes.tsv", "extra_ends.tsv"]:
    a_, b_ = open(f"{tmp}/solve_out/{f}").read(), open(f"{SO}/{f}").read()
    print(f"{f}: {'BYTE-IDENTICAL' if a_ == b_ else 'DIFFERENT'}")
for n, f, key in [("U", f"{P_}/workflow/results/allele_reconstruction/array_unit_layers.tsv", ["local_array_id"]),
                  ("C", f"{I}/alleles_by_contig_463hap.tsv", ["contig"]), ("X", f"{I}/terminal_contigs_telomere_models.tsv", ["contig"])]:
    changes += field_diffs(pd.read_csv(f"{tmp}/{n}.tsv", sep="\t"), pd.read_csv(f, sep="\t"), key, (), os.path.basename(f))
S = pd.read_csv(f"{tmp}/solve_out/solved_ends.tsv", sep="\t"); Sf = pd.read_csv(f"{SO}/solved_ends.tsv", sep="\t")
changes += field_diffs(S, Sf, ["lab", "placement", "contigs"], (), "solved_ends")
pd.DataFrame(changes, columns=["table", "key", "changes"]).to_csv(f"{OUT}/v3_vs_published_all_fields.tsv", sep="\t", index=False)
CC = pd.read_csv(f"{tmp}/solve_out/contig_classes.tsv", sep="\t"); CCf = pd.read_csv(f"{SO}/contig_classes.tsv", sep="\t")
cm = CC.merge(CCf, on="contig", suffixes=("_v3", "_pub"))
print("contigs with a different array type:", int((cm.type_v3.astype(str) != cm.type_pub.astype(str)).sum()),
      "| different class:", int((cm.cls_v3 != cm.cls_pub).sum()))
H = pd.read_csv(f"{tmp}/solve_out/haplotype_status.tsv", sep="\t"); Hf = pd.read_csv(f"{SO}/haplotype_status.tsv", sep="\t")
print("haplotype status v3:", H.haplotype_status.value_counts().to_dict()); print("published:", Hf.haplotype_status.value_counts().to_dict())
