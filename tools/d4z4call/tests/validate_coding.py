#!/usr/bin/env python3
"""Compare a d4z4call coding screen (d4z4call coding / run output directory) with the published coding
tables. Every comparison is exact (strings as written); nothing is tolerated or tuned.

Usage: python tests/validate_coding.py <run dir> <report.tsv> [--per-label-only]

Published sources (read only):
  phase0_2026-08-12/human_pangenome_raw/orf_per_label/<L>.{tsv,contexts.fa,proteins.fa,vs_dux4.tsv}
      10_profile_dux4_orfs.py and blastp, as run by run_human_phase0_orf_pas_array.sbatch
  phase0_2026-08-12/human_pangenome_raw/pas_per_label/<L>.tsv           18_scan_contig_downstream_polya.py
  phase0_2026-08-12/human_pangenome_raw/evidence_per_label/<L>.tsv      116_build_raw_orf_pas_evidence.py
  phase0_2026-08-12/human_pangenome_raw/human_phase0_raw_catalogue.tsv  frozen catalogue (242,963 copies)
  d4z4_private workflow/results/k7_hd_frame/k7_hd_complete_elements.tsv k7_build.py (59,821 HD-complete)
  d4z4_private workflow/results/k7_regen/k7_candidates_2033.tsv          k7_regen.py (2,033 candidates)
  d4z4_private supplementary/tables/TableS_fulllength_strong_tier_elements.tsv  (the 234)
  d4z4_private supplementary/tables/pillar3_locus_summary.tsv            (Data S18 locus summary)
"""
import hashlib, os, sys
from collections import Counter
import pandas as pd

D = "/home/mchiara/frg2/d4z4/workflow/results/phase0_2026-08-12/human_pangenome_raw"
P = "/home/mchiara/frg2/d4z4_private"
K7E = f"{P}/workflow/results/k7_hd_frame/k7_hd_complete_elements.tsv"
K7C = f"{P}/workflow/results/k7_regen/k7_candidates_2033.tsv"
S234 = f"{P}/supplementary/tables/TableS_fulllength_strong_tier_elements.tsv"
S18 = f"{P}/supplementary/tables/pillar3_locus_summary.tsv"
REF = "T2T"

RUN, REPORT = sys.argv[1], sys.argv[2]
PER_LABEL_ONLY = "--per-label-only" in sys.argv
rows = []


def rec(check, scope, n_compared, n_identical, example="", expected="", observed=""):
    rows.append(dict(check=check, scope=scope, n_compared=n_compared, n_identical=n_identical,
                     n_mismatch=n_compared - n_identical, expected=expected, observed=observed, example=example))
    print(f"{check} [{scope}]: {n_identical}/{n_compared} identical" + (f"; e.g. {example}" if n_compared != n_identical else ""), flush=True)


def md5(p):
    with open(p, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def read(p, **kw):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, **kw)


labels = sorted(d for d in os.listdir(os.path.join(RUN, "assemblies")) if os.path.exists(os.path.join(RUN, "assemblies", d, "coding.tsv")))
C = read(os.path.join(RUN, "coding.tsv")) if os.path.exists(os.path.join(RUN, "coding.tsv")) else \
    pd.concat([read(os.path.join(RUN, "assemblies", l, "coding.tsv")) for l in labels], ignore_index=True)
print("labels", len(labels), "copies", len(C), flush=True)

# ------------------------------------------------------------------ per-label files
files = Counter(); fex = {}
orf_cols_cmp = Counter(); orf_ex = {}
pas_cmp = Counter(); pas_ex = {}
ev_cmp = Counter(); ev_ex = {}
ids_cmp = Counter(); ids_ex = {}
PASC = None
for l in labels:
    g = os.path.join(RUN, "assemblies", l)
    for mine, pub in (("orfs.tsv", f"{l}.tsv"), ("orf_contexts.fa", f"{l}.contexts.fa"), ("orf_proteins.fa", f"{l}.proteins.fa"),
                      ("orf_vs_dux4.tsv", f"{l}.vs_dux4.tsv")):
        pp = os.path.join(D, "orf_per_label", pub)
        files[(mine, "n")] += 1
        if os.path.exists(pp) and md5(os.path.join(g, mine)) == md5(pp):
            files[(mine, "ok")] += 1
        else:
            fex.setdefault(mine, l)
    # orfs.tsv cell by cell (columns other than sample_id/haplotype, which come from the sample sheet)
    a = read(os.path.join(g, "orfs.tsv")); b = read(os.path.join(D, "orf_per_label", f"{l}.tsv"))
    m = a.merge(b, on="dux4_id", how="outer", suffixes=("", "_pub"), indicator=True)
    ids_cmp["orf_ids_n"] += len(m); ids_cmp["orf_ids_ok"] += int((m._merge == "both").sum())
    if (m._merge != "both").any():
        ids_ex.setdefault("orf_ids", f"{l}:{m[m._merge != 'both'].dux4_id.iloc[0]}")
    m = m[m._merge == "both"]
    for c in a.columns:
        if c == "dux4_id":
            continue
        n_ok = int((m[c] == m[c + "_pub"]).sum())
        orf_cols_cmp[(c, "n")] += len(m); orf_cols_cmp[(c, "ok")] += n_ok
        if n_ok < len(m):
            r = m[m[c] != m[c + "_pub"]].iloc[0]; orf_ex.setdefault(c, f"{l}:{r.dux4_id}: {r[c]} vs {r[c + '_pub']}")
    # script-18 fields
    mine = read(os.path.join(g, "coding.tsv"))
    pub = read(os.path.join(D, "pas_per_label", f"{l}.tsv"))
    if PASC is None:
        PASC = [c for c in mine.columns if c.startswith(("stop_genomic_pos", "window_", "contig_stop1000"))]
    m = mine[["element_id"] + PASC].merge(pub[["element_id"] + PASC], on="element_id", how="outer", suffixes=("", "_pub"), indicator=True)
    ids_cmp["copies_n"] += len(m); ids_cmp["copies_ok"] += int((m._merge == "both").sum())
    if (m._merge != "both").any():
        ids_ex.setdefault("copies", f"{l}:{m[m._merge != 'both'].element_id.iloc[0]} ({m[m._merge != 'both']._merge.iloc[0]})")
    m = m[m._merge == "both"]
    for c in PASC:
        n_ok = int((m[c] == m[c + "_pub"]).sum()); pas_cmp[(c, "n")] += len(m); pas_cmp[(c, "ok")] += n_ok
        if n_ok < len(m):
            r = m[m[c] != m[c + "_pub"]].iloc[0]; pas_ex.setdefault(c, f"{l}:{r.element_id}: {r[c]} vs {r[c + '_pub']}")
    # 116 evidence
    pub = read(os.path.join(D, "evidence_per_label", f"{l}.tsv"))
    EVC = [c for c in pub.columns if c not in ("element_id",)]
    m = mine[["element_id"] + EVC].merge(pub, on="element_id", how="inner", suffixes=("", "_pub"))
    for c in EVC:
        n_ok = int((m[c] == m[c + "_pub"]).sum()); ev_cmp[(c, "n")] += len(m); ev_cmp[(c, "ok")] += n_ok
        if n_ok < len(m):
            r = m[m[c] != m[c + "_pub"]].iloc[0]; ev_ex.setdefault(c, f"{l}:{r.element_id}: {r[c]} vs {r[c + '_pub']}")

for f in ("orfs.tsv", "orf_contexts.fa", "orf_proteins.fa", "orf_vs_dux4.tsv"):
    rec(f"file md5 {f} = orf_per_label", "per label", files[(f, "n")], files[(f, "ok")], fex.get(f, ""))
rec("ORF ids (dux4_id) present in both", "all ORFs", ids_cmp["orf_ids_n"], ids_cmp["orf_ids_ok"], ids_ex.get("orf_ids", ""))
for c in sorted({k[0] for k in orf_cols_cmp}):
    rec(f"orfs.tsv column {c}", "all ORFs", orf_cols_cmp[(c, "n")], orf_cols_cmp[(c, "ok")], orf_ex.get(c, ""))
rec("copies (element_id) present in both", "pas_per_label", ids_cmp["copies_n"], ids_cmp["copies_ok"], ids_ex.get("copies", ""))
for c in PASC:
    rec(f"PAS window column {c}", "all copies", pas_cmp[(c, "n")], pas_cmp[(c, "ok")], pas_ex.get(c, ""))
for c in sorted({k[0] for k in ev_cmp}):
    rec(f"116 evidence column {c}", "all copies", ev_cmp[(c, "n")], ev_cmp[(c, "ok")], ev_ex.get(c, ""))

if not PER_LABEL_ONLY:
    # -------------------------------------------------------------- frozen catalogue
    cols = ["element_id", "label", "selected_orf_id", "selected_orf_status", "selected_orf_protein_length_aa",
            "hd1_reference_aa_covered", "hd2_reference_aa_covered", "both_reference_homeobox_spans_fully_covered",
            "pas_canonical_hits", "pas_alternative_hits", "pas_weak_hits", "pas_canonical_count", "pas_alternative_count"]
    cat = read(f"{D}/human_phase0_raw_catalogue.tsv", usecols=cols)
    cat = cat[cat.label.isin(labels)]
    m = C[cols].merge(cat, on="element_id", how="outer", suffixes=("", "_pub"), indicator=True)
    rec("catalogue copies present in both", "labels of the run", len(m), int((m._merge == "both").sum()),
        "" if (m._merge == "both").all() else str(m[m._merge != "both"][["element_id", "_merge"]].iloc[0].to_dict()))
    m = m[m._merge == "both"]
    for c in cols[2:]:
        bad = m[m[c] != m[c + "_pub"]]
        rec(f"catalogue column {c}", "all copies", len(m), len(m) - len(bad),
            "" if bad.empty else f"{bad.element_id.iloc[0]}: {bad[c].iloc[0]} vs {bad[c + '_pub'].iloc[0]}")

    # -------------------------------------------------------------- k7 per element
    num = lambda s: pd.to_numeric(s, errors="coerce")
    for c in ["funnel_two_homeodomains", "funnel_strong_or_alternative", "funnel_strong", "funnel_orf_ge403", "funnel_full_length", "two_homeodomains"]:
        C[c] = num(C[c]).fillna(0).astype(int)
    k7 = read(K7E)
    k7 = k7[k7.label.isin(labels)]
    hdc = C[C.both_reference_homeobox_spans_fully_covered == "1"]
    m = hdc.merge(k7, on="element_id", how="outer", suffixes=("", "_k7"), indicator=True)
    rec("HD-complete copies (116 both spans) = k7_hd_complete_elements", "per element", len(m), int((m._merge == "both").sum()),
        "" if (m._merge == "both").all() else str(m[m._merge != "both"][["element_id", "_merge"]].iloc[0].to_dict()))
    m = m[m._merge == "both"]
    for mine, pub in [("two_homeodomains", "pass_disjoint_projected"), ("cterm_327_424_aa_covered", "cterm_327_424_aa_covered"),
                      ("cterm_405_424_aa_covered", "cterm_405_424_aa_covered"), ("orf_len_aa", "orf_len_aa"), ("selected_orf_id", "selected_orf_id")]:
        a = m[mine].astype(str); b = m[pub + ("_k7" if mine == pub else "")].astype(str)
        if pub == "pass_disjoint_projected":
            b = b.map({"True": "1", "False": "0"}).fillna(b)
        bad = m[a != b]
        rec(f"k7 {pub}", "HD-complete copies", len(m), len(m) - len(bad),
            "" if bad.empty else f"{bad.element_id.iloc[0]}: {a[bad.index[0]]} vs {b[bad.index[0]]}")
    k7c = pd.read_csv(K7C, sep="\t", dtype=str, keep_default_na=False, skiprows=1)   # first line: "# basis ..." (element ids contain '#')
    k7_all = k7c.copy(); k7c = k7c[k7c.label.isin(labels)]
    s2 = C[C.funnel_strong_or_alternative == 1]
    m = s2.merge(k7c, on="element_id", how="outer", suffixes=("", "_k7"), indicator=True)
    rec("strong-or-alternative candidates = k7_candidates_2033", "per element", len(m), int((m._merge == "both").sum()),
        "" if (m._merge == "both").all() else str(m[m._merge != "both"][["element_id", "_merge"]].iloc[0].to_dict()))
    m = m[m._merge == "both"]
    for c in ["orf_len_aa", "orf_class", "pas_tier", "pas_position", "top_hexamer"]:
        bad = m[m[c].astype(str) != m[c + "_k7"].astype(str)]
        rec(f"k7_candidates_2033 {c}", "2,033 candidates", len(m), len(m) - len(bad),
            "" if bad.empty else f"{bad.element_id.iloc[0]}: {bad[c].iloc[0]} vs {bad[c + '_k7'].iloc[0]}")
    a = m.cterm_full.map({"1": "True", "0": "False"}); bad = m[a != m.cterm_full_k7]
    rec("k7_candidates_2033 cterm_full", "2,033 candidates", len(m), len(m) - len(bad), "" if bad.empty else bad.element_id.iloc[0])
    t = read(S234); t = t[t.label.isin(labels)]
    fl = C[C.funnel_full_length == 1]
    m = fl.merge(t, on="element_id", how="outer", suffixes=("", "_pub"), indicator=True)
    rec("full-length strong-tier set = TableS_fulllength_strong_tier_elements", "per element", len(m), int((m._merge == "both").sum()),
        "" if (m._merge == "both").all() else str(m[m._merge != "both"][["element_id", "_merge"]].iloc[0].to_dict()))
    m = m[m._merge == "both"]
    for c in ["orf_len_aa", "orf_class", "pas_tier", "pas_position", "top_hexamer"]:
        bad = m[m[c].astype(str) != m[c + "_pub"].astype(str)]
        rec(f"TableS_fulllength {c}", "full-length strong-tier", len(m), len(m) - len(bad),
            "" if bad.empty else f"{bad.element_id.iloc[0]}: {bad[c].iloc[0]} vs {bad[c + '_pub'].iloc[0]}")

    # -------------------------------------------------------------- funnel numbers
    steps = ["funnel_two_homeodomains", "funnel_strong_or_alternative", "funnel_strong", "funnel_orf_ge403", "funnel_full_length"]
    expected = {"T2T-inclusive": [242963, 42450, 2033, 978, 235, 234], "HPRC-only": [242440, 42351, 2029, None, None, 233],
                "T2T-CHM13": [523, None, None, None, None, 1]}
    for scope, d in (("T2T-inclusive", C), ("HPRC-only", C[C.label != REF]), ("T2T-CHM13", C[C.label == REF])):
        obs = [len(d)] + [int(d[s].sum()) for s in steps]
        for i, (name, o) in enumerate(zip(["copies"] + steps, obs)):
            e = expected[scope][i]
            rows.append(dict(check=f"funnel {name}", scope=scope, n_compared="", n_identical="",
                             n_mismatch="" if e is None else int(o != e), expected="" if e is None else e, observed=o, example=""))
            print(f"funnel {name} [{scope}]: observed {o}" + ("" if e is None else f", expected {e}"), flush=True)
    off = Counter(int(x.split("@")[1]) for x in C[C.funnel_full_length == 1].top_hexamer)
    rows.append(dict(check="hexamer offsets of the full-length set", scope="T2T-inclusive", n_compared="", n_identical="",
                     n_mismatch=int(dict(off) != {766: 230, 753: 3, 989: 1}), expected="766 x230; 753 x3; 989 x1",
                     observed="; ".join(f"{k} x{v}" for k, v in sorted(off.items(), key=lambda x: -x[1])), example=""))
    print("offsets", dict(off))
    # Data S18 locus summary: strong-tier candidates per published position (placement from k7_candidates_2033)
    p18 = pd.read_csv(S18, sep="\t", dtype=str, keep_default_na=False)
    p18.columns = [c.strip() for c in p18.columns]
    p18 = p18.apply(lambda s: s.str.strip())
    pos = k7_all[["element_id", "position_id"]]
    st = C[C.funnel_strong == 1].merge(pos, on="element_id", how="left")
    cnt = st.groupby("position_id").size()
    ok = 0
    for r in p18.itertuples(index=False):
        o = int(cnt.get(r.position_id, 0)); e = int(r.pas_strong)
        ok += int(o == e)
        if o != e:
            print("S18 mismatch", r.position_id, e, o)
    rec("Data S18 pas_strong per position (strong-tier set joined to published placement)", "14 positions", len(p18), ok)

pd.DataFrame(rows).to_csv(REPORT, sep="\t", index=False)
bad = sum(int(r["n_mismatch"]) for r in rows if str(r["n_mismatch"]) not in ("", "nan"))
print("TOTAL mismatching items", bad)
sys.exit(1 if bad else 0)
