#!/usr/bin/env python3
"""Census validation of d4z4call.window without BLAST or NUCmer.

Feeds d4z4call.window with the published inputs (probe-locus sequences and their published NUCmer delta /
show-snps files, the placed ends of the solve, the terminal arrays, the copy catalogue and copy sequences) and
compares every output with the as-run tables of 2026-11-03b:
  T1 locus_markers_941_2026-11-03_impl1.tsv         every column, 941 probe loci
  T2 labels_per_end_2026-11-03_impl1.tsv            every column the port produces, 920 placed ends
  T3 Data_S14_labels_per_end.tsv (prefinal 11-03)   every column the port produces, 920 placed ends
  T4 out_window_P10/fshd_population_numbers.tsv     restricted census letter and chromosome (window reading),
                                                    and the layer-2 (name) scorability counts of the impl1 numbers
  T5 the model / composition port (build_solved_tables.py + build_complete_allele_table.py) against the solved
     table, 920 placed ends.
--state 2026-11-03 (default) uses the allele-reconstruction tables as they were on 2026-11-03 (kept in
superseded_2026-12-03_earlier_labels/); --state current uses the tables of 2026-12-03 (taxonomy-v3 calls) and
reports every difference against the same targets.
Usage: python tests/window_census.py [--state 2026-11-03|current] [--out report.tsv] [--window-reference DIR]
       [--write-port ends.tsv] [--write-markers markers.tsv]
Exit code 0 only if every comparison is identical.
"""
import argparse, os, sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from d4z4call import window as W  # noqa: E402

P = "/home/mchiara/frg2/d4z4_private"
D = "/home/mchiara/frg2/d4z4"
R = f"{P}/workflow/results/allele_reconstruction"
SUP = f"{R}/superseded_2026-12-03_earlier_labels"
UPC = f"{D}/workflow/results/upstream_probe_catalog"
H = f"{P}/_stage_/labels_rebuild_2026-11-03b"
WREF_DEFAULT = f"{P}/_stage_/d4z4call_window_reference_2026-12-03/window"
STATE = {
    "2026-11-03": dict(S=f"{SUP}/tables/TableS_alleles_by_haplotype_solved.tsv", A=f"{SUP}/inputs/all_terminal_arrays_463hap.tsv",
                       U=f"{SUP}/array_unit_layers.tsv", SE=f"{SUP}/solve_out/solved_ends.tsv",
                       C=f"{SUP}/inputs/alleles_by_contig_463hap.tsv"),
    "current": dict(S=f"{P}/supplementary/tables/TableS_alleles_by_haplotype_solved.tsv", A=f"{R}/inputs/all_terminal_arrays_463hap.tsv",
                    U=f"{R}/array_unit_layers.tsv", SE=f"{R}/solve_out/solved_ends.tsv", C=f"{R}/inputs/alleles_by_contig_463hap.tsv"),
}
LG_F = f"{UPC}/lemmers_annotation/lemmers_locus_genotypes.tsv"
CLS = f"{P}/workflow/results/phase0_2026-08-12/human_pangenome_raw/human_phase0_classification.tsv"
RAW = f"{D}/workflow/results/phase0_2026-08-12/human_pangenome_raw/human_phase0_raw_catalogue.tsv"
ELFA = f"{D}/workflow/results/elements/d4z4.fa"
FL_F = f"{R}/extra_material_characterization_2026-10-28/extra_material_final_layers.tsv"
T1 = f"{H}/locus_markers_941_2026-11-03_impl1.tsv"
T2 = f"{H}/labels_per_end_2026-11-03_impl1.tsv"
T3 = f"{P}/_stage_/prefinal_2026-11-03/labels/Data_S14_labels_per_end.tsv"
T4 = f"{H}/out_window_P10/fshd_population_numbers.tsv"
T4b = f"{H}/labels_rebuild_numbers_2026-11-03_impl1.tsv"


def same(a, b):
    """cell equality: identical text, or both numbers with the same value (pandas writes 163 / 163.0)"""
    if a == b:
        return True
    try:
        return float(a) == float(b)
    except (TypeError, ValueError):
        return False


def compare(mine, ref, key, cols, target, rows, examples, rename=None):
    rename = rename or {}
    m = mine.copy(); r = ref.copy()
    blank = lambda x: x.astype(object).where(x.notna(), "").astype(str).replace({"nan": "", "None": ""})
    m = blank(m); r = blank(r)   # missing = empty cell on both sides (pandas writes NaN and None as "")
    keys_m, keys_r = set(m[key]), set(r[key])
    rows.append(dict(target=target, column="(rows)", compared=len(keys_r), identical=len(keys_m & keys_r),
                     raw_text_identical=len(keys_m & keys_r), differing=len(keys_m ^ keys_r)))
    j = r.merge(m, on=key, suffixes=("_ref", "_mine"))
    for c in cols:
        cm = rename.get(c, c)
        a, b = j[f"{c}_ref"] if f"{c}_ref" in j else j[c], j[f"{cm}_mine"] if f"{cm}_mine" in j else j[cm]
        eq = [same(x, y) for x, y in zip(a, b)]
        raw = int((a == b).sum())
        n_bad = len(eq) - sum(eq)
        rows.append(dict(target=target, column=c, compared=len(j), identical=sum(eq), raw_text_identical=raw, differing=n_bad))
        for k, x, y, e in zip(j[key], a, b, eq):
            if not e and len(examples) < 400:
                examples.append(dict(target=target, column=c, key=k, published=x, port=y))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", choices=sorted(STATE), default="2026-11-03")
    ap.add_argument("--out", default="window_census_report.tsv")
    ap.add_argument("--window-reference", default=None)
    ap.add_argument("--write-port", metavar="TSV", help="also write the port's per-end table (ported model/composition, frozen pattern ids)")
    ap.add_argument("--write-markers", metavar="TSV", help="also write the port's locus markers")
    a = ap.parse_args()
    st = STATE[a.state]
    wref = W.window_reference(None, a.window_reference or (WREF_DEFAULT if os.path.exists(WREF_DEFAULT) else None))
    F4 = W.read_fig4(wref); PAT = W.read_patterns(wref)
    probe = next(iter(W.read_fasta(f"{D}/lemmers_2010.fa").values()))

    # ---- 1. window markers from the published probe loci and NUCmer files
    LOCI = W.read_fasta(f"{UPC}/upstream_probe_loci.fa")
    LM = pd.DataFrame([W.locus_markers(lid, seq, open(f"{UPC}/delta_snps/{lid}.delta").read(),
                                       open(f"{UPC}/delta_snps/{lid}.snps").read(), probe) for lid, seq in LOCI.items()])

    # ---- 2. placed ends, arrays, loci, copies
    S = pd.read_csv(st["S"], sep="\t", low_memory=False)
    S["lab"] = S.individual + "_" + S.haplotype
    S["end_id"] = S.lab + "|" + S.locus
    SE = pd.read_csv(st["SE"], sep="\t"); SE["end_id"] = SE.lab + "|" + SE.placement
    S["end_status"] = S.end_id.map(SE.set_index("end_id").status)
    A_all = pd.read_csv(st["A"], sep="\t", low_memory=False).merge(
        pd.read_csv(st["U"], sep="\t")[["local_array_id", "outside_allele"]], on="local_array_id")
    A = A_all[~A_all.outside_allele]
    LG = pd.read_csv(LG_F, sep="\t", low_memory=False)
    loci = LG[["contig", "strand", "end", "locus_id"]]
    C = pd.read_csv(CLS, sep="\t", usecols=["element_id"])
    C["element_id"] = C.element_id.astype(str).str.strip()
    m = C.element_id.str.extract(r"_D4Z4_\d+_(?P<contig>.+)_(?P<s>\d+)_(?P<e>\d+)_(?P<st>[+-])\s*$")
    C = pd.concat([C, m], axis=1); C["s"], C["e"] = C.s.astype(int), C.e.astype(int)
    ELS = W.end_elements(S, A, C)
    WANT = {x[1] for v in ELS.values() for x in v}
    SEQ, cur, buf = {}, None, []
    with open(ELFA) as fh:
        for line in fh:
            if line[0] == ">":
                if cur: SEQ[cur] = "".join(buf).upper()
                h = line[1:].strip(); cur = h if h in WANT else None; buf = []
            elif cur:
                buf.append(line.strip())
        if cur: SEQ[cur] = "".join(buf).upper()
    assert WANT <= set(SEQ), "element sequences missing"

    rows, ex = [], []
    # ---- T5. model / composition port against the solved table
    placed = S[S.contigs.notna()].copy()
    CC = pd.read_csv(st["C"], sep="\t").set_index("contig")
    ctgs = set(";".join(placed.contigs).split(";"))
    K = pd.concat(ch[ch.contig.isin(ctgs)] for ch in pd.read_csv(RAW, sep="\t", usecols=["contig", "start", "end", "genomic_strand"], chunksize=50000))
    mc = [W.end_model_composition(s, c, A_all, CC, K) for s, c in zip(placed.allele_status, placed.contigs)]
    port_mc = pd.DataFrame(dict(end_id=placed.end_id, model=[x[0] for x in mc], composition=[x[1] for x in mc]))
    compare(port_mc, placed[["end_id", "model", "composition"]], "end_id", ["model", "composition"], "T5 model/composition", rows, ex)

    # ---- the port, on the solved table's model / composition (as impl1) and on the ported ones (as the tool)
    ends = S[["end_id", "lab", "individual", "locus", "contigs", "composition", "model", "end_status"]]
    OUT = W.name_ends(ends, A, loci, LM[W.MARKER_COLS], ELS, SEQ, F4, patterns=None)
    OUTF = W.name_ends(ends, A, loci, LM[W.MARKER_COLS], ELS, SEQ, F4, patterns=PAT)
    ends2 = ends.drop(columns=["composition", "model"]).merge(port_mc, on="end_id", how="left")
    OUT2 = W.name_ends(ends2, A, loci, LM[W.MARKER_COLS], ELS, SEQ, F4, patterns=PAT)
    pl = OUT[OUT.contigs.notna()]
    if a.write_port:
        OUT2[OUT2.contigs.notna()][W.COLS].to_csv(a.write_port, sep="\t", index=False)
    if a.write_markers:
        LM[W.MARKER_COLS].to_csv(a.write_markers, sep="\t", index=False)

    # ---- T1 locus markers
    t1 = pd.read_csv(T1, sep="\t", dtype=str)
    compare(LM[t1.columns], t1, "locus_id", [c for c in t1.columns if c != "locus_id"], "T1 locus markers", rows, ex)
    # ---- T2 impl1 per end
    t2 = pd.read_csv(T2, sep="\t", dtype=str); t2["end_id"] = t2.lab + "|" + t2.locus
    c2 = [c for c in t2.columns if c in pl.columns and c not in ("end_id", "lab", "locus")]
    not_ported = [c for c in t2.columns if c not in pl.columns]
    compare(pl, t2, "end_id", c2, "T2 impl1 labels_per_end", rows, ex)
    for tag, o in (("T2 impl1, frozen pattern table", OUTF), ("T2 impl1, ported model/composition", OUT2)):
        compare(o[o.contigs.notna()], t2, "end_id", c2, tag, rows, ex)
    # ---- T3 Data S14
    t3 = pd.read_csv(T3, sep="\t", dtype=str)
    c3 = [c for c in t3.columns if c in pl.columns and c not in ("end_id",)]
    not_ported3 = [c for c in t3.columns if c not in pl.columns]
    compare(pl, t3, "end_id", c3, "T3 Data S14", rows, ex)
    o2 = OUT2[OUT2.contigs.notna()]
    compare(o2, t3, "end_id", c3, "T3 Data S14, ported model/composition", rows, ex)

    # ---- T4 numbers
    FL = pd.read_csv(FL_F, sep="\t"); FL["individual"] = FL.lab.str.rsplit("_", n=1).str[0]
    EXC = set(FL[FL.reading.str[0].isin(["2", "3", "5"])].individual)
    num = pd.read_csv(T4, sep="\t").set_index("key").value
    numb = pd.read_csv(T4b, sep="\t").set_index("key").value
    import re
    for o, tag in ((OUT, "solved-table model/composition"), (OUT2, "ported model/composition")):
        d = o[o.contigs.notna()].copy()
        d["kept"] = ~d.individual.isin(EXC)
        for scope, sc in (("full census", d), ("restricted census", d[d.kept])):
            w = sc[sc.prox_contig.notna()]
            lab = ["not scorable" if not ws else ("unassigned" if r == "no published sequence" else r)
                   for ws, r in zip(w.window_scorable, w.window_reading)]
            parts = [l.split("/") if l not in ("unassigned", "not scorable") else [] for l in lab]
            letters = [{re.sub(r"^(?:4|10)([ABC]).*", r"\1", p) for p in ps} for ps in parts]
            chrs = [{re.match(r"^(4|10)", p).group(1) for p in ps} for ps in parts]
            lsc = [len(L) == 1 and isinstance(t, str) for L, t in zip(letters, w.distal_type)]
            lok = [s and ((list(L)[0] == "A") == (t == "qA")) for s, L, t in zip(lsc, letters, w.distal_type)]
            csc = [len(c) == 1 for c in chrs]
            cok = [s and (list(c)[0] == ("4" if loc == "4q35" else "10")) for s, c, loc in zip(csc, chrs, w.locus)]
            for k, v in ((f"{scope}|label|letter", f"{sum(lok)}/{sum(lsc)}"), (f"{scope}|label|chromosome_vs_locus", f"{sum(cok)}/{sum(csc)}")):
                rows.append(dict(target=f"T4 numbers ({tag})", column=k, compared=1, identical=int(str(num[k]) == v),
                                 raw_text_identical=int(str(num[k]) == v), differing=int(str(num[k]) != v)))
                if str(num[k]) != v: ex.append(dict(target="T4", column=k, key=tag, published=num[k], port=v))
        nn = d.scorability.value_counts()
        for k, v in (("full|placed ends", len(d)), ("full|scorability|scorable", int(nn.get("scorable", 0))),
                     ("full|scorability|not scorable: distal variant missing", int(nn.get("not scorable: distal variant missing", 0))),
                     ("full|scorability|not scorable: no probe window", int(nn.get("not scorable: no probe window", 0)))):
            ok = str(numb[k]) == str(v)
            rows.append(dict(target=f"T4 numbers ({tag})", column=k, compared=1, identical=int(ok), raw_text_identical=int(ok), differing=int(not ok)))
            if not ok: ex.append(dict(target="T4", column=k, key=tag, published=numb[k], port=v))
        nsc = int((d.scorability != "scorable").sum())
        rows.append(dict(target=f"T4 numbers ({tag})", column="full|not scorable (all reasons)", compared=1,
                         identical=int(nsc == 80), raw_text_identical=int(nsc == 80), differing=int(nsc != 80)))
        ok = bool(d.p10.sum() == 13 and set(d[d.p10].locus) == {"4q35"})
        rows.append(dict(target=f"T4 numbers ({tag})", column="full|P10 ends (13, all 4q35)", compared=1,
                         identical=int(ok), raw_text_identical=int(ok), differing=int(not ok)))
    rep = pd.DataFrame(rows)
    rep.to_csv(a.out, sep="\t", index=False)
    pd.DataFrame(ex, columns=["target", "column", "key", "published", "port"]).to_csv(a.out.replace(".tsv", "_mismatches.tsv"), sep="\t", index=False)
    with open(a.out.replace(".tsv", "_notes.txt"), "w") as fh:
        fh.write(f"state\t{a.state}\nwindow_reference\t{wref}\n")
        fh.write("T2 columns not produced by the port\t" + ",".join(not_ported) + "\n")
        fh.write("T3 columns not produced by the port\t" + ",".join(not_ported3) + "\n")
    g = rep.groupby("target")[["compared", "identical", "differing"]].sum()
    print(g.to_string())
    print("not ported (T2):", not_ported)
    print("not ported (T3):", not_ported3)
    sys.exit(0 if rep.differing.sum() == 0 else 1)


if __name__ == "__main__":
    main()
