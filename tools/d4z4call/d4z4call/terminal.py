"""Terminal-array layer: the inputs of the allele solve, built from one run's element catalogue.

Ports, rule for rule, of the code that produced the committed solve inputs
(d4z4_private/workflow/results/allele_reconstruction/inputs/, PROVENANCE.md):

  majority_vote()     135_juxtaposed_array_majority_vote_human_chr4_chr10.py  (L01 clusters, 10-kb gap;
                      L01.s01 votes chr10, other L01 sub-lineages chr4; > 25 % minority = mosaic)
  terminal_arrays()   builder of all_terminal_arrays_463hap.tsv (artifact version 68219705)
  full_units()        builder of array_full_units.tsv (artifact version a916497d)
  alleles_by_contig() builder of alleles_by_contig_463hap.tsv (artifact version e546229b)
  telomere_table()    builder of terminal_contigs_telomere.tsv (artifact version 10f9f5f6), with the
                      telomere scan applied to the first and last 20 kb of the contig exactly as it was
                      applied to the 50-kb end windows (forward window, and the end window reversed)
  telomere_models()   builder of terminal_contigs_telomere_models.tsv (artifact version 6254141c)

The L01 majority vote reads the run's lineage calls (`lineage`, `sublineage`, taxonomy v3), as the
published solve inputs do.

Inputs are pandas frames: E (elements with lineage calls and qA/qB flags), P (upstream-probe loci),
clen (contig -> length), ends (contig -> (first 20 kb, last 20 kb)).
"""
import re
from collections import Counter

import numpy as np
import pandas as pd


def majority_vote(E, max_gap=10_000, mosaic_fraction=0.25):
    rows = []
    E = E[~E.sample_id.isin(["", "T2T"])]
    for (sid, hap, contig), g in E.groupby(["sample_id", "haplotype", "contig"], sort=True):
        l01 = g[g.lineage == "L01"].sort_values(["start", "end"], kind="mergesort")
        if l01.empty:
            continue
        clusters, cur = [], []
        for r in l01.itertuples():
            if cur and r.start - cur[-1].end > max_gap:
                clusters.append(cur); cur = []
            cur.append(r)
        clusters.append(cur)
        for n, cl in enumerate(clusters, start=1):
            vote = Counter()
            for r in cl:
                sub = r.sublineage
                if isinstance(sub, str) and sub not in ("", "NA"):   # NA read back from TSV is NaN
                    vote["chr10" if sub == "L01.s01" else "chr4"] += 1
            inf = vote["chr4"] + vote["chr10"]
            start, end = min(r.start for r in cl), max(r.end for r in cl)
            if len(cl) < 2:
                call, mosaic, reason = "unresolved", "no", "singleton_L01_call"
            elif inf == 0:
                call, mosaic, reason = "unresolved", "no", "no_assigned_L01_sublineage"
            elif min(vote["chr4"], vote["chr10"]) / inf > mosaic_fraction:
                call, mosaic, reason = "unresolved", "yes", "minority_vote_gt_25pct"
            else:
                call = "chr4" if vote["chr4"] > vote["chr10"] else "chr10"
                mosaic, reason = "no", "clear_majority_vote"
            emb = g[(g.start >= start) & (g.end <= end)]
            # 135: pLAM-PAS copies among all embedded copies (annotation only; absent in old catalogues)
            pas = (list(emb.element_id[emb.plam_polyA_valid.astype(str).isin(["1", "1.0"])])
                   if "plam_polyA_valid" in emb.columns else None)
            rows.append(dict(sample_id=sid, haplotype=hap, contig=contig, local_array_id=f"{sid}|{hap}|{contig}|L01_{n}",
                             start=start, end=end, L01_repeat_count=len(cl), all_phase0_repeat_count=len(emb),
                             plam_polyA_valid_repeat_count=len(pas) if pas is not None else "NA",
                             plam_polyA_valid_element_ids=(";".join(pas) or "NA") if pas is not None else "NA",
                             chr4_votes=vote["chr4"], chr10_votes=vote["chr10"], unassigned_L01_repeats=len(cl) - inf,
                             majority_call=call, possible_mosaic=mosaic, resolution_reason=reason,
                             repeat_num_majority_rule=str(len(emb)) if call != "unresolved" else ""))   # empty, as in the published table
    return pd.DataFrame(rows)


def terminal_arrays(a, E, P, clen):
    a = a.copy()
    a["clen"] = a.contig.map(clen)
    tg = {k: v for k, v in E.groupby(["sample_id", "haplotype", "contig"])}
    cg = {k: v for k, v in P.groupby("contig")}
    rows = []
    for _, r in a.iterrows():
        e = tg.get((r.sample_id, r.haplotype, r.contig))
        lo = qa = qb = 0
        if e is not None:
            ins = e[(e.start >= r.start - 20000) & (e.end <= r.end + 20000)]
            qa = int((ins.qA_present == 1).sum()); qb = int((ins.qB_present == 1).sum())
            far = e[(e.end < r.start - 100_000) | (e.start > r.end + 100_000)]
            d = far.start.sub(r.end).abs().combine(far.end.sub(r.start).abs(), min)
            lo = int(((d >= 85e6) & (d <= 100e6)).sum())
        c = cg.get(r.contig)
        px = 0 if c is None else int((((c.start - r.start).abs() < 200_000) | ((c.end - r.end).abs() < 200_000)).sum())
        rows.append((lo, qa, qb, px))
    a[["locus", "qA", "qB", "prox"]] = pd.DataFrame(rows, index=a.index, columns=["locus", "qA", "qB", "prox"])
    a["type"] = ["hybrid" if m == "yes" else ("10-type" if c == "chr10" else "4-type" if c == "chr4" else "untyped")
                 for m, c in zip(a.possible_mosaic, a.majority_call)]
    a["place"] = ["4q35" if (cl > 145e6 and lo == 0) else "10q26" if lo > 0 else "unplaced" for cl, lo in zip(a.clen, a.locus)]
    a["lab"] = a.sample_id + "_" + a.haplotype
    a["dist_end"] = [min(s, cl - e) if pd.notna(cl) else None for s, e, cl in zip(a.start, a.end, a.clen)]
    a["both_probes"] = ((a.qA > 0) | (a.qB > 0)) & (a.prox > 0)
    gap = []
    for _, r in a.iterrows():
        c = cg.get(r.contig)
        if c is None:
            gap.append(np.nan); continue
        gap.append(int(np.minimum((c.end - r.start).abs(), (c.start - r.end).abs()).min()))
    a["probe_gap_bp"] = gap
    a["call"] = ["missing" if x == "singleton_L01_call" else t for x, t in zip(a.resolution_reason, a.type)]
    a["proximal_marker"] = a.probe_gap_bp.eq(0)
    a["distal_end"] = (a.qA > 0) | (a.qB > 0)
    a["placed_by_topology"] = a.place.where(a.place != "unplaced", "no")
    return a


def full_units(a, E):
    Eg = {k: v for k, v in E.groupby("contig")}
    out = a[["sample_id", "haplotype", "contig", "local_array_id"]].copy()
    out["full_units"] = [int(((g := Eg.get(r.contig)) is not None) and
                             ((g.start >= r.start) & (g.end <= r.end) & (g.length >= 2500)).sum())
                         for r in a.itertuples()]
    return out


def alleles_by_contig(a_full, clen):
    a_full = a_full.copy()
    a_full["prox_m"] = a_full.probe_gap_bp.le(1)
    a_full["dist_m"] = (a_full.qA > 0) | (a_full.qB > 0)
    c = a_full.groupby(["lab", "sample_id", "haplotype", "contig"]).agg(
        contig_bp=("clen", "first"), arrays=("local_array_id", "size"), L01_units=("L01_repeat_count", "sum"),
        v4=("chr4_votes", "sum"), v10=("chr10_votes", "sum"),
        singleton=("resolution_reason", lambda s: (s == "singleton_L01_call").all()),
        prox_marker=("prox_m", "any"), distal_end=("dist_m", "any"),
        kb_to_contig_end=("dist_end", "min"), locus=("locus", "max")).reset_index()
    c["kb_to_contig_end"] = (c.kb_to_contig_end / 1e3).round(1)
    c["contigs_in_haplotype"] = c.lab.map(c.groupby("lab").contig.nunique())
    c["both_markers"] = c.prox_marker & c.distal_end

    def contiguous(r):
        if r.singleton: return "missing"
        if r.contigs_in_haplotype <= 2: return "yes"
        return "yes" if r.both_markers else "no (scattered)"
    c["contiguous"] = c.apply(contiguous, axis=1)
    c["complete"] = c.both_markers.where(c.contiguous == "yes")
    c["placed"] = ["4q35" if (b > 145e6 and l == 0) else "10q26" if (l > 0 and b <= 145e6) else
                   ("both features" if (b > 145e6 and l > 0) else "not placed") for b, l in zip(c.contig_bp, c.locus)]

    def typ(r):
        inf = r.v4 + r.v10
        if inf < 2: return "missing"
        if min(r.v4, r.v10) / inf > 0.25: return "hybrid"
        return "10-type" if r.v10 > r.v4 else "4-type"
    c["type"] = c.apply(typ, axis=1)
    return c[["lab", "sample_id", "haplotype", "contig", "contig_bp", "contigs_in_haplotype", "arrays", "L01_units",
              "contiguous", "prox_marker", "distal_end", "complete", "kb_to_contig_end", "locus", "placed", "v4", "v10", "type"]]


TEL = re.compile(r"(?:TTAGGG|CCCTAA)")


def tract_with_offset(s, from_end=False, maxlen=20000, start_within=1000):
    L_s = len(s); n = 0; miss = 0; started = False; first = None
    for i in range(0, min(L_s, maxlen), 100):
        b = s[L_s - i - 100:L_s - i] if from_end else s[i:i + 100]
        ok = len(TEL.findall(b)) * 6 >= 50
        if ok:
            if not started: first = i
            started, miss = True, 0
            n = i + 100
        else:
            if not started and i >= start_within: break
            if started:
                miss += 1
                if miss > 1: break
    return (n - first if started else 0), (first if started else None)


def telomere_table(A, U, C, P, ends):
    A = A.merge(U[["local_array_id", "full_units"]], on="local_array_id", how="left")
    A["P"] = A.probe_gap_bp.le(1); A["D"] = (A.qA > 0) | (A.qB > 0)
    lo, hi, lo_off, hi_off = {}, {}, {}, {}
    for c in A.contig.unique():
        if c in ends:
            head, tail = ends[c]
            lo[c], lo_off[c] = tract_with_offset(head[:20000], False)
            # end window read from the end inward without reversing the string; this is the version
            # that produced the committed table (session transcript, telomere job of 2026-10-19). The
            # code stored with artifact 10f9f5f6 shows tail[::-1], which cannot match a q-arm tract.
            hi[c], hi_off[c] = tract_with_offset(tail[-20000:], True)
    strand = P.groupby("contig").strand.agg(lambda x: x.mode().iloc[0]) if len(P) else pd.Series(dtype=object)
    rows = []
    for c, g in A.groupby("contig"):
        r = C[C.contig == c].iloc[0]
        st = strand.get(c)
        fwd = (st == "+") if st is not None else ((g.clen.iloc[0] - g.end.max()) < g.start.min())
        g = g.sort_values("start", ascending=fwd)
        cl = int(g.clen.iloc[0])
        term = (cl - int(g.end.iloc[-1])) if fwd else (int(g.start.iloc[-1]) - 1)
        sp = [((b.start - a.end) if fwd else (a.start - b.end)) for a, b in zip(g.iloc[:-1].itertuples(), g.iloc[1:].itertuples())]
        rows.append(dict(lab=r.lab, contig=c, contig_Mb=round(cl / 1e6, 3),
                         orientation_from=("probe" if st is not None else "array position"), n_arrays=len(g),
                         marker_order="|".join(("P" if p else "") + ("D" if d else "") or "none" for p, d in zip(g.P, g.D)),
                         type_order="|".join(g.call.astype(str)),
                         units_order="|".join(str(int(u)) for u in g.full_units),
                         spacers_kb="|".join(f"{x/1e3:.1f}" for x in sp),
                         distal_array_to_contig_end_kb=round(term / 1e3, 1),
                         telomere_bp_distal_end=hi.get(c) if fwd else lo.get(c),
                         telomere_bp_proximal_end=lo.get(c) if fwd else hi.get(c),
                         telomere_offset_bp_distal_end=hi_off.get(c) if fwd else lo_off.get(c),
                         telomere_offset_bp_proximal_end=lo_off.get(c) if fwd else hi_off.get(c),
                         proximal_marker=bool(g.P.any()), distal_end=bool(g.D.any()),
                         place=("4q35" if cl > 145e6 else ("10q26" if r.locus > 0 else "not placeable")),
                         interstitial_copies=int(r.locus), contiguous_old=r.contiguous))
    return pd.DataFrame(rows)


def telomere_models(X):
    X = X.copy()
    X["telomere"] = (X.telomere_bp_distal_end >= 500) & (X.telomere_offset_bp_distal_end.fillna(1e9) <= 1000)
    X["complete"] = X.proximal_marker & X.distal_end & X.telomere
    X["strict"] = X.complete & X.place.isin(["4q35", "10q26"])

    def cfg(r):
        types = r.type_order.split("|")
        if r.n_arrays == 1:
            return "single array, hybrid" if types[0] == "hybrid" else "single array"
        base = f"cis, {r.n_arrays} arrays"
        if "hybrid" in types: base += ", contains a hybrid array"
        elif len(set(types)) > 1: base += ", arrays of different type"
        return base
    X["configuration"] = X.apply(cfg, axis=1)

    def model(r):
        if r.n_arrays == 1:
            return "1 single array" if r.type_order != "hybrid" else "2 single hybrid array"
        sp = [float(x) for x in str(r.spacers_kb).split("|")]
        types = r.type_order.split("|")
        rec = all(abs(x - 15.7) <= 0.3 for x in sp) or all(abs(x - 19.4) <= 0.3 for x in sp)
        if len(set(types)) > 1: return "5 cis, arrays of different type"
        return "3 cis, recurrent short spacer (15.7 kb / 19.4 kb)" if rec else "4 cis, other spacer (14.6-94.1 kb)"
    X["model"] = X.apply(model, axis=1)
    X["note"] = ""
    # The one manual reclassification of the published builder (HG00133_hap2, 2026-10-19) is applied
    # only when that haplotype is in the run; it is a model label and does not enter the solve.
    m = (X.lab == "HG00133_hap2") & X.complete & (X.n_arrays == 2)
    if m.sum() == 1:
        X.loc[m, "model"] = "1 single array"
        X.loc[m, "note"] = ("the '1-unit proximal array' is the inverted D4Z4 copy 42.3 kb upstream of the array "
                            "(opposite orientation to the 31-unit array), not a second array; reclassified single array 2026-10-19")
    return X
