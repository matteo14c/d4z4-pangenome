"""Repeat-unit counting layers per terminal L01 array (DEFINITIONS.md "Repeat-unit counting", revised
2026-10-20, approved M. Chiara). For every array the elements inside its interval (+/-50 bp, as in
finalize_allele_reaudit.py) are counted twice, once with the L01 complete form of Figure 1 (>= 3,100 bp)
and once with the earlier 2,500-bp threshold:
  complete_ge<T>   elements >= T bp (the pLAM-bearing terminal unit, 3.52-3.54 kb, is included)
  partial_lt<T>    elements < T bp (proximal partial, qB trailing partial, cut or split units)
  merges_<T>       pairs of adjacent internal elements, both < T bp, <= 100 bp apart, summing to
                   3,000-3,600 bp: one unit split by the caller, counted once
  units_<T>        clinical-convention count = complete_ge<T> + merges_<T>
  span_bp          array interval length (end - start + 1)
outside_allele marks an array lying on the proximal side of the probe that abuts the most proximal
array of its contig (the 4q35 upstream inverted copy when called as an L01 cluster). Units are counted
only between the anchors, so such an array never contributes to an allele.
Usage: python count_unit_layers.py <all_terminal_arrays.tsv> <human_phase0_terminal_probe_integrated.tsv>
       <lemmers_locus_genotypes.tsv> <out.tsv>"""
import sys, pandas as pd
fA, fE, fL, fout = sys.argv[1:5]
A = pd.read_csv(fA, sep="\t")
ctgs = set(A.contig)
E = pd.concat(ch[ch.contig.isin(ctgs)] for ch in pd.read_csv(fE, sep="\t", usecols=["contig", "start", "end", "length"],
                                                             chunksize=50000, low_memory=False))
L = pd.read_csv(fL, sep="\t")
Ec = {k: g.sort_values(["start", "end"]) for k, g in E.groupby("contig")}
Lc = {k: g for k, g in L.groupby("contig")}

def layer(L_, st, en, T):
    comp = sum(l >= T for l in L_); merges = 0; i = 0
    while i < len(L_) - 1:
        int1 = (i > 0 or L_[i] >= T); int2 = (i + 1 < len(L_) - 1 or L_[i + 1] >= T)
        if (int1 and int2 and L_[i] < T and L_[i + 1] < T and st[i + 1] - en[i] <= 100
                and 3000 <= L_[i] + L_[i + 1] <= 3600):
            merges += 1; i += 2
        else:
            i += 1
    return comp, len(L_) - comp, merges, comp + merges

rows = []
for a in A.itertuples():
    g = Ec.get(a.contig)
    em = g[(g.start >= a.start - 50) & (g.end <= a.end + 50)] if g is not None else E.iloc[0:0]
    L_ = em.length.astype(int).tolist(); st = em.start.astype(int).tolist(); en = em.end.astype(int).tolist()
    r = dict(local_array_id=a.local_array_id, sample_id=a.sample_id, haplotype=a.haplotype, contig=a.contig,
             start=int(a.start), end=int(a.end), span_bp=int(a.end - a.start + 1), n_elements=len(L_))
    for T in (3100, 2500):
        c, p, m, u = layer(L_, st, en, T)
        r.update({f"complete_ge{T}": c, f"partial_lt{T}": p, f"merges_{T}": m, f"units_{T}": u})
    rows.append(r)
R = pd.DataFrame(rows)
# arrays proximal of the probe abutting the most proximal array of the contig are outside every allele
R["outside_allele"] = False
for c, g in R.groupby("contig"):
    p = Lc.get(c)
    if p is None or len(g) < 2: continue
    abut = []
    for a in g.itertuples():
        for q in p.itertuples():
            if q.strand == "+" and 0 <= a.start - q.end <= 1: abut.append((a, q))
            if q.strand == "-" and 0 <= q.start - a.end <= 1: abut.append((a, q))
    if not abut: continue
    fwd = abut[0][1].strand == "+"
    a0, q0 = min(abut, key=lambda t: t[0].start) if fwd else max(abut, key=lambda t: t[0].end)
    for a in g.itertuples():
        if (fwd and a.end < q0.start) or ((not fwd) and a.start > q0.end):
            R.loc[a.Index, "outside_allele"] = True
R = R.sort_values(["contig", "start"]).reset_index(drop=True)
R.to_csv(fout, sep="\t", index=False)
print("arrays", len(R), "| outside the allele:", int(R.outside_allele.sum()),
      sorted((R[R.outside_allele].sample_id + "_" + R[R.outside_allele].haplotype).tolist()))
print("units_3100 != units_2500 in", int((R.units_3100 != R.units_2500).sum()), "arrays | merges 3100:",
      int(R.merges_3100.sum()), "| merges 2500:", int(R.merges_2500.sum()))
