"""Stage 3 (solve) and stage 4 (place) of DEFINITIONS.md "Allele reconstruction: complete ends,
allele models, solving, placement". Rules approved by M. Chiara 2026-10-19 (rules 1-5 accepted;
absence of the inverted copy is not evidence and may only support elimination; placement: direct
evidence first, then elimination).
Each haplotype has two chromosome ends. Contig classes:
  C  complete (proximal marker + array + distal end + telomere >= 500 bp): a finished end
  PD proximal marker + distal end, no telomere: an allele missing its telomeric end
  P  proximal marker only (proximal start);  Dt distal end + telomere (telomeric end)
  D  distal end, no telomere;  A array only;  M single L01 unit (missing, handled individually)
An end holds at most one start (C, PD, P) and at most one distal piece (C, PD, Dt, D); C stands alone;
A only joins an end built of pieces. Rule 5: PD + Dt of the same type form 'multi array, inferred',
allowed only when no assignment as good exists without it. Evidence on a contig (topology: >145 Mb
-> 4q35, interstitial locus -> 10q26; inverted copy present -> 4q35) ties it to an end: one end
carries at most one locus and the two ends never the same locus. Every assignment of pieces to at
most two ends is enumerated; the ones leaving the fewest pieces unassigned are optimal. An end
present in every optimal assignment is solved; other pieces are ambiguous; pieces unassigned in
every optimal assignment match no model. Complete and PD contigs occupy ends before any piece
(rules 1 and 5), but material carrying direct evidence is tied to its end and goes first (rule 3):
the optimum minimises, in order, unassigned material with direct evidence, unassigned complete /
PD / missing contigs, all unassigned material, and use of rule 5.
Revision 2026-10-20 (approved M. Chiara): unit size is the clinical-convention count of the L01
complete form (>= 3,100 bp) summed over the arrays between the anchors only (arrays proximal of the
probe, i.e. the 4q35 upstream inverted copy called as an L01 cluster, never count); the 2,500-bp layer
is carried alongside (count_unit_layers.py).
Revision 2026-10-27 (approved M. Chiara: "Models are learned from complete arrays. Placement is
done/inferred using complete with placement evidence. and finally elimination. What is left is
leftover, and reported."): no contig is removed before the solve. Contigs carrying a 10q26-type end on
an acrocentric short arm (acrocentric_10q26type_ends.tsv; model learned from NA19338_hap1,
assembly-complete) enter it like any other contig; they carry no placement evidence, and in every
haplotype that has them both slots are taken by ends with direct evidence, so they come out of the
solve as extra material (extra_ends.tsv labels them by that model). Material that no end can take is
extra material and is flagged also in haplotypes whose two slots are solved; haplotype_status.tsv
records, per haplotype, the slots holding an allele, the extra-material contigs and the status:
solved at 4q35 and 10q26 (with or without extra material), solved with a slot without an allele, or
ambiguous.
Usage: python solve_haplotypes.py <terminal_contigs_telomere.tsv> <alleles_by_contig.tsv>
       <all_terminal_arrays.tsv> <array_unit_layers.tsv> <lemmers_locus_genotypes.tsv>
       <human_phase0_raw_catalogue.tsv> <acrocentric_10q26type_ends.tsv> <outdir>"""
import sys, os, itertools, pandas as pd, numpy as np
fX, fC, fA, fU, fL, fK, fXE, out = sys.argv[1:9]
TYPE_TIEBREAK = "--type-tiebreak" in sys.argv   # what-if only, NOT an approved rule
os.makedirs(out, exist_ok=True)
X = pd.read_csv(fX, sep="\t"); C = pd.read_csv(fC, sep="\t"); A = pd.read_csv(fA, sep="\t")
U = pd.read_csv(fU, sep="\t"); L = pd.read_csv(fL, sep="\t")
A["lab"] = A.sample_id + "_" + A.haplotype
LAYER_COLS = ["span_bp", "n_elements", "complete_ge3100", "partial_lt3100", "merges_3100", "units_3100",
              "complete_ge2500", "partial_lt2500", "merges_2500", "units_2500"]
A = A.merge(U[["local_array_id", "outside_allele"] + LAYER_COLS], on="local_array_id", how="left")
assert A.units_3100.notna().all()
XE = pd.read_csv(fXE, sep="\t"); extra_ctgs = set(XE.contig)
# d4z4call: the published run asserted the census size (1,148 contigs, 463 haplotypes); a run on new
# assemblies has its own size, so the assertion is removed (one of two changes in this file; see line ~205).
X = X.merge(C[["contig", "type"]], on="contig", how="left")
K = pd.concat(ch[ch.contig.isin(set(X.contig))] for ch in pd.read_csv(
    fK, sep="\t", usecols=["contig", "start", "end", "length", "genomic_strand"], chunksize=50000))
strand = L.groupby("contig").strand.agg(lambda s: s.mode().iloc[0])
Ain = A[~A.outside_allele]
layer_sum = {col: Ain.groupby("contig")[col].sum() for col in LAYER_COLS}
units = layer_sum["units_3100"]
def units_order(contig):
    g = Ain[Ain.contig == contig]
    fwd = strand.get(contig, "+") == "+"
    g = g.sort_values("start", ascending=fwd)
    return "|".join(str(int(u)) for u in g.units_3100), "|".join(str(int(u)) for u in g.complete_ge2500)

def inverted_copy(contig):
    """present / absent (>=45 kb upstream assembled) / no evidence; orientation from the probe."""
    if contig not in strand.index: return "no evidence (no probe, orientation unknown)"
    fwd = strand[contig] == "+"
    g = A[A.contig == contig]; e = K[K.contig == contig]
    g = g.assign(o=[e[(e.start >= a.start) & (e.end <= a.end)].genomic_strand.mode().iloc[0]
                    if len(e[(e.start >= a.start) & (e.end <= a.end)]) else "?" for a in g.itertuples()])
    main = g.loc[g.L01_repeat_count.idxmax(), "o"]
    gm = g[g.o == main].sort_values("start", ascending=fwd)
    if gm.empty: return "no evidence (orientation unknown)"
    a0 = gm.iloc[0]
    avail = (a0.start - 1) if fwd else (a0.clen - a0.end)
    up = e[e.end < a0.start] if fwd else e[e.start > a0.end]
    d = (a0.start - up.end) if fwd else (up.start - a0.end)
    if len(up[(d >= 25000) & (d <= 60000) & (up.genomic_strand != main)]): return "present"
    return "absent (>=45 kb upstream assembled)" if avail >= 45000 else "no evidence (upstream not assembled)"

tel_any = X[["telomere_bp_distal_end", "telomere_bp_proximal_end"]].max(axis=1) >= 500
def cls(r, t):
    if r.type_order == "missing": return "M"
    if r.proximal_marker and r.distal_end: return "C" if (r.telomere_bp_distal_end >= 500 and
                                                         (r.telomere_offset_bp_distal_end or 0) <= 1000) else "PD"
    if r.proximal_marker: return "P"
    if r.distal_end: return "Dt" if t else "D"
    return "A"
X["cls"] = [cls(r, t) for r, t in zip(X.itertuples(), tel_any)]
X["inverted_copy"] = [inverted_copy(c) for c in X.contig]
X["topo"] = np.where(X.contig_Mb > 145, "4q35", np.where(X.interstitial_copies > 0, "10q26", ""))
def evidence(r):
    s = {r.topo} - {""}
    if r.inverted_copy == "present": s.add("4q35")
    return s
X["ev"] = X.apply(evidence, axis=1)
X["ev_str"] = X.ev.apply(lambda s: "conflict" if len(s) > 1 else (next(iter(s)) if s else ""))
uo = [units_order(c) for c in X.contig]
X["units_order_old"] = X.units_order
X["units_order"] = [u[0] for u in uo]
same = sum(str(o) == u[1] for o, u in zip(X.units_order_old, uo))
print("units_order check: previous order string reproduced (2,500-bp complete units, arrays inside the allele) for",
      same, "of", len(X), "contigs")
X["extra_end"] = X.contig.isin(extra_ctgs)
X.to_csv(f"{out}/contig_classes.tsv", sep="\t", index=False, columns=[
    "lab", "contig", "contig_Mb", "cls", "type", "topo", "inverted_copy", "ev_str", "marker_order",
    "units_order", "telomere_bp_distal_end", "telomere_bp_proximal_end", "extra_end"])

START, DIST = {"C", "PD", "P", "M"}, {"C", "PD", "Dt", "D", "M"}
def end_ok(items):
    cl = [x[1] for x in items]
    if not items: return True
    if ("C" in cl or "M" in cl) and len(cl) > 1: return False
    if sum(c in START for c in cl) > 1: return False
    nd = sum(c in DIST for c in cl)
    rule5 = False
    if nd > 1:
        # rule 5: PD + Dt of the same type -> multi array, inferred
        if sorted(c for c in cl if c in DIST) == ["Dt", "PD"] and len({x[2] for x in items if x[1] in ("PD", "Dt")}) == 1:
            rule5 = True
        else: return False
    if "A" in cl and ("PD" in cl or "C" in cl) and not rule5: return False
    if all(c == "A" for c in cl): return False
    ev = set().union(*[x[3] for x in items])
    if len(ev) > 1: return False
    return ("rule5" if rule5 else True)

def status(items):
    cl = sorted(x[1] for x in items)
    if cl == ["C"]: return "complete"
    if cl == ["M"]: return "missing: a single partial L01 element, no complete unit"
    if "PD" in cl and "Dt" in cl: return "multi array, inferred (proximal allele + telomeric piece)"
    if cl == ["PD"]: return "incomplete: telomere not assembled"
    s, d = any(c in START for c in cl), [c for c in cl if c in ("Dt", "D")]
    if s and d: return "joined" + (", telomere not assembled" if d == ["D"] else "")
    if s: return "proximal start only: telomeric end not assembled"
    return "telomeric end only: proximal start not assembled" if d == ["Dt"] else "distal piece only, no telomere"

res_ends, res_left, hap_status = [], [], []
for lab, g in X.groupby("lab"):   # 2026-10-27: no contig is removed before the solve
    items = [(r.contig, r.cls, r.type, r.ev) for r in g.itertuples()]
    best, sols = None, []
    for assign in itertools.product((0, 1, 2), repeat=len(items)):  # 0 = unassigned
        e1 = [it for it, a in zip(items, assign) if a == 1]; e2 = [it for it, a in zip(items, assign) if a == 2]
        o1, o2 = end_ok(e1), end_ok(e2)
        if not (o1 and o2): continue
        ev1 = set().union(*[x[3] for x in e1]) if e1 else set(); ev2 = set().union(*[x[3] for x in e2]) if e2 else set()
        if ev1 and ev1 == ev2: continue
        # rules 1 and 5: a complete contig is a finished end and a PD contig is an allele, so they
        # occupy ends before any piece; pieces fill what remains
        # rule 3: material carrying direct evidence is tied to its end, so it is assigned before
        # material without evidence
        left_allele_ev = sum(a == 0 and it[1] in ("C", "PD", "M") and bool(it[3]) for it, a in zip(items, assign))
        left_allele = sum(a == 0 and it[1] in ("C", "PD", "M") for it, a in zip(items, assign))
        left_ev = sum(a == 0 and bool(it[3]) for it, a in zip(items, assign))
        left = sum(a == 0 for a in assign); r5 = (o1 == "rule5") + (o2 == "rule5")
        mism = 0
        if TYPE_TIEBREAK:
            for e in (e1, e2):
                ts = {x[2] for x in e if x[1] != "A"} - {"hybrid", "missing"}
                mism += len(ts) > 1
        key = (left_ev, left_allele, left, r5, mism)
        sol = frozenset(frozenset(x[0] for x in e) for e in (e1, e2) if e)
        if best is None or key < best: best, sols = key, [sol]
        elif key == best and sol not in sols: sols.append(sol)
    common = frozenset.intersection(*sols) if sols else frozenset()
    evmap = {it[0]: it[3] for it in items}
    def loc(end): 
        ev = set().union(*[evmap[c] for c in end]); return next(iter(ev)) if ev else ""
    occupied = set.intersection(*[{loc(e) for e in sol} - {""} for sol in sols]) if sols else set()
    cores = []
    for l in sorted(occupied):
        ends_l = [next(e for e in sol if loc(e) == l) for sol in sols]
        core = frozenset.intersection(*ends_l)
        if core and core not in common: cores.append((core, len({frozenset(e - core) for e in ends_l})))
    assigned_any = set().union(*[set().union(*s_) for s_ in sols]) if sols else set()
    solved_ctgs = (set().union(*common) if common else set()) | set().union(*[c for c, _ in cores]) if (common or cores) else set()
    n_ends_all = {len(sol) for sol in sols}
    for end in common:
        its = [it for it in items if it[0] in end]
        ev = set().union(*[x[3] for x in its])
        res_ends.append(dict(lab=lab, contigs=";".join(sorted(end)), classes="+".join(sorted(x[1] for x in its)),
                             status=status(its), direct_evidence=next(iter(ev)) if ev else "",
                             loci_occupied_in_all_assignments=";".join(sorted(occupied)),
                             ends_in_haplotype=(n_ends_all.pop() if len(n_ends_all) == 1 else -1) if False else
                             (min({len(sol) for sol in sols}) if len({len(sol) for sol in sols}) == 1 else -1)))
    for core, k in cores:
        its = [it for it in items if it[0] in core]
        ev = set().union(*[x[3] for x in its])
        res_ends.append(dict(lab=lab, contigs=";".join(sorted(core)), classes="+".join(sorted(x[1] for x in its)),
                             status=f"partly solved: {status(its)}; the rest of this end is ambiguous ({k} alternatives)",
                             direct_evidence=next(iter(ev)) if ev else "",
                             loci_occupied_in_all_assignments=";".join(sorted(occupied)),
                             ends_in_haplotype=(min({len(sol) for sol in sols}) if len({len(sol) for sol in sols}) == 1 else -1)))
    for it in items:
        if it[0] in solved_ctgs: continue
        why = ("ambiguous: more than one assignment leaves as few pieces unassigned" if it[0] in assigned_any
               else "matches no model: no end of this haplotype can take it")
        res_left.append(dict(lab=lab, contig=it[0], cls=it[1], reason=why))
    hap_status.append(dict(lab=lab, n_optimal=len(sols), unassigned_in_best=best[0] if best else None,
                           solved=len(sols) == 1))
E = pd.DataFrame(res_ends).sort_values(["lab", "contigs"]).reset_index(drop=True)
Lf = pd.DataFrame(res_left, columns=["lab", "contig", "cls", "reason"]).sort_values(["lab", "contig"]).reset_index(drop=True); H = pd.DataFrame(hap_status)
# d4z4call: columns= added so that a run with no leftover contig does not fail (never empty in the published census)
# placement: direct evidence first, then elimination within the haplotype
E["placement"], E["placement_layer"] = E.direct_evidence, np.where(E.direct_evidence != "", "direct evidence", "")
E["elimination_support"] = ""
xi = X.set_index("contig")
for lab, g in E.groupby("lab"):
    occ = set(filter(None, str(g.loci_occupied_in_all_assignments.iloc[0]).replace("nan", "").split(";")))
    un = g[g.placement == ""]
    if len(occ) == 1 and len(un) == 1 and int(g.ends_in_haplotype.iloc[0]) == 2:
        i = un.index[0]; slot = ({"4q35", "10q26"} - occ).pop()
        E.loc[i, ["placement", "placement_layer"]] = [slot, "elimination"]
        sup = []
        for c in un.contigs.iloc[0].split(";"):
            r = xi.loc[c]
            if r.interstitial_copies == 0 and r.contig_Mb > 100: sup.append("interstitial locus absent over >100 Mb")
            if r.inverted_copy.startswith("absent"): sup.append("inverted copy absent")
        E.loc[i, "elimination_support"] = "; ".join(sorted(set(sup)))
dup = E[E.placement != ""].groupby(["lab", "placement"]).size()
E["slot_conflict"] = [dup.get((l, p), 0) > 1 for l, p in zip(E.lab, E.placement)]
E["unit_size"] = [int(sum(units.get(c, 0) for c in s.split(";"))) for s in E.contigs]
for col in LAYER_COLS:
    E[col] = [int(sum(layer_sum[col].get(c, 0) for c in s.split(";"))) for s in E.contigs]
# exact when the allele lies on one contig with both anchors (complete, or PD without telomere) or is
# a single partial element (missing); a lower bound when the end is built from pieces or lacks an anchor
E["unit_size_is_lower_bound"] = ~E.classes.isin(["C", "PD", "M"])
# haplotype status (2026-10-27, M. Chiara: solved means both allele slots occupied; what is left over
# after the solve is extra material, flagged also in solved haplotypes). A slot holds an allele when a
# placed end with at least one complete unit occupies it ('missing' = a single partial element).
nomodel = Lf[Lf.reason.str.startswith("matches no model")] if len(Lf) else Lf
slots_allele = E[E.placement.isin(["4q35", "10q26"]) & ~E.status.str.startswith("missing")].groupby("lab").placement.nunique()
H["slots_with_allele"] = H.lab.map(slots_allele).fillna(0).astype(int)
H["extra_material_contigs"] = H.lab.map(nomodel.groupby("lab").size()).fillna(0).astype(int)
def hap_state(r):
    if not r.solved: return "ambiguous"
    s = "solved at 4q35 and 10q26" if r.slots_with_allele == 2 else "solved, a slot without an allele"
    return s + (", with extra material" if r.extra_material_contigs else "")
H["haplotype_status"] = H.apply(hap_state, axis=1)
E.to_csv(f"{out}/solved_ends.tsv", sep="\t", index=False)
Lf.to_csv(f"{out}/unsolved_material.tsv", sep="\t", index=False)
H.to_csv(f"{out}/haplotype_status.tsv", sep="\t", index=False)
used = set(";".join(E.contigs).split(";")) | set(Lf.contig)
XEo = X[X.extra_end][["lab", "contig", "contig_Mb", "cls", "type", "inverted_copy", "telomere_bp_distal_end"]].copy()
for col in LAYER_COLS: XEo[col] = [int(layer_sum[col].get(c, 0)) for c in XEo.contig]
XEo.to_csv(f"{out}/extra_ends.tsv", sep="\t", index=False)
assert used == set(X.contig)
assert set(XEo.contig) <= set(nomodel.contig)   # every acrocentric-model contig comes out as extra material
assert len(set(";".join(E.contigs).split(";")) & set(Lf.contig)) == 0
print("extra material matching the 10q26-type acrocentric model:", len(XEo))
print(H.haplotype_status.value_counts().to_string())
print("ends", len(E), "| unsolved contigs", len(Lf), "| haplotypes solved uniquely", int(H.solved.sum()), "of", len(H))
print(E.status.value_counts().to_string()); print(); print(E.groupby(["placement_layer", "placement"]).size().to_string())
print(); print(Lf.reason.value_counts().to_string()); print("slot conflicts:", int(E.slot_conflict.sum()))
