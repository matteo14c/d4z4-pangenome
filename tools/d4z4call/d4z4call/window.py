"""Proximal-window reading and name attribution of placed 4q35 / 10q26 ends.

Port of the as-run final implementation of 2026-11-03b (project file
`_stage_/labels_rebuild_2026-11-03b/labels_rebuild_impl1_2026-11-03b.py`, with the per-end classes of
`_stage_/prefinal_2026-11-03/labels/build_label_tables_2026-11-03.py` that make Data S14), and of the two
lines of `workflow/scripts/allele_reconstruction/build_solved_tables.py` and
`build_complete_allele_table.py` that give each end its model and composition (allele configuration of
`section_fshd_population_min10_2026-11-02.py`, function config).

Window markers (per upstream-probe locus; the locus in probe orientation aligned alone to the Lemmers 2010
probe with `nucmer -l 9 --maxmatch -c 50`, `show-snps -Clr`, as build_upstream_probe_catalog.py):
  SSLP product   GGTGGAGTTCTGGTTTCAGC / CCTGTGCTTCAGAGGCATTTG, each found exactly once with <= 2
                 mismatches and none in the five 3' bases, reverse after forward, product inside an aligned
                 interval and without N; size = product length, + 1 bp when the 8-nt insertion
                 (CTAGTGGG before CAAGGATCC) is present; elements parsed from the product.
  D4F104S1       15 positions of the probe, 3,224-3,611 (AF117653 4,409-4,796 minus 1,185); a position
                 outside every aligned interval is 'n' (not observed); a deleted base is '-'.
Per placed end:
  window         first upstream-probe locus (catalogue order) on the first contig of the end that holds one.
  distal variant B if the distal-most distal array carries a qB copy, else A if it carries a qA copy, else
                 missing (array choice as section_allele_numbers.py).
  structure      in-silico BlnI (CCTAGG before CCCGGTGAGAGA) / XapI (CCGTGAAATT[CT], copy positions
                 900-2,500) reading of the unit after the window: 4q35 standard / H / Hi; 10q26 standard /
                 H / T, or a stated 'no published class' / 'undetermined' reason.
  name           chromosome + distal variant + SSLP size + suffix (published rule; D4F104S1 is not used,
                 2026-11-03b). Scorable needs a window, an SSLP product, distal A or B and a structure class.
  window reading the Lemmers 2010 Fig. 4 rows with the same SSLP size and the same 15-position D4F104S1 (all
                 15 positions observed); several names = composite.
  pattern        (SSLP size, D4F104S1) of a complete window; pattern ids P01-P28 are those of the census
                 (frozen table window/window_patterns_census.tsv); P10 = 159 bp on the 10B161T/4B163 D4F104S1.
Every rule, threshold and tie-break is the original one.
"""
import collections, os, re, subprocess, tempfile, uuid
from multiprocessing import Pool

import pandas as pd

# ------------------------------------------------------------------ constants of labels_rebuild_impl1_2026-11-03b.py
FP, RP = "GGTGGAGTTCTGGTTTCAGC", "CCTGTGCTTCAGAGGCATTTG"
_rc = lambda s: s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
RPrc = _rc(RP)
D15_AF = [4409, 4499, 4519, 4530, 4534, 4576, 4592, 4643, 4666, 4674, 4717, 4754, 4761, 4790, 4796]
D15 = [x - 1185 for x in D15_AF]
assert D15[:5] == [3224, 3314, 3334, 3345, 3349] and D15[-1] == 3611
ELEM = re.compile(r"^(?P<run1>(?:CA)+)(?P<aa>AA)?(?P<run2>(?:CA)*)(?P<s1595>[GT])T(?P<ct1>(?:CT)+)GTATGTCTCTTT"
                  r"(?P<ct2>(?:CT)*)GT(?P<ct3>(?:CT)+)(?P<sp>[ACGT]CTTCCTG)(?P<ins8>CTAGTGGG)?CAAGGATCC")
BLN = re.compile("(?=([ACGTN]{6})CCCGGTGAGAGA)")
XAP = re.compile("(?=CCGTGAAATT([ACGTN]))")
SUFFIX = {"standard": "", "T": "T", "H": "H", "Hi": "Hi"}
PUBN = ("4A157Hi 4A159 4A159Hi 4A161 4A161Hi 4B161 4B162 4B163 4A163 4A166 4A166Hi 4A166H 4C166H 4B166 4B168 4B168Hi "
        "4A168 4A170 4B170 4A172 4B172 4B172Hi 4B174 10B161T 10A162 10A164 10A164H 10A166 10A166H 10A176T 10A180T "
        "4A161L 4B164").split()
EL = ["CA1", "s1571", "CA2", "s1595", "CT1", "CT2", "CT3", "ins8"]
ELPOS = dict(CA1=1551, s1571=1571, CA2=1573, s1595=1595, CT1=1597, CT2=1619, CT3=1623, ins8=1644)
NAME_NOTE = "D4F104S1 requirement dropped for the name: window not fully observed"
P10 = "P10"


# ------------------------------------------------------------------ reference tables
def window_reference(bundle, override=None):
    """Folder with the frozen window tables: --window-reference, $D4Z4CALL_WINDOW_REFERENCE, or <bundle>/window."""
    for p in (override, os.environ.get("D4Z4CALL_WINDOW_REFERENCE"), os.path.join(bundle, "window") if bundle else None):
        if p and os.path.exists(os.path.join(p, "lemmers2010_fig4_transcribed.tsv")):
            return p
    raise SystemExit("window reference not found: pass --window-reference or set D4Z4CALL_WINDOW_REFERENCE "
                     "(folder with lemmers2010_fig4_transcribed.tsv and window_patterns_census.tsv)")


def read_fig4(wref):
    F4 = pd.read_csv(os.path.join(wref, "lemmers2010_fig4_transcribed.tsv"), sep="\t")
    F4["base"] = F4.name.str.replace(r"[abc]$", "", regex=True)
    assert set(F4.base) <= set(PUBN)
    return F4


def read_patterns(wref):
    T = pd.read_csv(os.path.join(wref, "window_patterns_census.tsv"), sep="\t", dtype={"D4F104S1": str})
    return {f"{int(s)}|{d}": p for p, s, d in zip(T.pattern_id, T.sslp_size, T.D4F104S1)}


def read_fasta(path):
    R, h = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            h = line[1:].split()[0]; R[h] = []
        elif h:
            R[h].append(line.upper())
    return {k: "".join(v) for k, v in R.items()}


# ------------------------------------------------------------------ NUCmer of a probe locus (delta kept)
def _nucmer_delta_snps(ref, seq, nucmer, show_snps, tmp):
    tok = uuid.uuid4().hex[:12]
    fa = os.path.join(tmp, f"q_{tok}.fa"); pre = os.path.join(tmp, f"r_{tok}")
    with open(fa, "w") as fh:
        fh.write(f">query\n{seq}\n")
    subprocess.run([nucmer, "-l", "9", "--maxmatch", "-c", "50", f"--prefix={pre}", ref, fa],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    r = subprocess.run([show_snps, "-Clr", f"{pre}.delta"], check=True, capture_output=True, text=True)
    delta = open(f"{pre}.delta").read()
    for f in (fa, f"{pre}.delta"):
        try:
            os.remove(f)
        except OSError:
            pass
    return delta, r.stdout


_CFG = {}


def _init(cfg):
    _CFG.update(cfg)


def _work(item):
    key, seq = item
    return key, _nucmer_delta_snps(_CFG["ref"], seq, _CFG["nucmer"], _CFG["show_snps"], _CFG["tmp"])


def nucmer_many(ref, items, nucmer, show_snps, threads, tmp_root):
    """items: [(key, sequence)] -> {key: (delta text, show-snps text)}"""
    if not items:
        return {}
    tmp = tempfile.mkdtemp(prefix="nucmer_w_", dir=tmp_root)
    with Pool(max(1, min(threads, len(items))), initializer=_init,
              initargs=(dict(ref=ref, nucmer=nucmer, show_snps=show_snps, tmp=tmp),)) as p:
        res = dict(p.imap_unordered(_work, items))
    try:
        os.rmdir(tmp)
    except OSError:
        pass
    return res


# ------------------------------------------------------------------ window markers of one probe locus
def delta_intervals(text):
    """impl1 delta(): alignment header lines (7 integers) -> (ref start, ref end, query start, query end)"""
    rng = []
    for line in text.splitlines():
        x = line.split()
        if len(x) == 7 and all(t.lstrip("-").isdigit() for t in x):
            rng.append(tuple(int(t) for t in x[:4]))
    return rng


def snp_calls(text):
    """impl1 snps(): show-snps -Clr rows; substitutions and deletions ('.') by probe position"""
    sub = {}
    for line in text.splitlines():
        x = line.split()
        if len(x) >= 11 and x[0].isdigit() and x[1] != ".":
            sub[int(x[0])] = x[2]
    return sub


def primer_hits(s, q, three_prime_slice):
    out = []
    for i in range(len(s) - len(q) + 1):
        w = s[i:i + len(q)]
        mm = [k for k in range(len(q)) if w[k] != q[k]]
        if len(mm) <= 2 and not any(k in three_prime_slice for k in mm):
            out.append((i, len(mm)))
    return out


def locus_markers(locus_id, seq, delta_text, snps_text, probe):
    """One row of locus_markers_941 (impl1 step 2)."""
    d = dict(locus_id=locus_id, window_bp=len(seq))
    rng = delta_intervals(delta_text); sub = snp_calls(snps_text)
    d["probe_aligned"] = ",".join(f"{a}-{b}" for a, b, _, _ in rng)
    fh = primer_hits(seq, FP, set(range(len(FP) - 5, len(FP))))
    rh = primer_hits(seq, RPrc, set(range(0, 5)))
    d["primer_hits"] = f"F{len(fh)} R{len(rh)}"
    d["sslp_status"] = "no product"
    if len(fh) == 1 and len(rh) == 1 and rh[0][0] > fh[0][0]:
        i, j = fh[0][0], rh[0][0] + len(RPrc)
        amp = seq[i:j]
        inside = any(min(c, e) <= i + 1 and j <= max(c, e) for _, _, c, e in rng)
        d.update(amp_seq=amp, amp_len=len(amp), primer_mismatches=fh[0][1] + rh[0][1])
        d["sslp_status"] = "N in product" if "N" in amp else ("product outside aligned interval" if not inside else "ok")
        d["ins8"] = "+" if "CTAGTGGGCAAGGATCC" in amp else "-"
        d["sslp_size"] = len(amp) + (1 if d["ins8"] == "+" else 0)
        m = ELEM.match(amp[19:])
        if m:
            g = m.groupdict()
            if g["aa"]:
                d.update(CA1=len(g["run1"]) // 2, s1571="A", CA2=len(g["run2"]) // 2)
            else:
                k = len(g["run1"]) // 2
                d.update(CA1=9, s1571="C", CA2=k - 10)
            d.update(s1595=g["s1595"], CT1=len(g["ct1"]) // 2, CT2=len(g["ct2"]) // 2, CT3=len(g["ct3"]) // 2,
                     spacer_1635=("C" if g["sp"][0] == "C" else f"C>{g['sp'][0]}"), parse="ok")
            assert d["ins8"] == ("+" if g["ins8"] else "-")
        else:
            d["parse"] = "unparsed"
    geno = []
    for p in D15:
        if not any(a <= p <= b for a, b, _, _ in rng):
            geno.append("n")
        else:
            b = sub.get(p, probe[p - 1])
            b = "-" if b == "." else b  # a deletion is assembled sequence, observed as "-"
            geno.append(b if b in "ACGT-" else "n")
    d["D4F104S1"] = "".join(geno)
    d["D4F104S1_observed"] = "n" not in d["D4F104S1"]
    return d


MARKER_COLS = ["locus_id", "window_bp", "probe_aligned", "primer_hits", "sslp_status", "amp_seq", "amp_len",
               "primer_mismatches", "ins8", "sslp_size", "CA1", "s1571", "CA2", "s1595", "CT1", "CT2", "CT3",
               "spacer_1635", "parse", "D4F104S1", "D4F104S1_observed"]


# ------------------------------------------------------------------ in-silico BlnI / XapI
def b_calls(s):
    return ["B+" if m.group(1) == "CCTAGG" else "B-" for m in BLN.finditer(s)]


def x_sites(s):
    return [(m.start(), "X+" if m.group(1) in "CT" else "X-") for m in XAP.finditer(s) if 900 <= m.start() <= 2500]


# ------------------------------------------------------------------ model and composition of an end
def _vote(v4, v10):
    inf = v4 + v10
    if inf < 2:
        return "missing"
    return "hybrid" if min(v4, v10) / inf > 0.25 else ("10-type" if v10 > v4 else "4-type")


def end_model_composition(status, contigs, A_all, C, K):
    """build_solved_tables.py: a complete end takes model and composition from build_complete_allele_table.py
    (arrays of its contig outside the upstream inverted copy = outside_allele False; model one / multi array with
    the orientation of the arrays, by the mode of their copies' strands; composition = the array call, hybrid if
    any array is hybrid, the common call or 'different type'); otherwise model from the status and composition
    from the 4-type / 10-type votes of its contigs (hybrid when the minority exceeds 25 %).
    A_all: terminal arrays with outside_allele; C: alleles_by_contig indexed by contig; K: copies (contig, start,
    end, genomic_strand)."""
    ctgs = contigs.split(";")
    if status == "complete":
        g = A_all[(A_all.contig == ctgs[0]) & (A_all.outside_allele != True)]
        e = K[K.contig == ctgs[0]]
        orients = [e[(e.start >= a.start) & (e.end <= a.end)].genomic_strand.mode().iloc[0] for a in g.itertuples()]
        types = list(g.call.astype(str)); n = len(g)
        model = "one array" if n == 1 else "multi array"
        orientation = "" if n == 1 else ("same" if len(set(orients)) == 1 else "opposite")
        if n == 1:
            compo = types[0]
        elif "hybrid" in types:
            compo = "hybrid"
        else:
            compo = types[0] if len(set(types)) == 1 else "different type"
        return model + (f", {orientation} orientation" if orientation else ""), compo
    model = ("multi array, inferred" if status.startswith("multi") else
             "no complete unit" if status.startswith("missing") else "one array")
    return model, _vote(int(C.loc[ctgs, "v4"].sum()), int(C.loc[ctgs, "v10"].sum()))


def config(composition, model, locus):
    """section_fshd_population_min10_2026-11-02.py config()"""
    if pd.isna(composition) or composition == "missing":
        return "no array"
    if str(model).startswith("multi"):
        return "arrays in cis"
    if composition == "hybrid":
        return "hybrid array"
    if locus == "10q26" and composition == "4-type":
        return "4-type array at 10q26"
    if locus == "4q35" and composition == "10-type":
        return "10-type array at 4q35"
    return "single homogeneous array of the locus type"


# ------------------------------------------------------------------ per placed end
def fields(n):
    m_ = re.fullmatch(r"(4|10)([ABC])(\d{3})(.*)", n)
    return m_.group(1), m_.group(2), int(m_.group(3)), m_.group(4)


PF = {n: fields(n) for n in PUBN}


def _norm(v):
    return int(v) if isinstance(v, float) and v == v and v.is_integer() else v


def seq_diffs(r, f):
    dif = []
    for e in EL:
        if str(_norm(getattr(r, e))) != str(getattr(f, e)):
            dif.append(f"SSLP {e} (AF117653 {ELPOS[e]}) {getattr(f, e)}>{_norm(getattr(r, e))}")
    if isinstance(r.spacer_1635, str) and r.spacer_1635 != "C":
        dif.append(f"SSLP spacer AF117653 1635 {r.spacer_1635}")
    for i, (o, q) in enumerate(zip(r.D4F104S1, f.D4F104S1)):
        if o != q:
            dif.append(f"D4F104S1 AF117653 {D15_AF[i]} (probe {D15[i]}) {q}>{o}")
    return dif


def end_elements(ends, A, elements):
    """impl1 ELS: per end, the copies inside each array (of the allele) on the end's contigs, in contig order,
    array order and copy order. elements: element_id, contig, s, e."""
    abyc = {c: g for c, g in A.groupby("contig")}
    ebyc = {k: g for k, g in elements.groupby("contig")}
    ELS = {}
    for r in ends.itertuples():
        rows_ = []
        if isinstance(r.contigs, str):
            for c in r.contigs.split(";"):
                if c in abyc and c in ebyc:
                    g = ebyc[c]
                    for a in abyc[c].itertuples():
                        rows_ += [(c, x.element_id, x.s) for x in g[(g.s >= a.start) & (g.e <= a.end)].itertuples()]
        ELS[r.end_id] = rows_
    return ELS


def name_ends(ends, A, loci, LM, ELS, SEQ, F4, patterns=None):
    """ends: end_id, lab, locus, contigs, composition, model (+ any pass-through columns), one row per slot
    (contigs NaN = no allele placed). A: arrays of the alleles (outside_allele False): contig, start, end,
    distal_end, qA, qB, plam_polyA_valid_repeat_count. loci: upstream-probe loci in catalogue order: contig,
    strand, end, locus_id. LM: locus markers (locus_markers rows). ELS: end_elements(). SEQ: element sequences.
    F4: read_fig4(). patterns: {pattern_key: pattern_id} (frozen census table) or None to number the patterns
    of this input by frequency (impl1 behaviour on the census).
    Returns one row per end with the impl1 per-end columns and the Data S14 classes."""
    E = ends.copy().reset_index(drop=True)
    n0 = len(E)
    strand = loci.groupby("contig").strand.agg(lambda s: s.mode().iloc[0])
    probe_contigs = set(loci.contig)
    abyc = {c: g for c, g in A.groupby("contig")}
    E["prox_contig"] = [next((c for c in s.split(";") if c in probe_contigs), None) if isinstance(s, str) else None
                        for s in E.contigs]
    E["config"] = [config(c, m, l) for c, m, l in zip(E.composition, E.model, E.locus)]
    first_locus = loci.groupby("contig").locus_id.first()
    E["window_locus"] = E.prox_contig.map(first_locus)
    E["probe_loci_on_contig"] = E.prox_contig.map(loci.groupby("contig").size())
    E = E.merge(LM, left_on="window_locus", right_on="locus_id", how="left")
    assert len(E) == n0
    # distal array (section_allele_numbers.py choice); distal type and PAS as section_fshd_population
    qa, qb, dt, pas = [], [], [], []
    for r in E.itertuples():
        a_qa = a_qb = t = p = None
        if isinstance(r.contigs, str):
            cs = r.contigs.split(";")
            dcs = [c for c in cs if c in abyc and (abyc[c].distal_end == True).any()]
            if dcs:
                g = abyc[dcs[-1]]; g = g[g.distal_end == True]
                if len(g) > 1:
                    g = g.sort_values("start", ascending=(strand.get(dcs[-1], "+") == "+"))
                a = g.iloc[-1]; a_qa, a_qb = int(a.qA), int(a.qB)
                p = bool(a.plam_polyA_valid_repeat_count > 0)
                t = "qA" if p else ("qB" if a.qB > 0 else "qA")
        qa.append(a_qa); qb.append(a_qb); dt.append(t); pas.append(p)
    E["distal_qA_hits"], E["distal_qB_hits"], E["distal_type"], E["pas"] = qa, qb, dt, pas
    E["distal_variant"] = [("missing" if x is None else ("B" if y > 0 else ("A" if x > 0 else "missing"))) for x, y in zip(qa, qb)]

    # in-silico restriction reading of the unit after the window
    first_end = loci.groupby("contig").end.first()
    rest = []
    for r in E.itertuples():
        els = ELS.get(r.end_id, []); d = dict(end_id=r.end_id)
        cnt = collections.Counter()
        for c, eid, s0 in els:
            for k in b_calls(SEQ[eid]): cnt[k] += 1
            for _, k in x_sites(SEQ[eid]): cnt[k] += 1
        d.update(nBpos=cnt["B+"], nBneg=cnt["B-"], nXpos=cnt["X+"], nXneg=cnt["X-"], n_elements=len(els))
        if not isinstance(r.contigs, str) or r.config == "no array" or not els:
            d["structure_class"] = "undetermined: no array"; rest.append(d); continue
        if not isinstance(r.prox_contig, str):
            d["structure_class"] = "undetermined: no probe window"; rest.append(d); continue
        we = first_end[r.prox_contig]
        pe = sorted([x for x in els if x[0] == r.prox_contig and x[2] >= we - 30], key=lambda x: x[2])
        if len(pe) < 2:
            d["structure_class"] = "undetermined: fewer than two elements after the window"; rest.append(d); continue
        s0_, s1_ = SEQ[pe[0][1]], SEQ[pe[1][1]]
        xs = x_sites(s1_)
        d["X1"] = xs[0][1] if xs else "no XapI anchor"
        span = s0_ + s1_[:(xs[0][0] if xs else 900)]
        bc = b_calls(s0_) + b_calls(s1_[:(xs[0][0] if xs else 900)])
        if not bc and "CCTAGG" in span:
            d["structure_class"] = "undetermined: unit-1 BlnI site not anchored"; rest.append(d); continue
        d["B1"] = "B+" if "B+" in bc else "B-"
        d["B1_anchor"] = "anchored" if bc else "no BlnI anchor in unit 1 (site region absent)"
        if r.config == "arrays in cis":
            d["structure_class"] = "no published class: arrays in cis"
        elif r.locus == "4q35":
            if cnt["B+"] == 0: d["structure_class"] = "standard"
            elif d["B1"] == "B+": d["structure_class"] = "H" if (cnt["X+"] > 0 or cnt["B-"] > 0) else "no published class: homogeneous BlnI-sensitive array at 4q35"
            else: d["structure_class"] = "Hi"
        else:
            if d["B1"] == "B+": d["structure_class"] = "standard" if (cnt["X+"] == 0 and cnt["B-"] == 0) else "H"
            else: d["structure_class"] = "T" if cnt["B+"] == 0 else "no published class: 10q26 array starting BlnI-resistant with BlnI-sensitive units"
        rest.append(d)
    RS = pd.DataFrame(rest, columns=["end_id", "nBpos", "nBneg", "nXpos", "nXneg", "n_elements", "structure_class",
                                     "X1", "B1", "B1_anchor"])
    E = E.merge(RS, on="end_id", how="left"); assert len(E) == n0

    def scorable(r):
        if not isinstance(r.prox_contig, str):
            return "not scorable: no probe window"
        if r.sslp_status != "ok":
            return f"not scorable: SSLP {r.sslp_status}"
        # 2026-11-03b: the name does not use D4F104S1, so a not fully observed D4F104S1 no longer blocks it
        if r.distal_variant != "A" and r.distal_variant != "B":
            return f"not scorable: distal variant {r.distal_variant}"
        if r.structure_class.startswith("undetermined"):
            return f"not scorable: structure class {r.structure_class.split(': ')[1]}"
        return "scorable"

    E["scorability"] = E.apply(scorable, axis=1) if len(E) else []
    E["scorable"] = E.scorability == "scorable"
    E["name_note"] = [(NAME_NOTE if (s and not o) else "") for s, o in zip(E.scorable, E.D4F104S1_observed)]
    E["window_scorable"] = E.prox_contig.map(lambda c: isinstance(c, str)) & (E.sslp_status == "ok") & (E.D4F104S1_observed == True)

    lab_rows = []
    for r in E.itertuples():
        out = dict(end_id=r.end_id)
        if r.scorable:
            ch = "4" if r.locus == "4q35" else "10"
            cl = r.structure_class
            if cl in SUFFIX:
                name = f"{ch}{r.distal_variant}{int(r.sslp_size)}{SUFFIX[cl]}"
                out["name_by_rule"] = name
                out["label_status"] = "published label" if name in PF else "no published label"
                mine = (ch, r.distal_variant, int(r.sslp_size), SUFFIX[cl])
            else:
                name = None
                out["name_by_rule"] = f"{ch}{r.distal_variant}{int(r.sslp_size)} ({cl.split(': ')[1]})"
                out["label_status"] = "no published label"
                mine = (ch, r.distal_variant, int(r.sslp_size), "?")
            out["published_label"] = name if out["label_status"] == "published label" else None
            if out["label_status"] != "published label":
                sc = []
                for n, (c2, l2, s2, x2) in PF.items():
                    k = (c2 != mine[0]) + (l2 != mine[1]) + (s2 != mine[2]) + (x2 != mine[3])
                    sc.append((k, abs(s2 - mine[2]), n, (c2, l2, s2, x2)))
                kmin = min(s[0] for s in sc); dmin = min(s[1] for s in sc if s[0] == kmin)
                near = [s for s in sc if s[0] == kmin and s[1] == dmin]
                out["nearest_published"] = " | ".join(s[2] for s in near)
                out["nearest_differences"] = " | ".join(
                    "; ".join(x for x in [f"size {mine[2] - s[3][2]:+d} bp" if s[3][2] != mine[2] else "",
                                          f"chromosome {s[3][0]}>{mine[0]}" if s[3][0] != mine[0] else "",
                                          f"distal {s[3][1]}>{mine[1]}" if s[3][1] != mine[1] else "",
                                          f"suffix {s[3][3] or 'none'}>{mine[3] or 'none'}" if s[3][3] != mine[3] else ""] if x)
                    for s in near)
            rowsF = F4[F4.base == name] if name else F4.iloc[0:0]
            if name and len(rowsF) and r.D4F104S1_observed:
                res = [(len(seq_diffs(r, f)), f.name, seq_diffs(r, f)) for f in rowsF.itertuples()]
                best = min(x[0] for x in res)
                out["sequence_tier"] = ("matches " + "/".join(x[1] for x in res if x[0] == 0)) if best == 0 else "differs"
                out["sequence_differences"] = " || ".join(f"{x[1]}: {'; '.join(x[2])}" for x in res if x[0] == best) if best else ""
            elif name and len(rowsF):  # 2026-11-03b: the letter needs the full D4F104S1
                out["sequence_tier"] = "not compared: D4F104S1 not fully observed"
            elif name:
                out["sequence_tier"] = "no published sequence"
        if r.window_scorable:
            hit = F4[(F4.published_size == r.sslp_size) & (F4.D4F104S1 == r.D4F104S1)]
            names = sorted(set(hit.base), key=lambda n: (fields(n)[0] != "4", n))
            out["window_reading"] = "/".join(names) if names else "no published sequence"
            out["window_reading_rows"] = "/".join(hit.name)
            chs = {fields(n)[0] for n in names}
            out["window_shared_both_chromosomes"] = chs == {"4", "10"}
        lab_rows.append(out)
    LB = pd.DataFrame(lab_rows, columns=["end_id", "name_by_rule", "label_status", "published_label", "nearest_published",
                                         "nearest_differences", "sequence_tier", "sequence_differences", "window_reading",
                                         "window_reading_rows", "window_shared_both_chromosomes"])
    E = E.merge(LB, on="end_id", how="left"); assert len(E) == n0

    E["pattern_key"] = [f"{int(r.sslp_size)}|{r.D4F104S1}" if r.window_scorable else None for r in E.itertuples()]
    if patterns is None:   # impl1: number the patterns of the complete windows of placed ends by frequency
        pc = E[E.window_scorable & E.contigs.notna()].groupby("pattern_key").size().rename("n").reset_index()
        pc["sz"] = pc.pattern_key.str.split("|").str[0].astype(int)
        pc["d4"] = pc.pattern_key.str.split("|").str[1]
        pc = pc.sort_values(["n", "sz", "d4"], ascending=[False, True, True]).reset_index(drop=True)
        patterns = {k: f"P{i + 1:02d}" for i, k in enumerate(pc.pattern_key)}
    E["pattern_id"] = E.pattern_key.map(patterns)
    E["p10"] = E.pattern_id.eq(P10)
    E["sslp_composition"] = [f"CA1 {r.CA1:.0f} {r.s1571} CA2 {r.CA2:.0f} {r.s1595} CT {r.CT1:.0f}/{r.CT2:.0f}/{r.CT3:.0f} ins8 {r.ins8}" + ("" if r.spacer_1635 == "C" else f" spacer {r.spacer_1635}")
                             if r.parse == "ok" else ("unparsed" if r.sslp_status == "ok" else None) for r in E.itertuples()]
    return add_classes(E)


# ------------------------------------------------------------------ Data S14 classes (build_label_tables_2026-11-03.py)
def _f2(n):
    m = re.match(r"^(4|10)([ABCL])(\d+)", n)
    return (m.group(1), m.group(2)) if m else (None, None)


def _claims(s):
    if not isinstance(s, str) or s == "no published sequence":
        return None, None
    names = [re.sub(r"[abc]$", "", x) for x in s.split("/")]
    ch = {_f2(n)[0] for n in names}
    le = {_f2(n)[1] for n in names}
    return (ch.pop() if len(ch) == 1 else None), (le.pop() if len(le) == 1 else None)


def _reading_class(r):
    if not isinstance(r.prox_contig, str):
        return "no window"
    if r.window_scorable is not True and str(r.window_scorable) != "True":
        return "window not read in full"
    s = r.window_reading
    if s == "no published sequence":
        return "no published sequence"
    if "/" not in s:
        return "one published name"
    return "several names, both chromosomes" if str(r.window_shared_both_chromosomes) == "True" else "several names, one chromosome"


def _name_class(r):
    if r.scorability != "scorable":
        return r.scorability.replace("not scorable: distal variant missing", "not named: no assembled distal end") \
                            .replace("not scorable: no probe window", "not named: no probe window")
    if "(arrays in cis)" in str(r.name_by_rule):
        return "no published class: arrays in cis"
    return "published name" if r.label_status == "published label" else "name never published"


def add_classes(L):
    L = L.copy()
    if not len(L):
        for c in ("window_class", "window_chromosome_claim", "window_letter_claim", "letter_agrees", "chromosome_agrees_locus",
                  "chromosome_agrees_arraytype", "name_class", "sequence_check"):
            L[c] = []
        return L
    L["window_class"] = L.apply(_reading_class, axis=1)
    cl = [_claims(s) if c not in ("no window", "window not read in full") else (None, None)
          for s, c in zip(L.window_reading, L.window_class)]
    L["window_chromosome_claim"] = [c[0] for c in cl]
    L["window_letter_claim"] = [c[1] for c in cl]
    loc_ch = L.locus.str.replace("q35", "").str.replace("q26", "")
    let_sc = L.window_letter_claim.notna() & L.distal_variant.isin(["A", "B"])
    let_ag = let_sc & (L.window_letter_claim == L.distal_variant)
    ch_sc = L.window_chromosome_claim.notna()
    ch_ag = ch_sc & (L.window_chromosome_claim == loc_ch)
    at_sc = ch_sc & L.composition.isin(["4-type", "10-type"])
    at_ag = at_sc & (L.window_chromosome_claim == L.composition.str.replace("-type", ""))
    yn = lambda sc, ag: ["" if not s else ("yes" if a else "no") for s, a in zip(sc, ag)]
    L["letter_agrees"] = yn(let_sc, let_ag)
    L["chromosome_agrees_locus"] = yn(ch_sc, ch_ag)
    L["chromosome_agrees_arraytype"] = yn(at_sc, at_ag)
    L["name_class"] = L.apply(_name_class, axis=1)
    L["sequence_check"] = [(re.sub(r"^matches .*", "matches a published sequence of the name", t) if isinstance(t, str) else "")
                           if c == "published name" else "" for t, c in zip(L.sequence_tier, L.name_class)]
    return L


# ------------------------------------------------------------------ output columns
COLS = ["end_id", "lab", "locus", "end_status", "contigs", "config", "composition", "model", "structure_class", "B1",
        "B1_anchor", "X1", "nBpos", "nBneg", "nXpos", "nXneg", "n_elements", "distal_qA_hits", "distal_qB_hits",
        "distal_variant", "distal_type", "pas", "prox_contig", "window_locus", "probe_loci_on_contig", "window_bp",
        "probe_aligned", "primer_hits", "primer_mismatches", "sslp_status", "amp_len", "ins8", "sslp_size",
        "sslp_composition", "D4F104S1", "D4F104S1_observed", "window_scorable", "window_class", "window_reading",
        "window_reading_rows", "window_shared_both_chromosomes", "window_chromosome_claim", "window_letter_claim",
        "letter_agrees", "chromosome_agrees_locus", "chromosome_agrees_arraytype", "pattern_key", "pattern_id", "p10",
        "scorability", "name_class", "name_note", "name_by_rule", "label_status", "published_label",
        "nearest_published", "nearest_differences", "sequence_tier", "sequence_check", "sequence_differences", "amp_seq"]
# columns added to placed_ends.tsv
PLACED_COLS = ["window_class", "window_reading", "pattern_id", "p10", "scorability", "name_class", "name_by_rule",
               "name_note", "structure_class", "distal_variant", "sslp_size", "D4F104S1"]
