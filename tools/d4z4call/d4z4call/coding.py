"""ORF / PAS coding screen. Python ports of the scripts that produced the published coding funnel:

  10_profile_dux4_orfs.py              one projected DUX4 ORF per copy: best DUX4 CDS hit of the copy
                                       (its own rule, below), ATG and CDS end projected from the hit,
                                       -500/+500 bp context in transcript orientation, translation from
                                       the projected ATG to the first in-frame stop
  run_human_phase0_orf_pas_array.sbatch blastp of the ORF proteins against DUX4-FL and DUX4-s
                                       (-max_target_seqs 2, default blastp parameters)
  18_scan_contig_downstream_polya.py   every PAS hexamer in the 1,000 bp after the END OF THE BEST DUX4
                                       CDS ALIGNMENT of the copy (script 14 hit, clipped to the copy; the
                                       DUX4 query includes the stop codon), on the copy's strand
  116_build_raw_orf_pas_evidence.py    selected ORF, best DUX4-FL HSP, HD1/HD2 reference-span coverage,
                                       PAS hits per annotation tier (pas_*_hits)
  124_summarize_human_orf_pas_candidates.py  'stringent' = both HD spans + canonical or alternative PAS
  k7_hd_frame/k7_build.py              two QUERY-DISJOINT homeodomains (pass_disjoint_projected);
                                       C-terminal intervals 327-424 and 405-424
  k7_hd_frame/k7_regen.py              project PAS tiers (strong AATAAA/ATTAAA; alternative AGTAAA,
                                       CATAAA, TATAAA), pLAM position 750-780, ORF class (>= 403 aa)

Funnel (published): copies -> two homeodomains -> strong- or alternative-tier hexamer -> strong-tier
hexamer -> ORF >= 403 aa (read-through included) -> both C-terminal intervals covered (full-length).

Every rule, threshold, tie-break and output format is the original one. The PAS window is anchored at
the alignment end, as run; it is not the ORF's own stop codon (see MANUAL.md).
"""
import hashlib, os, re, shutil, subprocess, tempfile
from collections import defaultdict

from . import scan

HERE = os.path.dirname(os.path.abspath(__file__))
# copy of /home/mchiara/frg2/d4z4/workflow/results/elements/dux4_protein.fa, the FASTA of the blastp
# database workflow/results/elements/dux4.protein.db (NP_001292997 DUX4-fl, 424 aa; NP_001350749 DUX4-s)
PROTEIN_FASTA = os.path.join(HERE, "data", "dux4_protein.fa")
PROTEIN_MD5 = "03672713f5c60f60483f84c8c2aa46c6"
BLASTP_FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"
BLASTP_MAX_TARGET_SEQS = 2

UPSTREAM, DOWNSTREAM, PLAM_WINDOW = 500, 500, 1000          # script 10 defaults
PAS_WINDOW = 1000                                            # script 18 default

# ------------------------------------------------------------------ 10_profile_dux4_orfs.py
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
ORF_HEADER = [
    "dux4_id", "sample_id", "haplotype", "label", "element_id", "element_class",
    "element_length", "contig", "strand",
    "dux4_hit_start", "dux4_hit_end", "dux4_qstart", "dux4_qend", "dux4_aln_len", "dux4_pid",
    "projected_atg", "projected_cds_end",
    "context_start", "context_end", "context_length", "context_upstream_bp", "context_downstream_bp",
    "plam_start", "plam_end", "dux4_to_plam_dist", "plam_present", "polyAplam", "polyA_motif",
    "start_codon", "orf_nt_len", "protein_aa_len", "orf_status", "valid_protein"]


def component_hits_filtered(rows, min_len, min_pid):
    """10 parse_component_hits: hits >= min_pid and >= min_len bp, NW_/NT_ subjects dropped."""
    hits = []
    for f in rows:
        pid, aln_len = float(f[2]), int(f[3])
        if pid < min_pid or aln_len < min_len:
            continue
        if f[1].startswith(("NW_", "NT_")):
            continue
        s1, s2, strand = int(f[8]), int(f[9]), "+"
        if s1 > s2:
            s1, s2, strand = s2, s1, "-"
        hits.append(dict(contig=f[1], start=s1, end=s2, strand=strand, pid=pid, aln_len=aln_len,
                         qstart=int(f[6]), qend=int(f[7]), bitscore=float(f[11])))
    return hits


def _overlap(a1, a2, b1, b2):
    s, e = max(a1, b1), min(a2, b2)
    return e - s + 1 if e >= s else 0


def orf_anchors(elements, dux_hits):
    """10: every filtered DUX4 hit goes to the same-strand copy it overlaps most (first copy in
    (start, end) order on ties); per copy, the hit with the largest (overlap, alignment length,
    identity, bitscore) is kept (first in BLAST order on ties). NOT the script-14 hit of the copy."""
    by = defaultdict(list)
    for el in elements:
        by[el["contig"]].append(el)
    for k in by:
        by[k].sort(key=lambda x: (x["start"], x["end"]))
    best = {}
    for hit in dux_hits:
        be, bo = None, 0
        for el in by.get(hit["contig"], []):
            if el["genomic_strand"] != hit["strand"]:
                continue
            ov = _overlap(el["start"], el["end"], hit["start"], hit["end"])
            if ov > bo:
                bo, be = ov, el
        if not be or bo <= 0:
            continue
        score = (bo, hit["aln_len"], hit["pid"], hit["bitscore"])
        cur = best.get(be["element_id"])
        if cur is None or score > cur["score"]:
            best[be["element_id"]] = dict(element=be, hit=hit, score=score)
    return best


def nearest_plam(hit, plam_hits, window=PLAM_WINDOW):
    best, bd = None, None
    for p in plam_hits:
        if p["contig"] != hit["contig"] or p["strand"] != hit["strand"]:
            continue
        dist = p["start"] - hit["end"] if hit["strand"] == "+" else hit["start"] - p["end"]
        if dist <= 0 or dist > window:
            continue
        if bd is None or dist < bd:
            best, bd = p, dist
    return best, bd


def project_dux4_coords(hit, qlen):
    if hit["strand"] == "+":
        return hit["start"] - (hit["qstart"] - 1), hit["end"] + (qlen - hit["qend"])
    return hit["end"] + (hit["qstart"] - 1), hit["start"] - (qlen - hit["qend"])


def translate_from_atg(ctx, off):
    if off < 0 or off + 3 > len(ctx):
        return dict(start_codon="NA", protein_seq="", orf_nt_len=0, protein_aa_len=0, stop_found=0,
                    status="context_too_short")
    start_codon = ctx[off:off + 3]
    protein, stop_found, nt_len, status = [], 0, 0, "no_stop"
    for i in range(off, len(ctx) - 2, 3):
        aa = CODON_TABLE.get(ctx[i:i + 3], "X")
        nt_len += 3
        if aa == "*":
            stop_found, status = 1, "stop_found"
            break
        protein.append(aa)
    return dict(start_codon=start_codon, protein_seq="".join(protein), orf_nt_len=nt_len,
                protein_aa_len=len(protein), stop_found=stop_found,
                status=status if start_codon == "ATG" else "start_codon_changed")


def classify_orf(tr, ref_len):
    if tr["start_codon"] == "NA":
        return "context_too_short", 0
    if tr["start_codon"] != "ATG":
        return "start_codon_changed", 0
    if not tr["stop_found"]:
        return ("stop_lost_or_extended", 0) if tr["protein_aa_len"] >= ref_len else ("truncated_no_stop", 0)
    if tr["protein_aa_len"] == ref_len:
        return "full_length", 1
    return ("premature_stop", 0) if tr["protein_aa_len"] < ref_len else ("extended", 0)


def polyA_status_plam(seq):
    """10 polyA_status (pLAM hit): AATAAA first, else ATTAAA."""
    seq = seq.upper()
    if "AATAAA" in seq:
        return 1, "AATAAA"
    if "ATTAAA" in seq:
        return 1, "ATTAAA"
    return 0, "NA"


# ------------------------------------------------------------------ 18_scan_contig_downstream_polya.py
PAS_MOTIF_TIERS = {   # annotation tiers of script 18 (Cheng et al. 2025); the funnel uses the project tiers
    "canonical": ("AATAAA",),
    "alternative": ("ATTAAA", "AGTAAA", "CATAAA", "TATAAA"),
    "weak": ("GATAAA", "ACTAAA", "AATACA", "AATATA", "AAGAAA", "AACAAA", "AATTAA", "AATCAA", "AATGAA", "AATAGA",
             "ATTATA", "ATTACA", "AACAAG"),
}
PAS_COLUMNS = [
    "stop_genomic_pos", "window_genomic_start", "window_genomic_end", "window_len_scanned",
    "contig_stop1000_polyA_valid", "contig_stop1000_polyA_motif", "contig_stop1000_polyA_pos_in_window",
    "contig_stop1000_polyA_dist_from_stop", "contig_stop1000_polyA_genomic_start", "contig_stop1000_polyA_genomic_end",
    "contig_stop1000_pas_canonical_count", "contig_stop1000_pas_canonical_hits",
    "contig_stop1000_pas_alternative_count", "contig_stop1000_pas_alternative_hits",
    "contig_stop1000_pas_weak_count", "contig_stop1000_pas_weak_hits"]


def pas_hits(seq):
    """18: all hits of every hexamer (re.finditer: non-overlapping per motif), 1-based, sorted by
    (position, tier, motif)."""
    seq = (seq or "").upper()
    hits = []
    if not seq:
        return hits
    for tier, motifs in PAS_MOTIF_TIERS.items():
        for motif in motifs:
            for m in re.finditer(motif, seq):
                hits.append(dict(tier=tier, motif=motif, pos=m.start() + 1))
    return sorted(hits, key=lambda h: (h["pos"], h["tier"], h["motif"]))


def pas_window(el, window=PAS_WINDOW):
    """18 build_targets: the window starts right after the copy's DUX4 alignment end (script-14 hit,
    dux4_genomic_start/end), in transcript orientation. None when the copy has no DUX4 hit."""
    if el.get("dux4_genomic_start") in (None, "", "NA") or el.get("dux4_genomic_end") in (None, "", "NA"):
        return None
    if el["genomic_strand"] == "+":
        stop = int(el["dux4_genomic_end"]); gs, ge = stop + 1, stop + window
    elif el["genomic_strand"] == "-":
        stop = int(el["dux4_genomic_start"]); gs, ge = max(1, stop - window), stop - 1
    else:
        return None
    if ge < gs:
        return None
    return stop, gs, ge


def scan_pas(el, win, fwd):
    """18 scan_label, for one copy; fwd = the genomic-forward window sequence (truncated at the contig
    end, as samtools faidx returns it)."""
    stop, gs, ge = win
    seq = (fwd or "").upper()
    oriented = seq if el["genomic_strand"] == "+" else scan.revcomp(seq)
    allh = pas_hits(oriented)
    canon = [h for h in allh if h["tier"] == "canonical"]
    if canon:
        h = max(canon, key=lambda x: x["pos"]); valid, motif, pos = "1", h["motif"], str(h["pos"])
    else:
        valid, motif, pos = "0", "NA", "NA"

    def gcoord(p):
        if el["genomic_strand"] == "+":
            s = gs + p - 1; return s, s + 5
        e = ge - p + 1; return e - 5, e
    out = dict(stop_genomic_pos=str(stop), window_genomic_start=str(gs), window_genomic_end=str(ge),
               window_len_scanned=str(len(oriented)), contig_stop1000_polyA_valid=valid,
               contig_stop1000_polyA_motif=motif, contig_stop1000_polyA_pos_in_window=pos,
               contig_stop1000_polyA_dist_from_stop=pos if valid == "1" else "NA")
    if valid == "1":
        s, e = gcoord(int(pos))
        out["contig_stop1000_polyA_genomic_start"], out["contig_stop1000_polyA_genomic_end"] = str(s), str(e)
    else:
        out["contig_stop1000_polyA_genomic_start"] = out["contig_stop1000_polyA_genomic_end"] = "NA"
    rec = defaultdict(list)
    for h in allh:
        s, e = gcoord(h["pos"])
        rec[h["tier"]].append(f'{h["motif"]}@{h["pos"]}@{s}-{e}')
    for tier in PAS_MOTIF_TIERS:
        out[f"contig_stop1000_pas_{tier}_count"] = str(len(rec[tier]))
        out[f"contig_stop1000_pas_{tier}_hits"] = ";".join(rec[tier]) if rec[tier] else "NA"
    return out


# ------------------------------------------------------------------ 116_build_raw_orf_pas_evidence.py
HOMEODOMAINS = (("HD1", 19, 78), ("HD2", 94, 153))
EVIDENCE_COLUMNS = [
    "element_id", "label", "selected_orf_id", "n_projected_orfs", "selected_orf_start_codon", "selected_orf_stop_found",
    "selected_orf_status", "selected_orf_protein_length_aa", "dux4_fl_best_pident", "dux4_fl_best_alignment_length_aa",
    "dux4_fl_best_orf_alignment_aa", "dux4_fl_best_reference_alignment_aa", "dux4_fl_best_evalue", "dux4_fl_best_bitscore",
    "hd1_reference_interval_aa", "hd1_reference_aa_covered", "hd1_reference_coverage_pct", "hd1_reference_span_fully_covered",
    "hd2_reference_interval_aa", "hd2_reference_aa_covered", "hd2_reference_coverage_pct", "hd2_reference_span_fully_covered",
    "both_reference_homeobox_spans_fully_covered", "pas_canonical_count", "pas_canonical_hits", "pas_alternative_count",
    "pas_alternative_hits", "pas_weak_count", "pas_weak_hits", "any_recognized_pas_candidate"]


def _int(v):
    try:
        return int(v)
    except (ValueError, TypeError):
        return None


def _num(v):
    try:
        return float(v)
    except (ValueError, TypeError):
        return None


def coverage(intervals, a, b):
    """116 coverage() = k7_build covered(): residues of [a, b] in the union of intervals (adjacent join)."""
    v = []
    for x, y in intervals:
        x, y = sorted((x, y)); x = max(x, a); y = min(y, b)
        if x <= y:
            v.append((x, y))
    if not v:
        return 0
    v.sort(); m = [list(v[0])]
    for x, y in v[1:]:
        if x <= m[-1][1] + 1:
            m[-1][1] = max(m[-1][1], y)
        else:
            m.append([x, y])
    return sum(y - x + 1 for x, y in m)


def read_blastp_fl(path):
    """116: DUX4-fl HSPs only (sseqid contains 'DUX4-fl'), keyed by ORF id, in file order."""
    hits = defaultdict(list)
    if not os.path.exists(path):
        return hits
    with open(path) as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12 or "DUX4-fl" not in f[1]:
                continue
            x = dict(pident=_num(f[2]), length=_int(f[3]), qstart=_int(f[4]), qend=_int(f[5]), sstart=_int(f[6]),
                     send=_int(f[7]), evalue=f[8], bitscore=_num(f[9]))
            if all(v is not None for k, v in x.items() if k != "evalue"):
                hits[f[0]].append(x)
    return hits


def evidence(el, pas, orf_rows_by_element, orf_by_id, hits):
    """116 for one copy. pas: the script-18 fields of the copy ({} when not scanned)."""
    ids = orf_rows_by_element.get(el["element_id"], [])
    cands = []
    for oid in ids:
        if oid in hits:
            h = max(hits[oid], key=lambda z: (z["bitscore"], z["length"], z["pident"]))
            cands.append((h["bitscore"], h["length"], h["pident"], oid, h))
    if cands:
        _, _, _, oid, best = max(cands); orf = orf_by_id[oid]; intervals = [(x["sstart"], x["send"]) for x in hits[oid]]
    else:
        oid, best, orf, intervals = None, None, {}, []
    out = {"element_id": el["element_id"], "label": el.get("label", "NA"), "selected_orf_id": oid or "NA",
           "n_projected_orfs": str(len(ids)), "selected_orf_start_codon": orf.get("start_codon", "NA"),
           "selected_orf_stop_found": "1" if orf.get("orf_status") in {"full_length", "premature_stop", "extended"} else "0" if oid else "NA",
           "selected_orf_status": orf.get("orf_status", "NA"), "selected_orf_protein_length_aa": orf.get("protein_aa_len", "NA"),
           "dux4_fl_best_pident": f'{best["pident"]:.3f}' if best else "NA",
           "dux4_fl_best_alignment_length_aa": str(best["length"]) if best else "NA",
           "dux4_fl_best_orf_alignment_aa": f'{best["qstart"]}-{best["qend"]}' if best else "NA",
           "dux4_fl_best_reference_alignment_aa": f'{best["sstart"]}-{best["send"]}' if best else "NA",
           "dux4_fl_best_evalue": best["evalue"] if best else "NA",
           "dux4_fl_best_bitscore": f'{best["bitscore"]:.1f}' if best else "NA"}
    for name, a, b in HOMEODOMAINS:
        n = coverage(intervals, a, b); p = name.lower()
        out[f"{p}_reference_interval_aa"] = f"{a}-{b}"
        out[f"{p}_reference_aa_covered"] = str(n) if oid else "NA"
        out[f"{p}_reference_coverage_pct"] = f"{100 * n / (b - a + 1):.1f}" if oid else "NA"
        out[f"{p}_reference_span_fully_covered"] = "1" if oid and n == b - a + 1 else "0" if oid else "NA"
    out["both_reference_homeobox_spans_fully_covered"] = "1" if oid and all(
        out[f"{x.lower()}_reference_span_fully_covered"] == "1" for x, _, _ in HOMEODOMAINS) else "0" if oid else "NA"
    for tier in ("canonical", "alternative", "weak"):
        out[f"pas_{tier}_count"] = pas.get(f"contig_stop1000_pas_{tier}_count", "NA")
        out[f"pas_{tier}_hits"] = pas.get(f"contig_stop1000_pas_{tier}_hits", "NA")
    out["any_recognized_pas_candidate"] = "1" if any(out[f"pas_{x}_count"] not in {"NA", "0", ""}
                                                     for x in ("canonical", "alternative", "weak")) else "0"
    return out


# ------------------------------------------------------------------ k7_build.py (funnel predicates)
HD = {"HD1": (19, 78), "HD2": (94, 153)}
CTERM = {"cterm_327_424": (327, 424), "cterm_405_424": (405, 424)}


def _project(h, s):
    qs, qe, ss, se = h
    if se == ss:
        return qs
    return qs + int(round((s - ss) * (qe - qs) / (se - ss)))


def _contributions(hsps, name):
    a, b = HD[name]; out = []
    for i, h in enumerate(hsps):
        lo, hi = max(h[2], a), min(h[3], b)
        if lo <= hi:
            out.append(dict(hsp=i, s=(lo, hi), qproj=(_project(h, lo), _project(h, hi)), qwhole=(h[0], h[1])))
    return out


def disjoint_pass(hsps, mode="projected"):
    """k7_build disjoint_pass: HD1 (19-78) and HD2 (94-153) each fully covered by HSP evidence that is
    disjoint in ORF (query) coordinates; mode 'projected' (published) or 'whole_hsp'."""
    c1, c2 = _contributions(hsps, "HD1"), _contributions(hsps, "HD2")
    n1 = HD["HD1"][1] - HD["HD1"][0] + 1
    n2 = HD["HD2"][1] - HD["HD2"][0] + 1
    if coverage([c["s"] for c in c1], *HD["HD1"]) < n1 or coverage([c["s"] for c in c2], *HD["HD2"]) < n2:
        return False
    key = "qproj" if mode == "projected" else "qwhole"
    for mask in range(1, 1 << len(c1)):
        s1 = [c1[k] for k in range(len(c1)) if mask >> k & 1]
        if coverage([c["s"] for c in s1], *HD["HD1"]) < n1:
            continue
        ok2 = []
        for c in c2:
            clash = False
            for d in s1:
                if mode == "whole_hsp" and d["hsp"] == c["hsp"]:
                    continue
                (x1, y1), (x2, y2) = d[key], c[key]
                if x1 <= y2 and x2 <= y1:
                    clash = True
                    break
            if not clash:
                ok2.append(c["s"])
        if coverage(ok2, *HD["HD2"]) == n2:
            return True
    return False


# ------------------------------------------------------------------ k7_regen.py (project PAS tiers)
STRONG = ("AATAAA", "ATTAAA")
ALT = ("AGTAAA", "CATAAA", "TATAAA")
PLAM_POSITION = (750, 780)
FULL_LENGTH_MIN_AA = 403
REF_PROTEIN_AA = 424


def _hits(s):
    out = []
    if isinstance(s, str):
        for h in s.replace(",", ";").split(";"):
            p = h.split("@")
            if len(p) >= 2 and p[1].lstrip("-").isdigit():
                out.append((p[0], int(p[1])))
    return out


def pas_fields(can, alt, weak):
    """k7_regen pas_fields: (tier, position, top hexamer) from the script-18 hit strings."""
    hs = _hits(can) + _hits(alt)
    st = [h for h in hs if h[0] in STRONG]
    al = [h for h in hs if h[0] in ALT]
    tier = "STRONG" if st else ("ALTERNATIVE_ONLY" if al else ("WEAK_ONLY" if _hits(weak) else "NONE"))
    pos = "NONE" if not (st or al) else (
        "pLAM" if any(PLAM_POSITION[0] <= d <= PLAM_POSITION[1] for _, d in st + al) else "ELSEWHERE")
    top = sorted(st + al, key=lambda x: (x[0] not in STRONG, x[1]))
    return tier, pos, (f"{top[0][0]}@{top[0][1]}" if top else "NA")


def orf_class(n):
    return "READ_THROUGH" if n > REF_PROTEIN_AA else ("COMPLETE" if n >= FULL_LENGTH_MIN_AA else "TRUNCATED")


FUNNEL_COLUMNS = [
    "two_homeodomains", "cterm_327_424_aa_covered", "cterm_405_424_aa_covered", "cterm_full", "orf_len_aa", "orf_class",
    "pas_tier", "pas_position", "top_hexamer", "pas_strong_or_alternative", "full_length",
    "funnel_two_homeodomains", "funnel_strong_or_alternative", "funnel_strong", "funnel_orf_ge403", "funnel_full_length"]


def funnel(ev, hsps):
    """Funnel predicates of one copy. ev: 116 evidence row; hsps: DUX4-fl HSPs of the selected ORF as
    (qstart, qend, sstart, send), sorted as in k7_build."""
    both = ev["both_reference_homeobox_spans_fully_covered"] == "1"
    two = both and disjoint_pass(hsps, "projected")
    out = {}
    out["two_homeodomains"] = int(two)
    sel = ev["selected_orf_id"] != "NA"
    for k, (a, b) in CTERM.items():
        out[f"{k}_aa_covered"] = coverage([(h[2], h[3]) for h in hsps], a, b) if sel else "NA"
    cfull = sel and all(out[f"{k}_aa_covered"] == b - a + 1 for k, (a, b) in CTERM.items())
    out["cterm_full"] = int(cfull) if sel else "NA"
    n = _int(ev["selected_orf_protein_length_aa"]) if sel else None
    out["orf_len_aa"] = n if n is not None else "NA"
    out["orf_class"] = orf_class(n) if n is not None else "NA"
    tier, pos, top = pas_fields(ev["pas_canonical_hits"], ev["pas_alternative_hits"], ev["pas_weak_hits"])
    out["pas_tier"], out["pas_position"], out["top_hexamer"] = tier, pos, top
    # 124 'stringent' PAS criterion: canonical or alternative annotation-tier count present
    sa = any(ev[f"pas_{t}_count"] not in {"", "NA", "0"} for t in ("canonical", "alternative"))
    out["pas_strong_or_alternative"] = int(sa)
    fl = two and n is not None and n >= FULL_LENGTH_MIN_AA and cfull
    out["full_length"] = int(fl)
    s1 = two
    s2 = s1 and sa
    s3 = s2 and tier == "STRONG"
    s4 = s3 and n is not None and n >= FULL_LENGTH_MIN_AA
    s5 = s4 and cfull
    for k, v in zip(FUNNEL_COLUMNS[-5:], (s1, s2, s3, s4, s5)):
        out[k] = int(bool(v))
    return out


# ------------------------------------------------------------------ driver
def protein_reference():
    with open(PROTEIN_FASTA, "rb") as fh:
        md5 = hashlib.md5(fh.read()).hexdigest()
    if md5 != PROTEIN_MD5:
        raise RuntimeError(f"{PROTEIN_FASTA}: md5 {md5}, expected {PROTEIN_MD5}")
    return PROTEIN_FASTA


def plan(elements, dux_rows, plam_rows, Q):
    """Copies' ORF anchors (script 10 rule) and the sequence windows the screen needs, as
    (key, contig, start, end, '+') regions for scan.extract_regions (forward strand; an end past the
    contig end is truncated by the slice, as in the original scripts)."""
    dhits = component_hits_filtered(dux_rows, int(Q["dux4"]["min_len"]), float(Q["dux4"]["min_pid"]))
    phits = component_hits_filtered(plam_rows, int(Q["plam"]["min_len"]), float(Q["plam"]["min_pid"]))
    qlen = scan.fasta_len(Q["dux4"]["path"])
    anchors = orf_anchors(elements, dhits)
    regions, orfs = [], {}
    for eid, pl in sorted(anchors.items()):
        hit = pl["hit"]
        atg, cds_end = project_dux4_coords(hit, qlen)
        if hit["strand"] == "+":
            cs, ce_req = max(1, atg - UPSTREAM), cds_end + DOWNSTREAM
        else:
            cs, ce_req = max(1, cds_end - DOWNSTREAM), atg + UPSTREAM
        ph, pdist = nearest_plam(hit, phits)
        orfs[eid] = dict(element=pl["element"], hit=hit, atg=atg, cds_end=cds_end, ctx_start=cs, plam=ph, plam_dist=pdist)
        regions.append((f"orfctx|{eid}", hit["contig"], cs, ce_req, "+"))
        if ph:
            regions.append((f"plamhit|{eid}", ph["contig"], ph["start"], ph["end"], "+"))
    pas = {}
    for el in elements:
        w = pas_window(el)
        if w:
            pas[el["element_id"]] = w
            regions.append((f"paswin|{el['element_id']}", el["contig"], w[1], w[2], "+"))
    return dict(orfs=orfs, pas=pas, regions=regions, qlen=qlen)


def _orf_row(eid, o, seqs, qlen):
    el, hit = o["element"], o["hit"]
    atg, cds_end, cs = o["atg"], o["cds_end"], o["ctx_start"]
    frag = seqs.get(f"orfctx|{eid}", "")
    ce = cs + len(frag) - 1                       # = min(contig length, requested end)
    if hit["strand"] == "+":
        up, down, off = atg - cs, ce - cds_end, atg - cs
        ctx = frag
    else:
        up, down = ce - atg, cds_end - cs
        off = up
        ctx = scan.revcomp(frag)
    tr = translate_from_atg(ctx, off)
    status, valid = classify_orf(tr, qlen // 3 - 1)
    ph = o["plam"]
    pA, motif = "NA", "NA"
    if ph:
        s = seqs.get(f"plamhit|{eid}", "")
        ok, motif = polyA_status_plam(s if ph["strand"] == "+" else scan.revcomp(s)); pA = str(ok)
    dux4_id = f"{eid}|DUX4|{hit['start']}|{hit['end']}"
    row = [dux4_id, el["sample_id"], el["haplotype"], el["label"], eid, el["class"], el["length"], hit["contig"], hit["strand"],
           hit["start"], hit["end"], hit["qstart"], hit["qend"], hit["aln_len"], f"{hit['pid']:.2f}", atg, cds_end,
           cs, ce, len(ctx), up, down, ph["start"] if ph else "NA", ph["end"] if ph else "NA",
           o["plam_dist"] if o["plam_dist"] is not None else "NA", 1 if ph else 0, pA, motif,
           tr["start_codon"], tr["orf_nt_len"], tr["protein_aa_len"], status, valid]
    return dux4_id, ctx, tr["protein_seq"], [str(x) for x in row]


def run_blastp(prot_fa, out, threads, tool_paths, tmp, log):
    """blastp of the ORF proteins against DUX4-FL / DUX4-s exactly as the published array job; an empty
    protein FASTA gives an empty output file (as there)."""
    if not os.path.exists(prot_fa) or os.path.getsize(prot_fa) == 0:
        open(out, "w").close(); return
    d = tempfile.mkdtemp(prefix="dux4prot_", dir=tmp)
    try:
        db = os.path.join(d, "dux4.protein.db")
        subprocess.run([tool_paths["makeblastdb"], "-in", protein_reference(), "-dbtype", "prot", "-out", db],
                       check=True, stdout=log, stderr=log)
        subprocess.run([tool_paths["blastp"], "-query", prot_fa, "-db", db, "-num_threads", str(threads),
                        "-max_target_seqs", str(BLASTP_MAX_TARGET_SEQS), "-outfmt", BLASTP_FMT, "-out", out],
                       check=True, stdout=log, stderr=log)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def screen(elements, P, seqs, gdir, threads, tool_paths, log, tmp=None):
    """Run the screen for one assembly. Writes in gdir: orfs.tsv (script 10 table), orf_contexts.fa,
    orf_proteins.fa, orf_vs_dux4.tsv (blastp), coding.tsv (one row per copy: script 18 window fields,
    116 evidence, funnel predicates). Element dicts are not modified. Returns the coding rows."""
    orf_rows, by_id, by_el = [], {}, defaultdict(list)
    pf = os.path.join(gdir, "orf_proteins.fa")
    with open(os.path.join(gdir, "orf_contexts.fa"), "w") as cf, open(pf, "w") as pfh:
        for eid in sorted(P["orfs"]):
            dux4_id, ctx, prot, row = _orf_row(eid, P["orfs"][eid], seqs, P["qlen"])
            cf.write(f">{dux4_id}\n{ctx}\n")
            if prot:
                pfh.write(f">{dux4_id}\n{prot}\n")
            orf_rows.append(row)
            r = dict(zip(ORF_HEADER, row)); by_id[dux4_id] = r; by_el[eid].append(dux4_id)
    with open(os.path.join(gdir, "orfs.tsv"), "w") as fh:
        fh.write("\t".join(ORF_HEADER) + "\n")
        for row in orf_rows:
            fh.write("\t".join(row) + "\n")
    bp = os.path.join(gdir, "orf_vs_dux4.tsv")
    run_blastp(pf, bp, threads, tool_paths, tmp or gdir, log)
    hits = read_blastp_fl(bp)
    rows = []
    for el in elements:
        w = P["pas"].get(el["element_id"])
        pas = scan_pas(el, w, seqs.get(f"paswin|{el['element_id']}", "")) if w else {}
        ev = evidence(el, pas, by_el, by_id, hits)
        oid = ev["selected_orf_id"]
        # k7_build: HSPs sorted by (qstart, sstart, qend, send), as (qstart, qend, sstart, send)
        hs = [(h["qstart"], h["qend"], h["sstart"], h["send"]) for h in
              sorted(hits.get(oid, []), key=lambda h: (h["qstart"], h["sstart"], h["qend"], h["send"]))] if oid != "NA" else []
        r = dict(element_id=el["element_id"], label=el["label"], contig=el["contig"], start=el["start"], end=el["end"],
                 genomic_strand=el["genomic_strand"])
        r.update({k: pas.get(k, "NA") for k in PAS_COLUMNS})
        r.update({k: ev[k] for k in EVIDENCE_COLUMNS if k not in ("element_id", "label")})
        r.update(funnel(ev, hs))
        rows.append(r)
    import pandas as pd
    cols = ["element_id", "label", "contig", "start", "end", "genomic_strand"] + PAS_COLUMNS + \
        [c for c in EVIDENCE_COLUMNS if c not in ("element_id", "label")] + FUNNEL_COLUMNS
    pd.DataFrame(rows, columns=cols).to_csv(os.path.join(gdir, "coding.tsv"), sep="\t", index=False)
    return rows


FUNNEL_STEPS = [("copies", None), ("two homeodomains", "funnel_two_homeodomains"),
                ("strong- or alternative-tier hexamer", "funnel_strong_or_alternative"),
                ("strong-tier hexamer", "funnel_strong"), ("ORF >= 403 aa", "funnel_orf_ge403"),
                ("full-length (both C-terminal intervals)", "funnel_full_length")]


def funnel_table(C):
    """Funnel counts over a coding table (DataFrame), all labels and per label."""
    import pandas as pd
    out = []
    for scope, d in [("all", C)] + [(l, g) for l, g in C.groupby("label", sort=True)]:
        for i, (step, col) in enumerate(FUNNEL_STEPS):
            out.append(dict(scope=scope, step=i, description=step, n=len(d) if col is None else int((d[col] == 1).sum())))
    return pd.DataFrame(out)
