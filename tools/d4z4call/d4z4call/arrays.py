"""Catalog arrays and their composition.

Clusters: the frozen spatial rule of 20_build_interleaved_clusters.py as used by
168_analyze_results1_array_homogeneity.py (cluster_members) and figure3/pillar2_common.py: copies of
one (label, contig) sorted by (start, end, element_id); a new cluster starts when
start - previous end - 1 > 10,000; clusters of >= 5 copies are arrays.
Architecture: pillar2_build.py — gap to the running maximum end of earlier copies; a pair abuts when
that gap is <= 50 bp; juxtaposed when the abutting fraction is >= 0.5 (class_t050).
Dominant lineage: 168 `dominant()` over core-classified copies (>= 2 needed), lexical tie-break.
"""
from collections import Counter

import numpy as np
import pandas as pd

MAX_GAP, MIN_CALLS, ABUT_GAP, T050, UNIT_LONG = 10000, 5, 50, 0.5, 3100


def merged_bp(lo, hi):
    if len(lo) == 0:
        return 0
    o = np.lexsort((hi, lo)); lo, hi = np.asarray(lo)[o], np.asarray(hi)[o]
    run_hi = np.maximum.accumulate(hi)
    first = np.flatnonzero(np.r_[True, lo[1:] > run_hi[:-1] + 1])
    return int((np.maximum.reduceat(hi, first) - np.minimum.reduceat(lo, first) + 1).sum())


def dominant(counts):
    best = max(counts.values())
    return sorted(k for k, v in counts.items() if v == best)[0], best / sum(counts.values())


def call_arrays(E, clen):
    """E: copies with lineage, sublineage, classification_basis (and qA/qB, pLAM PAS flags). Returns (arrays, membership)."""
    rows, members = [], []
    idx = 0
    for (label, contig), g in E.groupby(["label", "contig"], sort=True):
        g = g.sort_values(["start", "end", "element_id"], kind="mergesort")
        cur, prev_end, clusters = [], None, []
        for r in g.itertuples():
            if cur and r.start - prev_end - 1 > MAX_GAP:
                if len(cur) >= MIN_CALLS: clusters.append(cur)
                cur = []
            cur.append(r); prev_end = r.end
        if len(cur) >= MIN_CALLS: clusters.append(cur)
        for cl in clusters:
            idx += 1
            aid = f"{label}_array_{idx:05d}"
            st = np.array([r.start for r in cl]); en = np.array([r.end for r in cl])
            runmax = np.maximum.accumulate(en)
            mgap = st[1:] - runmax[:-1] - 1
            n_ab = int((mgap <= ABUT_GAP).sum())
            frac = n_ab / len(mgap)
            rec = dict(array_id=aid, label=label, contig=contig, contig_length=clen.get(contig),
                       start=int(cl[0].start), end=int(cl[-1].end), span_bp=int(cl[-1].end - cl[0].start + 1),
                       n_copies=len(cl), n_copies_ge3100=int(sum(r.length >= UNIT_LONG for r in cl)),
                       occupied_bp=merged_bp(st, en), frac_abutting=round(frac, 6),
                       architecture="juxtaposed" if frac >= T050 else "interleaved",
                       plus_strand=int(sum(r.genomic_strand == "+" for r in cl)),
                       minus_strand=int(sum(r.genomic_strand == "-" for r in cl)))
            rec["intervening_bp"] = rec["span_bp"] - rec["occupied_bp"]
            core = [r for r in cl if r.classification_basis == "frozen_empirical_two_pass_core"]
            cnt = Counter(r.lineage for r in core)
            if len(core) >= 2:
                d, f = dominant(cnt); rec["dominant_lineage"] = d; rec["dominant_lineage_fraction"] = round(f, 6)
            else:
                rec["dominant_lineage"] = "NA"; rec["dominant_lineage_fraction"] = "NA"
            allc = Counter(r.lineage if isinstance(r.lineage, str) else "NA" for r in cl)
            rec["lineage_composition"] = ";".join(f"{k}:{v}" for k, v in sorted(allc.items(), key=lambda x: (-x[1], x[0])))
            subc = Counter(r.sublineage for r in cl if isinstance(r.sublineage, str) and r.sublineage != "NA")
            rec["sublineage_composition"] = ";".join(f"{k}:{v}" for k, v in sorted(subc.items(), key=lambda x: (-x[1], x[0]))) or "NA"
            # annotation only (not used by any call): distal-probe and pLAM-PAS copies in the array
            rec["qA_copies"] = int(sum(str(getattr(r, "qA_present", 0)) in ("1", "1.0") for r in cl))
            rec["qB_copies"] = int(sum(str(getattr(r, "qB_present", 0)) in ("1", "1.0") for r in cl))
            rec["plam_pas_copies"] = (int(sum(str(r.plam_polyA_valid) in ("1", "1.0") for r in cl))
                                      if hasattr(cl[0], "plam_polyA_valid") else "NA")
            rows.append(rec)
            members += [(r.element_id, aid) for r in cl]
    return pd.DataFrame(rows), pd.DataFrame(members, columns=["element_id", "array_id"])
