"""Unit tests of the coding screen (d4z4call/coding.py) on synthetic inputs; no assembly or published
table is read. Run with pytest, or as a script: python tests/test_coding.py
The census comparison with the published tables is tests/validate_coding.py."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from d4z4call import coding, scan


def test_protein_reference_md5():
    assert coding.protein_reference().endswith("dux4_protein.fa")
    seqs = open(coding.PROTEIN_FASTA).read().split(">")[1:]
    names = [s.split("\n", 1)[0] for s in seqs]
    lens = [len("".join(s.split("\n", 1)[1].split())) for s in seqs]
    assert names == ["NP_001292997_DUX4-fl", "NP_001350749_DUX4-s"] and lens == [424, 160]


def test_translate_and_classify():
    ctx = "CC" + "ATG" + "GCT" * 3 + "TAA" + "GGG"
    tr = coding.translate_from_atg(ctx, 2)
    assert tr["protein_seq"] == "MAAA" and tr["stop_found"] == 1 and tr["orf_nt_len"] == 15
    assert coding.classify_orf(tr, 4) == ("full_length", 1)
    assert coding.classify_orf(tr, 5) == ("premature_stop", 0)
    assert coding.classify_orf(tr, 3) == ("extended", 0)
    tr = coding.translate_from_atg("ATGGCTGC", 0)                  # no stop, last partial codon dropped
    assert tr["status"] == "no_stop" and tr["protein_aa_len"] == 2
    assert coding.classify_orf(tr, 424) == ("truncated_no_stop", 0)
    assert coding.translate_from_atg("ATG", -1)["status"] == "context_too_short"
    tr = coding.translate_from_atg("GTGNNNTAA", 0)
    assert tr["protein_seq"] == "VX" and coding.classify_orf(tr, 2) == ("start_codon_changed", 0)


def test_projection():
    h = dict(strand="+", start=1001, end=2200, qstart=10, qend=1200)
    assert coding.project_dux4_coords(h, 1275) == (992, 2275)
    h = dict(strand="-", start=1001, end=2200, qstart=10, qend=1200)
    assert coding.project_dux4_coords(h, 1275) == (2209, 926)


def test_orf_anchor_rule():
    els = [dict(element_id="a", contig="c", start=100, end=3400, genomic_strand="+"),
           dict(element_id="b", contig="c", start=3401, end=6700, genomic_strand="+")]
    row = lambda s, e, pid, ln, bs, q=(1, 1275): ["dux4", "c", str(pid), str(ln), "0", "0", str(q[0]), str(q[1]), str(s), str(e), "0", str(bs)]
    hits = coding.component_hits_filtered([row(900, 2174, 90, 1275, 1700), row(900, 2174, 95, 1275, 1800),
                                           row(5000, 4000, 99, 1001, 1500), row(3000, 3790, 99, 799, 1000)], 800, 85)
    assert len(hits) == 3                                         # < 800 bp dropped
    best = coding.orf_anchors(els, hits)
    assert set(best) == {"a"} and best["a"]["hit"]["pid"] == 95   # '-' hit has no '-' copy; higher identity wins


def test_pas_hits_and_window():
    hs = coding.pas_hits("AATAAATAAA")                            # finditer: the second AATAAA overlaps the first
    assert [(h["motif"], h["pos"]) for h in hs] == [("AATAAA", 1)]
    hs = coding.pas_hits("GATTAAAC")
    assert [(h["tier"], h["motif"], h["pos"]) for h in hs] == [("alternative", "ATTAAA", 2)]
    el = dict(genomic_strand="+", dux4_genomic_start=100, dux4_genomic_end=1374)
    assert coding.pas_window(el) == (1374, 1375, 2374)
    el = dict(genomic_strand="-", dux4_genomic_start=500, dux4_genomic_end=1774)
    assert coding.pas_window(el) == (500, 1, 499)
    assert coding.pas_window(dict(genomic_strand="-", dux4_genomic_start=1, dux4_genomic_end=9)) is None
    assert coding.pas_window(dict(genomic_strand="+", dux4_genomic_start="NA", dux4_genomic_end="NA")) is None
    # '-' strand: the window is reverse-complemented; genomic interval of a hit
    el = dict(genomic_strand="-")
    fwd = "CC" + scan.revcomp("AATAAA") + "GG"                    # 10 bp window at 101-110
    out = coding.scan_pas(el, (111, 101, 110), fwd)
    assert out["contig_stop1000_pas_canonical_hits"] == "AATAAA@3@103-108"
    assert out["contig_stop1000_polyA_valid"] == "1" and out["contig_stop1000_polyA_genomic_start"] == "103"


def test_disjoint_homeodomains():
    colinear = [(1, 424, 1, 424)]                                 # one HSP: HD1 at 19-78, HD2 at 94-153
    assert coding.disjoint_pass(colinear)
    dup = [(10, 70, 19, 78), (10, 70, 94, 153)]                   # one ORF segment aligned to both domains
    assert not coding.disjoint_pass(dup)
    assert coding.coverage([(19, 50), (51, 78)], 19, 78) == 60    # adjacent intervals join
    assert not coding.disjoint_pass([(1, 60, 19, 78)])            # HD2 absent


def test_project_pas_tiers():
    assert coding.pas_fields("AATAAA@766@1-6", "NA", "NA") == ("STRONG", "pLAM", "AATAAA@766")
    assert coding.pas_fields("NA", "CATAAA@730@1-6;ATTAAA@989@1-6", "NA") == ("STRONG", "ELSEWHERE", "ATTAAA@989")
    assert coding.pas_fields("NA", "CATAAA@760@1-6", "AAGAAA@5@1-6") == ("ALTERNATIVE_ONLY", "pLAM", "CATAAA@760")
    assert coding.pas_fields("NA", "NA", "AAGAAA@5@1-6") == ("WEAK_ONLY", "NONE", "NA")
    assert coding.orf_class(402) == "TRUNCATED" and coding.orf_class(403) == "COMPLETE" and coding.orf_class(465) == "READ_THROUGH"


def test_funnel_steps():
    ev = dict(both_reference_homeobox_spans_fully_covered="1", selected_orf_id="x", selected_orf_protein_length_aa="424",
              pas_canonical_hits="NA", pas_alternative_hits="ATTAAA@766@1-6", pas_weak_hits="NA",
              pas_canonical_count="0", pas_alternative_count="1")
    f = coding.funnel(ev, [(1, 424, 1, 424)])
    assert [f[k] for k in coding.FUNNEL_COLUMNS[-5:]] == [1, 1, 1, 1, 1] and f["top_hexamer"] == "ATTAAA@766"
    f = coding.funnel(dict(ev, selected_orf_protein_length_aa="465"), [(1, 400, 1, 400)])   # read-through, no C-terminus
    assert [f[k] for k in coding.FUNNEL_COLUMNS[-5:]] == [1, 1, 1, 1, 0] and f["orf_class"] == "READ_THROUGH"
    f = coding.funnel(dict(ev, pas_alternative_hits="CATAAA@730@1-6"), [(1, 424, 1, 424)])
    assert [f[k] for k in coding.FUNNEL_COLUMNS[-5:]] == [1, 1, 0, 0, 0] and f["full_length"] == 1


if __name__ == "__main__":
    n = 0
    for k, v in list(globals().items()):
        if k.startswith("test_") and callable(v):
            v(); n += 1
    print(f"{n} tests passed")
