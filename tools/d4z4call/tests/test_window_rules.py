"""Rules of d4z4call.window on synthetic inputs built from the Lemmers 2010 probe (GRCh38 window, 4B163 pattern).
No data tree needed except the reference bundle (lemmers_2010.fa) and the window tables.
Run: python -m pytest tests/test_window_rules.py -q   (D4Z4CALL_REFERENCE / D4Z4CALL_WINDOW_REFERENCE as for a run)"""
import os, sys

import pandas as pd

try:
    import pytest
except ImportError:          # the cluster env has no pytest: python tests/test_window_rules.py runs every test
    pytest = None

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from d4z4call import window as W  # noqa: E402

BUNDLE = os.environ.get("D4Z4CALL_REFERENCE", "/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02/reference")
WREF = os.environ.get("D4Z4CALL_WINDOW_REFERENCE", "/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_window_reference_2026-12-03/window")
if not os.path.exists(os.path.join(BUNDLE, "queries", "lemmers_2010.fa")) or not os.path.exists(WREF):
    if pytest is None:
        sys.exit("reference bundle or window tables not available")
    pytest.skip("reference bundle or window tables not available", allow_module_level=True)
PROBE = next(iter(W.read_fasta(os.path.join(BUNDLE, "queries", "lemmers_2010.fa")).values()))
FULL = f"1 {len(PROBE)} 1 {len(PROBE)} 0 0 0\n"


def snp_line(pos, ref, alt):
    return f"{pos}   {ref} {alt}   {pos}   |  1  {pos}  |  3641  3641  |  1  1  hg38_dna\tq\n"


def test_reference_window():
    d = W.locus_markers("x", PROBE, FULL, "", PROBE)
    assert (d["primer_hits"], d["sslp_status"], d["sslp_size"], d["ins8"]) == ("F1 R1", "ok", 163, "-")
    assert (d["CA1"], d["s1571"], d["CA2"], d["s1595"], d["CT1"], d["CT2"], d["CT3"]) == (10, "A", 11, "G", 5, 1, 6)
    assert d["D4F104S1"] == "CTTACCATTGTTAAG" and d["D4F104S1_observed"] is True


def test_primer_mismatch_rule():
    i = PROBE.find(W.FP)
    two = PROBE[:i] + "CA" + PROBE[i + 2:]                         # 2 mismatches at the 5' end: still found
    assert W.locus_markers("x", two, FULL, "", PROBE)["primer_hits"] == "F1 R1"
    j = i + len(W.FP) - 1                                          # 1 mismatch in the last 3' base: not found
    end3 = PROBE[:j] + ("A" if PROBE[j] != "A" else "C") + PROBE[j + 1:]
    d = W.locus_markers("x", end3, FULL, "", PROBE)
    assert d["primer_hits"] == "F0 R1" and d["sslp_status"] == "no product"
    dup = PROBE + PROBE[i:i + 20]                                  # forward primer twice: no product
    assert W.locus_markers("x", dup, FULL, "", PROBE)["sslp_status"] == "no product"


def test_insertion_adds_one_bp():
    k = PROBE.find("CAAGGATCC", PROBE.find(W.FP))
    ins = PROBE[:k] + "CTAGTGGG" + PROBE[k:]
    d = W.locus_markers("x", ins, f"1 3641 1 {len(ins)} 0 0 0\n", "", PROBE)
    assert d["ins8"] == "+" and d["amp_len"] == 171 and d["sslp_size"] == 172


def test_product_outside_alignment_and_N():
    d = W.locus_markers("x", PROBE, "1 300 1 300 0 0 0\n", "", PROBE)
    assert d["sslp_status"] == "product outside aligned interval"
    i = PROBE.find(W.FP) + 40
    d = W.locus_markers("x", PROBE[:i] + "N" + PROBE[i + 1:], FULL, "", PROBE)
    assert d["sslp_status"] == "N in product"


def test_d4f104s1_observed_deleted_substituted():
    d = W.locus_markers("x", PROBE, "1 3300 1 3300 0 0 0\n", "", PROBE)   # only 3,224 of the 15 positions aligned
    assert d["D4F104S1"] == "Cnnnnnnnnnnnnnn" and d["D4F104S1_observed"] is False
    d = W.locus_markers("x", PROBE, FULL, snp_line(3224, "C", ".") + snp_line(3611, "G", "A"), PROBE)
    assert d["D4F104S1"] == "-TTACCATTGTTAAA" and d["D4F104S1_observed"] is True
    d = W.locus_markers("x", PROBE, FULL, snp_line(3224, ".", "T"), PROBE)   # insertion in the locus: not read
    assert d["D4F104S1"] == "CTTACCATTGTTAAG"


def test_vote_and_config():
    assert W._vote(10, 3) == "4-type" and W._vote(10, 4) == "hybrid" and W._vote(1, 0) == "missing" and W._vote(2, 9) == "10-type"
    assert W.config("4-type", "one array", "10q26") == "4-type array at 10q26"
    assert W.config("4-type", "multi array, same orientation", "4q35") == "arrays in cis"
    assert W.config(float("nan"), "one array", "4q35") == "no array"


# ---- a synthetic end: window locus followed by two copies; restriction sites placed by hand
BLN_MINUS, BLN_PLUS = "AAAAAA" + "CCCGGTGAGAGA", "CCTAGG" + "CCCGGTGAGAGA"
XAP_PLUS = "CCGTGAAATTC"


def copy_seq(bln, xap=True, at=200):
    """unit 1 of the structure reading = copy 1 + copy 2 up to its first XapI site (position 1,000)"""
    s = list("G" * 3300)
    s[at:at + len(bln)] = bln
    if xap:
        s[1000:1000 + len(XAP_PLUS)] = XAP_PLUS
    return "".join(s)


def run_end(locus, seqs, delta=FULL, qA=1, qB=0, cmp="4-type"):
    LM = pd.DataFrame([W.locus_markers("L1", PROBE, delta, "", PROBE)])[W.MARKER_COLS]
    loci = pd.DataFrame(dict(contig=["c1"], strand=["+"], end=[1000], locus_id=["L1"]))
    A = pd.DataFrame(dict(contig=["c1"], start=[1000], end=[1000 + 3300 * len(seqs)], distal_end=[True], qA=[qA], qB=[qB],
                          plam_polyA_valid_repeat_count=[0]))
    el = pd.DataFrame(dict(element_id=[f"e{i}" for i in range(len(seqs))], contig="c1",
                           s=[1000 + 3300 * i for i in range(len(seqs))], e=[1000 + 3300 * (i + 1) - 1 for i in range(len(seqs))]))
    ends = pd.DataFrame(dict(end_id=[f"x|{locus}"], lab=["x"], locus=[locus], contigs=["c1"], composition=[cmp], model=["one array"]))
    ELS = W.end_elements(ends, A, el)
    SEQ = {f"e{i}": s for i, s in enumerate(seqs)}
    return W.name_ends(ends, A, loci, LM, ELS, SEQ, W.read_fig4(WREF), W.read_patterns(WREF)).iloc[0]


def test_names_and_reading():
    r = run_end("4q35", [copy_seq(BLN_MINUS), copy_seq(BLN_MINUS)], qA=0, qB=1)
    assert (r.structure_class, r.distal_variant, r.name_by_rule, r.label_status) == ("standard", "B", "4B163", "published label")
    assert (r.window_reading, r.pattern_id, r.sequence_tier, r.window_class) == ("4B163", "P03", "matches 4B163", "one published name")
    r = run_end("4q35", [copy_seq(BLN_PLUS), copy_seq(BLN_MINUS)], qA=1)
    assert (r.structure_class, r.name_by_rule, r.label_status) == ("H", "4A163H", "no published label")
    r = run_end("4q35", [copy_seq(BLN_MINUS), copy_seq(BLN_PLUS)], qA=1)   # BlnI+ before the XapI site of copy 2: unit 1
    assert (r.structure_class, r.name_by_rule) == ("H", "4A163H")
    r = run_end("4q35", [copy_seq(BLN_MINUS), copy_seq(BLN_PLUS, at=2000)], qA=1)
    assert (r.structure_class, r.name_by_rule) == ("Hi", "4A163Hi")
    r = run_end("10q26", [copy_seq(BLN_PLUS, xap=False), copy_seq(BLN_PLUS, xap=False)], qA=1, cmp="10-type")
    assert (r.structure_class, r.name_by_rule) == ("standard", "10A163")
    r = run_end("10q26", [copy_seq(BLN_MINUS), copy_seq(BLN_MINUS)], qA=1)
    assert (r.structure_class, r.name_by_rule, r.config) == ("T", "10A163T", "4-type array at 10q26")
    r = run_end("4q35", [copy_seq(BLN_MINUS)], qA=1)
    assert r.scorability == "not scorable: structure class fewer than two elements after the window"


def test_incomplete_d4f104s1_names_but_no_letter():
    """2026-11-03b: a D4F104S1 not fully observed no longer blocks the name; the letter (sequence check, window
    reading, pattern) still needs all 15 positions."""
    r = run_end("4q35", [copy_seq(BLN_MINUS), copy_seq(BLN_MINUS)], delta="1 3300 1 3300 0 0 0\n", qA=0, qB=1)  # as NA19087_hap1
    assert (r.scorability, r.name_by_rule, r.name_note) == ("scorable", "4B163", W.NAME_NOTE)
    assert r.sequence_tier == "not compared: D4F104S1 not fully observed"
    assert r.window_class == "window not read in full" and not r.window_scorable and pd.isna(r.pattern_id)


def test_no_distal_end_not_named():
    r = run_end("4q35", [copy_seq(BLN_MINUS), copy_seq(BLN_MINUS)], qA=0, qB=0)
    assert r.scorability == "not scorable: distal variant missing" and r.name_class == "not named: no assembled distal end"


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
    print(f"{len(tests)} passed")
