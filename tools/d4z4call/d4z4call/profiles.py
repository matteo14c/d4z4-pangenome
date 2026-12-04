"""NUCmer genotyping.

marker_profile(): port of 05a_call_marker_profiles.pl — every element (in the D4Z4refLast query
orientation) is aligned alone to D4Z4refLast with `nucmer -l 9 --maxmatch -c 50`, SNPs are read
with `show-snps -Clr`, and runs of consecutive positions are collapsed into `pos_REF|ALT` markers
(parse_snps / format_variant, including their edge cases).

probe_genotype(): the upstream-probe locus aligned to the Lemmers 2010 probe with the same nucmer
parameters (build_upstream_probe_catalog.py); substitutions read as in section_fshd_population.py
(lines 329-335) and called with its two-position rule RULE (line 340).
"""
import os, subprocess, tempfile, uuid
from multiprocessing import Pool

RULE = {(".", "."): "4", (".", "C"): "10", ("G", "C"): "4"}
_CFG = {}


def _run_nucmer(ref, seq, nucmer, show_snps, tmp):
    tok = uuid.uuid4().hex[:12]
    fa = os.path.join(tmp, f"q_{tok}.fa"); pre = os.path.join(tmp, f"r_{tok}")
    with open(fa, "w") as fh:
        fh.write(f">query\n{seq}\n")
    subprocess.run([nucmer, "-l", "9", "--maxmatch", "-c", "50", f"--prefix={pre}", ref, fa],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    r = subprocess.run([show_snps, "-Clr", f"{pre}.delta"], check=True, capture_output=True, text=True)
    for f in (fa, f"{pre}.delta"):
        try:
            os.remove(f)
        except OSError:
            pass
    return r.stdout


def parse_snps(text):
    raw = {}
    for line in text.splitlines():
        if not line.strip() or line.startswith("[") or line.startswith("=") or line.startswith("NUCMER"):
            continue
        f = line.strip().split()
        if len(f) < 4 or not f[0].isdigit():
            continue
        pos, ref, alt = f[0], f[1], f[2]
        if "N" in alt:
            continue
        raw.setdefault(pos, ["", ""])
        raw[pos][0] += ref; raw[pos][1] += alt
    out = []
    prev_pos, prev_ref, prev_alt = 0, "na", "na"
    for pos in sorted(raw, key=int):
        p = int(pos)
        if p - prev_pos > 1:
            if prev_ref != "na":
                out.append(_fmt(prev_pos, prev_ref, prev_alt))
            prev_ref, prev_alt = raw[pos]
        else:
            prev_ref += raw[pos][0]; prev_alt += raw[pos][1]
        prev_pos = p
    if prev_ref != "na":
        out.append(_fmt(prev_pos, prev_ref, prev_alt))
    return out


def _fmt(prev_pos, ref, alt):
    pos = prev_pos - len(alt) + 1
    if pos < 1:
        pos = 1
    return f"{pos}_{ref}|{alt}"


def _init(cfg):
    _CFG.update(cfg)


def _work(item):
    key, seq = item
    txt = _run_nucmer(_CFG["ref"], seq, _CFG["nucmer"], _CFG["show_snps"], _CFG["tmp"])
    return key, txt


def run_many(ref, items, nucmer, show_snps, threads, tmp_root):
    """items: list of (key, sequence). Returns {key: show-snps text}."""
    tmp = tempfile.mkdtemp(prefix="nucmer_", dir=tmp_root)
    with Pool(threads, initializer=_init, initargs=(dict(ref=ref, nucmer=nucmer, show_snps=show_snps, tmp=tmp),)) as p:
        res = dict(p.imap_unordered(_work, items, chunksize=8))
    try:
        os.rmdir(tmp)
    except OSError:
        pass
    return res


def probe_substitutions(text):
    subs = {}
    for line in text.splitlines():
        p = line.split()
        if len(p) < 7 or not p[0].isdigit():
            continue
        if p[1] == "." or p[2] == ".":
            continue
        subs[int(p[0])] = p[2]
    return subs


def marker_call(subs):
    g = (subs.get(2373, "."), subs.get(2989, "."))
    return f"{g[0]}/{g[1]}", RULE.get(g, "?")
