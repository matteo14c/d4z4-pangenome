"""Assembly scan: BLAST database, BLAST searches, element extraction, component and terminal-probe
annotation, upstream-probe loci. Python ports of the d4z4 workflow scripts

  01_build_blast_dbs.pl, 02_run_blast_search.pl   makeblastdb / blastn -task blastn -evalue 1e-3
  03_extract_d4z4_elements.pl                     D4Z4refLast hits >= 85 % id, >= 350 bp -> elements
  14_build_repeat_structure_report.py             best component hit per element (all hits, by overlap)
  04_guess_alleles.pl                             qA/qB hit -> nearest strand-compatible DUX4 hit
  131_integrate_phase0_terminal_probes.py         qA/qB flags joined on (label, contig, DUX4 coords)
  17_add_polya_to_repeat_report.py                AATAAA / ATTAAA inside the copy's pLAM interval
  build_upstream_probe_catalog.py                 lemmers_2010 loci: HSPs merged within 20 kb,
                                                  best HSP >= 85 % id, merged query cover >= 75 %

Every rule, threshold and tie-break is the original one; the comments name the source lines where
the behaviour is not obvious.
"""
import gzip, os, re, subprocess

BLAST_FMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"
QUERIES = ["D4Z4refLast", "dux4", "plam", "qA", "qB", "DBE", "promoter", "lemmers_2010"]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_queries(bundle):
    rows = {}
    with open(os.path.join(bundle, "queries", "queries.tsv")) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            r["path"] = os.path.join(bundle, "queries", r["query_fasta"])
            rows[r["query_id"]] = r
    return rows


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def make_db(fasta, db_prefix, tool_paths, log):
    """Stream the assembly once: feed makeblastdb from stdin and record contig lengths and the first and
    last 20 kb of every contig (telomere scan). Returns (lengths, ends)."""
    lengths, ends = {}, {}
    cmd = [tool_paths["makeblastdb"], "-in", "-", "-dbtype", "nucl", "-parse_seqids", "-out", db_prefix,
           "-title", os.path.basename(db_prefix), "-max_file_sz", "4GB"]
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=log, stderr=log, text=True, bufsize=1 << 20)
    from collections import deque
    st = dict(cur=None, n=0, head=[], hl=0, tail=deque(), tl=0)

    def close():
        if st["cur"] is not None:
            lengths[st["cur"]] = st["n"]
            ends[st["cur"]] = ("".join(st["head"])[:20000].upper(), "".join(st["tail"])[-20000:].upper())
    with _open(fasta) as fh:
        for line in fh:
            p.stdin.write(line)
            if line[0] == ">":
                close()
                st.update(cur=line[1:].split()[0], n=0, head=[], hl=0, tail=deque(), tl=0)
                continue
            s = line.rstrip("\n\r")
            st["n"] += len(s)
            if st["hl"] < 20000:
                st["head"].append(s); st["hl"] += len(s)
            st["tail"].append(s); st["tl"] += len(s)
            while st["tl"] - len(st["tail"][0]) >= 20000:
                st["tl"] -= len(st["tail"].popleft())
        close()
    p.stdin.close()
    if p.wait() != 0:
        raise RuntimeError("makeblastdb failed")
    return lengths, ends


def run_blast(qpath, db_prefix, out, threads, tool_paths, log):
    subprocess.run([tool_paths["blastn"], "-query", qpath, "-db", db_prefix, "-task", "blastn",
                    "-num_threads", str(threads), "-evalue", "1e-3", "-outfmt", BLAST_FMT, "-out", out],
                   check=True, stdout=log, stderr=log)


def read_blast(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 12:
                rows.append(f)
    return rows


# ------------------------------------------------------------------ 03_extract_d4z4_elements.pl
def extract_elements(rows, label, sample_id, haplotype, min_pid=85.0, min_len=350):
    hits = []
    for f in rows:
        if float(f[2]) < min_pid or int(f[3]) < min_len:
            continue
        if f[1].startswith(("NW_", "NT_")):
            continue
        s, e, strand = int(f[8]), int(f[9]), "+"
        if s > e:
            s, e, strand = e, s, "-"
        rs, re_ = int(f[6]), int(f[7])
        if rs > re_:
            rs, re_ = re_, rs
        hits.append(dict(contig=f[1], start=s, end=e, strand=strand, length=e - s + 1, ref_start=rs, ref_end=re_))
    hits.sort(key=lambda h: (h["contig"], h["start"]))      # perl: $a->{contig} cmp $b->{contig} || start <=>
    out = []
    for n, h in enumerate(hits, start=1):
        eid = "_".join([label, f"D4Z4_{n:05d}", h["contig"], str(h["start"]), str(h["end"]), h["strand"]])
        out.append(dict(element_id=eid, sample_id=sample_id, haplotype=haplotype, label=label, contig=h["contig"],
                        start=h["start"], end=h["end"], genomic_strand=h["strand"], sequence_orientation="query",
                        length=h["length"], **{"class": "complete" if 3000 <= h["length"] <= 3800 else "partial"},
                        ref_start=h["ref_start"], ref_end=h["ref_end"]))
    return out


# ------------------------------------------------------------------ 14_build_repeat_structure_report.py
def component_hits(rows):
    by = {}
    for f in rows:
        s, e = int(f[8]), int(f[9])
        by.setdefault(f[1], []).append(dict(hit_start=min(s, e), hit_end=max(s, e), strand="+" if s <= e else "-",
                                            pident=float(f[2]), aln_len=int(f[3]), qstart=int(f[6]), qend=int(f[7]),
                                            bitscore=float(f[11])))
    return by


def best_hit(el, hits, qlen):
    rs, re_ = el["start"], el["end"]; cands = []
    for h in hits:
        s, e = max(rs, h["hit_start"]), min(re_, h["hit_end"])
        if s > e:
            continue
        ov = e - s + 1
        cands.append((ov / qlen if qlen else 0, ov, h["bitscore"], s, e, h))
    if not cands:
        return None
    cands.sort(key=lambda x: (x[0], x[1], x[2]), reverse=True)
    c = cands[0]
    return dict(query_cov=c[0], genomic_start=c[3], genomic_end=c[4], hit_strand=c[5]["strand"], pident=c[5]["pident"])


def fasta_len(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                n += len(line.strip())
    return n


# ------------------------------------------------------------------ 04_guess_alleles.pl
def filtered_hits(rows, conf):
    mlen, mpid = int(conf["min_len"]), float(conf["min_pid"]); out = []
    for f in rows:
        if float(f[2]) < mpid or int(f[3]) < mlen or f[1].startswith(("NW_", "NT_")):
            continue
        s, e, strand = int(f[8]), int(f[9]), "+"
        if s > e:
            s, e, strand = e, s, "-"
        out.append(dict(contig=f[1], start=s, end=e, strand=strand))
    return out


def guess_alleles(qhits, dux, window=15000):
    """qhits: {'qA': [...], 'qB': [...]}; returns allele rows with the raw DUX4 hit coordinates."""
    out = []
    for terminal in ("qA", "qB"):
        for q in qhits.get(terminal, []):
            best, bd = None, None
            for d in dux:
                if d["contig"] != q["contig"] or d["strand"] != q["strand"]:
                    continue
                dist = q["start"] - d["end"] if q["strand"] == "+" else d["start"] - q["end"]
                if not (0 < dist <= window):
                    continue
                if bd is None or dist < bd:
                    best, bd = d, dist
            if best is not None:
                out.append(dict(contig=q["contig"], terminal_type=terminal, dux4_start=best["start"], dux4_end=best["end"],
                                q_start=q["start"], q_end=q["end"], q_to_dux4_dist=bd))
    return out


def terminal_flags(elements, comp, dux4_len, alleles, label):
    """131: qA_present/qB_present per element, joined on (label, contig, dux4_genomic_start/end) where the
    element's DUX4 coordinates are those of its best-overlapping dux4 hit clipped to the element (script 14)."""
    calls = {}
    for a in alleles:
        calls.setdefault((label, a["contig"], a["dux4_start"], a["dux4_end"]), set()).add(a["terminal_type"])
    for el in elements:
        b = best_hit(el, comp.get(el["contig"], []), dux4_len)
        el["dux4_genomic_start"] = b["genomic_start"] if b else "NA"
        el["dux4_genomic_end"] = b["genomic_end"] if b else "NA"
        t = calls.get((label, el["contig"], el["dux4_genomic_start"], el["dux4_genomic_end"]), set()) if b else set()
        el["qA_present"] = 1 if "qA" in t else 0
        el["qB_present"] = 1 if "qB" in t else 0
    return elements


# ------------------------------------------------------------------ 14 (pLAM interval) + 17_add_polya_to_repeat_report.py
def plam_hit(el, hits, qlen):
    """14 best_hit_for_repeat for the pLAM query: best hit by (query cover, overlap, bitscore), first in
    BLAST order on ties; interval returned in the copy's own orientation (1-based, inclusive)."""
    rs, re_, cands = el["start"], el["end"], []
    for h in hits:
        s, e = max(rs, h["hit_start"]), min(re_, h["hit_end"])
        if s > e:
            continue
        ov = e - s + 1
        rel = (s - rs + 1, e - rs + 1) if el["genomic_strand"] == "+" else (re_ - e + 1, re_ - s + 1)
        cands.append((ov / qlen if qlen else 0, ov, h["bitscore"], rel))
    if not cands:
        return None
    cands.sort(key=lambda x: (x[0], x[1], x[2]), reverse=True)
    return cands[0][3]


def polya_status(seq):
    """17 polyA_status: strong-tier hexamers AATAAA / ATTAAA on the copy's strand inside the pLAM
    interval; the reported motif and position are those of the last hit (1-based in the interval)."""
    if not seq:
        return "NA", "NA", "NA"
    hits = [(m.start() + 1, motif) for motif in ("AATAAA", "ATTAAA") for m in re.finditer(motif, seq)]
    if not hits:
        return "0", "NA", "NA"
    pos, motif = max(hits, key=lambda x: x[0])
    return "1", motif, str(pos)


def plam_pas(elements, plam_rows, plam_len, seqs):
    """plam_present, plam_repeat_rel_start/end, plam_polyA_valid/motif/pos per copy (catalogue columns)."""
    comp = component_hits(plam_rows)
    for el in elements:
        iv = plam_hit(el, comp.get(el["contig"], []), plam_len)
        el["plam_present"] = 1 if iv else 0
        el["plam_repeat_rel_start"], el["plam_repeat_rel_end"] = iv if iv else ("NA", "NA")
        seq = seqs.get(el["element_id"], "")
        el["plam_polyA_valid"], el["plam_polyA_motif"], el["plam_polyA_pos"] = \
            polya_status(seq[iv[0] - 1:iv[1]]) if iv and seq else ("NA", "NA", "NA")
    return elements


# ------------------------------------------------------------------ build_upstream_probe_catalog.py
def probe_loci(rows, sample_id, haplotype, label, probe_len=3641):
    hsps = []
    for f in rows:
        s, e = int(f[8]), int(f[9])
        hsps.append(dict(sseqid=f[1], pident=float(f[2]), length=int(f[3]), qstart=int(f[6]), qend=int(f[7]),
                         sstart=min(s, e), send=max(s, e), bitscore=float(f[11]), strand="+" if s <= e else "-"))
    hsps.sort(key=lambda x: (x["sseqid"], x["strand"], x["sstart"]))
    loci = []
    for h in hsps:
        for loc in loci:
            if loc["sseqid"] == h["sseqid"] and loc["strand"] == h["strand"] and h["sstart"] <= loc["send"] + 20000:
                loc["hsps"].append(h); loc["sstart"] = min(loc["sstart"], h["sstart"]); loc["send"] = max(loc["send"], h["send"])
                break
        else:
            loci.append(dict(sseqid=h["sseqid"], strand=h["strand"], sstart=h["sstart"], send=h["send"], hsps=[h]))
    out = []
    for loc in loci:
        best = max(loc["hsps"], key=lambda x: (x["bitscore"], x["length"]))
        iv = sorted((h["qstart"], h["qend"]) for h in loc["hsps"]); merged = []
        for s, e in iv:
            if not merged or s > merged[-1][1]:
                merged.append([s, e])
            else:
                merged[-1][1] = max(merged[-1][1], e)
        cov = sum(e - s + 1 for s, e in merged) / probe_len * 100.0
        if best["pident"] >= 85.0 and cov >= 75.0:
            out.append(dict(assembly=label, sample_id=sample_id, haplotype=haplotype, contig=loc["sseqid"],
                            start=loc["sstart"], end=loc["send"], strand=loc["strand"], pident=round(best["pident"], 2),
                            merged_coverage=round(cov, 2), number_of_hsps=len(loc["hsps"])))
    return out


# ------------------------------------------------------------------ second pass: sequences
def extract_regions(fasta, regions):
    """regions: list of (key, contig, start, end, strand) with 1-based inclusive coordinates.
    One streaming pass; returns {key: sequence} (uppercase, reverse-complemented for '-')."""
    want = {}
    for r in regions:
        want.setdefault(r[1], []).append(r)
    out, cur, buf = {}, None, []

    def flush():
        if cur is not None and cur in want:
            seq = "".join(buf)
            for key, _, s, e, strand in want[cur]:
                x = seq[s - 1:e].upper()
                out[key] = revcomp(x) if strand == "-" else x
    with _open(fasta) as fh:
        for line in fh:
            if line[0] == ">":
                flush()
                cur = line[1:].split()[0]; buf = []
                continue
            if cur in want:
                buf.append(line.rstrip("\n\r"))
        flush()
    return out
