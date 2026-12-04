"""Run orchestration: per-assembly scan -> NUCmer -> classifier -> arrays; then the terminal layer and
the allele solve over all assemblies of the run."""
import gzip, json, os, shutil, subprocess, sys, time

import pandas as pd

from . import scan, profiles, terminal, arrays, window, coding
from .classify import Classifier

HERE = os.path.dirname(os.path.abspath(__file__))
_CLS = {}


def classifier(bundle, tag):
    if (bundle, tag) not in _CLS:
        _CLS[(bundle, tag)] = Classifier(bundle, tag)
    return _CLS[(bundle, tag)]
VENDORED = os.path.join(HERE, "vendored")


def default_bundle():
    for p in (os.environ.get("D4Z4CALL_REFERENCE"), os.path.join(os.path.dirname(HERE), "reference"),
              os.path.join(sys.prefix, "share", "d4z4call", "reference")):
        if p and os.path.exists(os.path.join(p, "MANIFEST.tsv")):
            return p
    raise SystemExit("reference bundle not found: set D4Z4CALL_REFERENCE")


def tools(blastp=True):
    t = {}
    for name in ("makeblastdb", "blastn") + (("blastp",) if blastp else ()) + ("nucmer", "show-snps"):
        p = shutil.which(name)
        if p is None:
            raise SystemExit(f"{name} not found on PATH (conda env: blast, mummer=3.23)")
        t[name] = p
    return t


def tool_versions(t):
    v = {}
    v["blastn"] = subprocess.run([t["blastn"], "-version"], capture_output=True, text=True).stdout.splitlines()[0]
    if "blastp" in t:
        v["blastp"] = subprocess.run([t["blastp"], "-version"], capture_output=True, text=True).stdout.splitlines()[0]
    r = subprocess.run([t["nucmer"], "--version"], capture_output=True, text=True)
    v["nucmer"] = (r.stdout + r.stderr).strip().splitlines()[-1] if (r.stdout + r.stderr).strip() else "unknown"
    v["python"] = sys.version.split()[0]; v["pandas"] = pd.__version__
    return v


class Timer:
    def __init__(self, path):
        self.path = path; self.rows = []

    def __call__(self, label, stage, t0):
        self.rows.append(dict(label=label, stage=stage, seconds=round(time.time() - t0, 1)))
        pd.DataFrame(self.rows).to_csv(self.path, sep="\t", index=False)


def split_label(label):
    """sample_id, haplotype of a label. A label without '_' (the reference, 'T2T') is used whole for both,
    as in the published catalogue (sample_id = haplotype = 'T2T')."""
    if "_" not in label:
        return label, label
    sid, hap = label.rsplit("_", 1)
    return sid, hap


def _locus_id(p):
    """build_upstream_probe_catalog.py: <sample>_<haplotype>_<contig>_<start>_<end>_<strand>"""
    return f"{p['sample_id']}_{p['haplotype']}_{p['contig']}_{p['start']}_{p['end']}_{p['strand']}"


def window_scan_seqs(E, P, seqs, gdir, bundle, threads, t, tmp):
    """Window markers of every upstream-probe locus (window.locus_markers on the locus aligned to the Lemmers 2010
    probe, delta kept) -> window_markers.tsv; the copy sequences (copy orientation) -> copies.fa.gz, read by the
    structure reading of the placed ends."""
    ref = os.path.join(bundle, "queries", "lemmers_2010.fa")
    probe = next(iter(window.read_fasta(ref).values()))
    keys = {_locus_id(p): f"probe|{p['contig']}|{p['start']}|{p['end']}|{p['strand']}" for p in P}
    res = window.nucmer_many(ref, [(lid, seqs[k]) for lid, k in keys.items()], t["nucmer"], t["show-snps"], threads, tmp)
    rows = [window.locus_markers(lid, seqs[k], res[lid][0], res[lid][1], probe) for lid, k in keys.items()]
    pd.DataFrame(rows, columns=window.MARKER_COLS).to_csv(os.path.join(gdir, "window_markers.tsv"), sep="\t", index=False)
    with gzip.open(os.path.join(gdir, "copies.fa.gz"), "wt") as fh:
        for e in E:
            fh.write(f">{e['element_id']}\n{seqs[e['element_id']]}\n")


def window_scan(fasta, label, outdir, bundle, threads, t, tmp=None):
    """Window inputs of an assembly scanned without them (resume of a 0.2.0 run): sequences re-read from FASTA."""
    gdir = os.path.join(outdir, "assemblies", label)
    E = pd.read_csv(os.path.join(gdir, "copies.tsv"), sep="\t", dtype={"sample_id": str, "haplotype": str}).to_dict("records") \
        if os.path.getsize(os.path.join(gdir, "copies.tsv")) > 1 else []
    P = pd.read_csv(os.path.join(gdir, "upstream_probe_loci.tsv"), sep="\t", dtype={"sample_id": str, "haplotype": str}).to_dict("records")
    regions = [(e["element_id"], e["contig"], int(e["start"]), int(e["end"]), e["genomic_strand"]) for e in E]
    regions += [(f"probe|{p['contig']}|{p['start']}|{p['end']}|{p['strand']}", p["contig"], int(p["start"]), int(p["end"]), p["strand"]) for p in P]
    seqs = scan.extract_regions(fasta, regions)
    window_scan_seqs(E, P, seqs, gdir, bundle, threads, t, tmp or gdir)


def name_run(outdir, labels, bundle, wref):
    """Window reading and name of every placed end of the run -> window_names.tsv; the main columns are added to
    placed_ends.tsv (window.PLACED_COLS)."""
    S = os.path.join(outdir, "solve")
    if os.path.getsize(os.path.join(outdir, "placed_ends.tsv")) <= 1:
        return
    # read as text and write back unchanged: the 0.2.0 columns keep their exact text ('NA', integers)
    PE = pd.read_csv(os.path.join(outdir, "placed_ends.tsv"), sep="\t", dtype=str, keep_default_na=False)
    if PE.empty:
        return
    A_all = pd.read_csv(os.path.join(S, "all_terminal_arrays.tsv"), sep="\t").merge(
        pd.read_csv(os.path.join(S, "array_unit_layers.tsv"), sep="\t")[["local_array_id", "outside_allele"]], on="local_array_id")
    A = A_all[~A_all.outside_allele]
    C = pd.read_csv(os.path.join(S, "alleles_by_contig.tsv"), sep="\t").set_index("contig")
    K = pd.read_csv(os.path.join(S, "copies_all.tsv"), sep="\t")
    L = pd.read_csv(os.path.join(S, "upstream_probe_loci.tsv"), sep="\t", dtype={"sample_id": str, "haplotype": str})
    L["locus_id"] = [_locus_id(p) for p in L.to_dict("records")]
    LM = pd.concat([pd.read_csv(os.path.join(outdir, "assemblies", l, "window_markers.tsv"), sep="\t", dtype={"D4F104S1": str})
                    for l in labels], ignore_index=True)
    ends = PE[["lab", "placement", "contigs", "status"]].rename(columns={"placement": "locus", "status": "end_status"})
    ends.insert(0, "end_id", ends.lab + "|" + ends.locus)
    mc = [window.end_model_composition(s, c, A_all, C, K) for s, c in zip(ends.end_status, ends.contigs)]
    ends["model"] = [x[0] for x in mc]; ends["composition"] = [x[1] for x in mc]
    elements = K.rename(columns={"start": "s", "end": "e"})[["element_id", "contig", "s", "e"]]
    ELS = window.end_elements(ends, A, elements)
    want = {x[1] for v in ELS.values() for x in v}
    SEQ = {}
    for l in labels:
        with gzip.open(os.path.join(outdir, "assemblies", l, "copies.fa.gz"), "rt") as fh:
            h = None
            for line in fh:
                if line[0] == ">":
                    h = line[1:].strip()
                elif h in want:
                    SEQ[h] = line.strip()
    W = window.name_ends(ends, A, L[["contig", "strand", "end", "locus_id"]], LM[window.MARKER_COLS], ELS, SEQ,
                         window.read_fig4(wref), window.read_patterns(wref))
    W[window.COLS].to_csv(os.path.join(outdir, "window_names.tsv"), sep="\t", index=False)
    PE["end_id"] = PE.lab + "|" + PE.placement
    PE = PE.merge(W[["end_id"] + window.PLACED_COLS], on="end_id", how="left").drop(columns="end_id")
    PE.to_csv(os.path.join(outdir, "placed_ends.tsv"), sep="\t", index=False)


def scan_assembly(fasta, label, outdir, bundle, threads, t, timer, keep_db=False, tmp=None, taxonomy="v3", with_window=True, coding_screen=True):
    sid, hap = split_label(label)
    gdir = os.path.join(outdir, "assemblies", label); os.makedirs(gdir, exist_ok=True)
    tmp = tmp or gdir
    log = open(os.path.join(gdir, "tools.log"), "w")
    Q = scan.read_queries(bundle)

    done = os.path.join(gdir, "blast.done")
    if os.path.exists(done):            # resume: BLAST outputs, contig lengths and contig ends already written
        x = pd.read_csv(os.path.join(gdir, "contig_lengths.tsv"), sep="\t")
        lengths = dict(zip(x.contig, x.length))
        with gzip.open(os.path.join(gdir, "contig_ends.json.gz"), "rt") as fh:
            ends = {k: tuple(v) for k, v in json.load(fh).items()}
        hits = {q: scan.read_blast(os.path.join(gdir, f"{q}.blast.tsv")) for q in scan.QUERIES}
    else:
        t0 = time.time()
        db = os.path.join(tmp, f"blastdb_{label}", label); os.makedirs(os.path.dirname(db), exist_ok=True)
        lengths, ends = scan.make_db(fasta, db, t, log)
        pd.Series(lengths, name="length").rename_axis("contig").reset_index().to_csv(os.path.join(gdir, "contig_lengths.tsv"), sep="\t", index=False)
        with gzip.open(os.path.join(gdir, "contig_ends.json.gz"), "wt") as fh:
            json.dump(ends, fh)
        timer(label, "1 BLAST database + contig lengths", t0)
        t0 = time.time(); hits = {}
        for q in scan.QUERIES:
            out = os.path.join(gdir, f"{q}.blast.tsv")
            scan.run_blast(Q[q]["path"], db, out, threads, t, log)
            hits[q] = scan.read_blast(out)
        timer(label, "2 BLAST searches (8 queries)", t0)
        if not keep_db:
            shutil.rmtree(os.path.dirname(db), ignore_errors=True)
        open(done, "w").close()

    t0 = time.time()
    E = scan.extract_elements(hits["D4Z4refLast"], label, sid, hap)
    comp = scan.component_hits(hits["dux4"])
    dux_len = scan.fasta_len(Q["dux4"]["path"])
    alle = scan.guess_alleles({k: scan.filtered_hits(hits[k], Q[k]) for k in ("qA", "qB")}, scan.filtered_hits(hits["dux4"], Q["dux4"]))
    E = scan.terminal_flags(E, comp, dux_len, alle, label)
    P = scan.probe_loci(hits["lemmers_2010"], sid, hap, label)
    regions = [(e["element_id"], e["contig"], e["start"], e["end"], e["genomic_strand"]) for e in E]
    regions += [(f"probe|{p['contig']}|{p['start']}|{p['end']}|{p['strand']}", p["contig"], p["start"], p["end"], p["strand"]) for p in P]
    CP = coding.plan(E, hits["dux4"], hits["plam"], Q) if coding_screen else None     # same FASTA pass
    seqs = scan.extract_regions(fasta, regions + (CP["regions"] if CP else []))
    E = scan.plam_pas(E, hits["plam"], scan.fasta_len(Q["plam"]["path"]), seqs)
    timer(label, "3 parse hits + extract sequences", t0)
    if CP:
        t0 = time.time()
        coding.screen(E, CP, seqs, gdir, threads, t, log, tmp)
        timer(label, "3b coding screen (ORF, blastp, PAS window)", t0)

    t0 = time.time()
    snps = profiles.run_many(os.path.join(bundle, "queries", "D4Z4refLast.fa"), [(e["element_id"], seqs[e["element_id"]]) for e in E],
                             t["nucmer"], t["show-snps"], threads, tmp)
    for e in E:
        e["variant_list"] = ",".join(profiles.parse_snps(snps[e["element_id"]]))
    psn = profiles.run_many(os.path.join(bundle, "queries", "lemmers_2010.fa"),
                            [(f"probe|{p['contig']}|{p['start']}|{p['end']}|{p['strand']}",
                              seqs[f"probe|{p['contig']}|{p['start']}|{p['end']}|{p['strand']}"]) for p in P],
                            t["nucmer"], t["show-snps"], threads, tmp)
    for p in P:
        g, call = profiles.marker_call(profiles.probe_substitutions(psn[f"probe|{p['contig']}|{p['start']}|{p['end']}|{p['strand']}"]))
        p["genotype_2373_2989"] = g; p["upstream_marker_call"] = call
    timer(label, "4 NUCmer genotyping", t0)

    if with_window:
        t0 = time.time()
        window_scan_seqs(E, P, seqs, gdir, bundle, threads, t, tmp)
        timer(label, "4b window markers (SSLP, D4F104S1) + copy sequences", t0)

    t0 = time.time()
    C = classifier(bundle, taxonomy)
    res = {r["element_id"]: r for r in C.classify(E)}
    for e in E:
        r = res[e["element_id"]]
        e["lineage"] = r["lineage"]; e["sublineage"] = r["sublineage"]
        e["conditional_sublineage_assignments"] = r["conditional_sublineage_assignments"]
        e["classification_basis"] = r["classification_basis"]; e["profile_status"] = r["profile_status"]
    Edf = pd.DataFrame(E)
    Edf.to_csv(os.path.join(gdir, "copies.tsv"), sep="\t", index=False)
    pd.DataFrame(P, columns=["assembly", "sample_id", "haplotype", "contig", "start", "end", "strand", "pident", "merged_coverage",
                             "number_of_hsps", "genotype_2373_2989", "upstream_marker_call"]).to_csv(
        os.path.join(gdir, "upstream_probe_loci.tsv"), sep="\t", index=False)
    timer(label, f"5 lineage classifier ({taxonomy})", t0)

    t0 = time.time()
    A, M = arrays.call_arrays(Edf, lengths) if len(Edf) else (pd.DataFrame(), pd.DataFrame())
    A.to_csv(os.path.join(gdir, "arrays.tsv"), sep="\t", index=False)
    M.to_csv(os.path.join(gdir, "array_membership.tsv"), sep="\t", index=False)
    timer(label, "6 array calls", t0)
    log.close()
    return gdir


def solve_run(outdir, labels, timer):
    t0 = time.time()
    S = os.path.join(outdir, "solve"); os.makedirs(S, exist_ok=True)
    E = pd.concat([pd.read_csv(os.path.join(outdir, "assemblies", l, "copies.tsv"), sep="\t", dtype={"sample_id": str, "haplotype": str})
                   for l in labels], ignore_index=True)
    P = pd.concat([pd.read_csv(os.path.join(outdir, "assemblies", l, "upstream_probe_loci.tsv"), sep="\t") for l in labels], ignore_index=True)
    clen, ends = {}, {}
    for l in labels:
        x = pd.read_csv(os.path.join(outdir, "assemblies", l, "contig_lengths.tsv"), sep="\t")
        clen.update(dict(zip(x.contig, x.length)))
        with gzip.open(os.path.join(outdir, "assemblies", l, "contig_ends.json.gz"), "rt") as fh:
            ends.update({k: tuple(v) for k, v in json.load(fh).items()})
    a = terminal.majority_vote(E)
    if a.empty:
        timer("all", "7 terminal layer + solve", t0); return None
    A = terminal.terminal_arrays(a, E, P, clen)
    U = terminal.full_units(A, E)
    C = terminal.alleles_by_contig(A, clen)
    X = terminal.telomere_models(terminal.telomere_table(A, U, C, P, ends))
    f = {k: os.path.join(S, v) for k, v in dict(A="all_terminal_arrays.tsv", C="alleles_by_contig.tsv", X="terminal_contigs_telomere_models.tsv",
                                                  U="array_unit_layers.tsv", L="upstream_probe_loci.tsv", K="copies_all.tsv",
                                                  XE="acrocentric_10q26type_ends.tsv").items()}
    A.to_csv(f["A"], sep="\t", index=False); C.to_csv(f["C"], sep="\t", index=False); X.to_csv(f["X"], sep="\t", index=False)
    P.to_csv(f["L"], sep="\t", index=False)
    E[["element_id", "label", "contig", "start", "end", "length", "genomic_strand"]].to_csv(f["K"], sep="\t", index=False)
    pc = ["element_id", "plam_present", "plam_repeat_rel_start", "plam_repeat_rel_end", "plam_polyA_valid", "plam_polyA_motif", "plam_polyA_pos"]
    E.reindex(columns=pc).to_csv(os.path.join(S, "copies_pas.tsv"), sep="\t", index=False)
    pd.DataFrame(columns=["contig"]).to_csv(f["XE"], sep="\t", index=False)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    with open(os.path.join(S, "solve.log"), "w") as log:
        subprocess.run([sys.executable, os.path.join(VENDORED, "count_unit_layers.py"), f["A"], f["K"], f["L"], f["U"]],
                       check=True, stdout=log, stderr=log, env=env)
        subprocess.run([sys.executable, os.path.join(VENDORED, "solve_haplotypes.py"), f["X"], f["C"], f["A"], f["U"], f["L"], f["K"],
                        f["XE"], os.path.join(S, "solve_out")], check=True, stdout=log, stderr=log, env=env)
    timer("all", "7 terminal layer + solve", t0)
    return S


_DISTAL = {}


def distal_annotation(contigs, outdir):
    """Distal type and pLAM PAS of one placed end, by the rule of section_allele_numbers.py (allele
    reconstruction): among the end's contigs, take the last one carrying an array with a distal probe
    (qA or qB); on it, the distal-most such array (orientation from the upstream-probe strand); pas =
    that array holds >= 1 copy with AATAAA / ATTAAA in its pLAM; distal_type = qA if pas, else qB if
    the array carries a qB copy, else qA. Arrays outside the allele (array_unit_layers) are ignored."""
    if outdir not in _DISTAL:
        S = os.path.join(outdir, "solve")
        A = pd.read_csv(os.path.join(S, "all_terminal_arrays.tsv"), sep="\t").merge(
            pd.read_csv(os.path.join(S, "array_unit_layers.tsv"), sep="\t")[["local_array_id", "outside_allele"]], on="local_array_id")
        A = A[~A.outside_allele]
        L = pd.read_csv(os.path.join(S, "upstream_probe_loci.tsv"), sep="\t")
        K = pd.read_csv(os.path.join(outdir, "solve", "copies_pas.tsv"), sep="\t").set_index("element_id")
        _DISTAL[outdir] = ({c: g for c, g in A.groupby("contig")}, L.groupby("contig").strand.agg(lambda x: x.mode().iloc[0]), K)
    by, strand, K = _DISTAL[outdir]
    out = dict(distal_type="NA", pas="NA", distal_array="NA", distal_qA_copies="NA", distal_qB_copies="NA", pas_motifs="NA", pas_element_ids="NA")
    if not isinstance(contigs, str):
        return out
    dcs = [c for c in contigs.split(";") if c in by and (by[c].distal_end == True).any()]
    if not dcs:
        return out
    g = by[dcs[-1]]; g = g[g.distal_end == True]
    if len(g) > 1:
        if dcs[-1] not in strand.index:      # the published census never reaches this case
            out["distal_type"] = "NA: several distal arrays, contig without upstream probe"; return out
        g = g.sort_values("start", ascending=(strand[dcs[-1]] == "+"))
    a = g.iloc[-1]
    n = int(a.plam_polyA_valid_repeat_count) if str(a.plam_polyA_valid_repeat_count) not in ("NA", "nan") else 0
    ids = [] if n == 0 else str(a.plam_polyA_valid_element_ids).split(";")
    pas = n > 0
    out.update(pas=pas, distal_type="qA" if pas else ("qB" if a.qB > 0 else "qA"), distal_array=a.local_array_id,
               distal_qA_copies=int(a.qA), distal_qB_copies=int(a.qB), pas_element_ids=";".join(ids) or "NA",
               pas_motifs=";".join(f"{K.loc[i, 'plam_polyA_motif']}@{K.loc[i, 'plam_polyA_pos']}" for i in ids) or "NA")
    return out


def report(outdir, labels):
    """Two user-facing tables: arrays.tsv (every catalog array with composition) and placed_ends.tsv."""
    A = pd.concat([pd.read_csv(os.path.join(outdir, "assemblies", l, "arrays.tsv"), sep="\t") for l in labels
                   if os.path.getsize(os.path.join(outdir, "assemblies", l, "arrays.tsv")) > 1], ignore_index=True)
    A.to_csv(os.path.join(outdir, "arrays.tsv"), sep="\t", index=False)
    so = os.path.join(outdir, "solve", "solve_out")
    if not os.path.exists(os.path.join(so, "solved_ends.tsv")):
        pd.DataFrame().to_csv(os.path.join(outdir, "placed_ends.tsv"), sep="\t", index=False); return
    E = pd.read_csv(os.path.join(so, "solved_ends.tsv"), sep="\t")
    CC = pd.read_csv(os.path.join(so, "contig_classes.tsv"), sep="\t")
    P = pd.read_csv(os.path.join(outdir, "solve", "upstream_probe_loci.tsv"), sep="\t")
    pm = P.groupby("contig").apply(lambda g: ";".join(f"{a}({b})" for a, b in zip(g.upstream_marker_call, g.genotype_2373_2989)),
                                   include_groups=False)
    cci = CC.set_index("contig")

    def per(s, col):
        return ";".join(str(cci.loc[c, col]) if c in cci.index else "NA" for c in s.split(";"))
    E["contig_classes"] = [per(s, "cls") for s in E.contigs]
    E["array_type_by_contig"] = [per(s, "type") for s in E.contigs]
    E["units_order_by_contig"] = [per(s, "units_order") for s in E.contigs]
    E["inverted_copy_by_contig"] = [per(s, "inverted_copy") for s in E.contigs]
    E["upstream_marker_call"] = [";".join(pm.get(c, "none") for c in s.split(";")) for s in E.contigs]
    E = E.join(pd.DataFrame([distal_annotation(c, outdir) for c in E.contigs], index=E.index))
    H = pd.read_csv(os.path.join(so, "haplotype_status.tsv"), sep="\t")
    E = E.merge(H[["lab", "haplotype_status"]], on="lab", how="left")
    cols = ["lab", "placement", "placement_layer", "status", "contigs", "unit_size", "unit_size_is_lower_bound", "units_2500",
            "distal_type", "pas", "distal_array", "distal_qA_copies", "distal_qB_copies", "pas_motifs", "pas_element_ids",
            "array_type_by_contig", "units_order_by_contig", "contig_classes", "direct_evidence", "inverted_copy_by_contig",
            "upstream_marker_call", "elimination_support", "slot_conflict", "haplotype_status"]
    E[cols + [c for c in E.columns if c not in cols]].to_csv(os.path.join(outdir, "placed_ends.tsv"), sep="\t", index=False)


def coding_report(outdir, labels):
    """Run-level coding table (every copy of every assembly) and funnel counts."""
    fs = [os.path.join(outdir, "assemblies", l, "coding.tsv") for l in labels]
    fs = [f for f in fs if os.path.exists(f)]
    if not fs:
        return None
    C = pd.concat([pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False) for f in fs], ignore_index=True)
    C.to_csv(os.path.join(outdir, "coding.tsv"), sep="\t", index=False)
    coding.funnel_table(C.assign(**{c: pd.to_numeric(C[c], errors="coerce") for c in coding.FUNNEL_COLUMNS[-5:]})).to_csv(
        os.path.join(outdir, "coding_funnel.tsv"), sep="\t", index=False)
    return C


def coding_from_blast(fasta, label, outdir, bundle, threads, t, blast_dir, blast_name, tmp=None):
    """The coding screen of one assembly from existing BLAST outputs (blastn tabular, the 12 columns of
    scan.BLAST_FMT) of the D4Z4refLast, dux4 and plam queries: copies (scan.extract_elements), their
    script-14 DUX4 hit (scan.terminal_flags), then the screen. One pass over the FASTA. Returns timings."""
    t0 = time.time(); rows = []
    sid, hap = split_label(label)
    gdir = os.path.join(outdir, "assemblies", label); os.makedirs(gdir, exist_ok=True)
    Q = scan.read_queries(bundle)
    hits = {q: scan.read_blast(os.path.join(blast_dir, blast_name.format(query=q, label=label))) for q in ("D4Z4refLast", "dux4", "plam")}
    E = scan.extract_elements(hits["D4Z4refLast"], label, sid, hap)
    E = scan.terminal_flags(E, scan.component_hits(hits["dux4"]), scan.fasta_len(Q["dux4"]["path"]), [], label)
    CP = coding.plan(E, hits["dux4"], hits["plam"], Q)
    seqs = scan.extract_regions(fasta, CP["regions"])
    rows.append(dict(label=label, stage="copies + extract sequences", seconds=round(time.time() - t0, 1))); t1 = time.time()
    with open(os.path.join(gdir, "tools.log"), "w") as log:
        coding.screen(E, CP, seqs, gdir, threads, t, log, tmp)
    rows.append(dict(label=label, stage="coding screen (ORF, blastp, PAS window)", seconds=round(time.time() - t1, 1)))
    rows.append(dict(label=label, stage="total per assembly", seconds=round(time.time() - t0, 1)))
    pd.DataFrame(rows).to_csv(os.path.join(gdir, "coding_timings.tsv"), sep="\t", index=False)
    return rows
