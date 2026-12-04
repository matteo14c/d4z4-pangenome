"""d4z4call: D4Z4 copies, arrays and placed 4q35/10q26 ends from human genome assemblies.

Each FASTA is one haplotype assembly. A run scans every assembly (BLAST, copy extraction,
NUCmer genotyping, lineage calls, arrays, ORF/PAS coding screen), then solves the two terminal ends
of each haplotype.

examples:
  d4z4call run -i HG002_mat.fa.gz -l HG002_mat -o out/ -t 8
  d4z4call run -i assemblies.tsv -o out/ -t 8           (fasta<TAB>label, one haplotype per row)
  d4z4call run -i assemblies.tsv -o out/ --resume        (skip assemblies already scanned)
  d4z4call coding -i assemblies.tsv -o cod/ --blast-dir blast/ -j 16
                                     (coding screen only, from existing BLAST outputs)
  d4z4call version

outputs (in OUT):
  arrays.tsv        every array of >= 5 copies <= 10 kb apart, with architecture and composition
  placed_ends.tsv   the solved 4q35 and 10q26 ends with placement, status and unit size, and (unless
                    --no-window) the window reading, pattern and name of each end
  window_names.tsv  per placed end: proximal-window markers (SSLP, D4F104S1), distal variant, in-silico
                    BlnI/XapI structure class, window reading and name (published rule)
  coding.tsv        ORF / PAS coding screen, one row per copy; coding_funnel.tsv: funnel counts
  assemblies/       per-assembly copies (copies.tsv), arrays and upstream-probe loci
  solve/            inputs and outputs of the allele solve
  timings.tsv, run.json
"""
import argparse, json, os, time
from multiprocessing import Pool

from . import __version__, pipeline, window

TAXONOMIES = ("v3",)


def _inputs(a):
    if a.input.endswith((".tsv", ".txt")):
        rows = []
        for line in open(a.input):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], f[1] if len(f) > 1 and f[1] else os.path.basename(f[0]).split(".")[0]))
        return rows
    return [(a.input, a.label or os.path.basename(a.input).split(".")[0])]


def cmd_run(a):
    bundle = a.reference or pipeline.default_bundle()
    wref = None if a.no_window else window.window_reference(bundle, a.window_reference)
    t = pipeline.tools(blastp=not a.skip_coding)
    os.makedirs(a.out, exist_ok=True)
    runs = _inputs(a)
    labels = [l for _, l in runs]
    if len(set(labels)) != len(labels):
        raise SystemExit("labels must be unique")
    meta_path = os.path.join(a.out, "run.json")
    if a.resume and os.path.exists(meta_path):
        prev = json.load(open(meta_path)).get("taxonomy", "unknown (prototype 0.1.0)")
        if prev != a.taxonomy:
            raise SystemExit(f"--resume: {a.out} was scanned with taxonomy {prev}, not {a.taxonomy}; use a new OUT")
    timer = pipeline.Timer(os.path.join(a.out, "timings.tsv"))
    meta = dict(version=__version__, taxonomy=a.taxonomy, tools=pipeline.tool_versions(t), reference=bundle, threads=a.threads,
                window_reference=wref,
                assemblies=[dict(fasta=f, label=l) for f, l in runs], started=time.strftime("%Y-%m-%d %H:%M:%S"))
    json.dump(meta, open(meta_path, "w"), indent=1)
    for fasta, label in runs:
        if a.resume and os.path.exists(os.path.join(a.out, "assemblies", label, "arrays.tsv")):
            if wref and not os.path.exists(os.path.join(a.out, "assemblies", label, "window_markers.tsv")):
                t0 = time.time()
                pipeline.window_scan(fasta, label, a.out, bundle, a.threads, t, tmp=a.tmp)
                timer(label, "4b window markers (SSLP, D4F104S1) + copy sequences, on resume", t0)
            continue
        t0 = time.time()
        pipeline.scan_assembly(fasta, label, a.out, bundle, a.threads, t, timer, keep_db=a.keep_db, tmp=a.tmp, taxonomy=a.taxonomy,
                               with_window=wref is not None, coding_screen=not a.skip_coding)
        timer(label, "total per assembly", t0)
        print(f"[d4z4call] {label} scanned", flush=True)
    pipeline.solve_run(a.out, labels, timer)
    pipeline.report(a.out, labels)
    if wref:
        t0 = time.time()
        pipeline.name_run(a.out, labels, bundle, wref)
        timer("all", "8 window reading and names", t0)
    if not a.skip_coding:
        pipeline.coding_report(a.out, labels)
    meta["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    json.dump(meta, open(meta_path, "w"), indent=1)
    print(f"[d4z4call] done: {a.out}/arrays.tsv, {a.out}/placed_ends.tsv", flush=True)


def _coding_one(job):
    fasta, label, out, bundle, threads, t, blast_dir, blast_name, tmp = job
    rows = pipeline.coding_from_blast(fasta, label, out, bundle, threads, t, blast_dir, blast_name, tmp)
    print(f"[d4z4call coding] {label} done ({rows[-1]['seconds']} s)", flush=True)
    return rows


def cmd_coding(a):
    bundle = a.reference or pipeline.default_bundle()
    t = pipeline.tools()
    os.makedirs(a.out, exist_ok=True)
    runs = _inputs(a)
    labels = [l for _, l in runs]
    if len(set(labels)) != len(labels):
        raise SystemExit("labels must be unique")
    meta = dict(version=__version__, command="coding", tools=pipeline.tool_versions(t), reference=bundle, blast_dir=a.blast_dir,
                blast_name=a.blast_name, threads=a.threads, jobs=a.jobs, assemblies=[dict(fasta=f, label=l) for f, l in runs],
                started=time.strftime("%Y-%m-%d %H:%M:%S"))
    json.dump(meta, open(os.path.join(a.out, "run.json"), "w"), indent=1)
    jobs = [(f, l, a.out, bundle, a.threads, t, a.blast_dir, a.blast_name, a.tmp) for f, l in runs
            if not (a.resume and os.path.exists(os.path.join(a.out, "assemblies", l, "coding_timings.tsv")))]
    if a.jobs > 1:
        with Pool(a.jobs) as pool:
            for _ in pool.imap_unordered(_coding_one, jobs):
                pass
    else:
        for j in jobs:
            _coding_one(j)
    import pandas as pd
    pd.concat([pd.read_csv(os.path.join(a.out, "assemblies", l, "coding_timings.tsv"), sep="\t") for l in labels],
              ignore_index=True).to_csv(os.path.join(a.out, "timings.tsv"), sep="\t", index=False)
    pipeline.coding_report(a.out, labels)
    meta["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    json.dump(meta, open(os.path.join(a.out, "run.json"), "w"), indent=1)
    print(f"[d4z4call coding] done: {a.out}/coding.tsv, {a.out}/coding_funnel.tsv", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="d4z4call", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True, metavar="{run,coding,version}")
    r = sub.add_parser("run", help="scan assemblies and solve their 4q35/10q26 ends",
                       description="Scan one or more haplotype assemblies and solve their 4q35/10q26 ends.")
    r.add_argument("-i", "--input", required=True, metavar="FASTA|TSV",
                   help="one assembly (.fa, .fa.gz) or a .tsv/.txt list: fasta<TAB>label per line")
    r.add_argument("-l", "--label", help="label of a single assembly, <sample>_<haplotype> (default: file name up to the first '.')")
    r.add_argument("-o", "--out", required=True, metavar="DIR", help="output directory")
    r.add_argument("-t", "--threads", type=int, default=8, help="threads for BLAST and NUCmer (default 8)")
    r.add_argument("--taxonomy", choices=TAXONOMIES, default="v3",
                   help="lineage taxonomy for copies, arrays and the L01 vote of the solve: v3, the 25-lineage "
                        "taxonomy of the paper (L01-L15, l16-l25), the only one shipped")
    r.add_argument("--reference", metavar="DIR", help="reference bundle (default: bundled, or $D4Z4CALL_REFERENCE)")
    r.add_argument("--tmp", metavar="DIR", help="scratch directory for the BLAST database (default: inside OUT)")
    r.add_argument("--keep-db", action="store_true", help="keep the BLAST database after the searches")
    r.add_argument("--resume", action="store_true", help="skip assemblies already scanned in OUT (same taxonomy only)")
    r.add_argument("--no-window", action="store_true",
                   help="skip the proximal-window reading and name attribution (window_names.tsv and the window columns "
                        "of placed_ends.tsv); every other output is unchanged")
    r.add_argument("--window-reference", metavar="DIR",
                   help="folder with the frozen window tables (lemmers2010_fig4_transcribed.tsv, window_patterns_census.tsv); "
                        "default: $D4Z4CALL_WINDOW_REFERENCE, then <reference>/window")
    r.add_argument("--skip-coding", action="store_true", help="do not run the ORF/PAS coding screen")
    r.set_defaults(func=cmd_run)
    k = sub.add_parser("coding", help="ORF/PAS coding screen from existing BLAST outputs",
                       description="ORF/PAS coding screen of one or more assemblies from existing blastn outputs of the "
                                   "D4Z4refLast, dux4 and plam queries (copies are re-extracted from them; the FASTA is "
                                   "read once for the sequence windows).")
    k.add_argument("-i", "--input", required=True, metavar="FASTA|TSV", help="one assembly or a .tsv/.txt list: fasta<TAB>label per line")
    k.add_argument("-l", "--label", help="label of a single assembly (default: file name up to the first '.')")
    k.add_argument("-o", "--out", required=True, metavar="DIR", help="output directory")
    k.add_argument("--blast-dir", required=True, metavar="DIR", help="directory of the blastn outputs")
    k.add_argument("--blast-name", default="{query}.{label}.blast.tsv",
                   help="file name template inside --blast-dir (default '{query}.{label}.blast.tsv', the workflow layout; "
                        "for a d4z4call run use --blast-dir RUN/assemblies/LABEL --blast-name '{query}.blast.tsv')")
    k.add_argument("-t", "--threads", type=int, default=1, help="blastp threads per assembly (default 1)")
    k.add_argument("-j", "--jobs", type=int, default=1, help="assemblies screened in parallel (default 1)")
    k.add_argument("--reference", metavar="DIR", help="reference bundle (default: bundled, or $D4Z4CALL_REFERENCE)")
    k.add_argument("--tmp", metavar="DIR", help="scratch directory for the protein BLAST database (default: inside OUT)")
    k.add_argument("--resume", action="store_true", help="skip assemblies already screened in OUT")
    k.set_defaults(func=cmd_coding)
    s = sub.add_parser("version", help="print the version and the reference bundle in use")
    s.set_defaults(func=lambda a: print(json.dumps(dict(d4z4call=__version__, reference=pipeline.default_bundle()), indent=1)))
    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
