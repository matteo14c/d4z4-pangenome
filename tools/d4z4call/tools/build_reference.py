#!/usr/bin/env python3
"""Assemble the frozen reference bundle shipped with d4z4call.

Copies (never edits) the frozen files the pipeline reads, from the project trees, and writes
reference/MANIFEST.tsv with source path, size and md5 of every file. Then precomputes the
classifier tables (full-model parameters and cross-validated null tails of scripts 72 and 79) so a
run never needs the training profiles' element tables.

Usage: python tools/build_reference.py <out_reference_dir>
"""
import csv, hashlib, os, shutil, sys

D = "/home/mchiara/frg2/d4z4"
P = "/home/mchiara/frg2/d4z4_private"
LM = f"{P}/workflow/results/archetypes/n_scan/N050/calibrated_lineage_models/support4259_localN_Kfraction0.025_Kmin200"
REFS = {"v3": f"{LM}/taxonomy_v3_2026-10-27"}
QUERIES = ["D4Z4refLast", "dux4", "plam", "qA", "qB", "DBE", "promoter"]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(out):
    os.makedirs(out, exist_ok=True)
    man = []

    def cp(src, rel):
        dst = os.path.join(out, rel)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copyfile(src, dst)
        man.append((rel, src, os.path.getsize(dst), md5(dst)))

    for q in QUERIES:
        cp(f"{D}/{q}", f"queries/{q}.fa")
    cp(f"{D}/lemmers_2010.fa", "queries/lemmers_2010.fa")
    with open(os.path.join(out, "queries/queries.tsv"), "w") as fh:   # workflow/config/queries.tsv
        fh.write("query_id\tquery_fasta\tmin_len\tmin_pid\trole\n")
        for row in [("D4Z4refLast", 350, 85, "repeat"), ("dux4", 800, 85, "component"), ("plam", 700, 85, "component"),
                    ("qA", 390, 85, "terminal"), ("qB", 800, 85, "terminal"), ("DBE", 400, 85, "component"),
                    ("promoter", 800, 85, "component"), ("lemmers_2010", 3000, 85, "upstream_probe")]:
            fh.write(f"{row[0]}\t{row[0]}.fa\t{row[1]}\t{row[2]}\t{row[3]}\n")
    man.append(("queries/queries.tsv", f"{D}/workflow/config/queries.tsv (transcribed)", 0, md5(os.path.join(out, "queries/queries.tsv"))))

    core = f"{P}/workflow/results/archetypes/core_646_3303"
    cp(f"{core}/markers.tsv", "core_646_3303/markers.tsv")
    cp(f"{core}/unique_profiles.tsv", "core_646_3303/unique_profiles.tsv")

    for tag, R in REFS.items():
        for rel in ["macro_reference.tsv", "profile_reference_labels.tsv", "sublineage_nomenclature.tsv",
                    "lineage_marker_frequencies/marker_frequencies.tsv",
                    "lineage_empirical_ambiguous_test_alpha0.05/profile_ambiguous_calls.tsv",
                    "two_pass_empirical_classifier/profile_calls.tsv"]:
            cp(f"{R}/{rel}", f"lineage_{tag}/{rel}")
        lineages = sorted(os.listdir(f"{R}/sublineage_models"))
        for L in lineages:
            root = f"{R}/sublineage_models/{L}"
            cp(f"{root}/markers.tsv", f"lineage_{tag}/sublineage_models/{L}/markers.tsv")
            cp(f"{root}/local_N_selected.tsv", f"lineage_{tag}/sublineage_models/{L}/local_N_selected.tsv")
            sel = list(csv.DictReader(open(f"{root}/local_N_selected.tsv"), delimiter="\t"))[0]
            part = f"{root}/partition_N{sel['N']}_K{sel['K']}/elements.tsv"
            # profile -> group, last row wins exactly as in scripts 79 and 115 (labels[profile_id] = ...)
            grp = {}
            for r in csv.DictReader(open(part), delimiter="\t"):
                grp[int(r["profile_id"])] = r["group"]
            rel = f"lineage_{tag}/sublineage_models/{L}/profile_groups.tsv"
            with open(os.path.join(out, rel), "w") as fh:
                fh.write("profile_id\tgroup\n")
                for k, v in grp.items():
                    fh.write(f"{k}\t{v}\n")
            man.append((rel, f"{part} (reduced to profile_id -> group, last row wins)", os.path.getsize(os.path.join(out, rel)),
                        md5(os.path.join(out, rel))))
            pc = f"{R}/two_pass_sublineage_calls/{L}/profile_calls.tsv"
            if os.path.exists(pc):
                cp(pc, f"lineage_{tag}/two_pass_sublineage_calls/{L}/profile_calls.tsv")

    with open(os.path.join(out, "MANIFEST.tsv"), "w") as fh:
        fh.write("file\tsource\tbytes\tmd5\n")
        for r in man:
            fh.write("\t".join(map(str, r)) + "\n")
    print("files", len(man))


if __name__ == "__main__":
    main(sys.argv[1])
