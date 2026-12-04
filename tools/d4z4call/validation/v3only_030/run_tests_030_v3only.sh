#SBATCH --partition=rio
#SBATCH --cpus-per-task=40
#SBATCH --mem=120G
#SBATCH --time=180
# d4z4call 0.3.0 with taxonomy v2 removed, tested with the 0.3.0 reference bundle (lineage_v2 deleted).
# The package is installed as a user would: code snapshot + d4z4call_reference_0.3.0.tar.gz unpacked next
# to it (the git copy of reference/window stays). No D4Z4CALL_* variables are set.
#  A. unit and census tests without assemblies
#  B. window census (state 2026-11-03 and current)
#  C. ten validation haplotypes from FASTA: validate_run.py, then every output byte-compared with the
#     previous merged run (_stage_/d4z4call_030_merge_2026-12-03/runs; .gz compared after decompression;
#     timings, logs and run.json excluded)
#  D. coding screen on the whole census from the published blastn outputs: validate_coding.py, and every
#     per-assembly coding file byte-compared with the previous census run (_stage_/d4z4call_orf_2026-12-03/r2)
set -eo pipefail
S=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_reference_0.3.0
PKG=$S/pkg
export PATH=/home/mchiara/frg2/envs/d4z4call/bin:$PATH
export PYTHONPATH=$PKG PYTHONDONTWRITEBYTECODE=1
unset D4Z4CALL_REFERENCE D4Z4CALL_WINDOW_REFERENCE
T=$S/tests_out; rm -rf $T; mkdir -p $T
cd $PKG
python3 -m d4z4call version | tee $T/version.txt
python3 -c "from d4z4call import pipeline; print('bundle', pipeline.default_bundle())" | tee -a $T/version.txt
python3 -m d4z4call run -h | grep -A2 -- "--taxonomy" | tee -a $T/version.txt

# A
python3 tests/test_window_rules.py > $T/A_test_window_rules.txt 2>&1 && echo "A window rules ok" || echo "A window rules FAILED"
python3 tests/test_coding.py > $T/A_test_coding.txt 2>&1 && echo "A coding ok" || echo "A coding FAILED"
python3 tests/test_classifier_tables.py reference v3 > $T/A_test_classifier_tables.txt 2>&1 || true
tail -2 $T/A_test_classifier_tables.txt
python3 tests/test_classify_catalogue_v3.py reference > $T/A_test_classify_catalogue_v3.txt 2>&1 || true
tail -3 $T/A_test_classify_catalogue_v3.txt
python3 tests/test_terminal_v3.py $T/v3_test reference > $T/A_test_terminal_v3.txt 2>&1 || true
cat $T/A_test_terminal_v3.txt

# B
python3 tests/window_census.py --state 2026-11-03 --out $T/B_window_census_2026-11-03.tsv > $T/B_window_census_2026-11-03.txt 2>&1 && echo "B census 11-03 all identical" || echo "B census 11-03 differences"
python3 tests/window_census.py --state current --out $T/B_window_census_current.tsv > $T/B_window_census_current.txt 2>&1 && echo "B census current all identical" || echo "B census current differences (expected: 2 ends)"
for f in 2026-11-03 current; do cmp -s $T/B_window_census_$f.tsv $PKG/validation/window_census_$f.tsv && echo "B report $f identical to the committed one" || echo "B report $f DIFFERS from the committed one"; done

# C
O=$T/runs; mkdir -p $O; TMPD=${TMPDIR:-/tmp}/d4z4call_t_$$; mkdir -p $TMPD
A=$PKG/validation/assemblies.tsv
head -5 $A > $TMPD/a.tsv; tail -n +6 $A > $TMPD/b.tsv
stream() { while IFS=$'\t' read -r fa lab; do [ -z "$fa" ] && continue
  /usr/bin/time -v -o "$O/$lab.time" python3 -m d4z4call run -i "$fa" -l "$lab" -o "$O/$lab" -t 8 --tmp "$TMPD" > "$O/$lab.log" 2>&1
  echo "$lab finished $(date +%T)"; done < "$1"; }
stream $TMPD/a.tsv & pa=$!; stream $TMPD/b.tsv & pb=$!; wait $pa; wait $pb
C=$O/combined; mkdir -p $C/assemblies
while IFS=$'\t' read -r fa lab; do ln -sfn "$O/$lab/assemblies/$lab" "$C/assemblies/$lab"; done < $A
python3 -m d4z4call run -i $A -o $C -t 8 --resume > $C/combined.log 2>&1
cat $O/*/timings.tsv $C/timings.tsv > $T/C_timings_runs.tsv
for f in $O/*.time; do echo -e "$(basename $f .time)\t$(grep 'Maximum resident' $f | awk '{print $NF}')"; done > $T/C_peak_rss_kb.tsv
python3 tests/validate_run.py $C $T/C_validation_report.tsv > $T/C_validation_stdout.txt 2>&1 || true
tail -3 $T/C_validation_stdout.txt
PREV=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_030_merge_2026-12-03/runs
python3 - "$O" "$PREV" "$T/C_byte_comparison.tsv" <<'PY'
import os, sys, gzip, hashlib
new, old, out = sys.argv[1:]
skip = {"timings.tsv", "run.json", "tools.log", "combined.log"}
def digest(p):
    data = gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()
    return hashlib.md5(data).hexdigest()
rows = []
for root, dirs, files in os.walk(new, followlinks=False):
    for f in files:
        if f in skip or f.endswith((".log", ".time")): continue
        pn = os.path.join(root, f); rel = os.path.relpath(pn, new); po = os.path.join(old, rel)
        if not os.path.exists(po): rows.append((rel, "only in new")); continue
        rows.append((rel, "identical" if digest(pn) == digest(po) else "DIFFERS"))
with open(out, "w") as fh:
    fh.write("file\tresult\n"); [fh.write(f"{a}\t{b}\n") for a, b in sorted(rows)]
from collections import Counter; print("C byte comparison vs previous merged run:", dict(Counter(b for _, b in rows)))
PY
rm -rf $TMPD

# D
D=$T/census; mkdir -p $D
D4Z4CALL_REFERENCE=$PKG/reference CODE=$PKG OUT=$D JOBS=36 bash $PKG/validation/coding_2026-12-03/run_census.sh > $T/D_run_census.txt 2>&1 || true
tail -3 $T/D_run_census.txt
PREVC=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_orf_2026-12-03/r2/census
python3 - "$D/census" "$PREVC" "$T/D_byte_comparison.tsv" <<'PY'
import os, sys, hashlib
new, old, out = sys.argv[1:]
rows = []
for lab in sorted(os.listdir(os.path.join(new, "assemblies"))):
    for f in ("coding.tsv", "orfs.tsv", "orf_contexts.fa", "orf_proteins.fa", "orf_vs_dux4.tsv"):
        pn = os.path.join(new, "assemblies", lab, f); po = os.path.join(old, "assemblies", lab, f)
        r = "identical" if open(pn, "rb").read() == open(po, "rb").read() else "DIFFERS"
        rows.append((f"{lab}/{f}", r))
for f in ("coding.tsv", "coding_funnel.tsv"):
    rows.append((f, "identical" if open(os.path.join(new, f), "rb").read() == open(os.path.join(old, f), "rb").read() else "DIFFERS"))
with open(out, "w") as fh:
    fh.write("file\tresult\n"); [fh.write(f"{a}\t{b}\n") for a, b in rows]
from collections import Counter; print("D byte comparison vs previous census:", dict(Counter(b for _, b in rows)))
print("D differing:", [a for a, b in rows if b != "identical"][:20])
PY
cp $D/validation_report_coding_census.tsv $D/validation_stdout_coding_census.txt $T/ 2>/dev/null || true
tail -3 $T/validation_stdout_coding_census.txt || true
echo ALL_DONE
