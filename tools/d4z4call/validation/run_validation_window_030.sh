#!/bin/bash
# d4z4call 0.3.0 (window reading and names) validation. Run inside a Slurm job (16 CPUs) from an empty workdir:
#   bash <worktree>/tools/d4z4call/validation/run_validation_window_030.sh <code dir> <scratch dir>
# 1. unit tests of the window rules (synthetic windows);
# 2. census without BLAST/NUCmer: tests/window_census.py, states 2026-11-03 and current;
# 3. the ten validation assemblies end to end from FASTA (taxonomy v3, two streams of five at 8 threads, then
#    one combined solve), tests/validate_run.py (published tables), window outputs against the census tables
#    (tests/window_compare_run.py), 0.2.0 outputs unchanged (validation/compare_default_outputs.py against the
#    staged 0.2.0 run);
# 4. the resume path: the staged 0.2.0 scans (no window inputs) resumed with 0.3.0, window inputs re-read
#    from FASTA; window_names.tsv must equal that of step 3.
# Reports are written to the current directory; run directories to <scratch dir>.
set -eo pipefail
CODE=$1; V=$2
[ -n "$CODE" ] && [ -n "$V" ] || { echo "usage: $0 <code dir> <scratch dir>"; exit 2; }
[ -e "$V" ] && { echo "$V exists: refusing to overwrite"; exit 3; }
mkdir -p "$V"
OUTD=$PWD
S020=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02/validation/runs_020_v3
export PATH=/home/mchiara/frg2/envs/d4z4call/bin:$PATH
export PYTHONPATH=$CODE PYTHONDONTWRITEBYTECODE=1
export D4Z4CALL_REFERENCE=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02/reference
export D4Z4CALL_WINDOW_REFERENCE=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_window_reference_2026-12-03/window
TMPD=${TMPDIR:-/tmp}/d4z4call_w_$$; mkdir -p $TMPD
python3 -c "import sys, pandas; print('python', sys.version.split()[0], 'pandas', pandas.__version__)"
python3 -m d4z4call version; blastn -version | head -1; nucmer -V 2>&1 | tail -1
A=$CODE/validation/assemblies.tsv

# 1
python3 $CODE/tests/test_window_rules.py 2>&1 | tee $OUTD/test_window_rules.txt
# 2
python3 $CODE/tests/window_census.py --state 2026-11-03 --out $OUTD/window_census_2026-11-03.tsv 2>&1 | tee $OUTD/window_census_2026-11-03.txt || true
python3 $CODE/tests/window_census.py --state current --out $OUTD/window_census_current.tsv \
    --write-port $OUTD/census_port_current.tsv --write-markers $OUTD/census_markers.tsv 2>&1 | tee $OUTD/window_census_current.txt || true
# 3
O=$V/runs_030_v3; mkdir -p $O
head -5 $A > $TMPD/a.tsv; tail -n +6 $A > $TMPD/b.tsv
stream() {
  while IFS=$'\t' read -r fa lab; do
    [ -z "$fa" ] && continue
    python3 -m d4z4call run -i "$fa" -l "$lab" -o "$O/$lab" -t 8 --tmp "$TMPD" > "$O/$lab.log" 2>&1
    echo "$lab finished $(date +%T)"
  done < "$1"
}
stream $TMPD/a.tsv & pa=$!
stream $TMPD/b.tsv & pb=$!
wait $pa; wait $pb
C=$O/combined; mkdir -p $C/assemblies
while IFS=$'\t' read -r fa lab; do ln -sfn "$O/$lab/assemblies/$lab" "$C/assemblies/$lab"; done < $A
python3 -m d4z4call run -i $A -o $C -t 8 --resume > $C/combined.log 2>&1
cp $C/window_names.tsv $OUTD/window_names_runs_030.tsv; cp $C/placed_ends.tsv $OUTD/placed_ends_runs_030.tsv
cat $O/*/timings.tsv $C/timings.tsv > $OUTD/timings_runs_030.tsv
python3 $CODE/tests/validate_run.py $C $OUTD/validation_report_030_v3.tsv > $OUTD/validation_stdout_030_v3.txt 2>&1 || true
python3 $CODE/tests/window_compare_run.py $C $OUTD/window_run_report.tsv $OUTD/census_port_current.tsv 2>&1 | tee $OUTD/window_run_report.txt || true
python3 $CODE/validation/compare_default_outputs.py $C $S020/combined $OUTD/default_outputs_unchanged.tsv 2>&1 | tee $OUTD/default_outputs_unchanged.txt || true
# 4
R=$V/resume_020; mkdir -p $R/assemblies
while IFS=$'\t' read -r fa lab; do
  mkdir -p $R/assemblies/$lab
  (cd $S020/$lab/assemblies/$lab && cp copies.tsv upstream_probe_loci.tsv arrays.tsv array_membership.tsv contig_lengths.tsv contig_ends.json.gz $R/assemblies/$lab/)
done < $A
python3 -m d4z4call run -i $A -o $R -t 8 --resume > $R/resume.log 2>&1
{ cmp $R/window_names.tsv $C/window_names.tsv && echo "window_names.tsv identical (resume path vs full run)"
  for l in $(cut -f2 $A); do cmp $R/assemblies/$l/window_markers.tsv $C/assemblies/$l/window_markers.tsv && echo "$l window_markers identical"; done
} 2>&1 | tee $OUTD/resume_path_check.txt || true
rm -rf $TMPD
ls -lh $OUTD
