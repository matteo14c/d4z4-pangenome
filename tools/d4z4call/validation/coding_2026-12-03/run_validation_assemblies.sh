#!/bin/bash
# d4z4call 0.3.0 `run` from FASTA on the validation haplotypes (../assemblies.tsv, 10; ../assemblies_4_further.tsv, 4):
# per-assembly scans (5 in parallel x 8 threads), combined solve per set, tests/validate_run.py (122 checks),
# tests/validate_coding.py --per-label-only, and md5 of every 0.2.0 output against runs_020_v3.
# Usage (inside a Slurm job, 40 CPUs / 48 GB): CODE=<package root> OUT=<dir> bash run_validation_assemblies.sh
set -eo pipefail
: "${CODE:?package root}" "${OUT:?output directory}"
R=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02
export PATH=/home/mchiara/frg2/envs/d4z4call/bin:$PATH
export PYTHONPATH=$CODE PYTHONDONTWRITEBYTECODE=1
export D4Z4CALL_REFERENCE=${D4Z4CALL_REFERENCE:-$R/reference}
W=$CODE/validation; V=$OUT/validation_runs; mkdir -p $V
TMPD=${TMPDIR:-/tmp}/d4z4call_val_$$; mkdir -p $TMPD
cat $W/assemblies.tsv $W/assemblies_4_further.tsv > $TMPD/all.tsv
one() { /usr/bin/time -v -o $V/$2.time python3 -m d4z4call run -i $1 -l $2 -o $V/$2 -t 8 --tmp $TMPD > $V/$2.log 2>&1; echo "$2 done $(date +%T)"; }
export -f one; export V TMPD
awk -F'\t' '{print $1" "$2}' $TMPD/all.tsv | xargs -P 5 -n 2 bash -c 'one "$0" "$1"'
for set in 10:assemblies.tsv 4:assemblies_4_further.tsv; do
  n=${set%%:*}; f=$W/${set#*:}; C=$V/combined_$n; mkdir -p $C/assemblies
  while IFS=$'\t' read -r fa lab; do ln -sfn $V/$lab/assemblies/$lab $C/assemblies/$lab; done < $f
  python3 -m d4z4call run -i $f -o $C -t 8 --resume > $C/combined.log 2>&1
  python3 $CODE/tests/validate_run.py $C $OUT/validation_report_run_${n}haplotypes.tsv > $OUT/validation_stdout_run_${n}haplotypes.txt 2>&1 || true
  python3 $CODE/tests/validate_coding.py $C $OUT/validation_report_coding_${n}haplotypes.tsv --per-label-only > $OUT/validation_stdout_coding_${n}haplotypes.txt 2>&1 || true
done
O=$R/validation/runs_020_v3
: > $OUT/md5_vs_020.tsv
cmp_md5() { a=$(md5sum < $1 | cut -d' ' -f1); b=$(md5sum < $2 | cut -d' ' -f1); echo -e "$3\t$4\t$([ $a = $b ] && echo identical || echo DIFFERENT)" >> $OUT/md5_vs_020.tsv; }
for lab in $(cut -f2 $W/assemblies.tsv); do
  for f in copies.tsv arrays.tsv array_membership.tsv upstream_probe_loci.tsv contig_lengths.tsv; do
    cmp_md5 $V/$lab/assemblies/$lab/$f $O/$lab/assemblies/$lab/$f $lab $f; done
done
for f in arrays.tsv placed_ends.tsv solve/all_terminal_arrays.tsv solve/alleles_by_contig.tsv solve/terminal_contigs_telomere_models.tsv \
         solve/array_unit_layers.tsv solve/copies_all.tsv solve/copies_pas.tsv solve/upstream_probe_loci.tsv; do
  cmp_md5 $V/combined_10/$f $O/combined/$f combined $f; done
for f in $(cd $O/combined/solve/solve_out && ls); do cmp_md5 $V/combined_10/solve/solve_out/$f $O/combined/solve/solve_out/$f combined solve_out/$f; done
cut -f3 $OUT/md5_vs_020.tsv | sort | uniq -c
(printf "label\tstage\tseconds\n"; for lab in $(cut -f2 $TMPD/all.tsv); do tail -n +2 $V/$lab/timings.tsv; done) > $OUT/timings_validation_assemblies.tsv
for lab in $(cut -f2 $TMPD/all.tsv); do echo -e "$lab\t$(grep 'Maximum resident' $V/$lab.time | awk '{print $NF}')"; done > $OUT/peak_rss_kb_validation.tsv
rm -rf $TMPD
