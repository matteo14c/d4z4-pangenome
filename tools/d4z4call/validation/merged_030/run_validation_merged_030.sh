#!/bin/bash
# d4z4call 0.3.0 merged (window reading + coding screen), commit 179df6e.
# Ten validation haplotypes from FASTA with both new stages on (default), then:
#  (1) tests/validate_run.py against the published tables (expect 122/122);
#  (2) window outputs vs the window-part run (runs_030_v3, commit e11e71f): window_names.tsv and every
#      assemblies/<label>/window_markers.tsv byte-identical;
#  (3) coding outputs vs the coding-part run (validation_runs, commit bc9e44b): every per-assembly
#      coding.tsv, orfs.tsv, orf_contexts.fa, orf_proteins.fa, orf_vs_dux4.tsv byte-identical, and the
#      run-level coding.tsv / coding_funnel.tsv restricted to the ten labels;
#  (4) the 0.2.0 outputs unchanged (validation/compare_default_outputs.py vs runs_020_v3);
#  (5) placed_ends.tsv equal to the window-part run's file (same columns: 0.2.0 + window).
#      Compared with runs_030_v3/combined_fix/ (window-part run re-solved after its placed_ends text
#      round-trip fix); runs_030_v3/combined/ holds the pre-fix file. The first pass compared with
#      the pre-fix file and reported DIFFERS: branch_equivalence_first_pass.tsv.
set -eo pipefail
S=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_030_merge_2026-12-03
CODE=$S/code_179df6e/tools/d4z4call
WIN=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_window_validation_2026-12-03/runs_030_v3
ORF=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_orf_2026-12-03/validation_runs
S020=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02/validation/runs_020_v3
[ -d $CODE ] || { mkdir -p $S/code_179df6e; git -C ~/wt_merge archive 179df6e | tar -x -C $S/code_179df6e; }
export PATH=/home/mchiara/frg2/envs/d4z4call/bin:$PATH
export PYTHONPATH=$CODE PYTHONDONTWRITEBYTECODE=1
export D4Z4CALL_REFERENCE=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02/reference
export D4Z4CALL_WINDOW_REFERENCE=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_window_reference_2026-12-03/window
O=$S/runs; [ -e $O ] && { echo "$O exists"; exit 3; }; mkdir -p $O
TMPD=${TMPDIR:-/tmp}/d4z4call_m_$$; mkdir -p $TMPD
python3 -m d4z4call version; blastn -version | head -1; blastp -version | head -1; nucmer -V 2>&1 | tail -1
A=$CODE/validation/assemblies.tsv
head -5 $A > $TMPD/a.tsv; tail -n +6 $A > $TMPD/b.tsv
stream() { while IFS=$'\t' read -r fa lab; do [ -z "$fa" ] && continue
  /usr/bin/time -v -o "$O/$lab.time" python3 -m d4z4call run -i "$fa" -l "$lab" -o "$O/$lab" -t 8 --tmp "$TMPD" > "$O/$lab.log" 2>&1
  echo "$lab finished $(date +%T)"; done < "$1"; }
stream $TMPD/a.tsv & pa=$!; stream $TMPD/b.tsv & pb=$!; wait $pa; wait $pb
C=$O/combined; mkdir -p $C/assemblies
while IFS=$'\t' read -r fa lab; do ln -sfn "$O/$lab/assemblies/$lab" "$C/assemblies/$lab"; done < $A
python3 -m d4z4call run -i $A -o $C -t 8 --resume > $C/combined.log 2>&1
cat $O/*/timings.tsv $C/timings.tsv > $S/timings_runs.tsv
for f in $O/*.time; do echo -e "$(basename $f .time)\t$(grep 'Maximum resident' $f | awk '{print $NF}')"; done > $S/peak_rss_kb.tsv
python3 $CODE/tests/validate_run.py $C $S/validation_report_merged_v3.tsv > $S/validation_stdout_merged_v3.txt 2>&1 || true
python3 $CODE/validation/compare_default_outputs.py $C $S020/combined $S/default_outputs_unchanged.tsv > $S/default_outputs_unchanged.txt 2>&1 || true
{
  printf "check\tfile\tresult\n"
  cmp -s $C/window_names.tsv $WIN/combined/window_names.tsv && r=identical || r=DIFFERS; printf "window\twindow_names.tsv\t$r\n"
  cmp -s $C/placed_ends.tsv $WIN/combined_fix/placed_ends.tsv && r=identical || r=DIFFERS; printf "window\tplaced_ends.tsv (vs window branch)\t$r\n"
  while IFS=$'\t' read -r fa lab; do
    cmp -s $O/$lab/assemblies/$lab/window_markers.tsv $WIN/$lab/assemblies/$lab/window_markers.tsv && r=identical || r=DIFFERS
    printf "window\t$lab/window_markers.tsv\t$r\n"
    for f in coding.tsv orfs.tsv orf_contexts.fa orf_proteins.fa orf_vs_dux4.tsv; do
      cmp -s $O/$lab/assemblies/$lab/$f $ORF/$lab/assemblies/$lab/$f && r=identical || r=DIFFERS
      printf "coding\t$lab/$f\t$r\n"
    done
  done < $A
} > $S/branch_equivalence.tsv
python3 - <<PY >> $S/branch_equivalence.tsv
import pandas as pd
labs=[l.split("\t")[1].strip() for l in open("$A") if l.strip()]
for f in ("coding.tsv","coding_funnel.tsv"):
    a=pd.read_csv("$C/"+f,sep="\t",dtype=str,keep_default_na=False); b=pd.read_csv("$ORF/combined_10/"+f,sep="\t",dtype=str,keep_default_na=False)
    print(f"coding\trun-level {f}\t{'identical' if a.equals(b) else 'DIFFERS'}")
PY
rm -rf $TMPD
grep -c identical $S/branch_equivalence.tsv; grep -c DIFFERS $S/branch_equivalence.tsv || true
echo done > done.txt
