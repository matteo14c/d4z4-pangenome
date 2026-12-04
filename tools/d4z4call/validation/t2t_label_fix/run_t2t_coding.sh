#!/bin/bash
# d4z4call coding screen on T2T-CHM13 only, from the published blastn outputs, with the split_label fix
# (label without '_' -> sample_id = haplotype = label); then tests/validate_coding.py restricted to T2T.
set -eo pipefail
D=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_t2t_label_fix_2026-12-03
export PATH=/home/mchiara/frg2/envs/d4z4call/bin:$PATH
export PYTHONPATH=$D/code PYTHONDONTWRITEBYTECODE=1
export D4Z4CALL_REFERENCE=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02/reference
rm -rf $D/out
python3 -m d4z4call coding -i $D/t2t.tsv -o $D/out --blast-dir /home/mchiara/frg2/d4z4/workflow/results/blast -t 4 -j 1 --tmp ${TMPDIR:-/tmp} > $D/coding.log 2>&1
python3 $D/code/tests/validate_coding.py $D/out $D/validation_report_coding_T2T.tsv --per-label-only > $D/validation_stdout_T2T.txt 2>&1 || true
python3 $D/code/tests/test_coding.py > $D/test_coding.txt 2>&1 || true
tail -5 $D/validation_stdout_T2T.txt; tail -3 $D/test_coding.txt
