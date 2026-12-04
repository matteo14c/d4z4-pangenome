#!/bin/bash
# d4z4call 0.3.0 coding screen on the whole census (463 HPRC haplotypes + T2T-CHM13) from the published
# blastn outputs (workflow/results/blast) and the assembly FASTAs, then tests/validate_coding.py.
# Usage (inside a Slurm job, 48 CPUs / 160 GB): CODE=<package root> OUT=<dir> bash run_census.sh
set -eo pipefail
: "${CODE:?package root (git archive of the commit)}" "${OUT:?output directory}"
export PATH=/home/mchiara/frg2/envs/d4z4call/bin:$PATH
export PYTHONPATH=$CODE PYTHONDONTWRITEBYTECODE=1
export D4Z4CALL_REFERENCE=${D4Z4CALL_REFERENCE:-/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02/reference}
mkdir -p $OUT
awk -F'\t' 'NR>1{print $3"\t"$5}' /home/mchiara/frg2/d4z4/workflow/config/hprc_samples.tsv > $OUT/census_assemblies.tsv
python3 -c "import sys, pandas; print('python', sys.version.split()[0], 'pandas', pandas.__version__)"; blastp -version | head -1
/usr/bin/time -v python3 -m d4z4call coding -i $OUT/census_assemblies.tsv -o $OUT/census \
   --blast-dir /home/mchiara/frg2/d4z4/workflow/results/blast -t 1 -j ${JOBS:-44} --tmp ${TMPDIR:-/tmp} > $OUT/census.log 2> $OUT/census.time
python3 $CODE/tests/validate_coding.py $OUT/census $OUT/validation_report_coding_census.tsv > $OUT/validation_stdout_coding_census.txt 2>&1 || true
tail -3 $OUT/validation_stdout_coding_census.txt
