#!/bin/bash
# d4z4call 0.2.0 validation on 10 HPRC haplotypes with a known solution.
# 1. taxonomy v3 (default): full scan, two streams of five assemblies at 8 threads, peak memory per
#    assembly from /usr/bin/time -v; then one combined solve over all ten.
# 2. tests/validate_run.py on the combined run.
set -eo pipefail
R=/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_2026-12-02
V=$R/validation
export PATH=/home/mchiara/frg2/envs/d4z4call/bin:$PATH
export PYTHONPATH=$R PYTHONDONTWRITEBYTECODE=1
TMPD=${TMPDIR:-/tmp}/d4z4call_$$; mkdir -p $TMPD
python3 -c "import sys, pandas, numpy; print('python', sys.version.split()[0], 'pandas', pandas.__version__, 'numpy', numpy.__version__)"
python3 -m d4z4call version
blastn -version | head -1; nucmer -V 2>&1 | tail -1
TIME=/usr/bin/time; [ -x $TIME ] || TIME=""
head -5 $V/assemblies.tsv > $TMPD/a.tsv; tail -n +6 $V/assemblies.tsv > $TMPD/b.tsv

stream() {   # $1 list, $2 out root, $3 taxonomy
  while IFS=$'\t' read -r fa lab; do
    [ -z "$fa" ] && continue
    if [ -n "$TIME" ]; then
      $TIME -v -o "$2/$lab.time" python3 -m d4z4call run -i "$fa" -l "$lab" -o "$2/$lab" -t 8 --tmp "$TMPD" --taxonomy "$3" > "$2/$lab.log" 2>&1
    else
      python3 -m d4z4call run -i "$fa" -l "$lab" -o "$2/$lab" -t 8 --tmp "$TMPD" --taxonomy "$3" > "$2/$lab.log" 2>&1
    fi
    echo "$3 $lab finished $(date +%T)"
  done < "$1"
}
combine() {  # $1 out root, $2 taxonomy
  C=$1/combined; mkdir -p $C/assemblies; : > $TMPD/t_$2.tsv
  while IFS=$'\t' read -r fa lab; do
    ln -sfn "$1/$lab/assemblies/$lab" "$C/assemblies/$lab"; tail -n +2 "$1/$lab/timings.tsv" >> $TMPD/t_$2.tsv
    [ -f "$1/$lab.time" ] && echo -e "$lab\t$(grep 'Maximum resident' $1/$lab.time | awk '{print $NF}')" >> $1/peak_rss_kb.tsv
  done < $V/assemblies.tsv
  python3 -m d4z4call run -i $V/assemblies.tsv -o $C -t 8 --taxonomy $2 --resume > $C/combined.log 2>&1
  (printf "label\tstage\tseconds\n"; cat $TMPD/t_$2.tsv; tail -n +2 $C/timings.tsv) > $1/timings_all.tsv
}

# 1. v3
O3=$V/runs_020_v3; rm -rf $O3; mkdir -p $O3
stream $TMPD/a.tsv $O3 v3 & pa=$!
stream $TMPD/b.tsv $O3 v3 & pb=$!
wait $pa; wait $pb
combine $O3 v3

# 2. comparison with the published tables
python3 $R/tests/validate_run.py $O3/combined $V/validation_report_020_v3.tsv > $V/validation_stdout_020_v3.txt 2>&1 || true
rm -rf $TMPD
ls -lh $O3/combined/placed_ends.tsv
echo done > done.txt
