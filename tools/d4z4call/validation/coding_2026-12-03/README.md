# Coding-screen validation, 2026-12-03 (d4z4call 0.3.0, commit bc9e44b)

Summary and numbers: `../VALIDATION.md`, section 0.3.0. Outputs (not in git):
`/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_orf_2026-12-03/r2/` (run 2, from `git archive bc9e44b`
in `../code_bc9e44b`); run 1 in the parent folder.

| file | content |
|---|---|
| run_census.sh, run_validation_assemblies.sh | the two Slurm job bodies, as run (`CODE`, `OUT` set by the job) |
| validation_report_coding_census.tsv, validation_stdout_coding_census.txt | tests/validate_coding.py on the census |
| census_coding_funnel.tsv, census_timings.tsv, census_time.txt | funnel per scope / label, per-assembly timings, wall time and peak memory |
| validation_report_run_{10,4}haplotypes.tsv | tests/validate_run.py (122 checks) on the end-to-end runs |
| validation_report_coding_{10,4}haplotypes.tsv | tests/validate_coding.py --per-label-only on the end-to-end runs |
| md5_vs_020.tsv | 64 outputs of the end-to-end run against the 0.2.0 run (runs_020_v3) |
| timings_validation_assemblies.tsv, peak_rss_kb_validation.tsv | per-stage timings and peak memory, end-to-end runs |
