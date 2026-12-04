# Changes after version 0.2.0 (2026-12-02)

## 0.3.0: taxonomy v2 removed, 2026-12-04

- Taxonomy v2 (an earlier, unpublished cut of the dendrogram) is removed. `--taxonomy` accepts `v3`
  only; `tools/build_reference.py` builds the v3 lineage model only; `tests/validate_run.py` validates
  v3 runs only; `tests/test_terminal_v3.py` drives the solve with the tool's v3 calls only.
- Removed: `tests/test_classify_catalogue.py` (v2 calls), `tests/test_terminal_from_catalogue.py`
  (phase-0 v2 calls), `tests/rederive_offline.py` (0.1.0 v2 + v3 layout), `tools/patch_taxonomy_v3.py`
  (0.1.0 -> 0.2.0 refactor), the v2 validation reports, `v2_v3_diff/`, `v3_test/copies_L01_v2_vs_v3.tsv`,
  and the v2 step of `validation/run_validation_v020.sh`.
- Reference bundle `d4z4call_reference_0.3.0.tar.gz`: the 0.2.0 bundle without `lineage_v2/`; its
  `MANIFEST.tsv` (117 entries, `project:` source paths, md5 1f7e8c3816dc6f5e13a6e54ef010db0f) is the
  copy in git.
- Tested with the new bundle installed next to the package (`validation/v3only_030/`): unit tests;
  32,425 / 32,425 classifier profile calls; 242,963 / 242,963 catalogue calls; solve rebuilt from the
  catalogue with every input and output identical to the published reconstruction; window census
  reports identical to the committed ones; ten haplotypes from FASTA 122 / 122, and 418 / 418 output
  files identical to the previous run; coding screen on the census 21,019,643 / 21,019,643 values
  identical, 2,321 of 2,322 files identical to the previous census run (the other is `T2T/orfs.tsv`,
  changed by the T2T label fix).

## 0.3.0, T2T label, 2026-12-03

- `pipeline.split_label`: a label without `_` (the reference, `T2T`) is used whole as sample and
  haplotype (`T2T` / `T2T`, as in the published catalogue) instead of `T2T` / `hap`. This removes the
  only difference of the census validation (the `haplotype` field of the 433 T2T-CHM13 ORF rows).
  Rerun of the T2T-CHM13 coding screen: 83 / 83 checks identical (`validation/t2t_label_fix/`).
  Haplotype labels with `_` are unaffected.

## 0.3.0 (merged), 2026-12-03

- The window part and the coding screen are merged. Conflicts in `cli.py`,
  `pipeline.py` and the documentation were resolved by keeping both sides; MANUAL window section
  renumbered 4.6. A default `run` now performs stage 3b (coding screen) and stage 4b (window markers)
  per assembly and stage 8 (window names) per run; `--skip-coding` and `--no-window` turn them off.
- Validation of the merged code on the ten haplotypes from FASTA: published tables 122 / 122; window
  and coding outputs byte-identical to the runs of the two parts (64 / 64 files); 0.2.0 outputs 65 / 65
  identical. Records in `validation/merged_030/`, summary in `validation/VALIDATION.md`.

## 0.3.0 (window part), 2026-12-03

- New module `d4z4call/window.py`: proximal-window reading and name attribution of every placed end.
  Port of the as-run final implementation `_stage_/labels_rebuild_2026-11-03b/labels_rebuild_impl1_2026-11-03b.py`
  (rule change of 2026-11-03b included: a D4F104S1 not fully observed no longer blocks the name; the letter
  still needs all 15 positions), of the Data S14 classes of
  `_stage_/prefinal_2026-11-03/labels/build_label_tables_2026-11-03.py`, and of the end model / composition of
  `workflow/scripts/allele_reconstruction/build_solved_tables.py` + `build_complete_allele_table.py`.
  Every rule, threshold and tie-break is the original one.
- Pipeline: new per-assembly stage 4b writes `assemblies/<label>/window_markers.tsv` (SSLP product, 8-nt
  insertion, size, elements, D4F104S1 per upstream-probe locus; NUCmer against the Lemmers 2010 probe with
  the delta kept) and `assemblies/<label>/copies.fa.gz` (copy sequences, read by the in-silico BlnI / XapI
  structure reading); new run stage 8 writes `window_names.tsv` and appends 12 columns to
  `placed_ends.tsv` (`window.PLACED_COLS`). `--no-window` skips both; `--window-reference DIR` names the
  window tables. On `--resume`, an assembly scanned by 0.2.0 gets its window inputs from its FASTA.
- Every 0.2.0 output is unchanged (65 / 65 files or tables identical on the ten validation haplotypes,
  `placed_ends.tsv` compared as text without the new columns; `validation/default_outputs_unchanged.tsv`).
- Two frozen tables are needed, outside the 0.2.0 bundle (which is not modified): the Lemmers 2010 Fig. 4
  transcription and the census pattern table (P01-P28), in a `window/` folder
  (`_stage_/d4z4call_window_reference_2026-12-03/window/`, `MANIFEST_window.tsv` with source and md5).
- Tests: `tests/test_window_rules.py` (synthetic windows: primer rule, 8-nt insertion, product checks,
  D4F104S1 observed / deleted, structure classes, 11-03b rule), `tests/window_census.py` and
  `tests/test_window_census.py` (whole census from the published inputs, no BLAST / NUCmer),
  `tests/window_compare_run.py` (a run against the census tables), `validation/compare_default_outputs.py`,
  `validation/run_validation_window_030.sh`. Results in `validation/VALIDATION.md` (section 0.3.0).
- Version 0.3.0-prototype (`__init__.py`, `pyproject.toml`).

## 0.3.0 (2026-12-03) — ORF / PAS coding screen

- New module `d4z4call/coding.py`: the DUX4 ORF / PAS coding screen of the paper, ported from
  `10_profile_dux4_orfs.py` (projected ORF per copy, script 10's own best-DUX4-hit rule), the blastp
  step of `run_human_phase0_orf_pas_array.sbatch` (DUX4-FL / DUX4-s, `-max_target_seqs 2`; the protein
  FASTA is shipped as `d4z4call/data/dux4_protein.fa`, md5 03672713f5c60f60483f84c8c2aa46c6, a copy of
  `workflow/results/elements/dux4_protein.fa`), `18_scan_contig_downstream_polya.py` (PAS hexamers in
  the 1 kb after the end of the best DUX4 CDS alignment, as run), `116_build_raw_orf_pas_evidence.py`,
  `124_summarize_human_orf_pas_candidates.py`, and the funnel predicates of `k7_hd_frame/k7_build.py`
  (two query-disjoint homeodomains, C-terminal intervals 327-424 and 405-424) and
  `k7_hd_frame/k7_regen.py` (project PAS tiers, pLAM position 750-780, ORF >= 403 aa). Source md5s:
  10 bc4bf91e, 18 9b99ba41, 116 4ac8f949, 124 f8fcfb44 (identical in `d4z4/` and `d4z4_private/`),
  array job 77446fe5; k7_build 17ec635c (repository; the `d4z4_private` copy f6cb033b differs only in
  the path of the homogeneity table, which the funnel does not use), k7_regen 8f1ff878.
- `d4z4call run` runs the screen per assembly (stage 3b; its windows are read in the same FASTA pass
  as stage 3) and writes `coding.tsv` and `coding_funnel.tsv`; per assembly `orfs.tsv`,
  `orf_contexts.fa`, `orf_proteins.fa`, `orf_vs_dux4.tsv`, `coding.tsv`. `--skip-coding` turns it off.
  No existing output changes (64 / 64 files byte-identical to 0.2.0 on the ten validation haplotypes;
  122 / 122 checks on ten and on four further haplotypes). `blastp` is now required on PATH (unless
  `--skip-coding`); `run.json` records its version.
- New subcommand `d4z4call coding`: the screen alone, from existing blastn outputs (D4Z4refLast,
  dux4, plam) and the FASTA, several assemblies in parallel (`-j`).
- Validation on the whole census (`validation/coding_2026-12-03/`): funnel 242,963 -> 42,450 ->
  2,033 -> 978 -> 235 -> 234 (233 HPRC + 1 T2T-CHM13), HPRC-only 242,440 / 42,351 / 2,029, offsets
  766 x230, 753 x3, 989 x1, all exact; every per-copy column of the published ORF, blastp, PAS,
  evidence and K7 tables identical except the `haplotype` field of the T2T-CHM13 ORF rows (`hap`
  from the label vs `T2T` from the sample sheet).
- New tests: `tests/test_coding.py` (unit, synthetic), `tests/validate_coding.py` (census comparison).
- The PAS window is anchored at the alignment end, as in the published analysis; no other anchor is
  implemented.

## 2026-12-03

- The paper's allele reconstruction was rebuilt on taxonomy v3 calls. With the default taxonomy (v3)
  the tool now reproduces the published tables on all 122 checks.
  README, MANUAL, METHODS and validation/VALIDATION.md updated; the CLI help and the docstring of
  `terminal.py` updated accordingly. No change to the code that computes any output.
- New `tests/test_classify_catalogue_v3.py`: the v3 calls of all 242,963 catalogue copies equal the
  project's v3 classification (`phase0_taxonomy_v3_2026-10-27/human_phase0_classification.tsv`).
- Validation repeated from FASTA on ten haplotypes (byte-identical outputs) and extended to four
  further haplotypes; reports `validation/validation_report_2026-12-03_*.tsv`.
- Not in the git repository: `reference/` (in the Zenodo archive) and the validation run
  directories (108 MB).
