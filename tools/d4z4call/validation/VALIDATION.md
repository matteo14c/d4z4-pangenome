# d4z4call validation

## 0.3.0 with taxonomy v2 removed (2026-12-04)

Code: the release tree with taxonomy v2 removed; reference bundle `d4z4call_reference_0.3.0.tar.gz`
(the 0.2.0 bundle without `lineage_v2/`; `MANIFEST.tsv` md5 1f7e8c3816dc6f5e13a6e54ef010db0f, 117
entries) unpacked next to the package as a user would; no `D4Z4CALL_*` variables set. Driver:
`validation/v3only_030/run_tests_030_v3only.sh` (Slurm, partition rio, 40 CPUs / 120 GB). Records in
`validation/v3only_030/`.

| check | result |
|---|---|
| unit tests: window rules, coding | 9 / 9 and 8 / 8 passed |
| classifier tables: new-profile scoring path vs frozen calls | 32,425 / 32,425 |
| catalogue classification vs the project's v3 classification | 242,963 / 242,963 (lineage, sub-lineage, basis, conditional assignments, unique call) |
| terminal layer + solve from the catalogue (`tests/test_terminal_v3.py`) | 1,183 terminal arrays, unit layers, contig and telomere tables, 920 solved ends: no field differs; five solver outputs byte-identical |
| window census, state 2026-11-03 and current | reports byte-identical to the committed `window_census_*.tsv` |
| ten haplotypes from FASTA, `tests/validate_run.py` | 122 / 122 |
| ten haplotypes: every output vs the previous merged run (`.gz` decompressed; timings, logs, `run.json` excluded) | 418 / 418 files identical |
| coding screen on the census, `tests/validate_coding.py` | 21,019,643 / 21,019,643 values identical; funnel 242,963 / 42,450 / 2,033 / 978 / 235 / 234 |
| census coding files vs the previous census run | 2,321 / 2,322 identical; the other is `T2T/orfs.tsv` (`haplotype` now `T2T`, the T2T label fix) |

Per haplotype: median 94.7 s (92.5-98.0 s), stage 5 (classifier) 12.6 s, peak memory 1.29-1.30 GB.

## 0.3.0 merged (2026-12-03): window reading and coding screen together

Code: commit 179df6e (merge of the window part, e11e71f, and the coding screen,
d520c3b), run from a `git archive` snapshot of that commit. Driver: `validation/merged_030/run_validation_merged_030.sh`
(Slurm, partition rio); default options (taxonomy v3, window reading and coding screen on),
the ten validation haplotypes from FASTA, 8 threads. Run directories not in git.

| Check | Result | Record |
|---|---|---|
| Published tables (`validate_run`) | 122 / 122 checks identical | `merged_030/validation_report_merged_v3.tsv` |
| Window outputs vs the window-part run: `window_names.tsv`, `placed_ends.tsv`, ten `window_markers.tsv` | 12 / 12 identical | `merged_030/branch_equivalence.tsv` |
| Coding outputs vs the coding-part run: per-assembly coding files, run-level `coding.tsv`, `coding_funnel.tsv` (restricted to the ten labels) | 52 / 52 identical | `merged_030/branch_equivalence.tsv` |
| 0.2.0 outputs unchanged (`compare_default_outputs.py` vs the 0.2.0 v3 run) | 65 / 65 identical | `merged_030/default_outputs_unchanged.tsv` |

The first pass of this comparison reported `placed_ends.tsv` as different
(`merged_030/branch_equivalence_first_pass.tsv`). It had been compared with the first combined file of
the window-part run, written before its `placed_ends.tsv` text round-trip fix (`1.0` for `1`, empty for
`NA` in seven columns). Compared with the file of the re-solve after the fix, it is byte-identical; the
driver now points to that file. No code was changed.

Peak resident memory per haplotype 1,288,296-1,299,796 kB. Mean time per haplotype 95.3 s, of which
stage 3b (coding screen) 0.41 s and stage 4b (window markers) 0.66 s (`merged_030/timings_runs.tsv`).

Noted, not changed (0.2.0 behaviour, kept so that the 0.2.0 outputs stay identical): the column
`pas_motifs` of `placed_ends.tsv` writes the pLAM position as a float (`ATTAAA@766.0`).

## 0.3.0 (2026-12-03): window reading and names

Driver: `validation/run_validation_window_030.sh` (Slurm, partition rio, 16 CPUs / 24 GB;
then a re-solve of the same scans after the `placed_ends.tsv` text fix). Run
directories: `d4z4_private/_stage_/d4z4call_window_validation_2026-12-03/` (not in git). A cell counts as
identical when the text is equal, or, where a TSV round trip writes `10` / `10.0`, when both are numbers of
equal value; the column `raw_text_identical` of each report gives the strict text count.

**Census, without BLAST or NUCmer** (`tests/window_census.py`; reports `window_census_2026-11-03.tsv`,
`window_census_current.tsv`). Inputs: the published probe-locus sequences and their published NUCmer
delta / show-snps files (941 loci), the placed ends of the solve, the terminal arrays, the copy catalogue
and copy sequences (`d4z4.fa`). State 2026-11-03 = the allele-reconstruction tables as they were when the
labels were built (kept in `superseded_2026-12-03_earlier_labels/`).

| target | items | state 2026-11-03 | state current (2026-12-03 tables) |
|---|---:|---:|---:|
| T1 `locus_markers_941_2026-11-03_impl1.tsv` (20 columns) | 941 loci, 18,820 cells | 18,820 identical | 18,820 identical |
| T2 `labels_per_end_2026-11-03_impl1.tsv` (48 columns produced by the port) | 920 ends, 44,160 cells | 44,160 identical | 44,156 identical, 4 differ |
| T3 `Data_S14_labels_per_end.tsv` (34 columns produced by the port) | 920 ends, 31,280 cells | 31,280 identical | 31,278 identical, 2 differ |
| T4 numbers: restricted census letter **405/407** and chromosome **526/527** (window reading, `out_window_P10/fshd_population_numbers.tsv`), full census 465/468 and 609/610; placed ends 920, layer-2 scorable **840**, not scorable **80** (74 no assembled distal end, 6 no probe window); 13 P10 ends, all 4q35 | 10 numbers | 10 identical | 10 identical |
| T5 model and composition of each end (port of build_solved_tables / build_complete_allele_table) vs the solved table | 920 ends, 1,840 cells | 1,840 identical | 1,840 identical |

T2 was run three ways: solved table's model and composition with pattern ids numbered from the data (as
impl1); the same with pattern ids from the frozen census table; ported model and composition with the
frozen pattern ids (as the tool). T3 and T4 were run two ways: the first and the last of these. All
variants are identical. In the state-2026-11-03 run every cell is also text-identical.
The differences of the current state are the two ends changed by the taxonomy-v3 rebuild of the
reconstruction (PROVENANCE.md, revision 2026-12-03), and only in counts that read the array's copies:

| end | column | 2026-11-03 tables (published labels) | 2026-12-03 tables |
|---|---|---:|---:|
| HG00126_hap2 4q35 | n_elements / nXpos | 18 / 17 | 17 / 16 |
| HG03583_hap2 4q35 | n_elements / nXpos | 23 / 22 | 22 / 21 |

(T3 carries nXpos but not n_elements.) Structure class, name, window reading and every other field of
these two ends are unchanged. Columns of the published tables not produced by the port: `haplotype`,
`census`, `macro_population` (study annotations), and, in impl1 only, `structure_class_v3`,
`structure_class_unit_order`, `typed_units_4`, `typed_units_10`, `proximal_unit_type` (earlier
structure readings kept by impl1 for comparison, not used by the name or the reading) and
`old_window_label` (the label of `lemmers_locus_genotypes.tsv`).

**Ten validation haplotypes, end to end from FASTA** (taxonomy v3; reports `window_run_report.tsv`,
`validation_report_030_v3.tsv`, `default_outputs_unchanged.tsv`):

| check | items | result |
|---|---:|---|
| `window_markers.tsv` vs `locus_markers_941` | 21 loci, 420 cells | 420 identical (315 text-identical; the rest `10` vs `10.0`) |
| `window_names.tsv` vs impl1 labels_per_end | 20 ends, 940 cells | 938 identical; HG00126_hap2 4q35 n_elements 18 -> 17, nXpos 17 -> 16 (the v3 difference above) |
| `window_names.tsv` vs Data S14 | 20 ends, 660 cells | 659 identical; HG00126_hap2 4q35 nXpos 17 -> 16 |
| `window_names.tsv` vs the census port on the current tables | 20 ends, 1,200 cells (60 columns) | 1,200 identical |
| `placed_ends.tsv` window columns vs `window_names.tsv` | 20 ends, 240 cells | 240 identical |
| `tests/validate_run.py` (published tables) | 122 checks | 122 identical |
| 0.2.0 outputs unchanged (vs the staged 0.2.0 run `runs_020_v3`) | 65 files / tables | 65 identical (`placed_ends.tsv` compared as text without the 12 new columns) |
| resume path: 0.2.0 scans resumed by 0.3.0 (window inputs re-read from FASTA) | `window_names.tsv` + 10 `window_markers.tsv` | byte-identical to the full run |
| `tests/test_window_rules.py` | 9 tests | 9 passed |

Stage 4b takes 0.5-0.8 s per haplotype, stage 8 about 0.1 s. The first run found one
defect, fixed before commit: stage 8 re-read `placed_ends.tsv` with default parsing and wrote it back
with `distal_qA_copies` / `distal_qB_copies` as `1.0` in 18 of 20 rows and every `NA` cell of the 0.2.0
columns (e.g. `distal_type` of the two ends without a distal end) as an empty cell; it now reads and
writes the 0.2.0 columns as text (re-solve: 65 / 65 identical).

## 0.3.0: ORF / PAS coding screen (2026-12-03)

Files: `validation/coding_2026-12-03/` (run scripts, reports, timings). Outputs (not in git):
`/home/mchiara/frg2/d4z4_private/_stage_/d4z4call_orf_2026-12-03/` (`census/`, `validation_runs/`).
Env `/home/mchiara/frg2/envs/d4z4call` (python 3.12.16, pandas 2.3.3, BLAST+ 2.17.0, MUMmer 3.23).

**Census** (`run_census.sh`): `d4z4call coding` on all 464 assemblies of the catalogue (463 HPRC
haplotypes and T2T-CHM13) from the published blastn outputs (`workflow/results/blast`) and the
FASTAs; 44 assemblies in parallel on one node, peak 0.85 GB per process; 6 min 22 s (run 1) and
13 min 7 s (run 2, concurrent with the end-to-end job). Per assembly (run 2): median 23.9 s
(17.9-260.1), of which the screen itself median 0.9 s (0.4-5.5) and the rest the FASTA pass.
`tests/validate_coding.py` compares every value as a string.

| funnel step | expected | T2T-inclusive | HPRC-only (expected) | T2T-CHM13 |
|---|---:|---:|---:|---:|
| copies | 242,963 | 242,963 | 242,440 (242,440) | 523 |
| two homeodomains (query-disjoint) | 42,450 | 42,450 | 42,351 (42,351) | 99 |
| strong- or alternative-tier hexamer | 2,033 | 2,033 | 2,029 (2,029) | 4 |
| strong-tier hexamer | 978 | 978 | 975 | 3 |
| ORF >= 403 aa | 235 | 235 | 234 | 1 |
| full-length (both C-terminal intervals) | 234 | 234 | 233 (233) | 1 (1) |

Hexamer offsets of the 234: 766 x230, 753 x3, 989 x1 (expected 766 x230, 753 x3, 989 x1). For all
234 the window anchor (alignment end) is the last base of the ORF's stop codon.

| comparison (per copy unless stated) | compared | identical |
|---|---:|---:|
| files `orf_per_label/<L>.contexts.fa`, `.proteins.fa`, `.vs_dux4.tsv` (md5, per assembly) | 3 x 464 | 3 x 464 |
| file `orf_per_label/<L>.tsv` (md5, per assembly) | 464 | 463 |
| ORF ids present in both | 198,526 | 198,526 |
| `orf_per_label` columns (32 columns x 198,526 ORFs) | 6,352,832 | 6,352,399 |
| copies present in both (`pas_per_label`, catalogue) | 242,963 | 242,963 |
| `pas_per_label` PAS-window columns (16 x 242,963) | 3,887,408 | 3,887,408 |
| `evidence_per_label` columns (29 x 242,963) | 7,045,927 | 7,045,927 |
| frozen catalogue `human_phase0_raw_catalogue.tsv` coding columns (11 x 242,963) | 2,672,593 | 2,672,593 |
| HD-complete set = `k7_hd_complete_elements.tsv` (element IDs) | 59,821 | 59,821 |
| K7 `pass_disjoint_projected`, `cterm_327_424_aa_covered`, `cterm_405_424_aa_covered`, `orf_len_aa`, `selected_orf_id` (5 x 59,821) | 299,105 | 299,105 |
| strong-or-alternative set = `k7_regen/k7_candidates_2033.tsv` (element IDs) | 2,033 | 2,033 |
| its `orf_len_aa`, `orf_class`, `pas_tier`, `pas_position`, `top_hexamer`, `cterm_full` (6 x 2,033) | 12,198 | 12,198 |
| full-length strong-tier set = `TableS_fulllength_strong_tier_elements.tsv` (element IDs) | 234 | 234 |
| its `orf_len_aa`, `orf_class`, `pas_tier`, `pas_position`, `top_hexamer` (5 x 234) | 1,170 | 1,170 |
| Data S18 source (`pillar3_locus_summary.tsv`): strong-tier candidates per position, with the published T2T placement of each candidate | 14 positions | 14 |

Data S18 sheet `inverted_copy_DUX4c` (source file `Data_S21_inverted_copy_DUX4c.tsv` of 2026-11-24, earlier
numbering): 442 / 442 elements found, all with two homeodomains; `orf_len_aa`, `selected_orf_status`,
hexamer tier and the full weak-tier hit strings identical in 442 / 442.

**The only difference (433 values, 1 file):** the `haplotype` column of the 433 T2T-CHM13 rows of
`orfs.tsv` is `hap` (the tool splits labels as `<sample>_<haplotype>`; `T2T` has no `_`), where the
published table has `T2T` from the sample sheet. No computed value depends on it. Fixed afterwards
(`pipeline.split_label`: a label without `_` is used whole as sample and haplotype, as in the published
catalogue). Coding screen of T2T-CHM13 rerun with the fix (`validation/t2t_label_fix/`): 83 / 83 checks
identical, `orfs.tsv` byte-identical to the published per-label file, `haplotype` 433 / 433; unit tests 8 / 8.

Not compared: the Data S17 / Data S18 spreadsheets themselves (not found on the cluster or in the
repository); Data S18 was checked through its source table and the DUX4c sheet, Data S17 through the funnel numbers
above (catalogue and HPRC-only scopes; its complete- and restricted-census scopes, hexamer-tier,
by-position and distal-unit sheets were not recomputed). The T2T placement of the candidates is
not part of the screen.

**End-to-end** (`run_validation_assemblies.sh`): `d4z4call run` from FASTA on the ten validation
haplotypes and the four further ones (5 in parallel x 8 threads). `tests/validate_run.py`: 122 / 122
checks identical on both sets. `tests/validate_coding.py --per-label-only`: 83 checks, 366,010 /
366,010 (ten) and 171,153 / 171,153 (four) values identical. Against the 0.2.0 runs (`runs_020_v3`):
64 / 64 files byte-identical (per assembly `copies.tsv`, `arrays.tsv`, `array_membership.tsv`,
`upstream_probe_loci.tsv`, `contig_lengths.tsv`; combined `arrays.tsv`, `placed_ends.tsv`, every
`solve/` input and output). In every one of the 14 haplotypes the per-copy `coding.tsv` of the run
from FASTA (the tool's own blastn) is byte-identical to that of `d4z4call coding` on the published
blastn outputs. Timings (run 1, ten haplotypes, medians): coding stage 3b 0.4 s (0.3-0.6 s; 0.3-0.6 s
over all 14); stage 3 17.7 s (0.2.0: 17.75 s); total 99.6 s (95.4-100.4) against 94.2 s for 0.2.0, the
difference being in stage 1 (makeblastdb, 59.4 vs 57.1 s; five assemblies in parallel here, two in
the 0.2.0 run), not in the screen. Peak memory 1.29-1.30 GB per haplotype (0.2.0: 1.29-1.30 GB).
In run 2 (concurrent with the census job) stage 3b took 0.7-3.4 s per haplotype.

**Reproducibility.** Both jobs were run twice: run 1 from a pre-commit snapshot (identical to commit
bc9e44b except the version string and the optional blastp check), run 2 from `git archive bc9e44b`.
All 2,320 per-assembly coding files of the census (5 x 464), the run-level `coding.tsv` and
`coding_funnel.tsv`, and the census comparison report are byte-identical between the two runs; the
reports in `validation/coding_2026-12-03/` are those of run 2.


## 0.2.0

The allele reconstruction of the paper was rebuilt on the v3 lineage calls on 2026-12-03 (project
`allele_reconstruction/inputs/PROVENANCE.md`); the checks below are against those tables. Reports:
`validation_report_020_v3.tsv`, `validation_report_2026-12-03_v3_10haplotypes.tsv` and
`validation_report_2026-12-03_v3_4haplotypes.tsv`.

Ten HPRC haplotypes with a published solution, chosen to cover the solve outcomes:
HG00097_hap1 (two complete ends), HG00097_hap2 (joined), HG00146_hap1 (joined), HG01258_mat
(multi array, inferred), HG00126_hap2 (ambiguous), HG00290_hap1 (slot without an allele),
HG02257_pat (extra material on an acrocentric arm; release r2 v1.1.0), HG01123_mat (placement by
elimination), HG06807_mat (GenBank v1.0 assembly), NA19700_hap2 (mosaic haplotype); and four further
haplotypes (HG03583_hap2, HG03710_mat, NA19159_hap1, NA19185_hap1).

Run: `validation/run_validation_v020.sh`, Slurm, partition rio, 16 CPUs / 24 GB: full scan, two
streams of five assemblies at 8 threads each, then one combined solve. Conda env built from
`environment.yml` (python 3.12.16, pandas 2.3.3, BLAST+ 2.17.0, MUMmer 3.23). The 10-haplotype run
was repeated from FASTA on 2026-12-03 and gave byte-identical outputs.

`tests/validate_run.py` compares every stage with the published tables, restricted to the run's
labels, on **every column the tool shares with the published table** (122 checks): **122 of 122
identical** on the ten and on the four.

| stage | items compared (ten haplotypes) | identical |
|---|---:|---:|
| copies (element IDs, length, reference span) | 5,016 | 5,016 |
| qA / qB flags | 5,016 | 5,016 |
| pLAM interval and PAS (present, interval, valid, motif, position) | 5,016 | 5,016 |
| NUCmer marker lists | 5,016 | 5,016 |
| lineage calls, core copies (lineage, sub-lineage assignments) | 3,516 | 3,516 |
| catalog arrays (end, copies, architecture, abutting fraction, intervening bp; dominant lineage) | 365 | 365 |
| upstream-probe loci | 21 | 21 |
| terminal arrays (all shared columns, pLAM PAS counts included) | 30 | 30 |
| terminal contigs incl. telomere tracts (all shared columns) | 27 | 27 |
| placed ends (all columns of solved_ends) | 20 | 20 |
| 4q35 ends: distal type and pLAM PAS (against `section/fshd_compatibility_4q35.tsv`) | 10 | 10 |
| haplotype status | 10 | 10 |
| unsolved material | 3 | 3 |

In these ten haplotypes 17 of 5,016 copies carry a pLAM PAS, all ATTAAA. Of the 10 placed 4q35
ends, 3 are qA with a PAS, 2 qA without, 3 qB, and 2 have no distal end on their contigs; the
10 10q26 ends are all qA without a PAS.

## Whole census, without assemblies

- `tests/test_classifier_tables.py`: the new-profile scoring path reproduces all 32,425 frozen
  profile calls.
- `tests/test_classify_catalogue_v3.py`: the calls of all 242,963 catalogue copies (lineage,
  sub-lineage, basis, conditional assignments, unique call) equal the project's classification.
- `tests/test_terminal_v3.py` (`v3_test/`): the terminal layer rebuilt from the catalogue with the
  tool's calls reproduces every column of the published solve inputs, and the vendored solver gives
  byte-identical `solved_ends.tsv`, `unsolved_material.tsv`, `haplotype_status.tsv`,
  `contig_classes.tsv` and `extra_ends.tsv`.

## Execution time and memory (0.2.0; per haplotype, 8 threads, ~3.1 Gb assembly)

| stage | median s | range |
|---|---:|---|
| BLAST database (one streaming pass, also contig lengths and ends) | 57.0 | 55.9-59.2 |
| BLAST searches, 8 queries | 4.0 | 3.8-4.3 |
| parse hits, extract sequences, pLAM PAS (second streaming pass) | 17.8 | 16.6-18.4 |
| NUCmer genotyping (~500 copies + probe loci) | 2.5 | 2.0-3.1 |
| lineage classifier (one taxonomy) | 12.6 | 12.2-12.9 |
| array calls | 0.0 | |
| **total per haplotype** | **94.2** | 91.5-96.7 |
| terminal layer + solve, all ten together | 1.2 | |

Peak resident memory per haplotype (`/usr/bin/time -v`): 1.29 GB (1,286,268-1,296,420 kB).

## Bugs found and fixed during validation

1. Distal telomere tract. The code stored with the artifact of `terminal_contigs_telomere.tsv`
   (version 10f9f5f6) reads the end window reversed (`s[::-1]`), which cannot match a q-arm
   TTAGGG tract. The session transcript shows that the table was produced by a later version that
   reads the end window from the end inward without reversal; the tool now does that, and all 27
   terminal contigs reproduce. The artifact's stored code is therefore not the code that produced
   the committed table — a provenance mismatch, reported, not fixed in the project.
2. `NA` read back from TSV as NaN counted as a chr4 vote in the L01 majority vote (9 of 30
   terminal arrays affected in the first run). Fixed.
3. The solver failed on a run with no left-over contig (never empty in the published census).
   Fixed with explicit columns; documented in the vendored file.
4. `repeat_num_majority_rule` was written `NA` for unresolved arrays where the published table
   leaves the cell empty (column not read by the solver). The tool now leaves it empty.
