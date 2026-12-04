# d4z4call (prototype 0.3.0)

D4Z4 repeat copies, tandem arrays, placed 4q35 / 10q26 ends and the DUX4 ORF / PAS coding screen
from human genome assemblies, with the rules of the D4Z4 pangenome paper; for every placed end, the
proximal-window reading and the name (chromosome + distal variant + SSLP size + structure suffix).
One FASTA = one haplotype assembly.

Documents: `MANUAL.md` (how to run, every output column), `validation/VALIDATION.md` (validation),
`METHODS.md`, `CHANGELOG.md` (changes after version 0.2.0).

## Install

```bash
conda env create -f environment.yml          # python 3.12, pandas 2.x, BLAST+, MUMmer 3.23
conda activate d4z4call
pip install -e .                              # provides the `d4z4call` command
```

The frozen reference bundle (`reference/`, 70 MB, of which 29 MB are the precomputed classifier tables: query sequences, Lemmers 2010 probe, core marker
index, lineage taxonomy v3, precomputed classifier tables) is found next to the package,
or at `$D4Z4CALL_REFERENCE`. `reference/MANIFEST.tsv` gives the source path and md5 of every file. The window reading (0.3.0) also needs two
small frozen tables, the Lemmers et al. 2010 Fig. 4 transcription and the census pattern table, in a
`window/` folder: `reference/window/` (in git, 11 kB; `window/MANIFEST_window.tsv` gives source and
md5), `$D4Z4CALL_WINDOW_REFERENCE` or `--window-reference DIR`. The rest of the bundle is not stored in git: download `d4z4call_reference_0.3.0.tar.gz` from the Zenodo record of this release (see the repository README) and unpack it in this directory (`tar xzf d4z4call_reference_0.3.0.tar.gz`).

## Run

```bash
d4z4call run -i HG002_mat.fa.gz -l HG002_mat -o out/ -t 8
d4z4call run -i assemblies.tsv -o out/ -t 8           # fasta<TAB>label, one haplotype per row
d4z4call run -i assemblies.tsv -o out/ --resume        # skip assemblies already scanned
d4z4call run -i HG002_mat.fa.gz -o out/ --no-window        # without the window reading and names
d4z4call coding -i assemblies.tsv -o cod/ --blast-dir blast/ -j 16   # coding screen only, from existing blastn outputs
d4z4call version
```

Labels are `<sample>_<haplotype>`; the two haplotypes of one individual are solved independently.

## Taxonomy

Lineage calls use the taxonomy of the paper: 25 lineages cut from the sequence-only dendrogram of the
catalogue, 15 major (L01-L15) and 10 minor (l16-l25), with 149 sub-lineages. Copies in the classifier
core receive the frozen two-pass naive Bayes calls; copies outside the core receive a presence-only
projection (`classification_basis`). The same calls drive arrays and the L01 majority vote of the solve.

## Outputs

| file | content |
|---|---|
| `arrays.tsv` | every array (>= 5 copies, <= 10 kb apart): coordinates, copies, architecture (juxtaposed / interleaved, abutting fraction >= 0.5), strand counts, dominant lineage and lineage / sub-lineage composition (`dominant_lineage`, `dominant_lineage_fraction`, `lineage_composition`, `sublineage_composition`) under the run's taxonomy; copies with a qA or qB distal probe and copies with a pLAM PAS (`qA_copies`, `qB_copies`, `plam_pas_copies`; annotation only) |
| `placed_ends.tsv` | one row per solved chromosome end: placement (4q35 / 10q26), placement layer (direct evidence / elimination), status (complete, joined, multi array inferred, ...), contigs, unit size (3,100-bp convention) and whether it is a lower bound, units at 2,500 bp, **distal type (qA / qB) and pLAM PAS** (`distal_type`, `pas`, with the distal array, its qA / qB copy counts and the PAS motif and position of each PAS copy), array type per contig, contig classes, inverted copy, upstream-marker call (positions 2,373 / 2,989), haplotype status; and (0.3.0) window class, window reading, pattern id, P10, scorability, name class, name, name note, structure class, distal variant, SSLP size, D4F104S1 |
| `window_names.tsv` | one row per placed end: proximal-window markers (SSLP product and size, 8-nt insertion, SSLP elements, 15-position D4F104S1), distal variant, in-silico BlnI / XapI structure class, window reading (published Fig. 4 names matching size and D4F104S1), pattern (P01-P28 of the census; P10 = 159 bp on the 10B161T / 4B163 D4F104S1), name by the published rule with its scorability, sequence check and nearest published names (column dictionary in MANUAL 4.6) |
| `assemblies/<label>/window_markers.tsv`, `copies.fa.gz` | window markers per upstream-probe locus; copy sequences (inputs of `window_names.tsv`) |
| `assemblies/<label>/copies.tsv` | every copy: coordinates, strand, reference span, qA / qB flags, NUCmer marker list, pLAM interval and pLAM PAS (`plam_present`, `plam_repeat_rel_start`, `plam_repeat_rel_end`, `plam_polyA_valid`, `plam_polyA_motif`, `plam_polyA_pos`), `lineage`, `sublineage`, `conditional_sublineage_assignments`, `classification_basis`, `profile_status` under the run's taxonomy |
| `coding.tsv` | **ORF / PAS coding screen**, one row per copy of every assembly: the projected DUX4 ORF (selected ORF, length, status), its best DUX4-FL blastp HSP and HD1 / HD2 reference-span coverage, every PAS hexamer in the 1 kb after the DUX4 alignment end by annotation tier, and the funnel predicates (two query-disjoint homeodomains, C-terminal coverage 327-424 / 405-424, project PAS tier strong / alternative, pLAM position 750-780, ORF class, `full_length`, `funnel_*`) |
| `coding_funnel.tsv` | funnel counts (copies -> two homeodomains -> strong- or alternative-tier hexamer -> strong-tier hexamer -> ORF >= 403 aa -> full-length), all assemblies and per assembly |
| `assemblies/<label>/orfs.tsv`, `orf_contexts.fa`, `orf_proteins.fa`, `orf_vs_dux4.tsv`, `coding.tsv` | per-assembly coding files: the ORF table, contexts and proteins in the format of `10_profile_dux4_orfs.py`, the blastp output, the per-copy coding table |
| `solve/` | the solver's inputs and outputs (`solve_out/solved_ends.tsv`, `unsolved_material.tsv`, `haplotype_status.tsv`, `contig_classes.tsv`) |
| `timings.tsv`, `run.json` | wall time per stage, taxonomy, tool versions, inputs |

## What runs

| stage | code | source in the project |
|---|---|---|
| BLAST database + 8 searches | `scan.make_db`, `scan.run_blast` | `01_build_blast_dbs.pl`, `02_run_blast_search.pl` (`blastn -task blastn -evalue 1e-3`) |
| copies | `scan.extract_elements` | `03_extract_d4z4_elements.pl` (D4Z4refLast hits >= 85 % id, >= 350 bp) |
| qA / qB | `scan.guess_alleles`, `scan.terminal_flags` | `04_guess_alleles.pl`, `14_build_repeat_structure_report.py`, `131_integrate_phase0_terminal_probes.py` |
| pLAM PAS | `scan.plam_pas` | pLAM interval of `14_build_repeat_structure_report.py`; `17_add_polya_to_repeat_report.py` (AATAAA / ATTAAA in the pLAM interval, on the copy's strand) |
| upstream probe | `scan.probe_loci`, `profiles.marker_call` | `build_upstream_probe_catalog.py`; rule of `section_fshd_population.py` |
| NUCmer genotyping | `profiles` | `05a_call_marker_profiles.pl` (`nucmer -l 9 --maxmatch -c 50`, `show-snps -Clr`) |
| lineage calls | `classify.Classifier` | scripts 27, 72, 79, 80, 115: frozen two-pass naive Bayes, applied as is |
| arrays | `arrays.call_arrays` | `20_build_interleaved_clusters.py`, `168_...homogeneity.py`, `figure3/pillar2_build.py` |
| terminal layer | `terminal` | builders of the five solve inputs (`allele_reconstruction/inputs/PROVENANCE.md`) and `135_juxtaposed_array_majority_vote...py` |
| distal type and PAS per placed end | `pipeline.distal_annotation` | per-end annotation of `allele_reconstruction/section_allele_numbers.py` (PAS on the distal-most distal-probe array -> qA; else qB probe -> qB; else qA) |
| unit counting, solve, placement | `vendored/count_unit_layers.py` (unchanged), `vendored/solve_haplotypes.py` | `workflow/scripts/allele_reconstruction/` |
| window markers: SSLP product, 8-nt insertion, size, elements; D4F104S1 (15 positions, deletion '-') | `window.locus_markers`, `pipeline.window_scan_seqs` | `_stage_/labels_rebuild_2026-11-03b/labels_rebuild_impl1_2026-11-03b.py` step 2; NUCmer as `build_upstream_probe_catalog.py` (`nucmer -l 9 --maxmatch -c 50`, `show-snps -Clr`, delta kept) |
| end model and composition | `window.end_model_composition`, `window.config` | `build_solved_tables.py` + `build_complete_allele_table.py` (model, composition); `section_fshd_population_min10_2026-11-02.py` (configuration) |
| window, distal variant, BlnI / XapI structure class, scorability, name, window reading, pattern | `window.name_ends`, `pipeline.name_run` | `labels_rebuild_impl1_2026-11-03b.py` step 3 (rule change of 2026-11-03b: an incompletely observed D4F104S1 no longer blocks the name; the letter needs all 15 positions) |
| Data S14 classes (window class, claims and agreement, name class, sequence check) | `window.add_classes` | `_stage_/prefinal_2026-11-03/labels/build_label_tables_2026-11-03.py` |
| projected DUX4 ORF per copy | `coding.orf_anchors`, `coding.plan`, `coding.translate_from_atg`, `coding.classify_orf` | `10_profile_dux4_orfs.py` (own best-DUX4-hit rule: hits >= 800 bp and >= 85 %, same strand, largest overlap, then alignment length, identity, bitscore; ATG and CDS end projected from the hit; -500 / +500 bp context in transcript orientation; translation from the projected ATG to the first in-frame stop) |
| ORF vs DUX4-FL / DUX4-s | `coding.run_blastp` | blastp step of `run_human_phase0_orf_pas_array.sbatch` (`-max_target_seqs 2`, default parameters; database of `d4z4call/data/dux4_protein.fa`, a copy of `workflow/results/elements/dux4_protein.fa`) |
| PAS window | `coding.pas_window`, `coding.scan_pas` | `18_scan_contig_downstream_polya.py` (all 18 annotated hexamers, three annotation tiers, in the 1,000 bp after the **end of the best DUX4 CDS alignment** of the copy, i.e. its script-14 DUX4 hit clipped to the copy; the DUX4 query includes the stop codon; as run) |
| coding evidence | `coding.evidence` | `116_build_raw_orf_pas_evidence.py` (selected ORF = the ORF with the best DUX4-FL HSP; only DUX4-FL HSPs used; HD1 19-78 / HD2 94-153 reference-span coverage; `pas_*_hits`) |
| coding funnel | `coding.funnel`, `coding.disjoint_pass`, `coding.pas_fields` | `124_summarize_human_orf_pas_candidates.py` (canonical or alternative PAS), `k7_hd_frame/k7_build.py` (two homeodomains disjoint in ORF coordinates, `pass_disjoint_projected`; C-terminal intervals 327-424 and 405-424), `k7_hd_frame/k7_regen.py` (project tiers: strong AATAAA / ATTAAA, alternative AGTAAA / CATAAA / TATAAA; pLAM position 750-780; ORF >= 403 aa, read-through included) |

`vendored/solve_haplotypes.py` differs from the project's file in two lines only, both marked
`# d4z4call:`: the census-size assertion (1,148 contigs, 463 haplotypes) is removed, and the
left-over table is built with explicit columns so that a run with no left-over contig does not fail.

minimap2 is not needed. The only solve input that used minimap2 (the 10q26-type ends on acrocentric
short arms) is a label on extra material; those contigs enter the solve like any other and the
placed ends do not depend on it. The tool writes an empty table there.

## Validation

See `validation/`. Two checks run without assemblies, from the published catalogue:

- the new-profile scoring path reproduces all 32,425 frozen profile calls
  (`tests/test_classifier_tables.py`), and the classifier's calls equal the project's classification
  of all 242,963 catalogue copies, outside-core projections included (`tests/test_classify_catalogue_v3.py`);
- the terminal layer rebuilt from the catalogue with the tool's own calls reproduces every column of
  the published solve inputs, and the vendored solver on them gives byte-identical `solved_ends.tsv`,
  `unsolved_material.tsv`, `haplotype_status.tsv`, `contig_classes.tsv` and `extra_ends.tsv`
  (`tests/test_terminal_v3.py`, output in `v3_test/`).

The end-to-end check runs the tool on HPRC haplotype FASTAs with a known solution and compares
every stage with the published tables (`tests/validate_run.py`, which reads the taxonomy from
`run.json`; every column shared with the published tables is compared; reports in `validation/`).
All 122 checks are identical, pLAM PAS and distal type included, on the ten validation haplotypes and
on four further haplotypes (HG03583_hap2, HG03710_mat, NA19159_hap1, NA19185_hap1). A run takes 95 s
and 1.3 GB per haplotype at 8 threads (median of ten).

Window reading and names (0.3.0; `validation/VALIDATION.md`): from the published inputs without BLAST
or NUCmer, the port reproduces every cell of the as-run 2026-11-03b tables (941 probe loci, 18,820 cells;
920 placed ends, 44,160 cells of `labels_per_end_2026-11-03_impl1.tsv` and 31,280 of Data S14) and the
published numbers (restricted census letter 405/407, chromosome 526/527; 840 of 920 ends named, 80 not;
13 P10 ends). On the 2026-12-03 (taxonomy-v3) tables, two partly solved 4q35 ends differ in their copy
counts only (n_elements, nXpos), as the reconstruction itself. From FASTA, the ten validation haplotypes
give the same window outputs as the census port, 122/122 published checks, and every 0.2.0 output
unchanged.

**Coding screen (0.3.0).** Run on the whole census (463 HPRC haplotypes and T2T-CHM13; `d4z4call
coding` from the published blastn outputs and the assembly FASTAs), the screen reproduces the
published funnel exactly: 242,963 copies -> 42,450 with two homeodomains -> 2,033 with a strong- or
alternative-tier hexamer -> 978 strong-tier -> 235 with ORF >= 403 aa -> 234 full-length (233 HPRC +
1 T2T-CHM13); HPRC-only 242,440 / 42,351 / 2,029; hexamer offsets of the 234: 766 x230, 753 x3,
989 x1. Per copy, every column of the published ORF, blastp, PAS-window and evidence tables and of
the K7 element tables is identical (21,019,643 of 21,019,643 values, `validation/VALIDATION.md`).
In `d4z4call run` the screen adds 0.3-3.4 s per haplotype (two runs) and changes no other output (64 / 64 files
byte-identical to 0.2.0 on the ten validation haplotypes; 122 / 122 checks on ten and on four further).

## Scope and limits

- Human assemblies only: every rule, threshold and model is calibrated on human 4q35 / 10q26.
- The models (lineage frequencies, telomere and placement rules) were learned from the 463 HPRC
  haplotypes; reproducing their solutions is a reproduction test, not a generalisation test. The tool
  has not been evaluated on assemblies outside the HPRC set.
- The reference bundle (`reference/`, 70 MB) is not in the git repository; it is in the Zenodo
  archive of the release (`d4z4call_reference_0.3.0.tar.gz`) and can be rebuilt with
  `tools/build_reference.py` from the project trees.
- MUMmer 3.23 (`nucmer` reports itself as version 3.1); MUMmer 4 is not validated.
- Window reading: pattern ids are those of the census (frozen table); a (size, D4F104S1) pair not seen
  in the census gets no pattern id. The structure reading takes the copies after the window by ascending
  coordinate, as the published code; every census window lies on the + strand, so a window on the
  - strand is handled by code the census never exercised.
- Coding screen: the PAS window starts at the end of the copy's best DUX4 CDS alignment, as in the
  published analysis, not at the stop codon of the copy's own ORF; the two coincide for all 234
  full-length candidates, but not for every copy (for example read-through ORFs). The screen
  reproduces the published analysis; it is not a functional call.
