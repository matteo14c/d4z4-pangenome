# d4z4call 0.3.0 — manual

d4z4call applies the pipeline of the D4Z4 pangenome paper to new human haplotype assemblies:
FASTA -> BLAST -> D4Z4 copies -> qA/qB, pLAM PAS -> NUCmer genotypes -> frozen naive Bayes lineage
calls -> arrays -> terminal-array layer -> allele solve and 4q35/10q26 placement -> proximal-window
reading and name of each placed end (0.3.0); and, per copy, the DUX4 ORF / PAS coding screen
(projected ORF -> blastp vs DUX4-FL -> PAS hexamers -> funnel; 0.3.0). Every rule,
threshold and model is the published one; nothing is re-estimated. One FASTA = one haplotype.

Contents: 1 Install · 2 Run · 3 Inputs · 4 Outputs (column dictionary) · 5 Taxonomy · 6 Running on
the frg cluster (Slurm) · 7 Tests and validation · 8 Rebuilding the reference bundle ·
9 Package layout · 10 Troubleshooting.

---------------------------------------------------------------------------------------------------

## 1. Install

```bash
conda env create -f environment.yml -p /path/to/envs/d4z4call   # python 3.12, pandas 2.x, numpy, BLAST+, MUMmer 3.23
conda activate /path/to/envs/d4z4call
pip install -e .                                                # provides the `d4z4call` command
d4z4call version                                                # version and reference bundle in use
```

Without `pip install`, run from the package root with `PYTHONPATH=<package root> python -m d4z4call ...`
(this is how every validation run was made).

Requirements and pins (`environment.yml`):

| dependency | pin | reason |
|---|---|---|
| python | 3.12 | validated with 3.12.16 (cluster) and 3.11 (local tests) |
| pandas | >= 2.2, < 3 | pandas 3 changes string dtypes; validated with 2.3.3 |
| BLAST+ | >= 2.12 | validated with 2.17.0 (`blastn`, `blastp`, `makeblastdb` on PATH) |
| MUMmer | 3.23 | `nucmer`, `show-snps` on PATH; `nucmer -V` reports "version 3.1"; MUMmer 4 not validated |

minimap2 is not needed.

The reference bundle (`reference/`, 70 MB; `d4z4call_reference_0.3.0.tar.gz` on Zenodo) must sit next to the `d4z4call/` package directory, or
be given with `--reference DIR` or the environment variable `D4Z4CALL_REFERENCE`.

The window reading needs a `window/` folder with two frozen tables, kept in git under `reference/window/` (not in the Zenodo bundle):
`lemmers2010_fig4_transcribed.tsv` (Lemmers et al. 2010 Fig. 4: SSLP elements, size and D4F104S1 of
every published sequence; from `project:nomenclature19_2026-11-02/`) and `window_patterns_census.tsv`
(the census patterns P01-P28; `project:labels_rebuild_2026-11-03b/patterns_2026-11-03_impl1.tsv`).
It is found at `--window-reference DIR`, `$D4Z4CALL_WINDOW_REFERENCE`, or `<reference>/window`.
`MANIFEST_window.tsv` lists source and md5 (fig4 `0f24664d363909ccf3aca7016aaf82fa`, patterns
`e5f3a43aa6b08d3426968348d4f081e1`). Staged copy: `project:d4z4call_window_reference_2026-12-03/window`.

## 2. Run

```bash
d4z4call run -i HG002_mat.fa.gz -l HG002_mat -o out/ -t 8              # one assembly
d4z4call run -i assemblies.tsv -o out/ -t 8                            # several: fasta<TAB>label per line
d4z4call run -i assemblies.tsv -o out/ --resume                        # skip assemblies already scanned in out/
d4z4call coding -i assemblies.tsv -o cod/ --blast-dir blast/ -j 16      # coding screen only (section 2.1)
d4z4call version
```

| option | meaning |
|---|---|
| `-i, --input FASTA or TSV` | one assembly (`.fa`, `.fa.gz`, plain gzip or BGZF) or a list `fasta<TAB>label`, one haplotype per line |
| `-l, --label LABEL` | label of a single assembly, `<sample>_<haplotype>` (default: file name up to the first `.`) |
| `-o, --out DIR` | output directory |
| `-t, --threads N` | threads for BLAST and NUCmer (default 8) |
| `--taxonomy v3` | lineage taxonomy; v3, the taxonomy of the paper, is the only value (section 5) |
| `--reference DIR` | reference bundle (default: bundled, or `$D4Z4CALL_REFERENCE`) |
| `--tmp DIR` | scratch for the BLAST database (default inside OUT); use node-local disk on a cluster |
| `--keep-db` | keep the BLAST database |
| `--resume` | skip assemblies whose scan is complete in OUT |
| `--no-window` | skip stage 4b and stage 8 (no `window_names.tsv`, no window columns in `placed_ends.tsv`); every other output is the same |
| `--window-reference DIR` | folder with the window tables (default `$D4Z4CALL_WINDOW_REFERENCE`, then `<reference>/window`) |
| `--skip-coding` | do not run the ORF / PAS coding screen (stage 3b) |

**Labels.** `<sample>_<haplotype>`; the part after the last `_` is the haplotype (`hap1`, `mat`, ...).
The two haplotypes of one individual are solved independently; the solve runs over all labels of
the run together (step 7) but never pairs haplotypes.

**Stages and resume.** Per assembly: (1) BLAST database + contig lengths and 20-kb contig ends,
(2) 8 BLAST searches, (3) copy extraction, qA/qB, pLAM PAS, upstream-probe loci and sequence
extraction, (3b) ORF / PAS coding screen (its sequence windows are taken in the same FASTA pass as
stage 3), (4) NUCmer genotyping, (4b) window markers of each probe locus and copy sequences, (5) lineage
classifier, (6) array calls. Then once for the run: (7) terminal layer + unit counting + solve, and the
report (`coding.tsv`, `coding_funnel.tsv` included), (8) window reading and names. On `--resume`, an
assembly scanned without stage 4b (0.2.0) gets its window inputs from its FASTA (one streaming pass);
it keeps the coding files it has, so a directory scanned by 0.2.0 has none: screen it with
`d4z4call coding --blast-dir OUT/assemblies/<label> --blast-name '{query}.blast.tsv'`. A file `blast.done` marks stages 1-2 as
complete; a directory with `blast.done` and the BLAST TSVs re-enters at stage 3. `--resume` skips assemblies whose `arrays.tsv` exists (the last
per-assembly file) and refuses to continue if `OUT/run.json` records a taxonomy other than v3.

**Resources.** Per haplotype (~3.1 Gb) at 8 threads: 94 s median (91.5-96.7), peak resident memory
1.29 GB; most of the time is the BLAST database (57 s) and the two streaming passes over the FASTA.
The solve over ten haplotypes takes about 1 s. Disk: the BLAST database is deleted after stage 2
unless `--keep-db`; per-assembly BLAST TSVs are ~0.7 MB.

### 2.1 Coding screen only: `d4z4call coding`

Re-screens assemblies whose blastn outputs already exist (for example the published census, or a
d4z4call run): the copies are re-extracted from the D4Z4refLast hits (03), their DUX4 hit from the
dux4 hits (14), then the screen runs as in stage 3b. Only the D4Z4refLast, dux4 and plam outputs are
read; the FASTA is read once, for the sequence windows. Outputs as in section 4 (`coding.tsv`,
`coding_funnel.tsv`, `assemblies/<label>/...`, `timings.tsv`, `run.json`).

```bash
d4z4call coding -i census.tsv -o cod/ --blast-dir project:workflow/results/blast -j 40
d4z4call coding -i HG002_mat.fa.gz -l HG002_mat -o cod/ --blast-dir out/assemblies/HG002_mat --blast-name '{query}.blast.tsv'
```

| option | meaning |
|---|---|
| `-i, --input`, `-l, --label`, `-o, --out`, `--reference`, `--resume` | as for `run` |
| `--blast-dir DIR` | directory of the blastn outputs (12-column tabular, `scan.BLAST_FMT`) |
| `--blast-name TEMPLATE` | file name inside `--blast-dir`; default `{query}.{label}.blast.tsv` (workflow layout) |
| `-t, --threads N` | blastp threads per assembly (default 1) |
| `-j, --jobs N` | assemblies screened in parallel (default 1) |
| `--tmp DIR` | scratch for the protein BLAST database |

Resources (census, 464 assemblies, 44 in parallel on one node, 1 blastp thread each): 6 min 22 s
wall (13 min 7 s when sharing the node with another job), peak 0.85 GB per process; per assembly
median 24-34 s (17.9-260 s), of which the screen itself (ORF, blastp, PAS) is median 0.9-1.3 s and the
rest is the FASTA pass.

## 3. Inputs

- Human haplotype assemblies in FASTA (gzip/BGZF accepted, no index needed). Sequence names are used
  verbatim as contig names; names beginning `NW_` or `NT_` are skipped by the copy extraction
  (rule of script 03).
- Scope: human 4q35 / 10q26. Every threshold and model is calibrated on human assemblies.
- The models were trained on the 463 HPRC haplotypes (+ CHM13). Running on those assemblies is a
  reproduction; on other assemblies the calls are an application of frozen models.

## 4. Outputs

```
OUT/
  run.json                  version, taxonomy, tool versions, reference path, threads, inputs
  timings.tsv               label, stage, seconds
  arrays.tsv                every array of every assembly (catalog arrays)
  placed_ends.tsv           one row per placed 4q35 / 10q26 end
  window_names.tsv          window reading and name of each placed end (0.3.0)
  coding.tsv                coding screen, one row per copy of every assembly (4.4)
  coding_funnel.tsv         funnel counts, all assemblies and per assembly (4.5)
  assemblies/<label>/
    copies.tsv              every D4Z4 copy
    arrays.tsv, array_membership.tsv
    upstream_probe_loci.tsv Lemmers 2010 probe loci with the 2,373 / 2,989 marker call
    window_markers.tsv      SSLP and D4F104S1 of each probe locus (0.3.0)
    copies.fa.gz            copy sequences, copy orientation (0.3.0)
    contig_lengths.tsv, contig_ends.json.gz (first / last 20 kb of every contig, for the telomere scan)
    <query>.blast.tsv       raw BLAST outputs (8), blast.done, tools.log
    orfs.tsv                projected ORF per copy (format of 10_profile_dux4_orfs.py)
    orf_contexts.fa, orf_proteins.fa   ORF contexts (-500/+500 bp, transcript orientation) and proteins
    orf_vs_dux4.tsv         blastp of the proteins vs DUX4-FL / DUX4-s (12 columns, see 4.4)
    coding.tsv              coding screen, one row per copy (4.4)
  solve/
    all_terminal_arrays.tsv, alleles_by_contig.tsv, terminal_contigs_telomere_models.tsv,
    array_unit_layers.tsv, upstream_probe_loci.tsv, copies_all.tsv, copies_pas.tsv,
    acrocentric_10q26type_ends.tsv (empty, header only), solve.log
    solve_out/ solved_ends.tsv, unsolved_material.tsv, haplotype_status.tsv, contig_classes.tsv, extra_ends.tsv
```

The files in `solve/` have the names, columns and semantics of the published solve inputs and
outputs (`d4z4_private/workflow/results/allele_reconstruction/`), restricted to the run's labels.

### 4.1 `copies.tsv`

| column | meaning (source script) |
|---|---|
| element_id | `<label>_D4Z4_<n>_<contig>_<start>_<end>_<strand>`; n numbers copies by contig name, then start (03) |
| sample_id, haplotype, label, contig | from the label and the FASTA |
| start, end, genomic_strand | 1-based inclusive genomic interval of the D4Z4refLast hit, strand of the hit (03) |
| sequence_orientation | always `query`: sequences are taken on the copy's strand (reverse-complemented for `-`) |
| length | end - start + 1 |
| class | `complete` if 3,000 <= length <= 3,800 bp, else `partial` (03) |
| ref_start, ref_end | interval of the D4Z4refLast reference covered by the hit (03) |
| dux4_genomic_start, dux4_genomic_end | best-overlapping DUX4 hit clipped to the copy (14); `NA` if none |
| qA_present, qB_present | 1 if a qA / qB hit is assigned to this copy's DUX4 hit: nearest strand-compatible DUX4 hit within 15 kb downstream (04, 131) |
| plam_present | 1 if a pLAM BLAST hit overlaps the copy (best by query cover, overlap, bitscore; 14) |
| plam_repeat_rel_start, plam_repeat_rel_end | pLAM interval in copy coordinates, copy orientation (14) |
| plam_polyA_valid | 1 if AATAAA or ATTAAA occurs in the pLAM interval on the copy's strand, 0 if not, `NA` without pLAM hit (17) |
| plam_polyA_motif, plam_polyA_pos | motif and 1-based position (in the pLAM interval) of the last hexamer found (17) |
| variant_list | NUCmer differences against D4Z4refLast, `pos_ref|alt` comma-separated (`nucmer -l 9 --maxmatch -c 50`, `show-snps -Clr`; 05a) |
| lineage, sublineage | call of the run's taxonomy; `NA` if none |
| conditional_sublineage_assignments | `lineage:sublineage` pairs of the two-pass classifier (core copies) |
| classification_basis | `frozen_empirical_two_pass_core` (copy spans the 646-3,303 core: frozen two-pass naive Bayes), `outside_core_presence_only_projection_unvalidated` (copy does not span the core: presence-only projection), `outside_core_no_informative_marker` |
| profile_status | `frozen_profile_<id>` when the copy's core profile is one of the 32,425 frozen profiles; `new_profile_scored` when its core profile is not frozen and is scored by the frozen models; `outside_core` |

### 4.2 `arrays.tsv` (catalog arrays)

Rule of scripts 20 / 168 / pillar2: copies on one contig, sorted by start, chained while the gap to
the previous copy is <= 10 kb; chains of >= 5 copies are arrays.

| column | meaning |
|---|---|
| array_id, label, contig, contig_length | identifiers |
| start, end, span_bp | first copy start, last copy end, span |
| n_copies, n_copies_ge3100 | copies, copies >= 3,100 bp |
| occupied_bp, intervening_bp | bp covered by copies (merged), span - occupied |
| frac_abutting | fraction of adjacent copy pairs that abut (gap <= 50 bp to the running end of the previous copies) |
| architecture | `juxtaposed` if frac_abutting >= 0.5, else `interleaved` |
| plus_strand, minus_strand | copies per strand |
| dominant_lineage, dominant_lineage_fraction | most frequent lineage among core copies (>= 2 core copies, else `NA`); ties go to the alphabetically first name |
| lineage_composition, sublineage_composition | `name:count` over all copies |
| qA_copies, qB_copies, plam_pas_copies | copies with qA, qB, pLAM PAS (annotation only) |

### 4.3 `placed_ends.tsv`

One row per placed end, from `solve/solve_out/solved_ends.tsv` with annotation columns.

| column | meaning |
|---|---|
| lab | label |
| placement | `4q35` or `10q26` |
| placement_layer | `direct evidence` (the upstream-probe marker call places it) or `elimination` |
| status | `complete`; `joined` (pieces joined by markers and orientation); `multi array, inferred (...)`; `partly solved: ...`; `telomeric end only: ...`; `missing: ...` |
| contigs | contigs of the end, `;`-separated, proximal first |
| unit_size, unit_size_is_lower_bound | number of units at the 3,100-bp convention (complete units + merges of split units); lower bound unless the contig class is C, PD or M |
| units_2500 | the same at the 2,500-bp cut-off |
| distal_type, pas | distal type (qA / qB) and pLAM PAS of the end, rule of `section_allele_numbers.py`: among the end's contigs take the last one with an array carrying a distal probe; on it the distal-most such array (orientation from the upstream-probe strand); `pas` = that array holds >= 1 copy with a pLAM PAS; `distal_type` = qA if pas, else qB if the array has a qB copy, else qA. `NA` if no contig of the end carries a distal probe. Arrays outside the allele (array_unit_layers) are ignored |
| distal_array, distal_qA_copies, distal_qB_copies | the array used, its qA / qB copy counts |
| pas_motifs, pas_element_ids | `motif@position` and element_id of each PAS copy of the distal array |
| array_type_by_contig | L01 majority-vote type per contig: `4-type`, `10-type`, `hybrid` (> 25 % minority), `missing` |
| units_order_by_contig | units per contig in order |
| contig_classes, classes | contig classes: C complete (proximal probe + distal end + telomere >= 500 bp within 1 kb), PD (proximal + distal, no telomere), P proximal only, Dt distal with telomere, D distal, A array only, M no complete unit |
| direct_evidence | locus given by the upstream-probe marker call |
| inverted_copy_by_contig | 4q35 upstream inverted copy present |
| upstream_marker_call | `call(genotype at 2,373/2,989)` per contig; rule {(.,.): 4, (.,C): 10, (G,C): 4}; `none` without probe |
| elimination_support, slot_conflict | solver fields (placement by elimination; conflict between ends) |
| haplotype_status | `solved at 4q35 and 10q26`, `... with extra material`, `solved, a slot without an allele`, `ambiguous` |
| loci_occupied_in_all_assignments, ends_in_haplotype | solver fields |
| span_bp, n_elements, complete_ge3100, partial_lt3100, merges_3100, units_3100, complete_ge2500, partial_lt2500, merges_2500 | unit-counting layers (count_unit_layers.py) |
| window_class, window_reading, pattern_id, p10, scorability, name_class, name_by_rule, name_note, structure_class, distal_variant, sslp_size, D4F104S1 | (0.3.0, last 12 columns) copied from `window_names.tsv`, section 4.6; absent with `--no-window` |

Definitions are those of `d4z4_private/DEFINITIONS.md` (repeat-unit counting, allele
reconstruction, permissive allele).

### 4.4 `coding.tsv` (ORF / PAS coding screen)

One row per copy (as `copies.tsv`). Sources: 10 = `10_profile_dux4_orfs.py`, 18 =
`18_scan_contig_downstream_polya.py`, 116 = `116_build_raw_orf_pas_evidence.py`, 124 =
`124_summarize_human_orf_pas_candidates.py`, K7 = `k7_hd_frame/k7_build.py`, K7R =
`k7_hd_frame/k7_regen.py`. Values are written exactly as the source scripts wrote them.

**ORF (10).** Each DUX4 hit (>= 800 bp, >= 85 % identity, `NW_`/`NT_` dropped) is assigned to the
same-strand copy it overlaps most; per copy the hit with the largest (overlap, alignment length,
identity, bitscore) is kept. This is script 10's own rule, not the script-14 hit of `copies.tsv`.
The ATG and the CDS end are projected from the hit (query 1-1,275, stop codon included), a context of
-500 / +500 bp is cut in transcript orientation (clipped at the contig ends) and translated from the
projected ATG to the first in-frame stop. The ORF id is `<element_id>|DUX4|<hit start>|<hit end>`;
`orfs.tsv` holds the full script-10 table (`orf_status` full_length / premature_stop / extended /
no stop / start_codon_changed / context_too_short against the 424-aa reference). The proteins are
aligned with blastp to DUX4-FL (NP_001292997, 424 aa) and DUX4-s (NP_001350749, 160 aa),
`-max_target_seqs 2`; only DUX4-FL HSPs are used below.

| column | meaning (source) |
|---|---|
| element_id, label, contig, start, end, genomic_strand | the copy |
| stop_genomic_pos | anchor of the PAS window: the end of the copy's best DUX4 CDS alignment in transcript orientation (`dux4_genomic_end` on `+`, `dux4_genomic_start` on `-`; script-14 hit clipped to the copy) (18) |
| window_genomic_start, window_genomic_end | the 1,000 bp after the anchor, genomic coordinates as requested (not clipped at the contig end) (18) |
| window_len_scanned | bases scanned (shorter at a contig end) (18) |
| contig_stop1000_polyA_valid, _motif, _pos_in_window, _dist_from_stop, _genomic_start, _genomic_end | legacy view: most distal canonical (AATAAA) hit (18) |
| contig_stop1000_pas_{canonical,alternative,weak}_count, _hits | every hit per annotation tier (canonical AATAAA; alternative ATTAAA, AGTAAA, CATAAA, TATAAA; weak 13 further hexamers) as `motif@position@genomic start-end`; position 1 = first base after the anchor; `re.finditer` per motif, so overlapping occurrences of the same motif are counted once (18) |
| selected_orf_id, n_projected_orfs | ORF with the best DUX4-FL HSP (bitscore, length, identity); `NA` if the copy has no ORF with a DUX4-FL HSP (116) |
| selected_orf_start_codon, selected_orf_stop_found, selected_orf_status, selected_orf_protein_length_aa | from the ORF table (116) |
| dux4_fl_best_pident, _alignment_length_aa, _orf_alignment_aa, _reference_alignment_aa, _evalue, _bitscore | best DUX4-FL HSP (116) |
| hd1_/hd2_reference_interval_aa, _aa_covered, _coverage_pct, _span_fully_covered | union coverage of HD1 (19-78) and HD2 (94-153) of DUX4-FL by the HSPs (116) |
| both_reference_homeobox_spans_fully_covered | both spans fully covered (116) |
| pas_{canonical,alternative,weak}_count, pas_*_hits, any_recognized_pas_candidate | the script-18 hits as copied by 116 |
| two_homeodomains | both spans covered AND covered by HSP evidence disjoint in ORF coordinates (`pass_disjoint_projected`, K7) |
| cterm_327_424_aa_covered, cterm_405_424_aa_covered, cterm_full | coverage of the C-terminal intervals 327-424 and 405-424; `cterm_full` = both complete (K7) |
| orf_len_aa, orf_class | selected ORF length; `TRUNCATED` < 403, `COMPLETE` 403-424, `READ_THROUGH` > 424 aa (K7R) |
| pas_tier | project tiers over the canonical + alternative hits: `STRONG` (AATAAA or ATTAAA), `ALTERNATIVE_ONLY` (AGTAAA, CATAAA, TATAAA), `WEAK_ONLY`, `NONE` (K7R) |
| pas_position | `pLAM` if a strong or alternative hit lies at 750-780, else `ELSEWHERE`, `NONE` without such hits (K7R) |
| top_hexamer | first strong hit by position, else first alternative hit, `motif@position` (K7R) |
| pas_strong_or_alternative | canonical or alternative annotation-tier hit present (124) |
| full_length | `two_homeodomains`, ORF >= 403 aa (read-through included) and `cterm_full`, regardless of the PAS |
| funnel_two_homeodomains, funnel_strong_or_alternative, funnel_strong, funnel_orf_ge403, funnel_full_length | the published funnel, each step within the previous one: two homeodomains -> strong- or alternative-tier hexamer -> strong-tier hexamer -> ORF >= 403 aa -> both C-terminal intervals |

**PAS anchor.** The window is anchored at the end of the DUX4 alignment, as in the published
analysis (script 18), not at the stop codon of the copy's own ORF. For all 234 full-length
strong-tier candidates of the census the two positions coincide; for an ORF that reads through the
reference stop they do not. The default reproduces the published analysis; no other anchor is
implemented.

### 4.5 `coding_funnel.tsv`

`scope` (`all` or a label), `step` (0-5), `description`, `n`: copies, two homeodomains, strong- or
alternative-tier hexamer, strong-tier hexamer, ORF >= 403 aa, full-length. On the published census
(all assemblies): 242,963 / 42,450 / 2,033 / 978 / 235 / 234.

### 4.6 `window_names.tsv` (0.3.0)

One row per placed end: the proximal window read from sequence and the name given by the published rule.
Source: `project:labels_rebuild_2026-11-03b/labels_rebuild_impl1_2026-11-03b.py` (as run, final; rule change
of 2026-11-03b) and, for the classes, `project:prefinal_2026-11-03/labels/build_label_tables_2026-11-03.py`
(Data S14). Names follow Lemmers et al. 2010 (AJHG); AF1 SM6 and Methods of the paper.

| column | meaning |
|---|---|
| end_id, lab, locus, end_status, contigs | `<lab>|<locus>`; label; `4q35` / `10q26`; solver status; contigs of the end |
| config | allele configuration (section script `config()`): `single homogeneous array of the locus type`, `hybrid array`, `arrays in cis`, `4-type array at 10q26`, `10-type array at 4q35`, `no array` |
| composition, model | of the end, as `TableS_alleles_by_haplotype_solved.tsv`: a complete end from its own arrays (outside_allele excluded; `one array` / `multi array, same|opposite orientation`; call of the array, `hybrid` if any array is hybrid, else the common call or `different type`); otherwise model from the status (`multi array, inferred`, `no complete unit`, `one array`) and composition from the 4-type / 10-type votes of its contigs (`hybrid` when the minority exceeds 25 %, `missing` with < 2 votes) |
| structure_class | in-silico BlnI / XapI reading: BlnI call per site = the 6 nt before `CCCGGTGAGAGA` are `CCTAGG` (B+) or not (B-); XapI = `CCGTGAAATT` followed by C/T (X+) or A/G (X-), copy positions 900-2,500. Unit 1 = the first copy after the window (copies on the window contig starting >= window end - 30, by ascending coordinate) plus the second copy up to its first XapI site. 4q35: `standard` (no B+ in the array), `H` (unit 1 B+ and the array has X+ or B-), `Hi` (unit 1 B-, B+ elsewhere); 10q26: `standard` (unit 1 B+, no X+ and no B-), `H` (unit 1 B+ otherwise), `T` (unit 1 B-, no B+). Otherwise `no published class: ...` or `undetermined: ...` (no array, no probe window, fewer than two copies after the window, unit-1 BlnI site not anchored) |
| B1, B1_anchor, X1 | unit-1 BlnI call and whether a site was anchored; XapI call of the second copy (`no XapI anchor`) |
| nBpos, nBneg, nXpos, nXneg, n_elements | BlnI / XapI calls summed over every copy inside the end's arrays; number of those copies |
| distal_qA_hits, distal_qB_hits, distal_variant | qA / qB copies of the distal-most distal array (choice as `placed_ends.distal_array`); `B` if qB > 0, else `A` if qA > 0, else `missing` |
| distal_type, pas | as `placed_ends.tsv` (section rule; empty without a distal array) |
| prox_contig, window_locus, probe_loci_on_contig | first contig of the end carrying an upstream-probe locus; its first locus (catalogue order) = the window; loci on that contig |
| window_bp, probe_aligned | window length; probe intervals aligned by NUCmer (`start-end`, Lemmers 2010 probe coordinates) |
| primer_hits, primer_mismatches | `F<n> R<n>`: hits of GGTGGAGTTCTGGTTTCAGC and of the reverse complement of CCTGTGCTTCAGAGGCATTTG with <= 2 mismatches, none in the five 3' bases; mismatches of the product's primers |
| sslp_status | `ok` (each primer exactly once, reverse after forward, product inside an aligned interval, no N), `no product`, `N in product`, `product outside aligned interval` |
| amp_len, ins8, sslp_size | product length; `+` if CTAGTGGG precedes CAAGGATCC; size = length + 1 with the insertion (the published sizes) |
| sslp_composition | `CA1 n A|C CA2 n G|T CT a/b/c ins8 +|-` (and `spacer C>x`), parsed from the product; `unparsed` |
| D4F104S1, D4F104S1_observed | the 15 positions 3,224-3,611 of the probe (AF117653 4,409-4,796 minus 1,185): base read, `-` deleted, `n` outside every aligned interval; True when no `n` |
| window_scorable | window, SSLP `ok` and all 15 positions observed |
| window_class | `one published name`, `several names, one chromosome`, `several names, both chromosomes`, `no published sequence`, `window not read in full`, `no window` |
| window_reading, window_reading_rows | the Fig. 4 names (and rows) with the same SSLP size and the same 15-position D4F104S1; names of 4 first, `/`-joined |
| window_shared_both_chromosomes, window_chromosome_claim, window_letter_claim | the reading names both chromosomes; the chromosome / distal letter all its names share |
| letter_agrees, chromosome_agrees_locus, chromosome_agrees_arraytype | `yes` / `no` when scored (letter vs distal_variant; chromosome vs locus; vs 4-type / 10-type composition), empty otherwise |
| pattern_key, pattern_id, p10 | `size|D4F104S1` of a complete window; id of the census pattern table (P01-P28, by census frequency; empty for a pattern not in the census); P10 = 159 bp on the 10B161T / 4B163 D4F104S1 |
| scorability | `scorable` or `not scorable: no probe window | SSLP <status> | distal variant missing | structure class <reason>` (D4F104S1 completeness is not required, 2026-11-03b) |
| name_class | `published name`, `name never published`, `no published class: arrays in cis`, `not named: no assembled distal end`, `not named: no probe window`, or the scorability reason |
| name_note | `D4F104S1 requirement dropped for the name: window not fully observed` when that applies |
| name_by_rule | chromosome (4 / 10) + distal variant + SSLP size + suffix (4q35: none / H / Hi; 10q26: none / H / T); `... (<class>)` when the structure has no published class |
| label_status, published_label | whether the name is one of the 33 published names |
| nearest_published, nearest_differences | for a name never published: the published names with fewest differing fields, then nearest size, and the differences |
| sequence_tier, sequence_check, sequence_differences | for a published name: the window against the Fig. 4 rows of that name (`matches <row>`, `differs`, `no published sequence`, `not compared: D4F104S1 not fully observed` - the letter needs all 15 positions); differences per element / position |
| amp_seq | the SSLP product |

`assemblies/<label>/window_markers.tsv` holds the window markers of every upstream-probe locus (`locus_id`
= `<sample>_<haplotype>_<contig>_<start>_<end>_<strand>`, then the columns above from window_bp to
D4F104S1_observed, with the SSLP elements CA1, s1571, CA2, s1595, CT1, CT2, CT3, spacer_1635, parse);
`assemblies/<label>/copies.fa.gz` the copy sequences in copy orientation.

The census pattern ids and the Fig. 4 transcription are frozen tables (`window/` folder, section 1). The
restricted-census numbers of the paper (letter 405/407, chromosome 526/527) score the window reading
against `distal_type` with the section script; they are study-level numbers and are not written by the tool
(`tests/window_census.py` recomputes them).


## 5. Taxonomy

d4z4call uses the lineage taxonomy of the paper for copies, arrays and the L01 majority vote of the
solve: 25 lineages cut from the sequence-only dendrogram of the catalogue, 15 major lineages (L01-L15)
and 10 minor lineages (l16-l25), with 149 sub-lineages. Copies in the classifier core receive the
frozen two-pass naive Bayes calls; copies outside the core receive a presence-only projection
(`classification_basis`). The taxonomy is recorded in `run.json`.

## 6. Running on the frg cluster (Slurm)

- Env: `project:envs/d4z4call` (built from `environment.yml`; python 3.12.16, pandas 2.3.3,
  BLAST+ 2.17.0, MUMmer 3.23). `module` does not exist in batch shells: put the env on PATH.
- Package root (staging, not committed): `project:d4z4call_2026-12-02`.
- Assemblies: `project:workflow/fastas/` (read-only; never copy).
- Partition `rio`. Measured peak memory is 1.3 GB per assembly, so 8 CPUs / 6 GB should suffice for one
  assembly (not tested); the validation used 16 CPUs / 24 GB for two concurrent streams. Login node: 1 GB / 30 CPU-min per process, so run everything in jobs.

```bash
#!/bin/bash
#SBATCH --partition=rio
#SBATCH --cpus-per-task=8
#SBATCH --mem=6G
#SBATCH --time=60
set -eo pipefail
R=project:d4z4call_2026-12-02
export PATH=project:envs/d4z4call/bin:$PATH
export PYTHONPATH=$R PYTHONDONTWRITEBYTECODE=1
python3 -m d4z4call run -i project:workflow/fastas/HG00097_hap1_hprc_r2_v1.0.1.fa.gz \
    -l HG00097_hap1 -o $HOME/d4z4call_out/HG00097_hap1 -t 8 --tmp ${TMPDIR:-/tmp}
```

Coding screen of the whole census from the published blastn outputs (one job, one node):
`CODE=<package root> OUT=<dir> bash validation/coding_2026-12-03/run_census.sh` (48 CPUs / 160 GB
requested, 44 assemblies in parallel, 6-13 min; peak 0.85 GB per process).

Write outputs outside the project directories.

## 7. Tests and validation

All tests read published tables of the project (`project:`; the absolute paths are hard-coded at the top of each script). Run them as Slurm jobs (memory > 1 GB) with the
env on PATH and `PYTHONPATH=<package root>`.

| test | command | checks | time |
|---|---|---|---|
| classifier tables | `python tests/test_classifier_tables.py reference v3` | scoring path for new profiles reproduces all 32,425 frozen profile calls | table build 679 s when `classifier_tables.pkl.gz` is absent; with the cache, loading only |
| catalogue classification | `python tests/test_classify_catalogue_v3.py reference` | v3 lineage, sub-lineage, basis, conditional assignments and unique call of all 242,963 catalogue copies against the project's v3 classification | about 1 min |
| terminal layer and solve | `python tests/test_terminal_v3.py <outdir> reference` | catalogue copies classified by the tool, solve inputs rebuilt and solved; every column of the solve inputs and outputs vs published; writes `<outdir>/v3_vs_published_all_fields.tsv` | 2 min 50 s |
| end-to-end | `bash validation/run_validation_v020.sh` inside a Slurm job (16 CPUs / 24 GB) | 10 haplotypes, `tests/validate_run.py` | ~8 min |
| window rules | `python tests/test_window_rules.py` (or pytest) | primer rule, 8-nt insertion, product checks, D4F104S1 observed / deleted / substituted, vote and configuration, structure classes, 11-03b rule, on synthetic windows | 1 s |
| window, census | `python tests/window_census.py [--state 2026-11-03\|current] --out r.tsv` (pytest: `tests/test_window_census.py`) | 941 loci and 920 placed ends from the published inputs, no BLAST / NUCmer, against impl1, Data S14 and the published numbers | about 1 min |
| window, end to end | `bash validation/run_validation_window_030.sh <package root> <new scratch dir>` inside a Slurm job (16 CPUs / 24 GB) | the above, the ten haplotypes from FASTA, `validate_run.py`, `tests/window_compare_run.py`, `validation/compare_default_outputs.py` (0.2.0 outputs unchanged), resume path | ~25 min |
| coding, unit | `python tests/test_coding.py` (or pytest) | translation, ORF classes, projection, script-10 hit rule, PAS hexamer scan and window, disjoint homeodomains, project PAS tiers, funnel; synthetic inputs | < 1 s |
| coding, census | `CODE=<root> OUT=<dir> bash validation/coding_2026-12-03/run_census.sh` in a Slurm job | `d4z4call coding` on all 464 assemblies, then `tests/validate_coding.py`: every published ORF / blastp / PAS / evidence file and the K7 tables, per copy | 6-13 min + comparison |
| coding, end-to-end | `CODE=<root> OUT=<dir> bash validation/coding_2026-12-03/run_validation_assemblies.sh` in a Slurm job (40 CPUs / 48 GB) | `d4z4call run` from FASTA on the 14 validation haplotypes; `validate_run.py` (122 checks), `validate_coding.py --per-label-only`, md5 of the 0.2.0 outputs | ~10 min |
| comparison only | `python tests/validate_run.py <run>/combined <report.tsv>` | 122 checks against the published tables, restricted to the run's labels; taxonomy read from run.json | < 1 min |

`tests/validate_run.py` only knows the published labels: on assemblies outside the 464 it reports
every row as `only_run`. `validation/assemblies.tsv` lists the ten validation haplotypes.

Expected results against the published tables: 122/122 identical on the ten validation haplotypes
and on four further ones (`validation/VALIDATION.md`).
Window (0.3.0): every cell of the 2026-11-03b tables on the census state 2026-11-03; on the current tables
only the copy counts of HG00126_hap2 and HG03583_hap2 4q35 differ (VALIDATION.md, section 0.3.0).

## 8. Rebuilding the reference bundle

```bash
python tools/build_reference.py <out_reference_dir>
```

Copies the frozen files (queries, Lemmers probe, core marker index, lineage model v3) from
the project trees without editing them, writes `MANIFEST.tsv` (source path, bytes, md5 of every
file), then precomputes `classifier_tables.pkl.gz` (~11 min). If the pickle is absent, `Classifier`
rebuilds it on first use. The window tables (`reference/window/`) are kept in git, not built here.

## 9. Package layout

```
d4z4call/          scan.py (01-04, 14, 17, 131, upstream probe), profiles.py (05a, marker call),
                   window.py (window markers, structure class, name, window reading: labels_rebuild 11-03b),
                   coding.py (10, blastp, 18, 116, 124, k7_build, k7_regen), data/dux4_protein.fa,
                   classify.py (27, 72, 79, 80, 115), arrays.py (20, 168, pillar2), terminal.py (135 and
                   builders of the solve inputs), pipeline.py (stages, solve, report), cli.py,
                   vendored/solve_haplotypes.py (2 marked changes), vendored/count_unit_layers.py (unchanged)
reference/         frozen bundle + MANIFEST.tsv
tests/             section 7
tools/             build_reference.py
validation/        assemblies.tsv, run drivers, reports, VALIDATION.md
v3_test/           output of tests/test_terminal_v3.py
README.md, MANUAL.md, METHODS.md, CHANGELOG.md, environment.yml, pyproject.toml
```

## 10. Troubleshooting

| symptom | cause |
|---|---|
| `ModuleNotFoundError: pandas` in a job | env not on PATH; compute-node `python3` has no pandas |
| `--resume: OUT was scanned with taxonomy ...` | OUT was written by a 0.1.0 run; use a new OUT |
| `makeblastdb` taxid2offset error | two jobs writing the same database name; give each `--tmp` its own directory |
| everything `only_run` in validate_run.py | labels not in the published census |
| different lineage names from a published table | taxonomy mismatch (section 5) |
| `window reference not found` | give `--window-reference DIR` or `$D4Z4CALL_WINDOW_REFERENCE`, or use `--no-window` |
| `blastp not found on PATH` | BLAST+ without blastp; 0.3.0 needs blastp for the coding screen (or `--skip-coding`) |
