# d4z4-pangenome

Software, figure code and plot tables for **"The D4Z4 repeat family across the human pangenome and apes refines the model of the FSHD locus"** (V. Salsi, S. Pini, A. Canevotti, C. Merli, D. S. Horner, G. Pesole, R. Tupler, M. Chiara; submitted).

Archived release: https://doi.org/10.5281/zenodo.24794904

d4z4call reproduces the human census results from the assemblies (copies, lineages, arrays, placed 4q35 and 10q26 ends, window names and the coding screen), and every figure redraws from its plot tables. The data are in Additional files 2–3 of the article and on Zenodo.

## 1. The tool: d4z4call

`tools/d4z4call/` contains **d4z4call 0.3.0**, a prototype command-line tool that applies the pipeline of the paper to a human haplotype assembly (one FASTA = one haplotype). For each assembly it returns:

- the D4Z4-like copies and their lineage and sub-lineage calls under the taxonomy of the paper;
- the tandem arrays and their architecture;
- the placed 4q35 and 10q26 ends, with unit count, distal type (qA / qB), pLAM polyadenylation signal and upstream-marker call;
- the reading of the proximal window of each placed end (SSLP product, D4F104S1, in-silico BlnI / XapI structure) and the haplotype name it supports;
- the DUX4 open-reading-frame and polyadenylation-signal screen of every copy, with the funnel of the paper.

```bash
cd tools/d4z4call
conda env create -f environment.yml && conda activate d4z4call
pip install -e .                                   # provides the `d4z4call` command
# reference bundle (70 MB, not stored in git): download d4z4call_reference_0.3.0.tar.gz
# from the Zenodo record of this release (link above), then
tar xzf d4z4call_reference_0.3.0.tar.gz            # creates reference/ next to the package
d4z4call run -i HG002_mat.fa.gz -l HG002_mat -o out/ -t 8
d4z4call run -i assemblies.tsv -o out/ -t 8        # fasta<TAB>label, one haplotype per row
```

Main outputs: `placed_ends.tsv` (one row per placed 4q35 / 10q26 end), `window_names.tsv` (window reading and name per end), `arrays.tsv` (every array), `coding.tsv` and `coding_funnel.tsv` (coding screen), and `assemblies/<label>/copies.tsv` (every copy). Every column is described in `tools/d4z4call/MANUAL.md`.

What it reproduces: on ten HPRC haplotypes with a known solution, run from FASTA, all 122 compared values are identical to the published tables; the classifier reproduces the lineage calls of all 242,963 catalogued copies; the window reading reproduces the published names and window classes of all 920 placed ends; the coding screen reproduces the published funnel (242,963 copies to 234 full-length candidates) and every per-copy ORF, blastp and polyadenylation-signal value of the 464 assemblies. Details in `tools/d4z4call/validation/VALIDATION.md`. A run takes about 95 s and 1.3 GB per haplotype at 8 threads.

Scope: a prototype for human assemblies. Every rule and threshold is the one of the paper; the tool has not been evaluated on assemblies outside the HPRC set. Further documentation: `tools/d4z4call/README.md`, `MANUAL.md`, `METHODS.md`, `CHANGELOG.md`.

## 2. The figures

`workflow/scripts/figures_msv9/` contains the scripts that draw every main and supplementary figure and the plot tables they read (`plot_data/`, and one directory per supplementary figure). Every figure can be redrawn from these tables, without the assemblies:

```bash
conda env create -f workflow/envs/d4z4_figures.yml
conda activate d4z4_figures
bash workflow/scripts/figures_msv9/render_all_figures.sh
```

Main figures are written to `workflow/scripts/figures_msv9/out/`, each supplementary figure to the `out/` folder of its build directory; `workflow/scripts/figures_msv9/SUPP_FIGURE_NUMBER_MAP.tsv` lists the script and output of every article figure. Build-directory and file names keep the numbering of 2 November 2026.

Each figure script gives a reproducible PNG when run on its own; in batch runs one or two supplementary PNGs (Fig. S1, S8 or S14 in our runs) can differ at the pixel level (anti-aliasing), and PDFs differ in embedded metadata.

## 3. The data

The catalogue of all 242,963 D4Z4-like copies in the 463 HPRC Release 2 haplotype assemblies and T2T-CHM13 (coordinates, lineage and sub-lineage calls, arrays, terminal-array membership, allele locus and in-silico restriction calls), with its README, and the d4z4call reference bundle are archived on Zenodo: https://doi.org/10.5281/zenodo.24794904 (CC BY 4.0).

No sequence data is redistributed. `data/sources.tsv` lists every assembly FASTA file and dataset used, with accession or source path, release or date tag, and URL; `data/sources_with_evidence.tsv` adds the provenance of each value. Data sources:

- Human Pangenome Reference Consortium Release 2 (463 haplotype assemblies, 232 individuals)
- T2T-CHM13 v2.0
- Complete ape genomes (T2T Primates) and the rhesus macaque reference T2T-MMU8 v2.0
- Public Pore-C, Omni-C and Hi-C data for HG002, CHM13hTERT and a chimpanzee cell line


## Licence

Code (d4z4call, figure scripts): MIT License, see `LICENSE`. Copyright (c) 2026 Matteo Chiara.

Data tables (plot tables under `workflow/scripts/figures_msv9/`, files under `data/`): Creative Commons Attribution 4.0 International (CC BY 4.0), see `LICENSE-DATA`.

The copy catalogue and the d4z4call reference bundle on Zenodo (https://doi.org/10.5281/zenodo.24794904) are released under CC BY 4.0.

No sequence data is redistributed; the assemblies and contact datasets remain under the terms of their original providers (see `data/sources.tsv`).

## Citation

If you use d4z4call, the figure code or the data tables, please cite the article and the archived release:

Salsi V, Pini S, Canevotti A, Merli C, Horner DS, Pesole G, Tupler R, Chiara M. The D4Z4 repeat family across the human pangenome and apes refines the model of the FSHD locus. Submitted.

Chiara M. d4z4-pangenome: the d4z4call tool, figure code and data tables (release msv9-submission). Zenodo. 2026. https://doi.org/10.5281/zenodo.24794904

Machine-readable metadata are in `CITATION.cff`.

## Contact

Matteo Chiara, matteo.chiara@unimi.it
