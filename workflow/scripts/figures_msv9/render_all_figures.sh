#!/usr/bin/env bash
# Redraw every main and supplementary figure of the article from the plot tables in this repository.
# Requirements: the conda environment workflow/envs/d4z4_figures.yml, active (Rscript on PATH).
# Main figures are written to out/ in this directory; each supplementary figure to the out/ folder of
# its build directory (Fig. S18: next to its script). SUPP_FIGURE_NUMBER_MAP.tsv lists the script and
# output of every article figure.
set -euo pipefail
cd "$(dirname "$0")"
for s in fig1_msv9.R fig2_msv9.R fig3_msv9.R fig4_msv9.R fig5_msv9.R figS3_msv9.R figS7_msv9.R; do
  echo "== $s"; Rscript "$s" < /dev/null > /dev/null
done
SUPP=(
  "FigS1__build_S1/v2|figS1.R|Fig. S1"
  "FigS2__build_S2/v2|figS2.R|Fig. S2"
  "FigS4__build_S6/final_2026-11-03/v2|figS6.R|Fig. S4"
  "FigS6__build_S8|figS8.R|Fig. S6"
  "FigS7__build_S9/v2|figS9.R|Fig. S7"
  "FigS8__build_S10/v2|figS10.R|Fig. S8"
  "FigS9__build_S12/v2_notext|figS12.R|Fig. S9"
  "FigS10__build_S14/v2|figS14.R|Fig. S10"
  "FigS13__build_S4/v2|figS4.R|Fig. S13"
  "FigS14__build_S15/v2|figS15.R|Fig. S14"
  "FigS15__build_S5|figS5.R|Fig. S15"
  "FigS17__build_S_spacer_annotation_layers/v2_notext|figS_spacer_annotation_layers.R|Fig. S17"
  "FigS18__build_S13/final_2026-11-02/figS13|figS13_2026-11-02.R|Fig. S18"
  "FigS19__build_S11/v2_notext|figS11.R|Fig. S19"
)
for e in "${SUPP[@]}"; do
  IFS='|' read -r dir script fig <<< "$e"
  echo "== $fig ($dir/$script)"
  ( cd "supplementary/$dir" && mkdir -p out && Rscript "$script" < /dev/null > /dev/null )
done
echo "all figures drawn"
