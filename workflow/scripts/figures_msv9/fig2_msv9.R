#!/usr/bin/env Rscript
# Figure 2 (main), redraw 2026-11-02.
# Two architectures of D4Z4-like repeat arrays in the human pangenome.
#
# Inputs: plot_data/ written by fig2_2026-11-02_prep.py (every quoted number is
# asserted there and listed in plot_data/fig2_numbers_2026-11-02.tsv). This script
# re-asserts the numbers the figure draws, so a changed table stops the render.
# Usage:  Rscript fig2_2026-11-02.R <output_dir>
# House style: workflow/scripts/figures_draft/style_d4z4.R (no colour or size is
# hard-coded here except the light-grey "total" fill and the schematic backbone).

args <- commandArgs(trailingOnly = TRUE)
OUTDIR <- if (length(args) >= 1) args[1] else "out"
PD <- "plot_data/fig2"
source("style_d4z4.R")
suppressPackageStartupMessages({
  library(patchwork); library(grid); library(dplyr); library(scales)
})

ann <- pt2mm(d4z4_pt$annotation)          # 7 pt
col_total <- "#E3E3E3"                     # denominator bars (a)
col_backbone <- "#7F7F7F"                  # schematic chromosome line (a)
col_l01 <- fig1_colours$l01               # paper-wide L01 colour (= juxtaposed red)
col_jux <- col_architecture[["juxtaposed"]]
col_int <- col_architecture[["interleaved"]]
col_disp <- col_architecture[["unclustered"]]
rd <- function(f) read_plot_data(file.path(PD, f))
chk <- function(cond, msg) if (!isTRUE(cond)) stop("assertion failed: ", msg)

base_th <- theme_d4z4_draft() +
  theme(plot.margin = margin(1.5, 1.5, 1.5, 1.5, "mm"))

# ============================================================ a: architecture model and counts
fa  <- rd("fig2_a_architecture_counts.tsv")
su  <- rd("fig2_a_schematic_units.tsv")
FA  <- split(fa, fa$architecture)          # named by architecture
chk(FA$juxtaposed$n_arrays == 1157 && FA$interleaved$n_arrays == 16806, "a: arrays per architecture")
chk(all(fa$n_total_hprc_arrays == 17963), "a: total HPRC arrays")
chk(FA$juxtaposed$n_l01_dominated == 1154 && FA$interleaved$n_l01_dominated == 0, "a: L01-dominated")
chk(max(su$end_bp[su$architecture == "juxtaposed"]) == 19062 &&
    max(su$end_bp[su$architecture == "interleaved"]) == 37362, "a: schematic spans")
chk(all(table(su$architecture) == 6), "a: six units drawn")

XS <- c(-1.6, 39.0)                         # common kb scale for both schematics
a_lab_th <- theme(axis.text.y = element_text(size = d4z4_pt$axis_title, colour = col_text,
                                             hjust = 1, margin = margin(r = 1.5, unit = "mm")))
schematic <- function(arch, colour, scalebar = FALSE) {
  d <- su[su$architecture == arch, ]
  bb <- data.frame(x = min(d$start_bp) / 1e3 - 1.2, xend = max(d$end_bp) / 1e3 + 1.2)
  p <- ggplot() +
    geom_segment(data = bb, aes(x = x, xend = xend, y = 0, yend = 0),
                 colour = col_backbone, linewidth = d4z4_lw$data) +
    geom_rect(data = d, aes(xmin = start_bp / 1e3, xmax = end_bp / 1e3, ymin = -0.5, ymax = 0.5),
              fill = colour, colour = "white", linewidth = 0.45 / pt_per_mm)
  if (scalebar) {
    p <- p +
      annotate("segment", x = 33, xend = 38, y = 0, yend = 0,
               colour = col_text, linewidth = d4z4_lw$data) +
      annotate("text", x = 35.5, y = 0.42, label = "5 kb", size = ann, vjust = 0,
               colour = col_text)
  }
  p + scale_x_continuous(limits = XS, expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.75, 1.15), breaks = 0, labels = arch, expand = c(0, 0)) +
    theme_void(base_family = d4z4_font) + a_lab_th +
    theme(axis.text.y = element_text(colour = colour, face = "bold", size = d4z4_pt$axis_title,
                                     hjust = 1, margin = margin(r = 1.5, unit = "mm")),
          plot.margin = margin(0.5, 1.5, 0.5, 1.5, "mm"))
}
bar_count <- function(arch, colour) {
  d <- FA[[arch]]
  ggplot(d) +
    geom_rect(aes(xmin = 1, xmax = n_total_hprc_arrays, ymin = -0.42, ymax = 0.42), fill = col_total) +
    geom_rect(aes(xmin = 1, xmax = n_arrays, ymin = -0.22, ymax = 0.22), fill = colour) +
    scale_x_log10(limits = c(1, 3e4), breaks = 10^(0:4), labels = lab_comma, expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.5, 0.5), breaks = 0, labels = "arrays", expand = c(0, 0)) +
    base_th + a_lab_th +
    theme(axis.title = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(0.3, 1.5, 0.8, 1.5, "mm"))
}
bar_pct <- function(arch) {
  d <- FA[[arch]]
  p <- ggplot(d) +
    geom_rect(aes(xmin = 0, xmax = 100, ymin = -0.42, ymax = 0.42), fill = col_total) +
    geom_rect(aes(xmin = 0, xmax = pct_l01_dominated, ymin = -0.22, ymax = 0.22), fill = col_l01)
  if (d$pct_l01_dominated == 0) {
    p <- p + geom_point(aes(x = 0, y = 0), colour = col_l01, size = 1.3)
  }
  p + scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.5, 0.5), breaks = 0, labels = "% L01", expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    base_th + a_lab_th +
    theme(axis.title = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(0.3, 1.5, 0.8, 1.5, "mm"))
}
pa <- wrap_plots(
  plot_spacer(),                             # keeps the panel letter clear of the first label
  schematic("juxtaposed", col_jux, scalebar = TRUE), bar_count("juxtaposed", col_jux), bar_pct("juxtaposed"),
  plot_spacer(),
  schematic("interleaved", col_int), bar_count("interleaved", col_int), bar_pct("interleaved"),
  ncol = 1, heights = c(0.32, 0.9, 1, 1, 0.35, 0.9, 1, 1))
panel_a <- wrap_elements(full = pa)

# ============================================================ b: three chromosome-level haplotypes
bp <- rd("fig2_b_array_positions.tsv")
bl <- rd("fig2_b_chromosome_lengths.tsv")
chk(sum(bp$class_t050 == "juxtaposed") == 6 && sum(bp$class_t050 == "interleaved") == 108, "b: 6 + 108")
chk(nrow(bl) == 24, "b: 24 chromosome lines")
CHR <- c("chr1", "chr4", "chr10", "chr13", "chr14", "chr15", "chr21", "chr22")
OFF <- c(T2T = 0.27, hg002v1.1_mat = 0, hg002v1.1_pat = -0.27)
yb <- function(chrom, label) (length(CHR) + 1 - match(chrom, CHR)) + OFF[label]
bp$y <- yb(bp$contig_chrom, bp$label); bl$y <- yb(bl$contig_chrom, bl$label)
bp$arch <- factor(bp$class_t050, levels = c("juxtaposed", "interleaved"))
bp <- bp[order(bp$arch == "juxtaposed"), ]
loc <- bl %>% filter(contig_chrom %in% c("chr4", "chr10")) %>% group_by(contig_chrom) %>%
  summarise(x = max(contig_length) / 1e6, .groups = "drop") %>%
  mutate(y = length(CHR) + 1 - match(contig_chrom, CHR),
         lab = ifelse(contig_chrom == "chr4", "4q35", "10q26"))
panel_b <- ggplot() +
  geom_segment(data = bl, aes(x = 0, xend = contig_length / 1e6, y = y, yend = y),
               colour = "#D0D0D0", linewidth = 1.0) +
  geom_point(data = bp, aes(array_start / 1e6, y, colour = arch), size = 1.1, alpha = 0.9, stroke = 0) +
  geom_text(data = loc, aes(x + 5, y, label = lab), hjust = 0, size = ann, colour = col_jux) +
  scale_colour_manual(values = c(juxtaposed = col_jux, interleaved = col_int), name = NULL,
                      guide = guide_legend(override.aes = list(size = 1.8, alpha = 1))) +
  scale_x_continuous(name = "position on the chromosome (Mb)", breaks = seq(0, 250, 50),
                     limits = c(0, 262), expand = expansion(mult = c(0.01, 0))) +
  scale_y_continuous(breaks = length(CHR):1, labels = CHR, limits = c(0.55, length(CHR) + 0.45),
                     expand = c(0, 0)) +
  base_th +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        legend.position = "inside", legend.position.inside = c(1, 0.05),
        legend.justification = c(1, 0), legend.key.size = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = d4z4_pt$legend_text))

# ============================================================ c: copies per haplotype
cc <- rd("fig2_c_copies_per_haplotype.tsv")
cs <- rd("fig2_c_summary.tsv")
chk(all(table(cc$class) == 463), "c: 463 haplotypes per class")
chk(all(cs$median == c(53, 400, 70)) && all(cs$min == c(15, 177, 38)) && all(cs$max == c(163, 632, 126)),
    "c: medians and ranges")
LV <- c("juxtaposed", "interleaved", "dispersed")
cc$class <- factor(cc$class, levels = LV)
panel_c <- ggplot(cc, aes(class, copies)) +
  geom_point(aes(colour = class), position = position_jitter(width = 0.22, height = 0, seed = 1),
             size = 0.55, alpha = 0.35, stroke = 0) +
  geom_boxplot(width = 0.45, outlier.shape = NA, fill = NA, linewidth = d4z4_lw$data, colour = col_text) +
  scale_colour_manual(values = c(juxtaposed = col_jux, interleaved = col_int, dispersed = col_disp),
                      guide = "none") +
  scale_y_log10(name = "D4Z4-like copies per haplotype", labels = lab_comma,
                limits = c(10, 1000), breaks = c(10, 30, 100, 300, 1000)) +
  base_th + theme(axis.title.x = element_blank(),
                  panel.grid.major.y = element_line(colour = "#E6E6E6", linewidth = 0.25 / pt_per_mm))

# ============================================================ d: copies per individual by macro-population
dd <- rd("fig2_d_copies_per_individual.tsv")
kw <- rd("fig2_d_kruskal_wallis.tsv")
POPS <- c("AFR", "EUR", "SAS", "AMR", "EAS")
chk(nrow(dd) == 2 * 230 && length(unique(dd$sample_id)) == 230, "d: 230 individuals")
chk(all(table(dd$superpopulation_code[dd$architecture == "juxtaposed"])[POPS] == c(70, 30, 36, 44, 50)), "d: n per group")
jm <- tapply(dd$copies[dd$architecture == "juxtaposed"], dd$superpopulation_code[dd$architecture == "juxtaposed"], median)
chk(all(jm[POPS] == c(134, 117, 111.5, 104.5, 80)), "d: juxtaposed medians")
st <- function(m) kw$asterisks[kw$metric == m & kw$control == "none"]
chk(st("jux_n_copies") == "***" && st("int_n_copies") == "*", "d: asterisks")
dd$pop <- factor(dd$superpopulation_code, levels = POPS)
pop_plot <- function(arch, colour, ylab, stars, breaks, lims) {
  d <- dd[dd$architecture == arch, ]
  ggplot(d, aes(pop, copies)) +
    geom_point(position = position_jitter(width = 0.24, height = 0, seed = 3),
               colour = colour, size = 0.8, alpha = 0.55, stroke = 0) +
    geom_boxplot(width = 0.55, outlier.shape = NA, fill = NA, linewidth = d4z4_lw$data, colour = col_text) +
    annotate("text", x = 3, y = lims[2], label = stars, vjust = 1, size = pt2mm(9), colour = col_text) +
    scale_y_continuous(name = ylab, labels = lab_comma, breaks = breaks, limits = lims,
                       expand = expansion(mult = c(0.02, 0))) +
    base_th + theme(axis.title.x = element_blank(),
                    panel.grid.major.y = element_line(colour = "#E6E6E6", linewidth = 0.25 / pt_per_mm))
}
chk(max(dd$copies[dd$architecture == "juxtaposed"]) < 300 && min(dd$copies[dd$architecture == "interleaved"]) > 400 &&
    max(dd$copies[dd$architecture == "interleaved"]) < 1150, "d: axis limits contain the data")
pd_j <- pop_plot("juxtaposed", col_jux, "juxtaposed copies\nper individual", st("jux_n_copies"),
                 seq(0, 300, 100), c(0, 320))
pd_i <- pop_plot("interleaved", col_int, "interleaved copies\nper individual", st("int_n_copies"),
                 seq(400, 1100, 200), c(400, 1200))
# MSv9: panel d keeps only the juxtaposed sub-panel; the interleaved sub-panel (pd_i)
# moves to Fig. S3c, which is rendered by figS3_msv9.R from the same plot_data.
panel_d <- wrap_elements(full = pd_j)

# ============================================================ e: internal composition (full catalog)
e <- rd("fig2_e_array_composition.tsv")
chk(nrow(e) == 18001 && sum(e$group == "L01-dominated") == 1156 && sum(e$group == "other") == 16845, "e: counts")
chk(min(e$mean_repeat_to_consensus_identity) >= 0.90, "e: y floor")
e$group <- factor(e$group, levels = c("L01-dominated", "other"))
# L01-dominated drawn first, 'other' on top: the four non-L01 arrays that are pure for
# one major lineage sit at (100%, ~100%) and would otherwise be hidden under the L01 cloud.
e <- e[order(e$group == "other"), ]
chk(sum(e$group == "other" & e$dominant_major_lineage_fraction == 1) == 4, "e: four non-L01 pure arrays")
set.seed(2)
e$xj <- e$dominant_major_lineage_fraction + runif(nrow(e), -0.006, 0.006)
panel_e <- ggplot(e, aes(xj, mean_repeat_to_consensus_identity, colour = group)) +
  geom_point(size = 0.45, alpha = 0.3, stroke = 0) +
  scale_colour_manual(values = c(`L01-dominated` = col_l01, other = col_int), name = NULL,
                      guide = guide_legend(override.aes = list(alpha = 1, size = 1.8))) +
  scale_x_continuous(name = "fraction of units of the dominant major lineage",
                     breaks = c(0.25, 0.5, 0.75, 1), labels = percent_format(accuracy = 1),
                     limits = c(0.09, 1.015), expand = c(0, 0)) +
  scale_y_continuous(name = "mean identity of units\nto the array consensus",
                     breaks = seq(0.90, 1.00, 0.02), labels = percent_format(accuracy = 1),
                     limits = c(0.899, 1.002), expand = c(0, 0)) +
  base_th +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1), legend.key.size = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = d4z4_pt$legend_text))

# ============================================================ f: single-sub-lineage L01 arrays
f <- rd("fig2_f_l01_single_sublineage.tsv")
chk(sum(f$n_arrays) == 1156 && sum(f$n_single) == 634, "f: totals")
chk(f$n_single[f$dominant_sublineage == "L01.s01"] == 534 && f$n_arrays[f$dominant_sublineage == "L01.s01"] == 560, "f: L01.s01")
f$sub <- factor(f$dominant_sublineage, levels = rev(f$dominant_sublineage))
panel_f <- ggplot(f, aes(pct_single, sub)) +
  geom_col(width = 0.66, fill = col_l01) +
  geom_point(data = f[f$n_single == 0, ], aes(x = 0, y = sub), colour = col_l01, size = 1.3) +
  scale_x_continuous(name = "arrays of a single sub-lineage (%)", breaks = seq(0, 100, 25),
                     limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(clip = "off") +
  base_th + theme(axis.title.y = element_blank(), axis.ticks.y = element_blank())

# ============================================================ composite
row1 <- (panel_a | panel_b) + plot_layout(widths = c(1, 1.62))
row2 <- (panel_c | panel_d) + plot_layout(widths = c(1, 1.075))
row3 <- (panel_e | panel_f) + plot_layout(widths = c(1.35, 1))
fig <- (row1 / row2 / row3) + plot_layout(heights = c(1.08, 1, 0.92)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, family = d4z4_font, face = "bold"))

W <- 174; H <- 186
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(OUTDIR, "Figure2")
ggsave(paste0(stem, ".pdf"), fig, width = W, height = H, units = "mm",
       device = grDevices::cairo_pdf, bg = "white")
ggsave(paste0(stem, ".png"), fig, width = W, height = H, units = "mm", dpi = 450,
       device = "png", type = "cairo", bg = "white")
cat("figure 2 written:", stem, W, "x", H, "mm\n")
