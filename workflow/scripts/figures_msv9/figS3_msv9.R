# Fig. S3 (redraw 2026-11-02): interleaved arrays (a) and interleaved material (b) per HPRC haplotype, counted on
# all contigs (x) and on contigs of at least 10 Mb only (y); dashed line, no loss. 463 HPRC haplotypes, architecture
# threshold 0.5, T2T-CHM13 excluded. Input: plot_data/figS3_per_haplotype.tsv, plot_data/figS3_summary.tsv.
source("style_d4z4.R")
suppressPackageStartupMessages({library(patchwork); library(grid)})
ann <- pt2mm(d4z4_pt$annotation)

d <- read_plot_data("plot_data/figS3/figS3_per_haplotype.tsv")
s <- read_plot_data("plot_data/figS3/figS3_summary.tsv"); V <- setNames(s$value, s$key)
stopifnot(nrow(d) == 463, all(d$int_n_clusters_ge10mb > 0),
          all(d$int_n_clusters_ge10mb <= d$int_n_clusters_all),
          all(d$int_interleaved_material_bp_ge10mb <= d$int_interleaved_material_bp_all))
stopifnot(sum(d$int_n_clusters_all) == as.numeric(V[["int_n_clusters_total_all"]]),
          sum(d$int_n_clusters_ge10mb) == as.numeric(V[["int_n_clusters_total_ge10mb"]]))

scatter <- function(x, y, lab, lim, brk, label_txt) {
  df <- data.frame(x = x, y = y)
  ggplot(df, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = col_reference, linewidth = d4z4_lw$reference) +
    geom_point(shape = 16, size = 0.9, alpha = 0.45, colour = col_architecture[["interleaved"]]) +
    annotate("text", x = lim[1] + 0.03 * diff(lim), y = lim[2] - 0.02 * diff(lim), label = label_txt,
             hjust = 0, vjust = 1, size = ann, colour = col_text, lineheight = 0.95) +
    annotate("text", x = lim[2] * 0.2, y = lim[2] * 0.2, label = "no loss", angle = 45, hjust = 0.5, vjust = -0.5,
             size = ann, colour = col_text_secondary) +
    scale_x_continuous(name = paste(lab, "on all contigs"), limits = lim, breaks = brk, expand = expansion(0)) +
    scale_y_continuous(name = paste(lab, "on contigs \u2265 10 Mb"), limits = lim, breaks = brk, expand = expansion(0)) +
    coord_fixed(clip = "off") +
    theme_d4z4_draft(grid_y = FALSE)
}
fmt <- function(x) format(as.numeric(x), big.mark = ",", scientific = FALSE, trim = TRUE)
pct <- function(k) sprintf("%.1f", as.numeric(V[[k]]))
la <- sprintf("all contigs: %s arrays\ncontigs \u2265 10 Mb: %s (%s%% removed)\nmedian haplotype keeps %s%%\nminimum kept: %s arrays",
              fmt(V[["int_n_clusters_total_all"]]), fmt(V[["int_n_clusters_total_ge10mb"]]),
              pct("int_n_clusters_pct_lost"), pct("int_n_clusters_median_retained_pct"), V[["int_n_clusters_min_ge10mb"]])
lb <- sprintf("all contigs: %.1f Mb\ncontigs \u2265 10 Mb: %.1f Mb (%s%% removed)\nmedian haplotype keeps %s%%",
              as.numeric(V[["int_interleaved_material_bp_total_all"]]) / 1e6,
              as.numeric(V[["int_interleaved_material_bp_total_ge10mb"]]) / 1e6,
              pct("int_interleaved_material_bp_pct_lost"), pct("int_interleaved_material_bp_median_retained_pct"))
pa <- scatter(d$int_n_clusters_all, d$int_n_clusters_ge10mb, "interleaved arrays", c(0, 60), seq(0, 60, 20), la)
pb <- scatter(d$int_interleaved_material_bp_all / 1e6, d$int_interleaved_material_bp_ge10mb / 1e6,
              "interleaved material (Mb)", c(0, 2.7), c(0, 0.5, 1, 1.5, 2, 2.5), lb)


# ---------------------------------------------------------------- MSv9: panel c
# Interleaved D4Z4-like copies per individual by macro-population. This is the right
# sub-panel of MSv8 Figure 2d, moved here by the MSv9 figure specification; it is drawn
# from the same plot tables as Figure 2 (fig2_d_copies_per_individual.tsv,
# fig2_d_kruskal_wallis.tsv), copied into this directory unchanged.
dd <- read_plot_data("plot_data/figS3/fig2_d_copies_per_individual.tsv")
kw <- read_plot_data("plot_data/figS3/fig2_d_kruskal_wallis.tsv")
POPS <- c("AFR", "EUR", "SAS", "AMR", "EAS")
stopifnot(nrow(dd) == 2 * 230, length(unique(dd$sample_id)) == 230)
p_none <- kw$p_adj_bh[kw$metric == "int_n_copies" & kw$control == "none"]
p_10mb <- kw$p_adj_bh[kw$metric == "int_n_copies" & kw$control == "contig_ge_10mb"]
stopifnot(length(p_none) == 1, length(p_10mb) == 1,
          round(p_none, 3) == 0.014, round(p_10mb, 3) == 0.061)
di <- dd[dd$architecture == "interleaved", ]
di$pop <- factor(di$superpopulation_code, levels = POPS)
stopifnot(min(di$copies) > 400, max(di$copies) < 1150)
pc <- ggplot(di, aes(pop, copies)) +
  geom_point(position = position_jitter(width = 0.24, height = 0, seed = 3),
             colour = col_architecture[["interleaved"]], size = 0.8, alpha = 0.55, stroke = 0) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = NA, linewidth = d4z4_lw$data, colour = col_text) +
  annotate("text", x = 3, y = 1200, vjust = 1, size = ann, colour = col_text,
           label = sprintf("adjusted P = %.3f;\nnot significant on contigs \u2265 10 Mb (adjusted P = %.3f)",
                           p_none, p_10mb)) +
  scale_y_continuous(name = "interleaved copies\nper individual", labels = lab_comma,
                     breaks = seq(400, 1100, 200), limits = c(400, 1200),
                     expand = expansion(mult = c(0.02, 0))) +
  theme_d4z4_draft(grid_y = TRUE) +
  theme(axis.title.x = element_blank())

fig <- ((pa | pb) / pc) + plot_layout(heights = c(1, 0.92)) +
  plot_annotation(tag_levels = "a",
                  caption = paste0("One point per HPRC haplotype (n = 463; T2T-CHM13 excluded); totals summed over the 463 haplotypes.\n",
                                   "Every haplotype, and every one of the ", V[["individuals_in_tests_ge10mb"]],
                                   " labelled individuals of the population tests, keeps interleaved arrays on contigs \u2265 10 Mb.")) &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font),
        plot.tag.position = "topleft",
        plot.caption = element_text(size = d4z4_pt$annotation, colour = col_text_secondary, hjust = 0, family = d4z4_font))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, "out/FigS3", width_mm = 174, height_mm = 170)
ggsave("out/FigS3.png", fig, width = 174, height = 170, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS3 written\n")
