# Fig. S11 (v2 2026-11-02, no long text inside the figure: panel sub-titles, value labels and the in-image
# caption moved to the legend). Per-assembly quality of the cross-species panel, WITHOUT the
# spacer-annotation panel (the spacer annotation has its own figure,
# figS_spacer_annotation_layers).
# Panels re-lettered from the 2026-10-30 version (b, c, d -> a, b, c); plot data unchanged:
# (a) number of contigs carrying classified arrays;     figS11_ii_iii_contig_distribution.tsv
# (b) classified loci per contig;                       figS11_ii_iii_contig_distribution.tsv
# (c) length of the contigs carrying candidate 45S clusters; figS11_iv_cluster_contig_lengths.tsv
# Species in the phylogenetic order of Figure 6 (figS11_assembly_order.tsv).
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})
ann <- pt2mm(d4z4_pt$annotation)

ord <- read_plot_data("figS11_assembly_order.tsv")
ord <- ord[order(ord$row), ]
ylev <- ord$y_label
yscale <- function() scale_y_discrete(limits = rev(ylev), drop = FALSE)
clades_present <- names(col_clade)[names(col_clade) %in% ord$clade]

B <- read_plot_data("figS11_ii_iii_contig_distribution.tsv")
D <- read_plot_data("figS11_iv_cluster_contig_lengths.tsv")
for (nm in c("B", "D")) {
  x <- get(nm); x$y_label <- factor(x$y_label, levels = ylev); assign(nm, x)
}
# ---- checks
stopifnot(nrow(ord) == 25, nrow(B) == 24, all(B$label %in% ord$label))
stopifnot(all(abs(B$classified_loci / B$contigs - B$loci_per_contig) <= 0.05 + 1e-9))
stopifnot(all(B$classified_arrays == B$juxtaposed + B$interleaved))
stopifnot(sum(B$classified_arrays) == 164, sum(B$juxtaposed) == 44, sum(B$interleaved) == 120)
stopifnot(nrow(D) == 152, all(D$label %in% ord$label))
# 45S clusters on contigs >= 10 Mb in the five scored species (main text, Fig. 6e): 6, 21, 37, 42, 19
cl10 <- tapply(D$clusters[D$contig_bp >= 1e7], D$label[D$contig_bp >= 1e7], sum)
stopifnot(cl10[["T2T"]] == 6, cl10[["mPanTro3_hap1"]] + cl10[["mPanTro3_hap2"]] == 21,
          cl10[["mPonAbe1_hap1"]] + cl10[["mPonAbe1_hap2"]] == 37,
          cl10[["mPonPyg2_hap1"]] + cl10[["mPonPyg2_hap2"]] == 42,
          cl10[["mPanPan1_mat"]] + cl10[["mPanPan1_pat"]] == 19)
none <- data.frame(y_label = factor(setdiff(ylev, as.character(B$y_label)), levels = ylev))
stopifnot(nrow(none) == 1, as.character(none$y_label) == "Lemur catta (pri)")

base_theme <- function(show_y = FALSE) {
  th <- theme_d4z4_draft(grid_y = TRUE) +
    theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
          legend.position = "none",
          plot.tag = element_text(face = "bold", size = d4z4_pt$panel_letter),
          plot.tag.position = "topleft")
  if (!show_y) th <- th + theme(axis.text.y = element_blank())
  th
}
lab_sp <- function(v) {          # species italic, haplotype tag upright
  sp <- sub(" \\(.*$", "", v); tg <- sub("^.*\\((.*)\\)$", "\\1", v)
  parse(text = sprintf('italic("%s")~"(%s)"', sp, tg))
}

pa <- ggplot(B, aes(contigs, y_label, colour = clade)) +
  geom_segment(aes(x = 0, xend = contigs, y = y_label, yend = y_label), linewidth = d4z4_lw$data) +
  geom_point(size = d4z4_point * 0.7) +
  geom_text(data = none, aes(x = 0, y = y_label, label = "none"), inherit.aes = FALSE,
            hjust = -0.1, size = ann, colour = col_text_secondary) +
  scale_colour_manual(values = col_clade, name = NULL, limits = clades_present, guide = "none") +
  scale_y_discrete(limits = rev(ylev), drop = FALSE, labels = lab_sp) +
  scale_x_continuous(name = "contigs with arrays", breaks = c(0, 5, 10), expand = expansion(mult = c(0.04, 0.08))) +
  labs(tag = "a") +
  base_theme(show_y = TRUE)

pb <- ggplot(B, aes(loci_per_contig, y_label, colour = clade)) +
  geom_segment(aes(x = 0, xend = loci_per_contig, y = y_label, yend = y_label),
               linewidth = d4z4_lw$data) +
  geom_point(size = d4z4_point * 0.7) +
  geom_text(data = none, aes(x = 0, y = y_label, label = "none"), inherit.aes = FALSE,
            hjust = -0.1, size = ann, colour = col_text_secondary) +
  scale_colour_manual(values = col_clade, name = NULL, limits = clades_present, guide = "none") +
  yscale() +
  scale_x_continuous(name = "loci per contig", breaks = c(0, 20, 40),
                     expand = expansion(mult = c(0.04, 0.10))) +
  labs(tag = "b") +
  base_theme()

pc <- ggplot(D, aes(contig_bp / 1e6, y_label, colour = clade)) +
  geom_vline(xintercept = 10, linetype = "dashed", linewidth = d4z4_lw$reference,
             colour = col_reference) +
  geom_point(size = d4z4_point * 0.55, alpha = 0.75) +
  scale_colour_manual(values = col_clade, name = NULL, limits = clades_present, guide = "none") +
  yscale() +
  scale_x_log10(name = "contig length (Mb)", breaks = c(0.1, 1, 10, 100),
                labels = c("0.1", "1", "10", "100"),
                expand = expansion(mult = c(0.06, 0.10))) +
  labs(tag = "c") +
  base_theme()

fig <- (pa | pb | pc) +
  plot_layout(widths = c(0.78, 0.78, 1.25)) &
  theme(legend.position = "none")

dir.create("out", recursive = TRUE, showWarnings = FALSE)
W <- 174; H <- 100
save_fig1_panel(fig, "out/figS11", width_mm = W, height_mm = H)
ggsave("out/figS11.png", fig, width = W, height = H, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS11 written; assemblies", nrow(ord), "panel a/b", nrow(B), "panel c contigs", nrow(D), "\n")
