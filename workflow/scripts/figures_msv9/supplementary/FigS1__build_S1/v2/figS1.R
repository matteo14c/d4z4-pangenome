# Fig. S1 (v2, 2026-11-02, no long text in the figure): assembly features of the 463 HPRC Release 2 haplotype
# assemblies and T2T-CHM13. (a) contig N50, (b) contig N90, (c) contigs per assembly, histograms of the 463 HPRC
# assemblies with the HPRC median (dashed) and T2T-CHM13 (triangle); (d) share of each assembly's D4Z4-like copies
# on contigs > 10 Mb, 1-10 Mb and < 1 Mb, one column per assembly (all 464). Every number goes in the legend.
# Input: ../plot_data/figS1_assembly_features.tsv, ../plot_data/figS1_summary.tsv (figS1_prep.py). Run from v2/.
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})

d <- read_plot_data("../plot_data/figS1_assembly_features.tsv")
s <- read_plot_data("../plot_data/figS1_summary.tsv"); V <- setNames(s$value, s$key)
d$is_reference <- d$is_reference %in% c(TRUE, "True")
stopifnot(nrow(d) == 464, sum(d$is_reference) == 1)
h <- d[!d$is_reference, ]; r <- d[d$is_reference, ]
stopifnot(nrow(h) == 463,
          sprintf("%.1f", median(h$n50_mb)) == V[["hprc_median_n50_mb"]],
          sprintf("%.1f", median(h$n90_mb)) == V[["hprc_median_n90_mb"]],
          as.character(median(h$n_contigs)) == V[["hprc_median_contigs"]])

key_shape <- scale_shape_manual(values = c(`T2T-CHM13` = 17), name = NULL)
key_line <- scale_linetype_manual(values = c(`HPRC median` = "dashed"), name = NULL)
hist_panel <- function(x, xref, bw, xlab, xlim) {
  ymax <- max(table(cut(x, seq(floor(min(x) / bw) * bw, ceiling(max(x) / bw) * bw + bw, by = bw), right = FALSE)))
  ggplot(data.frame(x = x), aes(x)) +
    geom_histogram(binwidth = bw, boundary = 0, fill = col_accent[["mid"]], colour = "white", linewidth = 0.1) +
    geom_hline(yintercept = 0, colour = "#BDBDBD", linewidth = d4z4_lw$axis) +
    geom_segment(data = data.frame(m = median(x)), aes(x = m, xend = m, y = 0, yend = Inf, linetype = "HPRC median"),
                 colour = col_accent[["dark"]], linewidth = d4z4_lw$data, inherit.aes = FALSE) +
    geom_point(data = data.frame(x = xref, y = -0.075 * ymax), aes(x, y, shape = "T2T-CHM13"),
               size = 1.5, colour = col_text, inherit.aes = FALSE) +
    key_shape + key_line +
    scale_y_continuous(name = "HPRC assemblies", expand = expansion(mult = c(0.14, 0.05))) +
    scale_x_continuous(name = xlab, limits = xlim, expand = expansion(mult = c(0.02, 0.02))) +
    coord_cartesian(clip = "off") +
    theme_d4z4_draft()
}
pa <- hist_panel(h$n50_mb, r$n50_mb, 2.5, "contig N50 (Mb)", c(100, 160))
pb <- hist_panel(h$n90_mb, r$n90_mb, 2.5, "contig N90 (Mb)", c(35, 90))
pc <- hist_panel(h$n_contigs, r$n_contigs, 5, "contigs per assembly", c(15, 210))

lev <- c("gt10", "1to10", "lt1")
lab_cls <- c(gt10 = "contigs > 10 Mb", `1to10` = "contigs of 1\u201310 Mb", lt1 = "contigs < 1 Mb")
col_cls <- setNames(c(col_accent[["dark"]], col_accent[["mid"]], "#E6C4D8"), unname(lab_cls))
d <- d[order(-d$pct_gt10, -d$pct_1to10), ]
d$rank <- seq_len(nrow(d))
long <- do.call(rbind, lapply(lev, function(k) data.frame(rank = d$rank, cls = lab_cls[[k]], pct = d[[paste0("pct_", k)]])))
long$cls <- factor(long$cls, levels = rev(unname(lab_cls)))
stopifnot(all(abs(tapply(long$pct, long$rank, sum) - 100) < 1e-6))
rr <- d$rank[d$is_reference]
pd <- ggplot(long, aes(rank, pct)) +
  geom_col(aes(fill = cls), width = 1, linewidth = 0) +
  geom_point(data = data.frame(rank = rr, pct = -3.5), aes(shape = "T2T-CHM13"), size = 1.5, colour = col_text) +
  scale_fill_manual(values = col_cls, name = NULL, breaks = unname(lab_cls)) +
  key_shape +
  scale_y_continuous(name = "copies in the assembly (%)", breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0.065, 0.01))) +
  scale_x_continuous(name = "assemblies, ranked", breaks = c(100, 200, 300, 400, 464),
                     expand = expansion(mult = c(0.005, 0.005))) +
  coord_cartesian(clip = "off") +
  theme_d4z4_draft()

fig <- (pa | pb | pc) / pd + plot_layout(heights = c(1, 1.08), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font),
        plot.tag.position = "topleft", legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(1, "mm"))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, "out/figS1", width_mm = 174, height_mm = 110)
ggsave("out/figS1.png", fig, width = 174, height = 110, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS1 v2 written; T2T rank", rr, "\n")
