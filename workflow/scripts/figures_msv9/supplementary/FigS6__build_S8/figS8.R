# Fig. S8 (v2, 2026-11-02, no long text in the figure; supersedes the 2026-10-30 redraw): fraction of short alleles
# at thresholds of 10, 8 and 6 full units, by macro-population and allele class, restricted census, 230-label
# manifest; points, fraction; bars, Wilson 95% intervals. The short/total counts formerly printed beside each
# interval go in the legend. Input: plot_data/figS8_short_allele_thresholds_restricted.tsv (2026-10-30 artifact;
# fraction 0-1, wilson_low / wilson_high in percent).
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(grid)})

d <- read_plot_data("plot_data/figS8_short_allele_thresholds_restricted.tsv")
stopifnot(all(d$scope == "restricted census"), all(d$wilson_low <= 100 & d$wilson_high <= 100),
          all(100 * d$fraction >= d$wilson_low - 1e-6 & 100 * d$fraction <= d$wilson_high + 1e-6),
          all(abs(d$fraction - d$short / d$alleles) < 1e-5))
d$pct <- 100 * d$fraction
d$lo <- pmax(0, d$wilson_low)                      # removes floating-point values of order -1e-15
# pooled counts quoted in the main text and the legend
pool <- d[d$macropopulation == "all", ]
chk <- function(thr, cls) pool$short[pool$threshold_units == thr & pool$allele_class == cls]
stopifnot(chk(10, "4q35 permissive") == 6, chk(8, "4q35 permissive") == 3, chk(6, "4q35 permissive") == 0,
          chk(10, "10q26 qA") == 62, chk(8, "10q26 qA") == 46, chk(6, "10q26 qA") == 19,
          all(pool$alleles[pool$allele_class == "4q35 permissive"] == 138), all(pool$alleles[pool$allele_class == "10q26 qA"] == 281))

lev <- c("4q35 permissive", "4q35 qB", "4q35 qA no PAS", "10q26 qA")
labs_f <- c("4q35 permissive", "4q35 qB", "4q35 qA without a PAS", "10q26 qA")
d$cls <- factor(d$allele_class, levels = rev(lev), labels = rev(labs_f))
col_cls <- setNames(c("#E64B35", "#7E6148", "#F39B7F", "#4DBBD5"), labs_f)
ylev <- c("all", "", "AFR", "AMR", "EAS", "EUR", "SAS")
d$mp <- factor(d$macropopulation, levels = ylev)
d$thr <- factor(sprintf("\u2264 %d units", d$threshold_units), levels = sprintf("\u2264 %d units", c(10, 8, 6)))

dg <- position_dodge(width = 0.72)
p <- ggplot(d, aes(pct, mp, colour = cls)) +
  geom_hline(yintercept = 6, linewidth = d4z4_lw$axis, colour = col_reference) +
  geom_errorbarh(aes(xmin = lo, xmax = wilson_high), height = 0, linewidth = d4z4_lw$data, position = dg) +
  geom_point(size = d4z4_point * 0.65, position = dg) +
  facet_wrap(~ thr, nrow = 1) +
  scale_colour_manual(values = col_cls, name = NULL, breaks = labs_f, guide = guide_legend(nrow = 1)) +
  scale_y_discrete(limits = rev(ylev), drop = FALSE) +
  scale_x_continuous(name = "short alleles (%)", limits = c(0, 72), breaks = seq(0, 60, 20),
                     expand = expansion(mult = c(0.02, 0.02))) +
  theme_d4z4_draft(grid_y = TRUE) +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        strip.text = element_text(colour = col_text), panel.spacing = grid::unit(3.2, "mm"))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(p, "out/figS8", width_mm = 174, height_mm = 100)
ggsave("out/figS8.png", p, width = 174, height = 100, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS8 v2 written; max wilson_high", max(d$wilson_high), "\n")
