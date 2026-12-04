# Fig. S5 (v2, 2026-11-02, no long text in the figure; supersedes the 2026-10-30 redraw): the 1,157 juxtaposed HPRC
# arrays by their position in the allele reconstruction. (a) arrays per class; (b) the same arrays as shares of all
# 1,157. Counts are read off the axes; every number goes in the legend.
# Input: plot_data/figS5_class_counts.tsv, cross-checked against plot_data/figS5_juxtaposed_stratification.tsv
# (one row per array, column s5f), both from the 2026-10-30 artifacts. Run from S5/.
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})

d <- read_plot_data("plot_data/figS5_class_counts.tsv")
st <- read_plot_data("plot_data/figS5_juxtaposed_stratification.tsv")
lev <- c("placed: completely assembled end",
         "placed: solved from fragments or no assembled telomere",
         "no allele model could take it",
         "L07 recurrent array (not a terminal array)")
short <- c("placed, complete end", "placed, solved end", "no allele model", "L07 array")
stopifnot(setequal(d$s5f, lev), nrow(st) == 1157, !anyDuplicated(st$array_id),
          all(table(factor(st$s5f, levels = lev)) == d$arrays[match(lev, d$s5f)]),
          sum(d$arrays) == 1157, d$arrays[match(lev, d$s5f)] == c(721, 342, 91, 3))
d$cls <- factor(short[match(d$s5f, lev)], levels = rev(short))
col_s5 <- setNames(c("#1B7837", "#A6DBA0", "#F1A340", "#8C8C8C"), short)
d$pct <- 100 * d$arrays / sum(d$arrays)

pa <- ggplot(d, aes(arrays, cls, fill = cls)) +
  geom_col(width = 0.62) +
  scale_fill_manual(values = col_s5, guide = "none") +
  scale_x_continuous(name = "juxtaposed HPRC arrays", breaks = seq(0, 800, 200), limits = c(0, 800),
                     expand = expansion(mult = c(0, 0.02))) +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#E6E6E6", linewidth = 0.25 / pt_per_mm))
pb <- ggplot(d, aes(pct, "all", fill = factor(as.character(cls), levels = rev(short)))) +
  geom_col(width = 0.5, colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = col_s5, guide = "none") +
  scale_x_continuous(name = "share of the juxtaposed HPRC arrays (%)", breaks = seq(0, 100, 25), limits = c(0, 100.01),
                     expand = expansion(mult = c(0, 0.01))) +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank())

fig <- (pa / pb) + plot_layout(heights = c(1, 0.24)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font),
        plot.tag.position = "topleft")

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, "out/figS5", width_mm = 174, height_mm = 72)
ggsave("out/figS5.png", fig, width = 174, height = 72, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS5 v2 written\n")
