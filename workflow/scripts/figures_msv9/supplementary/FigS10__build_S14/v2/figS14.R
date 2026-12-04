# Fig. S14 (v2, 2026-11-02, no numbers written in the figure): T2T-CHM13 chromosome partition of the candidate
# 45S rDNA clusters (a) and of the classified DUX4-like arrays by architecture (b); in (b) a bar is filled when the
# chromosome carries a candidate 45S cluster and open when it does not. Counts are read off the axes; every number
# goes in the legend. Input: ../plot_data/figS14_partition.tsv (figS14_prep.py). Run from v2/.
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})
ann <- pt2mm(d4z4_pt$annotation)

w <- read_plot_data("../plot_data/figS14_partition.tsv")
w$acrocentric <- w$acrocentric %in% c(TRUE, "True")
stopifnot(sum(w$interleaved_arrays[w$acrocentric]) == 24, sum(w$interleaved_with_45S[w$acrocentric]) == 24,
          w$interleaved_arrays[w$chromosome == "chr1"] == 4, w$interleaved_with_45S[w$chromosome == "chr1"] == 0,
          sum(w$juxtaposed_arrays) == 2, sum(w$juxtaposed_with_45S) == 0, sum(w$clusters_45S) == 6)
# sharing is a chromosome-level property: all arrays of a chromosome share or none does (asserted)
stopifnot(all((w$interleaved_with_45S == w$interleaved_arrays) == (w$clusters_45S > 0) | w$interleaved_arrays == 0),
          all((w$juxtaposed_with_45S == w$juxtaposed_arrays) == (w$clusters_45S > 0) | w$juxtaposed_arrays == 0))
chr_order <- c("chr1", "chr4", "chr10", "chr13", "chr14", "chr15", "chr21", "chr22")
w$chromosome <- factor(w$chromosome, levels = rev(chr_order))
arr <- rbind(data.frame(chromosome = w$chromosome, architecture = "juxtaposed", n = w$juxtaposed_arrays),
             data.frame(chromosome = w$chromosome, architecture = "interleaved", n = w$interleaved_arrays))
arr <- arr[arr$n > 0, ]
arr$on45 <- ifelse(w$clusters_45S[match(arr$chromosome, w$chromosome)] > 0, "yes", "no")
arr$architecture <- factor(arr$architecture, levels = c("juxtaposed", "interleaved"))
acro_y <- range(which(rev(chr_order) %in% c("chr13", "chr14", "chr15", "chr21", "chr22")))

pa <- ggplot(w, aes(clusters_45S, chromosome)) +
  geom_col(width = 0.66, fill = "#7E6148") +
  scale_x_continuous(name = "candidate 45S clusters", breaks = 0:2, limits = c(0, 2.2), expand = expansion(0)) +
  theme_d4z4_draft(grid_y = FALSE) +
  theme(axis.title.y = element_blank(), panel.grid.major.x = element_line(colour = "#E6E6E6", linewidth = 0.25 / pt_per_mm))
pb <- ggplot(arr, aes(n, chromosome)) +
  geom_col(aes(fill = architecture, colour = architecture, alpha = on45), width = 0.66, linewidth = 0.4) +
  annotate("segment", x = 10.3, xend = 10.3, y = acro_y[1] - 0.4, yend = acro_y[2] + 0.4,
           colour = col_text_secondary, linewidth = d4z4_lw$axis) +
  annotate("text", x = 10.7, y = mean(acro_y), label = "acrocentric", angle = 270, size = ann, colour = col_text_secondary) +
  scale_fill_manual(values = col_architecture[c("juxtaposed", "interleaved")], name = "array", guide = guide_legend(order = 1)) +
  scale_colour_manual(values = col_architecture[c("juxtaposed", "interleaved")], name = "array", guide = guide_legend(order = 1)) +
  scale_alpha_manual(values = c(yes = 1, no = 0), breaks = c("yes", "no"),
                     labels = c("yes" = "yes", "no" = "no"), name = "on a 45S chromosome",
                     guide = guide_legend(order = 2, override.aes = list(fill = c("#8C8C8C", "white"), colour = "#8C8C8C", alpha = 1))) +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(name = "classified arrays", breaks = seq(0, 10, 2), expand = expansion(0)) +
  coord_cartesian(xlim = c(0, 10), clip = "off") +
  theme_d4z4_draft(grid_y = FALSE) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#E6E6E6", linewidth = 0.25 / pt_per_mm),
        plot.margin = margin(1.5, 8, 1.5, 1.5, "mm"))

fig <- (pa | pb) + plot_layout(widths = c(0.42, 1), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font),
        plot.tag.position = "topleft", legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, "out/figS14", width_mm = 140, height_mm = 72)
ggsave("out/figS14.png", fig, width = 140, height = 72, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS14 v2 written\n")
