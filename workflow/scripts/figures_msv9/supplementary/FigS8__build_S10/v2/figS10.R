# Fig. S10 (v2, 2026-11-02, no long text in the figure): placement margins of the 2,033 stratum (a) candidates on
# T2T-CHM13 per placement locus: median (dot, filled by hexamer tier) and minimum (tick). Candidate counts as a
# right-hand axis; symbols defined in the legend: bullet, 4q35/10q26 terminal array; superscript 1/2, the two loci
# of one position; section sign, the locus requiring a placement-confidence caveat.
# Input: ../plot_data/figS10_placement_margins.tsv (figS10_prep.py). Run from v2/.
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(grid)})
ann <- pt2mm(d4z4_pt$annotation)

d <- read_plot_data("../plot_data/figS10_placement_margins.tsv")
stopifnot(nrow(d) == 16, sum(d$n_candidates) == 2033, length(unique(d$position_id)) == 14,
          all(d$min_delta_pident <= d$median_delta_pident))
d <- d[order(d$median_delta_pident, d$n_candidates), ]
d$y <- seq_len(nrow(d))
pretty_locus <- function(l) {
  m <- regmatches(l, regexec("^(chr[0-9XY]+):([0-9]+)-([0-9]+)$", l))[[1]]
  sprintf("%s:%s\u2013%s", m[2], format(as.numeric(m[3]), big.mark = ","), format(as.numeric(m[4]), big.mark = ","))
}
pair_ids <- unique(d$position_id[d$n_loci_in_position > 1])
stopifnot(length(pair_ids) == 2)
pair_mark <- setNames(c("\u00b9", "\u00b2"), pair_ids)
caveat <- "chr22:9582421-9584362"
stopifnot(d$n_candidates[d$locus == caveat] == 291)
d$ylab <- sprintf("%s%s%s%s", vapply(d$locus, pretty_locus, ""),
                  ifelse(d$n_loci_in_position > 1, pair_mark[d$position_id], ""),
                  ifelse(d$canonical_4q_10q == "yes", " \u2022", ""),
                  ifelse(d$locus == caveat, " \u00a7", ""))
d$tier <- factor(d$tier, levels = c("strong", "alternative only"))
bands <- data.frame(xmin = c(0, 1, 5), xmax = c(1, 5, 12.5), lab = c("low", "moderate", "high"),
                    fill = c("#E3E3E3", "#F0F0F0", "#FFFFFF"))
p <- ggplot(d) +
  geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = bands$fill) +
  geom_text(data = bands, aes(x = (xmin + xmax) / 2, y = nrow(d) + 1.1, label = lab), size = ann,
            colour = col_text_secondary) +
  geom_segment(aes(x = min_delta_pident, xend = median_delta_pident, y = y, yend = y), colour = col_text_secondary,
               linewidth = d4z4_lw$data) +
  geom_point(aes(min_delta_pident, y), shape = 124, size = 2.2, colour = col_text_secondary) +
  geom_point(aes(median_delta_pident, y, fill = tier), shape = 21, size = d4z4_point * 0.8, colour = col_text, stroke = 0.3) +
  scale_fill_manual(values = c(strong = col_pas_tier[["strong"]], `alternative only` = col_pas_tier[["alternative"]]),
                    name = "hexamer tier") +
  scale_x_continuous(name = "placement margin (percentage points of identity)",
                     limits = c(-0.3, 12.5), breaks = c(0, 1, 5, 10), expand = expansion(0)) +
  scale_y_continuous(breaks = d$y, labels = d$ylab, expand = expansion(0),
                     sec.axis = dup_axis(name = "candidates", labels = formatC(d$n_candidates, big.mark = ",", format = "d"))) +
  coord_cartesian(ylim = c(0.4, nrow(d) + 1.6), clip = "off") +
  theme_d4z4_draft() +
  theme(axis.title.y.left = element_blank(), axis.ticks.y = element_blank(), axis.line.y.right = element_blank(),
        axis.title.y.right = element_text(angle = 90, size = d4z4_pt$axis_title, margin = margin(0, 0, 0, 2.5, "mm")),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(1.5, 2, 1.5, 1.5, "mm"))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(p, "out/figS10", width_mm = 174, height_mm = 92)
ggsave("out/figS10.png", p, width = 174, height = 92, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS10 v2 written\n")
