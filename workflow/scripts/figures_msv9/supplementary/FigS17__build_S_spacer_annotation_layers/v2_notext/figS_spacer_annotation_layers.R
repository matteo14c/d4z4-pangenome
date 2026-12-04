# Fig. S[spacer] (v2 2026-11-02; figure of the Supplementary Note on the spacer annotation, numbered later in
# citation order). No long text inside the figure: panel sub-titles, spacer counts and the ring-tailed lemur
# note moved to the legend; the lemur row (no RepeatMasker run) is omitted.
# Formerly: UNNUMBERED figure, for a possible Supplementary Note on the three-layer spacer annotation
# (former panel a of Fig. S11).
# Input: figS_spacer_annotation_layers_fractions.tsv (figS_spacer_annotation_layers_prep.py; from
#        figS11_i_annotated_fraction.tsv and Data S22, assembly rows).
# (a) fraction of ALL spacer bases of each assembly annotated by each layer (stacked, cumulative to 100%);
# (b) median over the spacers of each assembly of the annotated fraction after each layer (cumulative).
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})
ann <- pt2mm(d4z4_pt$annotation)

ord <- read_plot_data("figS_spacer_annotation_layers_assembly_order.tsv")
ord <- ord[order(ord$row), ]
ylev <- ord$y_label[ord$y_label != "Lemur catta (pri)"]
T <- read_plot_data("figS_spacer_annotation_layers_fractions.tsv")
stopifnot(nrow(T) == 48, all(T$label %in% ord$label))
stopifnot(all(abs(T$inc_curated + T$inc_uncurated + T$inc_manual + T$unannotated - 1) < 0.0015))
stopifnot(setequal(ylev, unique(T$y_label)), length(ylev) == 24)
yv <- setNames(rev(seq_along(ylev)), ylev)
T$y <- yv[T$y_label]
lab_sp <- function(v) {
  sp <- sub(" \\(.*$", "", v); tg <- sub("^.*\\((.*)\\)$", "\\1", v)
  parse(text = sprintf('italic("%s")~"(%s)"', sp, tg))
}
col_layer <- c("curated Dfam" = "#3A3A3A", "uncurated Dfam" = "#8C8C8C", "manual" = "#C9C9C9",
               "unannotated" = "white")

# ---- panel a: stacked layers, all spacer bases of the assembly
A <- T[T$level == "assembly", ]
seg <- do.call(rbind, lapply(seq_len(nrow(A)), function(i) {
  r <- A[i, ]; v <- c(r$inc_curated, r$inc_uncurated, r$inc_manual, r$unannotated)
  data.frame(y = r$y, layer = names(col_layer), xmin = c(0, cumsum(v)[1:3]), xmax = cumsum(v))
}))
seg$layer <- factor(seg$layer, levels = names(col_layer))
seg <- seg[seg$xmax - seg$xmin > 0, ]
ybreaks <- yv[ylev]
pa <- ggplot(seg) +
  geom_rect(aes(xmin = 100 * xmin, xmax = 100 * xmax, ymin = y - 0.36, ymax = y + 0.36, fill = layer),
            colour = NA) +
  geom_rect(data = A, aes(xmin = 0, xmax = 100, ymin = y - 0.36, ymax = y + 0.36), fill = NA,
            colour = "#9A9A9A", linewidth = 0.25 / pt_per_mm) +
  scale_fill_manual(values = col_layer, name = NULL, drop = FALSE,
                    labels = c("curated Dfam", "uncurated Dfam", "manual", "unannotated"),
                    guide = guide_legend(nrow = 1, byrow = TRUE,
                                        override.aes = list(colour = "#9A9A9A", linewidth = 0.25 / pt_per_mm))) +
  scale_y_continuous(breaks = ybreaks, labels = lab_sp(names(ybreaks)), expand = expansion(add = c(0.6, 0.6))) +
  scale_x_continuous(name = "spacer bases of the assembly (%)", breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(0, 100), clip = "off") +
  labs(tag = "a") +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(colour = col_text),
        plot.tag = element_text(face = "bold", size = d4z4_pt$panel_letter), plot.tag.position = "topleft",
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(2.6, "mm"),
        plot.margin = margin(1.5, 4, 1.5, 1.5, "mm"))

# ---- panel b: median over spacers, cumulative after each layer
Bm <- T[T$level == "median", ]
pts <- rbind(data.frame(y = Bm$y, x = Bm$frac_curated, step = "curated Dfam"),
             data.frame(y = Bm$y, x = Bm$frac_cur_uncur, step = "uncurated Dfam"),
             data.frame(y = Bm$y, x = Bm$frac_three_layer, step = "manual"))
pts$step <- factor(pts$step, levels = names(col_layer)[1:3])
pb <- ggplot() +
  geom_segment(data = Bm, aes(x = 100 * frac_curated, xend = 100 * frac_three_layer, y = y, yend = y),
               colour = "#BDBDBD", linewidth = d4z4_lw$data) +
  geom_point(data = pts, aes(100 * x, y, fill = step), shape = 21, colour = col_text, stroke = 0.3,
             size = d4z4_point * 0.62) +
  scale_fill_manual(values = col_layer[1:3], guide = "none") +
  scale_y_continuous(breaks = ybreaks, labels = NULL, expand = expansion(add = c(0.6, 0.6))) +
  scale_x_continuous(name = "median spacer annotated (%)", limits = c(0, 100), breaks = c(0, 50, 100),
                     expand = expansion(mult = c(0.04, 0.04))) +
  labs(tag = "b") +
  theme_d4z4_draft(grid_y = TRUE) +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        plot.tag = element_text(face = "bold", size = d4z4_pt$panel_letter), plot.tag.position = "topleft")

fig <- (pa | pb) + plot_layout(widths = c(1.35, 1), guides = "collect") &
  theme(legend.position = "bottom")

dir.create("out", recursive = TRUE, showWarnings = FALSE)
W <- 174; H <- 112
save_fig1_panel(fig, "out/figS_spacer_annotation_layers", width_mm = W, height_mm = H)
ggsave("out/figS_spacer_annotation_layers.png", fig, width = W, height = H, units = "mm", dpi = 450,
       device = "png", bg = "white")
cat("figS_spacer_annotation_layers written; assemblies", nrow(A), "\n")
