# Figure 3 (redraw of 2026-11-02): reconstruction of the terminal 4q and 10q alleles.
#   (a) schematic of an allele and its chromosome end (not to scale; short labels only)
#   (b) allele models and their composition, placed complete chromosome ends (unchanged data; wider bars,
#       larger labels)
#   (c) unit size of single type-matched arrays: complete chromosome ends against alleles joined from two or
#       more contigs (redrawn on the 2026-10-28 counting base; medians removed from the plot)
# The census text block of the former panel (a) is removed; its numbers are in the legend or in the Results.
# Plot data: plot_data/fig3_b_models.tsv, plot_data/fig3_c_unit_size.tsv, plot_data/fig3_c_tests.tsv, written by
# fig3_prep_2026-11-02.py from the current reconstruction tables (every count asserted there).
# Run from this directory:
#   Rscript fig3_msv9.R   (run from this directory)
source("style_d4z4.R")
suppressPackageStartupMessages({library(patchwork); library(grid)})
KEEP_SKETCH <- TRUE                     # FALSE renders the two-panel version (b, c re-lettered a, b)
PD <- "plot_data/fig3"
# type ladder for this figure: 9 pt titles and strips, 8 pt every other label (raised from 7 pt,
# 2026-11-02); panel letters from the house style.
pt_head <- 9; pt_lab <- d4z4_pt$axis_title
stopifnot(pt_lab == 8)
lab_mm <- pt2mm(pt_lab)
col_locus <- c(`4q35` = "#E64B35", `10q26` = "#4DBBD5")
theme_fig3 <- function(...) theme_d4z4_draft(...) +
  theme(axis.title = element_text(size = pt_head), axis.text = element_text(size = pt_lab, colour = col_text),
        strip.text = element_text(size = pt_head, colour = col_text), legend.text = element_text(size = pt_lab),
        legend.title = element_text(size = pt_lab))

# ================================================================ (a) schematic, no data
# MSv9 additions to the MSv8 schematic, per the figure change specification:
#   (i)   the inverted copy is named and restricted to 4q35
#   (ii)  a box for the interstitial 10q-only locus, beyond a second break symbol at the centromeric end
#   (iii) the contig-length cue under the centromere arrow
#   (iv)  the pLAM hexamers under the distal end
#   (v)   "not to scale" kept in the figure
pent <- function(x0, x1, y0, y1, dir = 1, tip = 0.28) {   # unit drawn as an arrow (orientation)
  if (dir == 1) data.frame(x = c(x0, x1 - tip, x1, x1 - tip, x0), y = c(y0, y0, (y0 + y1) / 2, y1, y1))
  else data.frame(x = c(x1, x0 + tip, x0, x0 + tip, x1), y = c(y0, y0, (y0 + y1) / 2, y1, y1))
}
units <- do.call(rbind, lapply(0:5, function(i) cbind(pent(i, i + 0.92, 0.1, 0.9), id = i)))
inv   <- pent(-7.4, -6.4, 0.15, 0.85, dir = -1)
prox  <- data.frame(xmin = -3.7, xmax = -0.25, ymin = 0.12, ymax = 0.88)
dist  <- data.frame(xmin = 6.05, xmax = 8.55, ymin = 0.12, ymax = 0.88)
telo  <- data.frame(xmin = 8.65, xmax = 10.25, ymin = 0.27, ymax = 0.73)
inter <- data.frame(xmin = -14.0, xmax = -12.4, ymin = 0.17, ymax = 0.83)
brk <- function(x) list(                                   # break symbol centred on x
  annotate("rect", xmin = x - 0.25, xmax = x + 0.25, ymin = 0.3, ymax = 0.7, fill = "white", colour = NA),
  annotate("segment", x = c(x - 0.4, x + 0.1), xend = c(x - 0.1, x + 0.4), y = 0.25, yend = 0.75,
           linewidth = d4z4_lw$data, colour = col_text))
labs_a <- data.frame(x = c(-1.975, 2.96, 7.3), y = 1.28,
                     t = c("proximal marker", "array", "distal end"))
panel_a <- ggplot() +
  geom_segment(aes(x = -14.5, xend = 10.25, y = 0.5, yend = 0.5), linewidth = d4z4_lw$data, colour = col_text) +
  annotate("segment", x = -14.5, xend = -15.3, y = 0.5, yend = 0.5, linewidth = d4z4_lw$data, colour = col_text,
           arrow = arrow(length = unit(1.4, "mm"), type = "closed")) +
  brk(-11.0) +                                             # interstitial locus to inverted copy
  brk(-4.9) +                                              # inverted copy to proximal marker (42-43 kb, not drawn)
  geom_rect(data = inter, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = col_locus[["10q26"]], colour = col_text, linewidth = d4z4_lw$axis) +
  geom_polygon(data = inv, aes(x, y), fill = "white", colour = col_text, linewidth = d4z4_lw$data) +
  geom_rect(data = prox, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = col_accent[["light"]],
            colour = col_accent[["dark"]], linewidth = d4z4_lw$data) +
  geom_polygon(data = units, aes(x, y, group = id), fill = col_neutral, colour = "white", linewidth = d4z4_lw$axis) +
  geom_rect(data = dist, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = col_distal[["qA"]], colour = NA) +
  geom_rect(data = telo, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = col_text_secondary, colour = NA) +
  geom_text(data = labs_a, aes(x, y, label = t), size = lab_mm, colour = col_text, vjust = 0, lineheight = 0.95) +
  annotate("text", x = -11.8, y = 1.72, label = "interstitial D4Z4-like locus\n(10q only; 85\u2013100 Mb proximal)",
           size = lab_mm, colour = col_text, vjust = 0, hjust = 1, lineheight = 0.95) +
  annotate("segment", x = -13.2, xend = -13.2, y = 1.66, yend = 0.9,
           linewidth = d4z4_lw$axis, colour = col_text_secondary) +
  annotate("text", x = -6.9, y = 1.72, label = "inverted D4Z4 copy\n(DUX4c; 4q35 only)",
           size = lab_mm, colour = col_text, vjust = 0, lineheight = 0.95) +
  annotate("segment", x = -6.9, xend = -6.9, y = 1.66, yend = 0.9,
           linewidth = d4z4_lw$axis, colour = col_text_secondary) +
  annotate("text", x = -15.5, y = 0.62, label = "centromere", hjust = 1, vjust = 0, size = lab_mm, colour = col_text) +
  annotate("text", x = -15.5, y = 0.34, label = "contig > 145 Mb \u2192 4q35", hjust = 1, vjust = 1,
           size = lab_mm, colour = col_text_secondary) +
  annotate("text", x = 10.6, y = 0.5, label = "telomere", hjust = 0, size = lab_mm, colour = col_text) +
  annotate("text", x = 7.3, y = -0.02, label = "pLAM hexamer: ATTAAA (4-type, permissive)\nor ATCAAA (10-type)",
           hjust = 0.5, vjust = 1, size = lab_mm, colour = col_text, lineheight = 0.95) +
  annotate("text", x = -21.0, y = -0.45, label = "not to scale", hjust = 0, vjust = 1,
           size = lab_mm, colour = col_text_secondary) +
  coord_cartesian(xlim = c(-21.2, 14.6), ylim = c(-0.75, 2.0), expand = FALSE, clip = "off") +
  theme_void(base_family = d4z4_font) + theme(plot.margin = margin(1, 2, 0, 2, "mm"))

# ================================================================ (b) allele models (data unchanged)
b <- read_plot_data(file.path(PD, "fig3_b_models.tsv"))
stopifnot(nrow(b) == 18, sum(b$n) == 701,
          sum(b$n[b$locus == "4q35"]) == 351, sum(b$n[b$locus == "10q26"]) == 350,
          sum(b$n[b$model == "arrays in cis" & b$locus == "4q35"]) == 12,
          sum(b$n[b$model == "arrays in cis" & b$locus == "10q26"]) == 12)
b$composition <- factor(b$composition, levels = c("4-type", "10-type", "hybrid", "different type"))
b$distal <- factor(b$distal, levels = c("qA with a PAS", "qA without a PAS", "qB"))
b$model <- factor(b$model, levels = c("one array", "arrays in cis"))
b$locus <- factor(b$locus, levels = c("4q35", "10q26"))
stopifnot(!anyNA(b$composition), !anyNA(b$distal), !anyNA(b$model), !anyNA(b$locus))
col_comp <- c(`4-type` = "#B2182B", `10-type` = "#2166AC", hybrid = "#F1A340", `different type` = "#7E6148")
bar_w <- 0.86                          # was 0.70
dodge <- position_dodge2(preserve = "single", padding = 0.08)
# MSv9: each "arrays in cis" bar is annotated with the number of its ends whose arrays are joined
# across an assembly gap, written in parentheses after the count. The split is read from
# fig3_b_cis_gap_split.tsv, derived from
# _stage_/cis_arrays_2026-11-02/cis_alleles_table.tsv (column spacer_class, values starting
# values starting "assembly gap"), restricted to completeness == "complete end (one contig, telomere)".
gp <- read_plot_data(file.path(PD, "fig3_b_cis_gap_split.tsv"))
stopifnot(nrow(gp) == 5, sum(gp$n) == 24, sum(gp$gap_joined) == 12,
          all(gp$spacer_assembled + gp$gap_joined == gp$n))
gp_key <- paste(gp$locus, gp$distal, gp$composition)
bc <- b[b$model == "arrays in cis", ]
stopifnot(setequal(paste(bc$locus, bc$distal, bc$composition), gp_key),
          all(bc$n[match(gp_key, paste(bc$locus, bc$distal, bc$composition))] == gp$n))
# the in-cis bars are a few units wide on an axis that reaches 350, so the gap-joined share is
# written out next to those bars rather than hatched (2026-11-24)
b$bar_lab <- lab_comma(b$n)
mk <- match(paste(b$locus, b$distal, b$composition), gp_key)
cis <- b$model == "arrays in cis" & !is.na(mk)
b$bar_lab[cis] <- sprintf("%s (%d gap-joined)", lab_comma(b$n[cis]), gp$gap_joined[mk[cis]])
stopifnot(sum(cis) == 5)

panel_b <- ggplot(b, aes(n, distal, fill = composition)) +
  geom_col(width = bar_w, position = dodge) +
  geom_text(aes(label = bar_lab), hjust = -0.2, size = lab_mm, colour = col_text,
            position = position_dodge2(width = bar_w, preserve = "single", padding = 0.08)) +
  facet_grid(model ~ locus, scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = col_comp, name = "composition of the arrays") +
  scale_y_discrete(limits = rev(levels(b$distal))) +
  scale_x_continuous(name = "complete chromosome ends", labels = lab_comma, breaks = seq(0, 300, 100),
                     expand = expansion(mult = c(0, 0.12))) +
  theme_fig3() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 90, size = pt_head, colour = col_text),
        panel.spacing = grid::unit(2, "mm"))

# ================================================================ (c) unit size, complete vs joined
cdat <- read_plot_data(file.path(PD, "fig3_c_unit_size.tsv"))
ct   <- read_plot_data(file.path(PD, "fig3_c_tests.tsv"))
nn <- table(cdat$locus, cdat$group)
stopifnot(nn["4q35", "complete chromosome end"] == 329, nn["4q35", "joined from two or more contigs"] == 44,
          nn["10q26", "complete chromosome end"] == 314, nn["10q26", "joined from two or more contigs"] == 55)
stopifnot(all(ct$n_complete == c(329, 314)), all(ct$n_joined == c(44, 55)),
          signif(ct$P_mann_whitney, 2) == c(2.4e-5, 1.5e-6))
cdat$locus <- factor(cdat$locus, levels = c("4q35", "10q26"))
cdat$group <- factor(cdat$group, levels = c("complete chromosome end", "joined from two or more contigs"))
ct$locus <- factor(ct$locus, levels = levels(cdat$locus))
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
ct$stars <- stars(ct$P_mann_whitney)
stopifnot(all(ct$stars == "***"))
ymax_c <- max(cdat$unit_size)
br <- data.frame(locus = ct$locus, y = ymax_c + 6, lab = ct$stars)
nlab <- aggregate(unit_size ~ locus + group, cdat, length); names(nlab)[3] <- "n"
xlab_c <- function(locus) { x <- nlab[nlab$locus == locus, ]
  setNames(sprintf("%s\nn = %d", ifelse(x$group == "complete chromosome end", "complete end", "joined (lower bound)"), x$n), paste(locus, x$group)) }
cdat$xg <- factor(paste(cdat$locus, cdat$group), levels = paste(rep(levels(cdat$locus), each = 2), levels(cdat$group)))
xl <- c(xlab_c("4q35"), xlab_c("10q26"))
stopifnot(length(xl) == 4, all(levels(cdat$xg) %in% names(xl)))
panel_c <- ggplot(cdat, aes(xg, unit_size)) +
  geom_point(aes(colour = locus), position = position_jitter(width = 0.17, height = 0, seed = 1),
             size = d4z4_point * 0.45, alpha = 0.45, stroke = 0) +
  geom_boxplot(width = 0.46, outlier.shape = NA, fill = NA, linewidth = d4z4_lw$data, colour = col_text) +
  geom_segment(data = br, aes(x = 1, xend = 2, y = y, yend = y), inherit.aes = FALSE, linewidth = d4z4_lw$axis, colour = col_text) +
  geom_segment(data = rbind(transform(br, x = 1), transform(br, x = 2)), aes(x = x, xend = x, y = y, yend = y - 3),
               inherit.aes = FALSE, linewidth = d4z4_lw$axis, colour = col_text) +
  geom_text(data = br, aes(x = 1.5, y = y + 0.6, label = lab), inherit.aes = FALSE, size = pt2mm(10), colour = col_text, vjust = 0) +
  scale_colour_manual(values = col_locus, guide = "none") +
  facet_wrap(~ locus, nrow = 1, scales = "free_x") +
  scale_y_continuous(name = "allele size (complete units)", breaks = seq(0, 100, 25),
                     limits = c(0, ymax_c + 16), expand = expansion(mult = c(0.02, 0))) +
  scale_x_discrete(labels = xl) +
  coord_cartesian(clip = "off") +
  theme_fig3(grid_y = TRUE) +
  theme(axis.title.x = element_blank(), panel.spacing = grid::unit(6, "mm"))

# ================================================================ (c) MSv9: short alleles (MSv8 Fig. 4c)
# Content unchanged; re-coloured to the Figure 3 palette, 10q26 qA in the 10-type blue of panel (b).
sa <- read_plot_data(file.path(PD, "fig4_c_short_alleles.tsv"))
cpf <- read_plot_data(file.path(PD, "fig4_c_fisher_comparisons.tsv"))
s_lev <- c("4q35 permissive", "4q35 qA no PAS", "4q35 qB", "10q26 qA")
s_lab <- c("4q35 qA with a PAS\n(permissive)", "4q35 qA without\na PAS", "4q35 qB", "10q26 qA")
stopifnot(setequal(sa$group, s_lev),
          paste(sa$short, sa$alleles, sep = "/")[match(s_lev, sa$group)] == c("6/138", "0/7", "11/155", "62/281"))
col_short <- c(`4q35 permissive` = unname(col_comp[["4-type"]]), `4q35 qA no PAS` = "#F4A582",
               `4q35 qB` = "#F4A582", `10q26 qA` = unname(col_comp[["10-type"]]))
sa$fillg <- sa$group
sa$group <- factor(sa$group, levels = s_lev, labels = s_lab)
starf <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
cpf$stars <- starf(cpf$P_fisher)
stopifnot(identical(cpf$stars, c("***", "***", "")))
ypos <- setNames(4:1, s_lev)
brk_c <- cpf[cpf$stars != "", ]
brk_c$y1 <- ypos[brk_c$group_1]; brk_c$y2 <- ypos[brk_c$group_2]
brk_c$x <- c(36.6, 31.5)[match(brk_c$group_1, c("4q35 permissive", "4q35 qB"))]
stopifnot(nrow(brk_c) == 2, all(!is.na(brk_c$x)), max(sa$pct_short) < 23)
brk_seg <- rbind(data.frame(x = brk_c$x, xend = brk_c$x, y = brk_c$y1, yend = brk_c$y2),
                 data.frame(x = brk_c$x, xend = brk_c$x - 0.7, y = brk_c$y1, yend = brk_c$y1),
                 data.frame(x = brk_c$x, xend = brk_c$x - 0.7, y = brk_c$y2, yend = brk_c$y2))
panel_short <- ggplot(sa, aes(pct_short, group)) +
  geom_col(aes(fill = fillg), width = 0.64) +
  geom_text(aes(label = sprintf("%d/%d", short, alleles)), hjust = -0.15, size = lab_mm, colour = col_text) +
  geom_segment(data = brk_seg, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
               linewidth = d4z4_lw$axis, colour = col_text) +
  geom_text(data = brk_c, aes(x = x + 0.6, y = (y1 + y2) / 2, label = stars), inherit.aes = FALSE,
            hjust = 0, vjust = 0.75, size = pt2mm(10), colour = col_text) +
  scale_fill_manual(values = col_short, guide = "none") +
  scale_y_discrete(limits = rev(s_lab)) +
  scale_x_continuous(name = "short alleles, \u2264 10 units (%)", breaks = seq(0, 20, 10),
                     limits = c(0, 41.2), expand = expansion(mult = c(0, 0))) +
  guides(x = guide_axis(cap = "upper")) +
  theme_fig3() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(lineheight = 0.95), plot.margin = margin(1, 1, 1, 1, "mm"))

# ================================================================ composite
tag_theme <- theme(plot.tag = element_text(size = d4z4_pt$panel_letter, family = d4z4_font, face = "bold"))
dir.create("out", showWarnings = FALSE)
sv <- function(p, stem, w, h) {
  ggsave(paste0(stem, ".pdf"), p, width = w, height = h, units = "mm", device = grDevices::cairo_pdf, bg = "white")
  ggsave(paste0(stem, ".png"), p, width = w, height = h, units = "mm", dpi = 450, device = "png",
         type = "cairo", bg = "white")
}
# MSv9 Figure 3: a (schematic), b (allele models, in-cis gap-joined counts), c (short alleles, from MSv8 Fig. 4c)
fig <- panel_a / panel_b / free(panel_short) + plot_layout(heights = c(0.34, 1.30, 0.62)) +
  plot_annotation(tag_levels = "a") & tag_theme
sv(fig, "out/Figure3", 174, 196)
# MSv9 Fig. S19: the MSv8 panel 3c, unchanged, standalone
sv(panel_c, "out/FigS19", 140, 95)
cat("MSv9 Figure 3 and Fig. S19 written\n")
cat("cis gap split reported to the manuscript side:\n")
print(gp[, c("locus", "distal", "composition", "n", "spacer_assembled", "gap_joined")])
