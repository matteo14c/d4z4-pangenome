# Figure 1 (redraw, 2026-11-02): a sequence-only taxonomy of human D4Z4-like
# repeats and the distinct status of L01. Taxonomy v3.
# Plot data: plot_data/fig1_*.tsv, written by fig1_2026-11-02_prep.py from the
# source files listed there. This script adds the derived tables
# fig1_c_cluster_order.tsv, fig1_c_average_linkage_merges.tsv,
# fig1_f_beeswarm_points.tsv and fig1_f_beeswarm_subsample_summary.tsv, and renders
# two composites that differ only in panel f: figure1_2026-11-02_heatmapF (100-bp
# bin shares) and figure1_2026-11-02_beeswarmF (subsampled quasirandom swarm).
# Run from _stage_/mainfigs_2026-11-02/figure1/.
grDevices::pdf(NULL)   # layer_data()/ggplot_build() open a device; keep Rplots.pdf out of the tree
source("style_d4z4.R")
suppressPackageStartupMessages({
  library(patchwork); library(grid); library(dplyr); library(scales)
})
PD  <- "plot_data/fig1"
OUT <- "out"
dir.create(OUT, showWarnings = FALSE)
TAX <- c(sprintf("L%02d", 1:15), sprintf("l%d", 16:25))
stopifnot(length(TAX) == 25)

ann     <- pt2mm(d4z4_pt$annotation)      # 7 pt in-plot text
lab_pt  <- 8                              # lineage / sub-lineage category labels
fig_w   <- 174                            # mm
tag_th  <- theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold",
                                         family = d4z4_font),
                 plot.tag.position = "topleft", plot.tag.location = "margin")
col_lt  <- "#3C5488"; col_ge <- "#B2182B"   # unit-length classes (panel b and beeswarmF points); col_ge also = 3,100-bp line in heatmapF

# ================================================================ a: the catalog
a_counts <- read_plot_data(file.path(PD, "fig1_a_catalog_counts.tsv"))
a_contig <- read_plot_data(file.path(PD, "fig1_a_copies_by_contig_length.tsv"))
stopifnot(identical(as.numeric(a_counts$value), c(464, 232, 242963, 170368)),
          identical(a_contig$contig_class, c("<1 Mb", "1-10 Mb", ">10 Mb")),
          sum(a_contig$copies) == 242963,
          identical(sprintf("%.1f%%", 100 * a_contig$fraction), c("2.1%", "21.9%", "76.1%")))

# one plot: the four catalog counts above a horizontal stacked bar of contig-length
# classes (ascending length from left to right). Class names sit on the x axis
# below the bar (ticks at segment centres, two tiers); proportions inside the bar.
strip <- data.frame(y = c(4.45, 3.6, 2.75, 1.9), value = lab_comma(a_counts$value),
                    item = a_counts$item)
a_contig$contig_class <- factor(a_contig$contig_class, levels = c("<1 Mb", "1-10 Mb", ">10 Mb"))
a_contig$xmax <- cumsum(a_contig$fraction)
a_contig$xmin <- a_contig$xmax - a_contig$fraction
a_contig$xmid <- (a_contig$xmin + a_contig$xmax) / 2
a_contig$pct  <- sprintf("%.1f%%", 100 * a_contig$fraction)
a_contig$axis_lab <- c("<1 Mb", "1\u201310 Mb", ">10 Mb")
# the <1 Mb segment (2.1%) is too narrow for its label: it sits just left of the bar
a_contig$tx   <- ifelse(a_contig$fraction < 0.05, -0.015, a_contig$xmid)
a_contig$hj   <- ifelse(a_contig$fraction < 0.05, 1, 0.5)
a_contig$tcol <- c(col_text, col_text, "white")
panel_a <- ggplot(a_contig) +
  geom_text(data = strip, aes(0.25, y, label = value), hjust = 1,
            size = pt2mm(d4z4_pt$mini_heading), fontface = "bold", colour = col_accent[["dark"]]) +
  geom_text(data = strip, aes(0.275, y, label = item), hjust = 0, size = ann, colour = col_text) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill = contig_class), colour = NA) +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = NA,
           colour = col_text_secondary, linewidth = d4z4_lw$axis * 0.6) +
  geom_text(aes(x = tx, y = 0.5, label = pct, hjust = hj, colour = I(tcol)), size = ann) +
  scale_fill_manual(values = c(`<1 Mb` = col_accent[["light"]], `1-10 Mb` = col_accent[["mid"]],
                               `>10 Mb` = col_accent[["dark"]]), guide = "none") +
  scale_x_continuous(breaks = a_contig$xmid, labels = a_contig$axis_lab,
                     guide = guide_axis(n.dodge = 2), expand = expansion(0)) +
  scale_y_continuous(expand = expansion(0)) +
  coord_cartesian(xlim = c(-0.13, 1), ylim = c(0, 4.85), clip = "off") +
  labs(tag = "a") +
  theme_d4z4_draft() + tag_th +
  theme(axis.title = element_blank(), axis.line = element_blank(),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.ticks.x = element_line(colour = col_text_secondary),
        axis.ticks.length.x = unit(0.9, "mm"),
        plot.margin = margin(1, 4, 0, 1, "mm"))
zero_pw <- plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))

# unit-length axes of b and f: data and bins in bp, tick labels in kb (one decimal)
lab_kb <- function(x) sprintf("%.1f", x / 1000)

# ================================================================ b: unit length, all copies
b   <- read_plot_data(file.path(PD, "fig1_b_unit_length_25bp_bins.tsv"))
bst <- read_plot_data(file.path(PD, "fig1_b_summary_stats.tsv"))
b$ge <- as.logical(b$ge3100)
stopifnot(!anyNA(b$ge))
stopifnot(sum(b$n) == 242963, sum(b$n[b$ge]) == 32433, sum(b$n[!b$ge]) == 210530,
          !any(duplicated(b$bin25r)), all(b$bin25r[b$ge] > 3100), all(b$bin25r[!b$ge] <= 3100),
          bst$n_valley_2850_3299 == 1584, bst$n_bin_3101_3125 == 1077,
          b$n[b$bin25r == 3125] == 1077)
b$cls <- factor(ifelse(b$ge, "ge", "lt"), levels = c("lt", "ge"))
ytop <- max(b$n)
panel_b <- ggplot(b, aes(bin25r - 12.5, n, fill = cls)) +
  annotate("rect", xmin = 2850, xmax = 3300, ymin = 0, ymax = Inf,
           fill = col_reference, alpha = 0.13) +
  geom_col(width = 25) +
  geom_vline(xintercept = 3100, linetype = "22", linewidth = d4z4_lw$reference, colour = col_text) +
  annotate("text", x = 400, y = ytop * 0.97, hjust = 0, vjust = 1, size = ann,
           colour = col_lt, label = "< 3,100 bp") +
  annotate("text", x = 400, y = ytop * 0.66, hjust = 0, vjust = 1, size = ann,
           colour = col_ge, label = "\u2265 3,100 bp") +
  scale_fill_manual(values = c(lt = col_lt, ge = col_ge), guide = "none") +
  scale_y_sqrt(name = "copies", labels = lab_comma, breaks = c(0, 2500, 10000, 40000),
               limits = c(0, ytop), expand = expansion(mult = c(0, 0.02))) +
  scale_x_continuous(name = "unit length (kb)", labels = lab_kb, breaks = seq(500, 3500, 500)) +
  labs(tag = "b") +
  theme_d4z4_draft(grid_y = TRUE) + tag_th

# ================================================================ c: abundance and Nei distance
ab  <- read_plot_data(file.path(PD, "fig1_c_lineage_abundance.tsv"))
nm  <- read_plot_data(file.path(PD, "fig1_c_nei_matrix.tsv"))
npl <- read_plot_data(file.path(PD, "fig1_c_nei_pairwise_long.tsv"))
stopifnot(identical(ab$assigned_lineages, TAX), sum(ab$copies) == 170368,
          identical(nm$lineage, TAX), identical(colnames(nm)[-1], TAX), nrow(npl) == 300)
M <- as.matrix(nm[, TAX]); rownames(M) <- nm$lineage
stopifnot(isSymmetric(unname(M)), all(diag(M) == 0))
# average linkage (UPGMA) on the Nei distance matrix; leaf order as returned by hclust
hc  <- hclust(as.dist(M), method = "average")
ord <- hc$labels[hc$order]
stopifnot(length(ord) == 25, setequal(ord, TAX))
write.table(data.frame(position = 1:25, lineage = ord,
                       copies = ab$copies[match(ord, ab$assigned_lineages)]),
            file.path(PD, "fig1_c_cluster_order.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# record the merge steps as well (height = average Nei distance between the joined groups)
mg <- data.frame(step = seq_len(nrow(hc$merge)), left = hc$merge[, 1], right = hc$merge[, 2],
                 height = hc$height)
lab_of <- function(i) if (i < 0) hc$labels[-i] else paste0("step", i)
mg$left  <- vapply(mg$left, lab_of, ""); mg$right <- vapply(mg$right, lab_of, "")
write.table(mg, file.path(PD, "fig1_c_average_linkage_merges.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

dlim <- range(npl$nei_distance)
ab$lin <- factor(ab$assigned_lineages, levels = ord)
pc_bar <- ggplot(ab, aes(lin, copies)) +
  geom_col(fill = col_neutral, width = 0.72) +
  scale_y_sqrt(name = "copies", labels = lab_comma, breaks = c(0, 10000, 30000),
               limits = c(0, max(ab$copies)), expand = expansion(mult = c(0, 0.04))) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  labs(tag = "c") +
  theme_d4z4_draft(grid_y = TRUE) + tag_th +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        plot.margin = margin(1, 1, 0.6, 1, "mm"))

long <- expand.grid(l1 = TAX, l2 = TAX, stringsAsFactors = FALSE)
long$d <- M[cbind(long$l1, long$l2)]
long$d[long$l1 == long$l2] <- NA                      # self-comparison, drawn grey
long$l1 <- factor(long$l1, levels = ord)
long$l2 <- factor(long$l2, levels = rev(ord))
pc_mat <- ggplot(long, aes(l1, l2, fill = d)) +
  geom_tile() +
  scale_fill_viridis_c(option = heatmap_option, limits = dlim, na.value = col_null, guide = "none") +
  coord_cartesian(expand = FALSE) +
  theme_d4z4_draft() +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(size = lab_pt, angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(size = lab_pt),
        axis.ticks = element_blank(), axis.line = element_blank(),
        plot.margin = margin(0, 1, 1, 1, "mm"))

set.seed(1)
npl$y <- runif(nrow(npl), -1, 1)
hl  <- npl[npl$lineage_1 == "L01" & npl$lineage_2 == "L02", ]
stopifnot(nrow(hl) == 1, hl$rank_ascending == 120, round(hl$nei_distance, 4) == 0.0544)
med <- median(npl$nei_distance)
stopifnot(round(med, 4) == 0.0615)
pc_strip <- ggplot(npl, aes(nei_distance, y, colour = nei_distance)) +
  geom_point(size = d4z4_point * 0.5, alpha = 0.85) +
  annotate("segment", x = med, xend = med, y = -1.25, yend = 1.25, linetype = "22",
           linewidth = d4z4_lw$reference, colour = col_text) +
  geom_point(data = hl, shape = 21, size = d4z4_point * 1.5, stroke = 0.45,
             colour = col_text, fill = NA) +
  geom_segment(data = hl, aes(x = nei_distance, xend = nei_distance, y = y + 0.4, yend = 1.9),
               linewidth = d4z4_lw$axis, colour = col_text_secondary) +
  geom_text(data = hl, aes(y = 2.05, label = "L01\u2013L02"), vjust = 0, hjust = 0.5,
            size = ann, colour = col_text) +
  scale_colour_viridis_c(option = heatmap_option, guide = "none", limits = dlim) +
  scale_x_continuous(name = "multiallelic Nei distance", breaks = c(0.05, 0.10, 0.15)) +
  coord_cartesian(ylim = c(-1.3, 3.2), clip = "off") +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        plot.margin = margin(1.5, 1, 1, 1, "mm"))

# relative panel heights; the composite height is tuned so that the bar panel
# is 8.4 mm tall (1.5 x the 5.6 mm of the 2026-10-30 draft), checked on the render
c_heights <- c(8.3, 72.5, 6.5)
panel_c <- (pc_bar / pc_mat / pc_strip) + plot_layout(heights = c_heights) + zero_pw
# MSv9: the former panel c becomes supplementary figure S17, standalone and untagged
panel_S17 <- ((pc_bar + labs(tag = NULL)) / pc_mat / pc_strip) +
  plot_layout(heights = c_heights) + zero_pw

# ================================================================ d: chromosome composition
d  <- read_plot_data(file.path(PD, "fig1_d_chromosome_composition.tsv"))
ds <- read_plot_data(file.path(PD, "fig1_d_lineage_summary.tsv"))
stopifnot(sum(d$n) == 1083, identical(ds$lineage, TAX), sum(ds$control_copies) == 1083,
          all(abs(tapply(d$share, d$lineage, sum) - 1) < 1e-9))
chr_lev <- c("chr4", "chr10", "chr1", "chr13", "chr14", "chr15", "chr21", "chr22",
             "chr3", "chr9", "chrY")
stopifnot(setequal(unique(d$chromosome), chr_lev))
col_chr <- c(chr4 = "#B2182B", chr10 = "#2166AC", chr1 = "#F1A340", chr13 = "#7FBC41",
             chr14 = "#4D9221", chr15 = "#C51B7D", chr21 = "#DE77AE", chr22 = "#8073AC",
             chr3 = "#80CDC1", chr9 = "#BF812D", chrY = "#8C8C8C")
d$chromosome <- factor(d$chromosome, levels = chr_lev)
d$ypos <- 26 - match(d$lineage, TAX)                  # L01 at the top (25), l25 at the bottom (1)
d_breaks <- 26 - seq_along(TAX)
d_n_lab  <- lab_comma(ds$control_copies)               # ds is in TAX order (asserted above)
panel_d <- ggplot(d, aes(share, ypos, fill = chromosome)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.18, orientation = "y",
           position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = col_chr, name = NULL,
                    guide = guide_legend(nrow = 2, byrow = TRUE,
                                         keyheight = unit(2.6, "mm"), keywidth = unit(2.6, "mm"))) +
  scale_x_continuous(labels = percent_format(accuracy = 1), breaks = c(0, 0.5, 1),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_y_continuous(breaks = d_breaks, labels = TAX, expand = expansion(add = 0.6),
                     sec.axis = sec_axis(transform = ~ ., name = "control copies",
                                         breaks = d_breaks, labels = d_n_lab)) +
  labs(tag = "c") +
  theme_d4z4_draft() + tag_th +
  theme(axis.title.x = element_blank(), axis.title.y.left = element_blank(),
        axis.title.y.right = element_text(size = d4z4_pt$axis_title, angle = 90,
                                          margin = margin(0, 0, 0, 1, "mm")),
        axis.text.y.left = element_text(size = lab_pt),
        axis.text.y.right = element_text(size = d4z4_pt$axis_text, hjust = 1,
                                         colour = col_text_secondary),
        axis.ticks.y = element_blank(), axis.line.y.right = element_blank(),
        axis.line.y.left = element_line(colour = col_text, linewidth = d4z4_lw$axis),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-1, 0, 0, 0, "mm"), legend.justification = "center",
        legend.text = element_text(size = d4z4_pt$legend_text, margin = margin(0, 2, 0, 0.8, "mm")))

# check, on the built plot, that each row's lineage label, its secondary-axis count and
# its bar segments refer to the same lineage
bd  <- ggplot_build(panel_d)
pp  <- bd$layout$panel_params[[1]]
lab_l <- setNames(pp$y$get_labels(), pp$y$get_breaks())
lab_r <- setNames(pp$y.sec$get_labels(), pp$y.sec$get_breaks())
stopifnot(identical(unname(lab_l[as.character(d_breaks)]), TAX),
          identical(unname(lab_r[as.character(d_breaks)]), lab_comma(ds$control_copies)))
seg <- layer_data(panel_d, 1)
seg_tot <- tapply(seg$xmax - seg$xmin, round(seg$y), sum)
stopifnot(all(abs(seg_tot - 1) < 1e-9),
          all(tapply(seg$fill, round(seg$y), length)[as.character(d_breaks)] == ds$n_chromosomes))

# ================================================================ e: L01 by sub-lineage
e <- read_plot_data(file.path(PD, "fig1_e_l01_sublineage_by_chromosome.tsv"))
e$represented <- as.logical(e$represented)
stopifnot(!anyNA(e$represented))
stopifnot(nrow(e) == 8, sum(e$chr4, na.rm = TRUE) == 101, sum(e$chr10, na.rm = TRUE) == 82,
          identical(e$sublineage[!e$represented], c("L01.s04", "L01.s08")))
e$signif[is.na(e$signif)] <- ""
sig_ok <- with(e[e$represented, ], all(
  (fdr < 0.001 & signif == "***") | (fdr >= 0.001 & fdr < 0.01 & signif == "**") |
  (fdr >= 0.01 & fdr < 0.05 & signif == "*") | (fdr >= 0.05 & signif == "n.s.")))
stopifnot(sig_ok)
el <- rbind(data.frame(sublineage = e$sublineage, chromosome = "chr4",  n = e$chr4),
            data.frame(sublineage = e$sublineage, chromosome = "chr10", n = e$chr10))
el$chromosome <- factor(el$chromosome, levels = c("chr4", "chr10"))
el$sublineage <- factor(el$sublineage, levels = rev(e$sublineage))
el$lab  <- ifelse(is.na(el$n), "\u2013", lab_comma(el$n))
# dark text on the light half of the colour scale (contrast), white on the dark half
el$tcol <- ifelse(is.na(el$n), col_text_secondary,
                  ifelse(el$n > 0.5 * max(el$n, na.rm = TRUE), col_text, "white"))
es <- data.frame(sublineage = factor(e$sublineage, levels = levels(el$sublineage)), lab = e$signif)
panel_e <- ggplot(el, aes(chromosome, sublineage)) +
  geom_tile(aes(fill = n), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab, colour = I(tcol)), size = ann) +
  geom_text(data = es, aes(x = 2.62, y = sublineage, label = lab), hjust = 0,
            size = ann, colour = col_text, inherit.aes = FALSE) +
  scale_fill_viridis_c(option = heatmap_option, na.value = fig1_colours$background,
                       name = "control copies", limits = c(0, max(el$n, na.rm = TRUE)),
                       breaks = c(0, 40, 80),
                       guide = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(16, "mm"),
                                               title.position = "top")) +
  scale_x_discrete(expand = expansion(add = c(0.5, 0.5))) +
  coord_cartesian(clip = "off") +
  labs(tag = "d") +
  theme_d4z4_draft() + tag_th +
  theme(axis.title = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        axis.text.y = element_text(size = lab_pt),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(1.5, 9, 1.5, 1.5, "mm"))

# ================================================================ f: unit length by lineage
f   <- read_plot_data(file.path(PD, "fig1_f_core_unit_length_100bp_by_lineage.tsv"))
iqr <- read_plot_data(file.path(PD, "fig1_f_lineage_iqr.tsv"))
stopifnot(sum(f$n) == 170368, identical(iqr$assigned_lineages, TAX),
          all(abs(tapply(f$frac, f$assigned_lineages, sum) - 1) < 1e-9),
          min(f$bin100r) >= 2700, max(f$bin100r) <= 3600)
f$lin   <- factor(f$assigned_lineages, levels = rev(TAX))
iqr$lin <- factor(iqr$assigned_lineages, levels = rev(TAX))
f_x <- scale_x_continuous(name = "unit length (kb)", labels = lab_kb, limits = c(2600, 3600),
                          breaks = seq(2600, 3600, 200), expand = expansion(mult = c(0.01, 0.01)))
f_theme <- theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
                 axis.text.y = element_text(size = lab_pt))

panel_f_heat <- ggplot(f, aes(bin100r - 50, lin, fill = frac)) +
  geom_tile(width = 100, height = 0.84) +
  geom_segment(data = iqr, aes(x = q25_bp, xend = q75_bp, y = lin, yend = lin),
               colour = col_text, linewidth = d4z4_lw$data, inherit.aes = FALSE) +
  geom_point(data = iqr, aes(median_bp, lin), colour = col_text,
             size = d4z4_point * 0.4, inherit.aes = FALSE) +
  geom_vline(xintercept = 3100, linetype = "22", linewidth = d4z4_lw$reference, colour = col_ge) +
  scale_fill_viridis_c(option = heatmap_option, name = "lineage's copy",
                       labels = percent_format(accuracy = 1), transform = "sqrt",
                       limits = c(0, 1), breaks = c(0.01, 0.1, 0.3, 0.6, 1),
                       guide = guide_colourbar(barheight = unit(20, "mm"), barwidth = unit(2, "mm"))) +
  f_x +
  labs(tag = "e") +
  theme_d4z4_draft() + tag_th + f_theme

# ---- f, beeswarm-like variant. No beeswarm package (ggbeeswarm, vipor, beeswarm)
# is installed in the figures env, so quasirandom offsets are computed here:
# per lineage, a random subsample of up to n_show copies (R sample.int after
# set.seed(f_seed), lineages in taxonomy order); vertical offset of each copy =
# van der Corput number in [-1, 1] assigned by rank of unit length (ties by
# element_id) x Gaussian kernel density of unit length at the copy (bandwidth
# 10 bp) relative to the highest density among the lineage's shown copies x 0.42
# row heights. Medians are those of ALL copies of the lineage.
ul <- read.delim(gzfile(file.path(PD, "fig1_f_unit_length_per_copy.tsv.gz")), stringsAsFactors = FALSE)
stopifnot(nrow(ul) == 170368, setequal(unique(ul$assigned_lineages), TAX),
          !anyDuplicated(ul$element_id))
med_all <- tapply(ul$unit_length_bp, ul$assigned_lineages, median)[TAX]
stopifnot(all(med_all == iqr$median_bp))
n_show <- 500; f_seed <- 20261102; f_bw <- 10; f_halfwidth <- 0.42
vdc <- function(n, base = 2) vapply(seq_len(n), function(i) {
  r <- 0; f <- 1 / base
  while (i > 0) { r <- r + f * (i %% base); i <- i %/% base; f <- f / base }
  r
}, numeric(1))
set.seed(f_seed)
sw <- do.call(rbind, lapply(TAX, function(l) {
  d <- ul[ul$assigned_lineages == l, ]
  k <- min(n_show, nrow(d))
  d <- d[sort(sample.int(nrow(d), k)), ]
  den <- density(d$unit_length_bp, bw = f_bw, kernel = "gaussian")
  rel <- approx(den$x, den$y, xout = d$unit_length_bp)$y
  rel <- rel / max(rel)
  q <- numeric(k)
  q[order(d$unit_length_bp, d$element_id)] <- 2 * vdc(k) - 1
  d$offset <- f_halfwidth * rel * q
  d
}))
stopifnot(all(table(sw$assigned_lineages)[TAX] == pmin(n_show, table(ul$assigned_lineages)[TAX])),
          all(abs(sw$offset) <= f_halfwidth))
write.table(sw[, c("assigned_lineages", "element_id", "unit_length_bp", "offset")],
            file.path(PD, "fig1_f_beeswarm_points.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# what the subsample leaves out, per lineage (100-bp right-closed bins, as in heatmapF)
bin_r <- function(x) ceiling(x / 100) * 100
sws <- do.call(rbind, lapply(TAX, function(l) {
  a <- ul$unit_length_bp[ul$assigned_lineages == l]; s_ <- sw$unit_length_bp[sw$assigned_lineages == l]
  miss <- setdiff(unique(bin_r(a)), unique(bin_r(s_)))
  data.frame(lineage = l, copies = length(a), shown = length(s_), median_all_bp = median(a),
             median_shown_bp = median(s_), bins_all = length(unique(bin_r(a))),
             bins_shown = length(unique(bin_r(s_))), copies_in_bins_not_shown = sum(bin_r(a) %in% miss))
}))
write.table(sws, file.path(PD, "fig1_f_beeswarm_subsample_summary.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
sw$y <- 26 - match(sw$assigned_lineages, TAX) + sw$offset
# colour rule and colours of panel b: red >= 3,100 bp, blue < 3,100 bp
sw$cls <- factor(ifelse(sw$unit_length_bp >= 3100, "ge", "lt"), levels = c("lt", "ge"))
stopifnot(!anyNA(sw$cls))
f_med <- data.frame(y = 26 - seq_along(TAX), x = as.numeric(med_all))
panel_f_swarm <- ggplot(sw, aes(unit_length_bp, y, colour = cls)) +
  geom_vline(xintercept = 3100, linetype = "22", linewidth = d4z4_lw$reference, colour = col_text) +
  geom_point(shape = 16, size = 0.36, stroke = 0, alpha = 0.45) +
  scale_colour_manual(values = c(lt = col_lt, ge = col_ge), guide = "none") +
  geom_segment(data = f_med, aes(x = x, xend = x, y = y - 0.46, yend = y + 0.46),
               colour = col_text, linewidth = d4z4_lw$axis, inherit.aes = FALSE) +
  scale_y_continuous(breaks = 26 - seq_along(TAX), labels = TAX, expand = expansion(add = 0.6)) +
  f_x +
  labs(tag = "e") +
  theme_d4z4_draft() + tag_th + f_theme

# ================================================================ composite
fig_h <- 232                    # Springer Nature artwork maximum: 174 x 234 mm
save_fig <- function(plot, stem, w = fig_w, h = fig_h, dpi = 450) {
  ggsave(paste0(stem, ".pdf"), plot, width = w, height = h, units = "mm",
         device = grDevices::cairo_pdf, bg = "white")
  ggsave(paste0(stem, ".png"), plot, width = w, height = h, units = "mm", dpi = dpi,
         bg = "white", device = "png", type = "cairo")
}
# MSv9 layout: the Nei block (MSv8 panel c) has moved to Fig. S17, so the five
# remaining panels are a | b, then c (MSv8 d) | d (MSv8 e), then e (MSv8 f) full width.
compose <- function(pf) {
  no_m <- theme(plot.margin = margin(0, 0, 0, 0))
  w <- function(x) wrap_elements(full = x) + no_m
  row1 <- (w(panel_a) | w(panel_b)) + plot_layout(widths = c(0.62, 1.12)) + zero_pw
  row2 <- (w(panel_d) | w(panel_e)) + plot_layout(widths = c(0.74, 0.50)) + zero_pw
  row3 <- pf
  (w(row1) / w(row2) / w(row3)) + plot_layout(heights = row_h) +
    plot_annotation(theme = theme(plot.margin = margin(1, 1, 1, 1, "mm")))
}
row_h <- c(34, 108, 90)
# two composites, identical except for panel f
# The beeswarm panel f is used; only that composite is rendered. panel_f_heat is
# kept above for reference; figure1_2026-11-02_heatmapF (bp axes) was rendered by the
# previous version of this script and is not overwritten.
stopifnot(identical(lab_kb(seq(2600, 3600, 200)), c("2.6", "2.8", "3.0", "3.2", "3.4", "3.6")),
          identical(lab_kb(seq(500, 3500, 500)), c("0.5", "1.0", "1.5", "2.0", "2.5", "3.0", "3.5")))
save_fig(compose(panel_f_swarm), file.path(OUT, "Figure1"))
save_fig(panel_S17, file.path(OUT, "FigS17"), w = 140, h = 157)
cat("MSv9 Figure 1 and Fig. S17 written\n")
