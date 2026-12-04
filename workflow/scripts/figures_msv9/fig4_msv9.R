# Figure 4 version d (pre-final 2026-11-03): copy of _stage_/mainfigs_2026-11-02/figure4/fig4_2026-11-02c.R in which
# (a) the row '10B161 label at 4q35' is renamed 'P10 window at 4q35' (same 11 ends, same counts and P), and
# (b) is redrawn as two layers per configuration (what the window reads; the complete name), all 797 ends.
# Plot data written by fig4d_prep_2026-11-03.py. Run from this directory.
# Figure 4 (redraw of 2026-11-02; version c: panel (d) brackets Bonferroni-corrected over the 13 comparisons of Data S18 tested with >= 10 alleles per group, 2026-11-02). Restricted census, 230-label manifest. In-figure captions, titles and
# statistics removed (2026-11-02); their content is in the legend.
#   (a) allele configurations by macro-population: one small bar chart per configuration, five
#       macro-population bars side by side; asterisk = Bonferroni-corrected P < 0.05 against the other four
#   (b) published labels of the proximal window by configuration; the dominant configuration on its own
#       full-scale axis, the other four on an expanded axis (0-25 ends)
#   (c) short alleles by locus and distal end; brackets and asterisks for the significant Fisher comparisons
#   (d) NEW: allele size by macro-population, 4q35 permissive / 10q26 qA / 4q35 qB, n per box; brackets for
#       the permissive vs 10q26 qA comparison reported in the Results, where P < 0.05 and both n >= 10
# Plot data: plot_data/*.tsv, written by fig4_prep_2026-11-02.py (every number asserted there).
# Run from this directory:
#   Rscript fig4_msv9.R   (run from this directory)
source("style_d4z4.R")
if (nzchar(Sys.getenv("FIG_FONT"))) { fig1_font_family <- Sys.getenv("FIG_FONT"); d4z4_font <- fig1_font_family }
suppressPackageStartupMessages({library(patchwork); library(grid)})
PD <- "plot_data/fig4"
ZOOM_MAX <- 25          # expanded axis of panel (b), lower row; the four configurations hold at most 25 ends
DRAW_ALL_TESTABLE_D <- FALSE   # TRUE also draws the qB comparisons of Data S18 (not reported in the Results)
pt_head <- 9; pt_lab <- d4z4_pt$axis_title; stopifnot(pt_lab == 8)
lab_mm <- pt2mm(pt_lab)
star_mm <- pt2mm(10)            # significance asterisks, all panels
MP <- c("AFR", "AMR", "EAS", "EUR", "SAS")
theme_fig4 <- function(...) theme_d4z4_draft(...) +
  theme(axis.title = element_text(size = pt_head), axis.text = element_text(size = pt_lab, colour = col_text),
        strip.text = element_text(size = pt_lab, colour = col_text), legend.text = element_text(size = pt_lab),
        legend.title = element_text(size = pt_lab))
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
col_class <- c(`4q35 permissive` = col_allele_group[["chr4 permissive"]],
               `4q35 qA no PAS`  = col_allele_group[["chr4 non-permissive"]],
               `4q35 qB`         = col_allele_group[["chr4 non-permissive"]],
               `10q26 qA`        = col_allele_group[["chr10"]])

# ================================================================ (a) configurations by macro-population
a <- read_plot_data(file.path(PD, "fig4_a_configurations_by_macropopulation.tsv"))
# MSv9 chart order: the configurations listed as exceptions in Table 3 come first, in the order of
# the MSv9 figure specification, then the four common configurations. Data unchanged.
lev <- c("P10 window at 4q35", "10q26-type end on an acrocentric short arm", "hybrid array",
         "4-type array at 10q26", "arrays in cis at 4q35", "arrays in cis at 10q26",
         "permissive 4q35 allele", "qB 4q35 allele", "short 4q35 allele", "short 10q26 allele")
labs_a <- c("P10 window\nat 4q35", "acrocentric\n10q26-type end", "hybrid\narray",
            "4-type array\nat 10q26", "arrays in cis\nat 4q35", "arrays in cis\nat 10q26",
            "permissive\n4q35 allele", "qB allele\nat 4q35", "short\n4q35 allele", "short\n10q26 allele")
stopifnot(nrow(a) == 50, setequal(unique(a$configuration), lev), setequal(unique(a$macropopulation), MP))
a$configuration <- factor(a$configuration, levels = lev, labels = labs_a)
den <- unique(a[, c("macropopulation", "haplotypes_in_macropopulation")])
den <- den[match(MP, den$macropopulation), ]
stopifnot(nrow(den) == 5, all(den$haplotypes_in_macropopulation == c(114, 78, 89, 48, 68)),
          sum(den$haplotypes_in_macropopulation) == 397)
a$macro_lab <- factor(a$macropopulation, levels = MP, labels = sprintf("%s (%d)", MP, den$haplotypes_in_macropopulation))
a$sig <- a$P_bonferroni < 0.05                       # recomputed here; the TSV flag is not trusted
stopifnot(sum(a$sig) == 9, all(abs(a$pct - 100 * a$haplotypes_with / a$haplotypes_in_macropopulation) < 1e-9))
pal_a <- setNames(col_population[MP], levels(a$macro_lab))
ymax_a <- aggregate(pct ~ configuration, a, max); ymax_a$pct <- ymax_a$pct * 1.22
panel_a <- ggplot(a, aes(macro_lab, pct, fill = macro_lab)) +
  geom_col(width = 0.82, colour = col_text, linewidth = 0.15) +
  geom_text(data = a[a$sig, ], aes(label = "*", y = pct), vjust = 0.15, size = star_mm, colour = col_text) +
  geom_blank(data = ymax_a, aes(x = 1, y = pct), inherit.aes = FALSE) +
  facet_wrap(~ configuration, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = pal_a, name = NULL) +
  scale_y_continuous(name = "labelled haplotypes (%)", breaks = scales::breaks_pretty(n = 4),
                     expand = expansion(mult = c(0, 0.02))) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_fig4() +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        strip.text = element_text(size = pt_lab, lineheight = 0.95, margin = margin(0.5, 0, 0.8, 0, "mm")),
        panel.spacing.x = unit(3, "mm"), panel.spacing.y = unit(2.5, "mm"))

# ================================================================ (b) two layers: what the window reads, and the complete name
b <- read_plot_data(file.path(PD, "fig4_b_label_layers.tsv"))
cfg_lev <- c("single homogeneous array of the locus type", "4-type array at 10q26", "arrays in cis", "hybrid array", "no array")
cfg_lab <- c("single homogeneous\narray of the locus type", "4-type array at 10q26", "arrays in cis", "hybrid array", "no array")
stopifnot(setequal(unique(b$configuration), cfg_lev), sum(b$n[b$layer == "window"]) == 797, sum(b$n[b$layer == "name"]) == 797)
b$configuration <- factor(b$configuration, levels = cfg_lev, labels = cfg_lab)
win_lev <- c("one published name", "several names, one chromosome", "several names, both chromosomes",
             "no published sequence", "window not read in full", "no window")
nam_lev <- c("published name, sequence matches", "published name, sequence differs or not published",
             "name never published", "no published class: arrays in cis", "not named: no assembled distal end",
             "not named: no probe window")
stopifnot(setequal(unique(b$cls[b$layer == "window"]), win_lev), setequal(unique(b$cls[b$layer == "name"]), nam_lev))
# window: 'window not read in full' (1) and 'no window' (6) drawn together as 'not read'
bw <- b[b$layer == "window", ]; bw$cls[bw$cls %in% c("window not read in full", "no window")] <- "not read"
bw <- aggregate(n ~ configuration + cls, bw, sum)
bw$cls <- factor(bw$cls, levels = c(win_lev[1:4], "not read"))
bn <- b[b$layer == "name", ]; bn$cls[grepl("^not named", bn$cls)] <- "not named"
bn <- aggregate(n ~ configuration + cls, bn, sum)
bn$cls <- factor(bn$cls, levels = c(nam_lev[1:4], "not named"))
stopifnot(sum(bw$n[bw$cls == "one published name"]) == 215, sum(bw$n[bw$cls == "no published sequence"]) == 33,
          sum(bn$n[bn$cls == "published name, sequence matches"]) == 639, sum(bn$n[bn$cls == "name never published"]) == 13,
          sum(bn$n[bn$cls == "not named"]) == 69)
col_win <- c("one published name" = "#1B7837", "several names, one chromosome" = "#A6DBA0",
             "several names, both chromosomes" = "#F1A340", "no published sequence" = "#762A83", "not read" = "#D9D9D9")
col_nam <- c("published name, sequence matches" = "#1B7837", "published name, sequence differs or not published" = "#A6DBA0",
             "name never published" = "#762A83", "no published class: arrays in cis" = "#F1A340", "not named" = "#D9D9D9")
lab_nam <- c("published name, sequence matches" = "published name,\nsequence matches",
             "published name, sequence differs or not published" = "published name, sequence\ndiffers or not published",
             "name never published" = "name never\npublished", "no published class: arrays in cis" = "no class:\narrays in cis",
             "not named" = "not named")
lab_win <- c("one published name" = "one published\nname", "several names, one chromosome" = "several names,\none chromosome",
             "several names, both chromosomes" = "several names,\nboth chromosomes", "no published sequence" = "no published\nsequence",
             "not read" = "not read")
tot_w <- aggregate(n ~ configuration, bw, sum)
stopifnot(max(tot_w$n[tot_w$configuration != cfg_lab[1]]) <= ZOOM_MAX, tot_w$n[tot_w$configuration == cfg_lab[1]] == 731)
bar_l <- function(d, pal, labs_, xmax, brk, title, show_y, show_x_title, show_legend, bar_w = 0.66) {
  ggplot(d, aes(n, configuration, fill = cls)) +
    geom_col(width = bar_w) +
    scale_fill_manual(values = pal, labels = labs_, name = NULL, drop = FALSE) +
    scale_y_discrete(limits = rev(levels(droplevels(d$configuration)))) +
    scale_x_continuous(name = if (show_x_title) "ends" else NULL,
                       labels = lab_comma, breaks = brk, limits = c(0, xmax), expand = expansion(mult = c(0, 0.02))) +
    labs(title = title) +
    guides(fill = guide_legend(ncol = 2, byrow = TRUE, keyheight = unit(3, "mm"), keywidth = unit(3, "mm"))) +
    theme_fig4() +
    theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = if (show_y) element_text(lineheight = 0.95) else element_blank(),
          plot.title = element_text(size = pt_lab, colour = col_text_secondary, hjust = 0, margin = margin(0, 0, 1, 0, "mm")),
          legend.position = if (show_legend) "bottom" else "none", legend.margin = margin(0, 0, 0, 0),
          legend.text = element_text(size = pt_lab - 1, lineheight = 0.9, margin = margin(0, 3, 0, 1, "mm")),
          legend.justification = "left", legend.spacing.y = unit(1, "mm"), legend.box.spacing = unit(2, "mm"),
          plot.margin = margin(1, 2, 1, 1, "mm"))
}
wt <- bar_l(bw[bw$configuration == cfg_lab[1], ], col_win, lab_win, 760, c(0, 350, 700), "window reading", TRUE, FALSE, FALSE)
wb <- bar_l(bw[bw$configuration != cfg_lab[1], ], col_win, lab_win, ZOOM_MAX, seq(0, ZOOM_MAX, 10), NULL, TRUE, TRUE, TRUE, bar_w = 0.72)
nt <- bar_l(bn[bn$configuration == cfg_lab[1], ], col_nam, lab_nam, 760, c(0, 350, 700), "complete name", FALSE, FALSE, FALSE)
nb <- bar_l(bn[bn$configuration != cfg_lab[1], ], col_nam, lab_nam, ZOOM_MAX, seq(0, ZOOM_MAX, 10), NULL, FALSE, TRUE, TRUE, bar_w = 0.72)
wt <- wt + labs(tag = "b") + theme(plot.margin = margin(4, 2, 1, 1, "mm"))
nt <- nt + theme(plot.margin = margin(4, 2, 1, 1, "mm"))
panel_b <- (wt | nt) / (wb | nb) + plot_layout(heights = c(1, 2.9))

# ================================================================ (c) short alleles by locus and distal end
s  <- read_plot_data(file.path(PD, "fig4_c_short_alleles.tsv"))
cp <- read_plot_data(file.path(PD, "fig4_c_fisher_comparisons.tsv"))
s_lev <- c("4q35 permissive", "4q35 qA no PAS", "4q35 qB", "10q26 qA")
s_lab <- c("4q35 qA with a PAS\n(permissive)", "4q35 qA without\na PAS", "4q35 qB", "10q26 qA")
stopifnot(setequal(s$group, s_lev), paste(s$short, s$alleles, sep = "/")[match(s_lev, s$group)] == c("6/138", "0/7", "11/155", "62/281"))
s$fill <- s$group
s$group <- factor(s$group, levels = s_lev, labels = s_lab)
cp$stars <- stars(cp$P_fisher)
stopifnot(identical(cp$stars, c("***", "***", "")))
ypos <- setNames(4:1, s_lev)               # discrete y, top to bottom
brk_c <- cp[cp$stars != "", ]
brk_c$y1 <- ypos[brk_c$group_1]; brk_c$y2 <- ypos[brk_c$group_2]
brk_c$x <- c(36.6, 31.5)[match(brk_c$group_1, c("4q35 permissive", "4q35 qB"))]
stopifnot(nrow(brk_c) == 2, all(!is.na(brk_c$x)), max(s$pct_short) < 23)
brk_seg <- rbind(data.frame(x = brk_c$x, xend = brk_c$x, y = brk_c$y1, yend = brk_c$y2),
                 data.frame(x = brk_c$x, xend = brk_c$x - 0.7, y = brk_c$y1, yend = brk_c$y1),
                 data.frame(x = brk_c$x, xend = brk_c$x - 0.7, y = brk_c$y2, yend = brk_c$y2))
panel_c <- ggplot(s, aes(pct_short, group)) +
  geom_col(aes(fill = fill), width = 0.64) +
  geom_text(aes(label = sprintf("%d/%d", short, alleles)), hjust = -0.15, size = lab_mm, colour = col_text) +
  geom_segment(data = brk_seg, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
               linewidth = d4z4_lw$axis, colour = col_text) +
  geom_text(data = brk_c, aes(x = x + 0.6, y = (y1 + y2) / 2, label = stars), inherit.aes = FALSE,
            hjust = 0, vjust = 0.75, size = star_mm, colour = col_text) +
  scale_fill_manual(values = col_class, guide = "none") +
  scale_y_discrete(limits = rev(s_lab)) +
  scale_x_continuous(name = "short alleles, \u2264 10 units (%)", breaks = seq(0, 20, 10),
                     limits = c(0, 41.2), expand = expansion(mult = c(0, 0))) +
  guides(x = guide_axis(cap = "upper")) +
  theme_fig4() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(lineheight = 0.95),
        plot.margin = margin(1, 1, 1, 1, "mm"))

# ================================================================ (d) allele size by macro-population
d  <- read_plot_data(file.path(PD, "fig4_d_allele_sizes.tsv"))
ds <- read_plot_data(file.path(PD, "fig4_d_group_summary.tsv"))
dt <- read_plot_data(file.path(PD, "fig4_d_tests_bonferroni_min10_2026-11-02.tsv"))   # 2026-11-02c: no test with < 10 alleles; Bonferroni over the 13 tested comparisons of Data S18
cl_lev <- c("4q35 permissive", "10q26 qA", "4q35 qB")
stopifnot(setequal(unique(d$allele_class), cl_lev), setequal(unique(d$macropopulation), MP), nrow(ds) == 15)
nn <- as.data.frame(table(macropopulation = d$macropopulation, allele_class = d$allele_class), stringsAsFactors = FALSE)
chkn <- merge(nn, ds, by = c("macropopulation", "allele_class"))
stopifnot(nrow(chkn) == 15, all(chkn$Freq == chkn$n),
          sum(ds$n[ds$allele_class == "4q35 permissive"]) == 136, sum(ds$n[ds$allele_class == "10q26 qA"]) == 278,
          sum(ds$n[ds$allele_class == "4q35 qB"]) == 153,
          ds$n[ds$macropopulation == "AFR" & ds$allele_class == "4q35 qB"] == 8)
med <- aggregate(full_units ~ macropopulation + allele_class, d, median)
mm <- merge(med, ds, by = c("macropopulation", "allele_class")); stopifnot(all(mm$full_units == mm$median))
d$allele_class  <- factor(d$allele_class, levels = cl_lev)
ds$allele_class <- factor(ds$allele_class, levels = cl_lev)
d$macropopulation <- factor(d$macropopulation, levels = MP); ds$macropopulation <- factor(ds$macropopulation, levels = MP)
dw <- 0.84; off <- setNames(c(-1, 0, 1) * dw / 3, cl_lev)
tst <- as.logical(dt$tested)
stopifnot(all(dt$comparisons_in_scope == 13), sum(!tst) == 2, all(is.na(dt$P_bonferroni[!tst])),
          all(abs(dt$P_bonferroni[tst] - pmin(1, 13 * dt$P_mann_whitney[tst])) < 1e-9))
draw <- if (DRAW_ALL_TESTABLE_D) tst & !is.na(dt$P_bonferroni) & stars(dt$P_bonferroni) != "" else as.logical(dt$drawn_bonferroni)
stopifnot(sum(draw) == 1, dt$macropopulation[draw] == "AMR",
          !any(draw & !as.logical(dt$testable_n_ge_10)))
bt <- dt[draw, ]
bt$stars <- stars(bt$P_bonferroni)
bt$x1 <- match(bt$macropopulation, MP) + off[bt$group_1]; bt$x2 <- match(bt$macropopulation, MP) + off[bt$group_2]
bt$y <- mapply(function(mp, g1, g2) max(d$full_units[d$macropopulation == mp & d$allele_class %in% c(g1, g2)]),
               bt$macropopulation, bt$group_1, bt$group_2) + 6
bt$y <- bt$y + (ave(seq_len(nrow(bt)), bt$macropopulation, FUN = seq_along) - 1) * 9   # stack brackets within a macro-population
bseg <- rbind(data.frame(x = bt$x1, xend = bt$x2, y = bt$y, yend = bt$y),
              data.frame(x = bt$x1, xend = bt$x1, y = bt$y, yend = bt$y - 3),
              data.frame(x = bt$x2, xend = bt$x2, y = bt$y, yend = bt$y - 3))
ds$x <- match(as.character(ds$macropopulation), MP) + off[as.character(ds$allele_class)]
y_top <- 140
stopifnot(max(d$full_units) <= 135)
panel_d <- ggplot(d, aes(macropopulation, full_units)) +
  geom_boxplot(aes(fill = allele_class), width = dw / 3 * 0.86, position = position_dodge(width = dw),
               outlier.shape = NA, colour = col_text, linewidth = d4z4_lw$axis, alpha = 0.75) +
  geom_point(aes(group = allele_class), position = position_jitterdodge(jitter.width = 0.09, jitter.height = 0,
             dodge.width = dw, seed = 1), size = 0.55, alpha = 0.5, colour = col_text, stroke = 0) +
  geom_segment(data = bseg, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
               linewidth = d4z4_lw$axis, colour = col_text) +
  geom_text(data = bt, aes(x = (x1 + x2) / 2, y = y + 0.5, label = stars), inherit.aes = FALSE, vjust = 0,
            size = star_mm, colour = col_text) +
  geom_text(data = ds, aes(x = x, y = -8, label = n), inherit.aes = FALSE, size = lab_mm, colour = col_text_secondary) +
  scale_fill_manual(values = col_class[cl_lev], name = NULL) +
  scale_y_continuous(name = "allele size (complete units)", breaks = seq(0, 125, 25),
                     limits = c(-13, y_top), expand = expansion(mult = c(0, 0))) +
  guides(y = guide_axis(cap = "lower")) +
  theme_fig4(grid_y = TRUE) +
  theme(axis.title.x = element_blank(), legend.position = "top", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))

# ================================================================ composite
# panel letters set by hand: panel (b) is two stacked plots and carries one letter
# MSv9: panel (c) moves into Figure 3 as 3c and panel (d) becomes Fig. S7b; both are still built
# above, unchanged, and are rendered by fig3_msv9.R and figS7_msv9.R from the same plot tables.
panel_a <- panel_a + labs(tag = "a")
panel_b_t <- free(panel_b) + labs(tag = "b")
fig <- free(panel_a) / panel_b_t +
  plot_layout(heights = c(1.0, 1.0) ) &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, family = d4z4_font, face = "bold"),
        plot.tag.position = c(0, 1))
H <- 160
dir.create("out", showWarnings = FALSE)
ggsave("out/Figure4.pdf", fig, width = 174, height = H, units = "mm", device = grDevices::cairo_pdf, bg = "white")
ggsave("out/Figure4.png", fig, width = 174, height = H, units = "mm", dpi = 450, device = "png", type = "cairo", bg = "white")
cat("figure 4 written: 174 x", H, "mm\n")
