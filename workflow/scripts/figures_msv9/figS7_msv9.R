# Fig. S7 (v2, 2026-11-02, no long text in the figure; supersedes the 2026-10-30 redraw): empirical cumulative
# distribution of allele size (full units, log axis) by allele class, restricted census, one-array model, alleles
# assembled on one contig whose array type matches the locus. Dashed line, the 10-unit short-allele threshold;
# n per class and all other numbers go in the legend.
# Input: plot_data/figS7_allele_sizes_restricted_census.tsv (2026-10-30 artifact; columns allele_class, full_units).
source("style_d4z4.R")
suppressPackageStartupMessages({library(patchwork)})
PD <- "plot_data/figS7"
pt_head <- 9; pt_lab <- d4z4_pt$axis_title
lab_mm <- pt2mm(pt_lab); star_mm <- pt2mm(10)
MP <- c("AFR", "AMR", "EAS", "EUR", "SAS")
theme_fig4 <- function(...) theme_d4z4_draft(...) +
  theme(axis.title = element_text(size = pt_head), axis.text = element_text(size = pt_lab, colour = col_text),
        strip.text = element_text(size = pt_lab, colour = col_text), legend.text = element_text(size = pt_lab),
        legend.title = element_text(size = pt_lab))
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
DRAW_ALL_TESTABLE_D <- FALSE
# MSv9: panel (b) takes the same Figure 3c palette as panel (a); defined after col_msv9 below
col_class <- c(`4q35 permissive` = "#B2182B", `4q35 qA no PAS` = "#9E9E9E",
               `4q35 qB` = "#F4A582", `10q26 qA` = "#2166AC")
suppressPackageStartupMessages({library(grid)})

ec <- read_plot_data("plot_data/figS7/figS7_allele_sizes_restricted_census.tsv")
lev <- c("4q35 permissive", "4q35 qB", "4q35 qA no PAS", "10q26 qA")
stopifnot(setequal(ec$allele_class, lev), all(ec$model == "one array"), all(ec$contig_classes %in% c("C", "PD")),
          !anyDuplicated(paste(ec$lab, ec$locus)))
n <- as.integer(table(ec$allele_class)[lev])
stopifnot(identical(n, c(138L, 155L, 7L, 281L)))
labs_f <- c("4q35 permissive", "4q35 qB", "4q35 qA without a PAS", "10q26 qA")
ec$cls <- factor(ec$allele_class, levels = lev, labels = labs_f)
# MSv9 (2026-11-24): the Figure 3c palette, the same colours in both panels.
# 4q35 permissive red, 4q35 qB light red, 10q26 qA the 10-type blue of Fig. 3b,
# 4q35 qA without a PAS neutral grey.
col_msv9 <- c(`4q35 permissive` = "#B2182B", `4q35 qB` = "#F4A582",
              `4q35 qA no PAS` = "#9E9E9E", `10q26 qA` = "#2166AC")
col_cls <- setNames(unname(col_msv9[lev]), labs_f)

p <- ggplot(ec, aes(full_units, colour = cls)) +
  geom_vline(xintercept = 10, linetype = "dashed", linewidth = d4z4_lw$reference, colour = col_reference) +
  stat_ecdf(geom = "step", linewidth = d4z4_lw$data, pad = FALSE) +
  scale_colour_manual(values = col_cls, name = NULL, guide = guide_legend(ncol = 1)) +
  scale_x_log10(name = "allele size (full units)", breaks = c(3, 5, 10, 20, 50, 100),
                labels = c("3", "5", "10", "20", "50", "100"), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(name = "cumulative fraction of alleles", limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0.01, 0.01))) +
  theme_d4z4_draft(grid_y = TRUE) +
  theme(legend.position = c(0.985, 0.03), legend.justification = c(1, 0),
        legend.background = element_rect(fill = "white", colour = NA), legend.key = element_blank())

# ---------------------------------------------------------------- MSv9: panel (b)
# Allele size by macro-population: the MSv8 Figure 4d, moved here unchanged by the MSv9 figure
# specification. Plot tables copied from the Figure 4 build directory without modification.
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


# ---------------------------------------------------------------- composite
fig <- (p + labs(tag = "a")) / (panel_d + labs(tag = "b")) + plot_layout(heights = c(1, 1.15)) &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font),
        plot.tag.position = "topleft")
dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, "out/FigS7", width_mm = 160, height_mm = 180)
ggsave("out/FigS7.png", fig, width = 160, height = 180, units = "mm", dpi = 450, device = "png", bg = "white")
cat("FigS7 MSv9 written; S7a n =", paste(n, collapse = "/"), "| S7b medians per class printed below\n")
print(tapply(ec$full_units, ec$cls, median))
