# Fig. S4 (redraw 2026-11-02, v2: no explanatory text inside the figure; significance as asterisks, defined in the
# legend). Within-array ordering excess, taxonomy v3: observed same-lineage adjacencies against the within-array
# label-permutation null (labels shuffled inside each array, every array's composition preserved; 100,000
# permutations; one-sided, higher; BH within the test family).
# (a) 15 lineages and 10 minor lineages; (b) 147 sub-lineages with labelled copies in arrays.
# Asterisks: * FDR < 0.05, ** FDR < 0.01, *** FDR < 0.001 (bh_fdr_within_test_family).
# Input: figS4_adjacency_null.tsv, figS4_stats.tsv (figS4_prep.py; values read from
#   results1_array_permutation_nulls_taxonomy_v3_2026-10-27, not recomputed).
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})
ann <- pt2mm(d4z4_pt$annotation)
pd_path <- function(f) if (file.exists(file.path("plot_data", f))) file.path("plot_data", f) else f

a  <- read_plot_data(pd_path("figS4_adjacency_null.tsv"))
a$tested <- as.logical(a$tested); a$degenerate <- as.logical(a$degenerate)
L <- subset(a, level == "lineage"); S <- subset(a, level == "sub-lineage")

# ---- assertions (values of the main text and of the run)
stopifnot(nrow(L) == 25, all(L$permutations == 100000), nrow(S) == 149, sum(S$tested) == 147)
sigL <- L$lineage[L$status == "FDR < 0.05"]
stopifnot(setequal(sigL, c("L02", "L03", "L09", "L12", "l17", "l18", "l19", "l25")))
stopifnot(setequal(L$lineage[L$degenerate], c("L01", "l21", "l22")))
l03 <- L[L$lineage == "L03", ]; stopifnot(l03$observed == 3367, round(l03$null_mean) == 960)
sigS <- S$lineage[S$status == "FDR < 0.05"]
stopifnot(length(sigS) == 18, sum(grepl("^L01\\.", sigS)) == 8, sum(!grepl("^L01\\.", sigS)) == 10)
stopifnot(sum(S$degenerate) == 76, all(S$observed[S$degenerate] == 0), all(S$null_mean[S$degenerate] == 0))
stopifnot(all(L$alternative_direction == "higher"), all(S$alternative_direction[S$tested] == "higher"))

stars <- function(q) ifelse(is.na(q) | q >= 0.05, "", ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", "*")))
a_sig <- function(df) df$status == "FDR < 0.05"
stopifnot(all((stars(L$bh_fdr_within_test_family) != "") == a_sig(L)))

st_lev <- c("FDR < 0.05", "not significant", "degenerate (null SD 0)")
st_lab <- c("significant excess", "not significant", "degenerate test")
shape_v <- c(21, 21, 4); names(shape_v) <- st_lab
plog <- scales::pseudo_log_trans(sigma = 1, base = 10)
brk <- c(0, 1, 10, 100, 1000, 10000); brk_lab <- c("0", "1", "10", "100", "1k", "10k")
col_l01 <- fig1_colours$l01
fill_of <- function(df) ifelse(df$status == "FDR < 0.05", ifelse(grepl("^L01", df$lineage), col_l01, col_text), "white")
col_of  <- function(df) ifelse(grepl("^L01", df$lineage), col_l01, ifelse(df$status == "FDR < 0.05", col_text, "#7A7A7A"))

# ---- (a) lineages: null mean +- 2 SD (bar, truncated at 0), tick at the null mean, observed point, asterisks
lev_L <- c(sprintf("L%02d", 1:15), sprintf("l%02d", 16:25)); stopifnot(setequal(lev_L, L$lineage))
L$y <- factor(L$lineage, levels = rev(lev_L))
L$lo <- pmax(0, L$null_mean - 2 * L$null_sd); L$hi <- L$null_mean + 2 * L$null_sd
L$st <- factor(st_lab[match(L$status, st_lev)], levels = st_lab)
L$fillc <- fill_of(L); L$colc <- col_of(L)
L$star <- stars(L$bh_fdr_within_test_family)
L$star_x <- plog$inverse(plog$transform(pmax(L$observed, L$hi)) + 0.14)
pa <- ggplot(L, aes(y = y)) +
  geom_hline(yintercept = 10.5, linewidth = d4z4_lw$axis * 0.6, colour = "#D0D0D0") +
  geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = 2.1, colour = col_null, lineend = "butt") +
  geom_point(aes(x = null_mean), shape = 124, size = 2.3, colour = "#6E6E6E") +
  geom_point(aes(x = observed, shape = st), fill = L$fillc, colour = L$colc, size = d4z4_point * 0.62, stroke = 0.45) +
  geom_text(data = subset(L, star != ""), aes(x = star_x, label = star), hjust = 0, vjust = 0.75, size = ann,
            colour = col_text) +
  scale_shape_manual(values = shape_v, drop = FALSE, name = NULL) +
  scale_x_continuous(trans = plog, breaks = brk, labels = brk_lab, limits = c(0, 40000),
                     name = "same-lineage adjacent pairs in arrays", expand = expansion(mult = c(0.02, 0.03))) +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "none")

# ---- (b) sub-lineages: observed against null mean
S <- subset(S, tested)
S$st <- factor(st_lab[match(S$status, st_lev)], levels = st_lab)
S$fillc <- fill_of(S); S$colc <- col_of(S)
S$star <- stars(S$bh_fdr_within_test_family)
stopifnot(all((S$star != "") == (S$status == "FDR < 0.05")))
S$ord <- ifelse(S$status == "FDR < 0.05", 3, ifelse(S$degenerate, 1, 2))
S <- S[order(S$ord), ]
S$tx <- plog$transform(S$null_mean); S$ty <- plog$transform(S$observed)
lab_df <- subset(S, status == "FDR < 0.05")
lab_df$label <- paste(lab_df$lineage, lab_df$star)
lab_df$colc <- ifelse(grepl("^L01", lab_df$lineage), col_l01, col_text)
# label placement (deterministic, in pseudo-log units):
#  non-L01, two high points: label above the point; the low cluster: a column to the right, ordered as the points
#  are (observed, then expected); L01.s01: label left of the point; L01.s02-s08: a column below the diagonal,
#  ordered by observed so that leaders do not cross.
nl <- subset(lab_df, !grepl("^L01", lineage))
hi <- subset(nl, observed > 50)
lo <- subset(nl, observed <= 50); lo <- lo[order(lo$observed, lo$null_mean), ]
stopifnot(nrow(lo) == 8, nrow(hi) == 2)
lo$lty <- c(0.08, 0.26, 0.44, 0.86, 1.04, 1.22, 1.40, 1.58); lo$ltx <- plog$transform(160)
l1 <- subset(lab_df, lineage == "L01.s01")
lc <- subset(lab_df, grepl("^L01", lineage) & lineage != "L01.s01"); lc <- lc[order(-lc$ty, -lc$tx), ]
stopifnot(nrow(lc) == 7, nrow(l1) == 1)
lc$lty <- seq(3.0, 2.1, length.out = 7); lc$ltx <- 3.45
lead <- rbind(lo[, c("tx", "ty", "ltx", "lty")], lc[, c("tx", "ty", "ltx", "lty")])
txt  <- rbind(data.frame(x = lo$ltx + 0.03, y = lo$lty, label = lo$label, colc = lo$colc, hj = 0),
              data.frame(x = lc$ltx + 0.03, y = lc$lty, label = lc$label, colc = lc$colc, hj = 0),
              data.frame(x = hi$tx, y = hi$ty + 0.13, label = hi$label, colc = hi$colc, hj = 0.5),
              data.frame(x = l1$tx - 0.1, y = l1$ty, label = l1$label, colc = l1$colc, hj = 1))
# back-transform text positions to data units for the pseudo-log scales
txt$xd <- plog$inverse(txt$x); txt$yd <- plog$inverse(txt$y)
lead <- transform(lead, x0 = plog$inverse(tx), y0 = plog$inverse(ty), x1 = plog$inverse(ltx), y1 = plog$inverse(lty))

key_df <- data.frame(st = factor(st_lab, levels = st_lab))
pb <- ggplot(S, aes(null_mean, observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = d4z4_lw$reference, colour = col_reference) +
  geom_segment(data = lead, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE, linewidth = 0.2,
               colour = "#7A7A7A") +
  geom_point(aes(shape = st), fill = S$fillc, colour = S$colc, size = d4z4_point * 0.55, stroke = 0.4) +
  geom_text(data = txt, aes(xd, yd, label = label), inherit.aes = FALSE, hjust = txt$hj, size = ann,
            colour = txt$colc) +
  scale_shape_manual(values = shape_v, drop = FALSE, name = NULL,
                     guide = guide_legend(override.aes = list(fill = c(col_text, "white", NA),
                                                              colour = c(col_text, "#7A7A7A", "#7A7A7A")))) +
  scale_x_continuous(trans = plog, breaks = brk, labels = brk_lab, limits = c(0, 20000),
                     name = "expected under the within-array null (mean)", expand = expansion(mult = c(0.02, 0.04))) +
  scale_y_continuous(trans = plog, breaks = brk, labels = brk_lab, limits = c(0, 20000),
                     name = "observed same-sub-lineage adjacent pairs", expand = expansion(mult = c(0.02, 0.04))) +
  theme_d4z4_draft() +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.99), legend.justification = c(0, 1),
        legend.key.size = grid::unit(3, "mm"))

fig <- (pa | pb) + plot_layout(widths = c(1, 1.12)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, "out/figS4", width_mm = 174, height_mm = 98)
ggsave("out/figS4.png", fig, width = 174, height = 98, units = "mm", dpi = 450, device = "png", bg = "white")
print(L[L$star != "", c("lineage", "observed", "null_mean", "bh_fdr_within_test_family", "star")])
print(lab_df[, c("lineage", "observed", "null_mean", "bh_fdr_within_test_family", "star")])
cat("figS4 written\n")
