# Fig. S6 (2026-11-03: second marker set = the 15 published D4F104S1 positions; values identical to the 11-position set) (redraw 2026-11-02, v2: no explanatory text inside the figure; values, n and definitions are in the legend): agreement of upstream probe positions with the array type (4-type or
# 10-type) of the reconstructed ends, held out by individual (20 splits, 30% of individuals held out),
# per macro-population, restricted census, 230-label manifest.
# Input: figS6_marker_heldout_by_macropopulation.tsv (figS6_marker_by_macropopulation.py: the unmodified
#   section_fshd_population.py rerun, byte-identical to _stage_/pop230_2026-10-30/fshd_230, with its own
#   held-out procedure kept per end so that it can be summarised per macro-population).
# Point: mean over the 20 splits of the share of held-out ends called correctly; bar: lowest-highest split.
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(grid)})
ann <- pt2mm(d4z4_pt$annotation)
pd_path <- function(f) if (file.exists(file.path("plot_data", f))) file.path("plot_data", f) else f

d <- utils::read.delim(pd_path("figS6_marker_heldout_by_macropopulation.tsv"), sep = "\t", check.names = FALSE,
                       stringsAsFactors = FALSE, na.strings = "")   # "NA" = no macro-population label, kept as text
d <- subset(d, scope == "restricted census")
MAC <- c("AFR", "AMR", "EAS", "EUR", "SAS")
sets <- c("two proposed positions", "15 published D4F104S1 positions", "all variable positions")
g <- function(mp, s, col) { v <- d[which(d$macropopulation == mp & d$marker_set == s), col]; stopifnot(length(v) == 1); v }

# ---- assertions: pooled values must equal the section script's (main text: 100%, 91.7%, 92.3%; 772 ends)
stopifnot(g("ALL", sets[1], "ends") == 772, g("ALL", sets[1], "individuals") == 201)
stopifnot(abs(g("ALL", sets[1], "heldout_pct_mean") - g("ALL", sets[1], "section_script_pooled_mean")) < 1e-9,
          abs(g("ALL", sets[2], "heldout_pct_mean") - g("ALL", sets[2], "section_script_pooled_mean")) < 1e-9,
          abs(g("ALL", sets[3], "heldout_pct_mean") - g("ALL", sets[3], "section_script_pooled_mean")) < 1e-9)
stopifnot(sprintf("%.1f", g("ALL", sets[1], "heldout_pct_mean")) == "100.0",
          sprintf("%.1f", g("ALL", sets[1], "heldout_pct_min")) == "100.0",
          sprintf("%.1f", g("ALL", sets[2], "heldout_pct_mean")) == "91.7",
          sprintf("%.1f", g("ALL", sets[3], "heldout_pct_mean")) == "92.3")
stopifnot(sum(sapply(MAC, function(m) g(m, sets[1], "ends"))) + g("NA", sets[1], "ends") == 772,
          g("NA", sets[1], "ends") == 8, g("NA", sets[1], "individuals") == 2)
stopifnot(all(d$splits_with_heldout_ends[d$macropopulation %in% c(MAC, "ALL")] == 20))
fn <- read_plot_data(pd_path("fshd_population_numbers.tsv"))
nvar <- as.integer(fn$value[fn$key == "restricted census|marker|variable_positions"])
stopifnot(nvar == 142, fn$value[fn$key == "restricted census|marker|array_type"] == "772/772")

p_d <- subset(d, macropopulation %in% c(MAC, "ALL"))
ylev <- c("ALL", "gap", MAC)
ylab <- c("pooled", "", MAC)
ylab <- unname(ylab)
p_d$mp <- factor(p_d$macropopulation, levels = ylev, labels = ylab)
set_lab <- c("2,373 + 2,989", "15 D4F104S1", "all variable")
p_d$set <- factor(p_d$marker_set, levels = rev(sets), labels = rev(set_lab))
shape_v <- setNames(c(16, 21, 23), set_lab); fill_v <- setNames(c(col_text, "white", "#BDBDBD"), set_lab)
colr_v <- setNames(c(col_text, col_text, "#6E6E6E"), set_lab)

dg <- position_dodge(width = 0.66, orientation = "y")
p <- ggplot(p_d, aes(heldout_pct_mean, mp, shape = set, fill = set, colour = set)) +
  geom_hline(yintercept = 6, linewidth = d4z4_lw$axis * 0.6, colour = "#D0D0D0") +
  geom_errorbarh(aes(xmin = heldout_pct_min, xmax = heldout_pct_max), height = 0, linewidth = d4z4_lw$data,
                 position = dg) +
  geom_point(size = d4z4_point * 0.7, stroke = 0.45, position = dg) +
  scale_shape_manual(values = shape_v, limits = set_lab, name = NULL) +
  scale_fill_manual(values = fill_v, limits = set_lab, name = NULL) +
  scale_colour_manual(values = colr_v, limits = set_lab, name = NULL) +
  scale_y_discrete(limits = rev(ylab), drop = FALSE) +
  scale_x_continuous(name = "held-out ends whose call agrees with the array type (%)",
                     limits = c(77.5, 100.6), breaks = c(80, 85, 90, 95, 100), expand = expansion(mult = c(0, 0.01))) +
  guides(shape = guide_legend(nrow = 1), fill = guide_legend(nrow = 1), colour = guide_legend(nrow = 1)) +
  theme_d4z4_draft(grid_y = FALSE) +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(hjust = 1),
        panel.grid.major.x = element_line(colour = "#EDEDED", linewidth = 0.25 / pt_per_mm),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-1, 0, 0, 0, "mm"))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(p, "out/figS6", width_mm = 150, height_mm = 80)
ggsave("out/figS6.png", p, width = 150, height = 80, units = "mm", dpi = 450, device = "png", bg = "white")
print(p_d[, c("macropopulation", "marker_set", "ends", "heldout_pct_mean", "heldout_pct_min", "heldout_pct_max")])
cat("figS6 written\n")
