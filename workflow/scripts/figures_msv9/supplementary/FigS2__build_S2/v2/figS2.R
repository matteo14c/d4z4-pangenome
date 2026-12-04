# Fig. S2 (redraw 2026-11-02, v2: no explanatory text inside the figure; statistics and n are in the legend): population structure of sub-lineage composition, taxonomy v3,
# 230-label manifest. (a) Bray-Curtis principal coordinates 1-2 of within-haplotype sub-lineage
# proportions, 459 labelled haplotypes; (b) distance of each haplotype to its superpopulation centroid
# in the positive principal-coordinate space (PERMDISP).
# Inputs: figS2_pcoa_dispersion.tsv, figS2_stats.tsv (built by figS2_prep.py from
#   results1_haplotype_population_pca_permanova_pop230_2026-10-30; statistics read from the run files).
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})
ann <- pt2mm(d4z4_pt$annotation)
pd_path <- function(f) if (file.exists(file.path("plot_data", f))) file.path("plot_data", f) else f

d  <- read_plot_data(pd_path("figS2_pcoa_dispersion.tsv"))
st <- read_plot_data(pd_path("figS2_stats.tsv"))
sv <- setNames(as.numeric(st$value), st$statistic)
MAC <- c("AFR", "AMR", "EAS", "EUR", "SAS")

# ---- assertions against the run's numbers
stopifnot(nrow(d) == 459, length(unique(d$sample_id)) == 230, sv["haplotypes"] == 459, sv["individuals"] == 230)
stopifnot(abs(sv["pseudo_F"] - 10.99482618) < 1e-6, abs(sv["R2"] - 0.08831552699) < 1e-9,
          sv["PERMANOVA_P"] == 1e-4, sv["permutations"] == 9999,
          abs(sv["PERMDISP_F"] - 8.692830238) < 1e-6, sv["PERMDISP_P"] == 2e-4)
gm <- tapply(d$distance_to_centroid, d$macro_population, mean)
for (k in MAC) stopifnot(abs(gm[[k]] - sv[[paste0("mean_distance_", k)]]) < 1e-7)
stopifnot(names(which.max(gm)) == "AFR")
nh <- table(d$macro_population); ni <- tapply(d$sample_id, d$macro_population, function(x) length(unique(x)))
stopifnot(all(nh[MAC] == c(140, 88, 99, 60, 72)), all(ni[MAC] == c(70, 44, 50, 30, 36)))

d$mp <- factor(d$macro_population, levels = MAC)
pop_lab <- MAC; names(pop_lab) <- MAC

# ---- (a) principal coordinates
pa <- ggplot(d, aes(PCo1, PCo2, fill = mp)) +
  geom_hline(yintercept = 0, linewidth = d4z4_lw$axis * 0.6, colour = "#E0E0E0") +
  geom_vline(xintercept = 0, linewidth = d4z4_lw$axis * 0.6, colour = "#E0E0E0") +
  geom_point(shape = 21, size = d4z4_point * 0.62, stroke = 0.18, colour = "#404040", alpha = 0.85) +
  scale_fill_manual(values = col_population, labels = pop_lab, name = NULL,
                    guide = guide_legend(override.aes = list(size = d4z4_point * 0.9, alpha = 1), nrow = 1,
                                         title.position = "left")) +
  scale_x_continuous(name = sprintf("principal coordinate 1 (%.1f%%)", sv["PCo1_pct_positive_eigen"]),
                     expand = expansion(mult = 0.04)) +
  scale_y_continuous(name = sprintf("principal coordinate 2 (%.1f%%)", sv["PCo2_pct_positive_eigen"]),
                     expand = expansion(mult = c(0.04, 0.05))) +
  theme_d4z4_draft() +
  theme(legend.position = "bottom", legend.key.size = grid::unit(2.6, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-1, 0, 0, 0, "mm"),
        legend.title = element_text(size = d4z4_pt$legend_text, colour = col_text_secondary))

# ---- (b) distance to centroid
lab_b <- MAC; names(lab_b) <- MAC
mean_df <- data.frame(mp = factor(MAC, levels = MAC), m = sapply(MAC, function(k) sv[[paste0("mean_distance_", k)]]))
set.seed(20261102)
pb <- ggplot(d, aes(mp, distance_to_centroid)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, linewidth = d4z4_lw$axis, colour = "#7A7A7A", fill = NA) +
  geom_jitter(aes(fill = mp), shape = 21, width = 0.17, height = 0, size = d4z4_point * 0.42,
              stroke = 0.12, colour = "#404040", alpha = 0.75) +
  geom_point(data = mean_df, aes(mp, m), inherit.aes = FALSE, shape = 23, size = d4z4_point * 0.85,
             fill = "white", colour = col_text, stroke = 0.45) +
  scale_fill_manual(values = col_population, guide = "none") +
  scale_x_discrete(labels = lab_b, expand = expansion(add = c(0.55, 0.45))) +
  scale_y_continuous(name = "distance to superpopulation centroid",
                     expand = expansion(mult = c(0.03, 0.05))) +
  theme_d4z4_draft(grid_y = TRUE) +
  theme(axis.title.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_text(lineheight = 0.9))

fig <- (pa | pb) + plot_layout(widths = c(1, 1.08)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font),
        plot.tag.position = c(0, 1))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, "out/figS2", width_mm = 174, height_mm = 80)
ggsave("out/figS2.png", fig, width = 174, height = 80, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS2 written; haplotypes", nrow(d), "individuals", length(unique(d$sample_id)), "\n")
print(round(gm[MAC], 4))
