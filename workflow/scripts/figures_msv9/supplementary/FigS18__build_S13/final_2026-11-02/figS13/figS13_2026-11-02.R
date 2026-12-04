# Fig. S13 (2026-11-02, reach layers): placement ranks of the human 4q and 10q flanks in each ape assembly, with the
# placements marked by reach layer and class at D = 30 kb (2026-11-02). Replaces
# _stage_/suppfigs_2026-11-02/S13/v2_notext/figS13.R, which marked the placements of the superseded rule
# (Data S23 'attributed'); ticks, axis, facets and size are unchanged. No long text inside the figure.
# Inputs (written by ../reach_layers_2026-11-02.py):
#   ../DataS23_placement_layers_2026-11-02.tsv   one row per placement (2,163): rank, support class, layer and class
#   ../reach_layers_first_rank_2026-11-02.tsv    one row per species x flank: first rank in layer 1, rank-1 layer
# Run from this directory:
#   Rscript figS13_2026-11-02.R   (environment: workflow/envs/d4z4_figures.yml)
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})

D <- read_plot_data("../DataS23_placement_layers_2026-11-02.tsv")
S <- read_plot_data("../reach_layers_first_rank_2026-11-02.tsv")

# ---- checks against the numbers this figure must carry (D = 30 kb)
stopifnot(nrow(D) == 2163, nrow(S) == 12)
stopifnot(sum(D$layer_30kb == 1 & D$class_30kb == "juxtaposed") == 16,
          sum(D$layer_30kb == 1 & D$class_30kb == "interleaved") == 0,
          sum(D$layer_30kb == 2) == 0,
          sum(D$layer_30kb == 3 & D$class_30kb == "juxtaposed") == 55,
          sum(D$layer_30kb == 3 & D$class_30kb == "interleaved") == 4,
          sum(D$layer_30kb == 4) == 2088)
f1 <- aggregate(rank ~ species + flank, data = D[D$layer_30kb == 1, ], FUN = min)
m <- merge(f1, S[, c("species", "flank", "first_rank_L1_30kb")], all.y = TRUE)
stopifnot(all((is.na(m$rank) & is.na(m$first_rank_L1_30kb)) | (m$rank == m$first_rank_L1_30kb)))
exp_first <- c(chimpanzee = 1, bonobo = 1, western_gorilla = 1)
for (sp in names(exp_first)) stopifnot(all(S$first_rank_L1_30kb[S$species == sp] == exp_first[sp]))
stopifnot(all(is.na(S$first_rank_L1_30kb[S$species %in% c("sumatran_orangutan", "bornean_orangutan")])))
stopifnot(S$first_rank_L1_30kb[S$species == "siamang" & S$flank == "4q"] == 22,
          S$first_rank_L1_30kb[S$species == "siamang" & S$flank == "10q"] == 30)

# ---- labels
sp_lev <- c("chimpanzee", "bonobo", "western_gorilla", "sumatran_orangutan", "bornean_orangutan", "siamang")
sp_lab <- c(chimpanzee = 'atop(italic("Pan troglodytes"), "mPanTro3 hap2")',
            bonobo = 'atop(italic("Pan paniscus"), "mPanPan1 pat")',
            western_gorilla = 'atop(italic("Gorilla gorilla"), "mGorGor1 pat")',
            sumatran_orangutan = 'atop(italic("Pongo abelii"), "mPonAbe1 hap2")',
            bornean_orangutan = 'atop(italic("Pongo pygmaeus"), "mPonPyg2 hap1")',
            siamang = 'atop(italic("Symphalangus syndactylus"), "mSymSyn1 hap2")')
stopifnot(setequal(unique(D$species), sp_lev))
fac <- function(x) factor(sp_lab[x], levels = sp_lab[sp_lev])
D$sp <- fac(D$species)
yv <- c("4q" = 2, "10q" = 1)
D$y <- yv[D$flank]
D$support <- factor(ifelse(D$support_class == "confident_pair", "confident pair", "partial-support pair"),
                    levels = c("confident pair", "partial-support pair"))
lay_lev <- c("layer 1", "layer 3")
R <- D[D$layer_30kb %in% c(1, 3), ]
R$layer <- factor(ifelse(R$layer_30kb == 1, lay_lev[1], lay_lev[2]), levels = lay_lev)
R$class <- factor(R$class_30kb, levels = c("juxtaposed", "interleaved"))
R <- R[order(-R$layer_30kb), ]          # layer 1 drawn on top of layer 3
first <- merge(D, S[!is.na(S$first_rank_L1_30kb), c("species", "flank", "first_rank_L1_30kb")],
               by = c("species", "flank"))
first <- first[first$rank == first$first_rank_L1_30kb, ]
stopifnot(nrow(first) == 8)

# ---- main strip panel
col_support <- c("confident pair" = col_text, "partial-support pair" = "#BDBDBD")
pm <- ggplot(D) +
  geom_segment(aes(x = rank, xend = rank, y = y - 0.30, yend = y + 0.30, colour = support),
               linewidth = 0.30 / pt_per_mm, key_glyph = "vpath") +
  geom_point(data = first, aes(rank, y, alpha = "first rank in layer 1"), shape = 21,
             size = d4z4_point * 1.25, stroke = 0.45, colour = col_architecture[["juxtaposed"]], fill = NA) +
  geom_point(data = R, aes(rank, y, shape = layer, fill = class), size = d4z4_point * 0.62, stroke = 0.15,
             colour = "white") +
  facet_grid(sp ~ ., switch = "y", labeller = label_parsed) +
  scale_colour_manual(values = col_support, name = NULL,
                      guide = guide_legend(order = 1, override.aes = list(linewidth = 0.6 / pt_per_mm))) +
  scale_shape_manual(values = setNames(c(21, 24), lay_lev), name = NULL, drop = FALSE,
                     guide = guide_legend(order = 2, override.aes = list(fill = col_text_secondary,
                                                                         size = d4z4_point * 0.8))) +
  scale_fill_manual(values = col_architecture[c("juxtaposed", "interleaved")], name = NULL, drop = FALSE,
                    guide = guide_legend(order = 3, override.aes = list(shape = 21, size = d4z4_point * 0.8))) +
  scale_alpha_manual(values = c("first rank in layer 1" = 1), name = NULL,
                     guide = guide_legend(order = 4, override.aes = list(shape = 21, fill = NA,
                                                                         colour = col_architecture[["juxtaposed"]],
                                                                         size = d4z4_point * 1.25, stroke = 0.45))) +
  scale_x_log10(name = "placement rank", limits = c(0.8, 1000),
                breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1,000"),
                expand = expansion(mult = c(0.01, 0.02))) +
  coord_cartesian(clip = "off") +
  scale_y_continuous(breaks = c(1, 2), labels = c("10q", "4q"), limits = c(0.55, 2.45), expand = c(0, 0)) +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1,
                                                                     size = d4z4_pt$axis_text, colour = col_text),
        strip.switch.pad.grid = unit(1, "mm"),
        panel.spacing.y = unit(1.6, "mm"),
        legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-1, 0, 0, 0, "mm"), legend.spacing.x = unit(2, "mm"),
        plot.margin = margin(2, 3, 1.5, 1.5, "mm"))

fig <- pm
W <- 174; H <- 96
save_fig1_panel(fig, "figS13", width_mm = W, height_mm = H)
ggsave("figS13.png", fig, width = W, height = H, units = "mm", dpi = 450, device = "png", bg = "white")
print(S[, c("species", "flank", "placements", "n_L1J_30kb", "n_L3J_30kb", "n_L3I_30kb", "first_rank_L1_30kb",
            "rank1_layer_30kb")])
cat("figS13 written\n")
