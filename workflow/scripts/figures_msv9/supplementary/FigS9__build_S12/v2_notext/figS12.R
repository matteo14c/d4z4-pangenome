# Fig. S12 (v2 2026-11-02, no long text inside the figure: the events/sites and arrays table of panel a and the
# k/n bar labels of panel b moved to the legend; was panel d of the retired four-figure Figure 4):
# orientation of DUX4-like ORFs within arrays.
# Inputs (written by figS12_prep.py in this directory):
#   figS12_orientation_rates.tsv       events / possible sites by architecture and human / non-human, Wilson 95%
#   figS12_orientation_by_species.tsv  arrays with and without an inversion, by species and architecture
# (a) inversion events per possible site; (b) arrays carrying at least one inversion, per species.
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(patchwork); library(grid)})
ann <- pt2mm(d4z4_pt$annotation)

R <- read_plot_data("figS12_orientation_rates.tsv")
S <- read_plot_data("figS12_orientation_by_species.tsv")

# ---- the numbers of Supplementary Note 2 that the figure carries
g <- function(a, s) R[R$architecture == a & R$group == s, ]
stopifnot(g("juxtaposed", "all")$arrays == 43, g("juxtaposed", "all")$events == 0,
          g("juxtaposed", "all")$possible_sites == 1217)
stopifnot(g("interleaved", "non-human")$arrays == 90, g("interleaved", "non-human")$arrays_with_inversion == 1)
stopifnot(g("interleaved", "all")$events == 30, g("interleaved", "all")$possible_sites == 1906)
stopifnot(g("all arrays", "all")$arrays == 161, g("all arrays", "all")$arrays_with_inversion == 12,
          g("all arrays", "all")$events == 30, g("all arrays", "all")$possible_sites == 3123)
stopifnot(g("interleaved", "human (T2T-CHM13)")$arrays == 28,
          g("interleaved", "human (T2T-CHM13)")$arrays_with_inversion == 11)
stopifnot(length(unique(S$organism)) == 14, length(unique(S$organism[S$arrays_with_inversion > 0])) == 2)
stopifnot(S$arrays_with_inversion[S$organism == "Macaca mulatta" & S$architecture == "interleaved"] == 1,
          S$arrays[S$organism == "Macaca mulatta" & S$architecture == "interleaved"] == 2)
stopifnot(sum(S$arrays) == 161, sum(S$arrays_with_inversion) == 12)

# ---- panel a
rows <- data.frame(
  architecture = c("juxtaposed", "juxtaposed", "juxtaposed", "interleaved", "interleaved", "interleaved", "all arrays"),
  group = c("all", "non-human", "human (T2T-CHM13)", "all", "non-human", "human (T2T-CHM13)", "all"),
  y = c(7, 6, 5, 3.7, 2.7, 1.7, 0.4),
  lab = c("juxtaposed", "\u2013 non-human", "\u2013 human (T2T-CHM13)",
          "interleaved", "\u2013 non-human", "\u2013 human (T2T-CHM13)", "all classified arrays"))
A <- merge(rows, R, by = c("architecture", "group"))
stopifnot(nrow(A) == 7)
A$hue <- ifelse(A$architecture == "all arrays", "all", A$architecture)
A$pooled <- A$group == "all"
col_a <- c(juxtaposed = col_architecture[["juxtaposed"]], interleaved = col_architecture[["interleaved"]],
           all = col_text)
pa <- ggplot(A, aes(100 * rate, y, colour = hue)) +
  geom_errorbarh(aes(xmin = 100 * ci_low, xmax = 100 * ci_high), height = 0, linewidth = d4z4_lw$data) +
  geom_point(data = A[A$pooled, ], size = d4z4_point * 0.75) +
  geom_point(data = A[!A$pooled, ], size = d4z4_point * 0.70, shape = 21, fill = "white", stroke = 0.5) +
  scale_colour_manual(values = col_a, guide = "none") +
  scale_y_continuous(breaks = A$y, labels = A$lab, expand = expansion(add = c(0.45, 0.45))) +
  scale_x_continuous(name = "inversion events per possible site (%)", limits = c(0, 20),
                     breaks = seq(0, 20, 5), expand = expansion(mult = c(0.03, 0.02))) +
  labs(tag = "a") +
  theme_d4z4_draft(grid_y = FALSE) +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(hjust = 0, colour = col_text),
        plot.tag = element_text(face = "bold", size = d4z4_pt$panel_letter),
        plot.tag.position = "topleft", plot.margin = margin(1.5, 2, 1.5, 1.5, "mm"))

# ---- panel b
sp_present <- species_order[species_order %in% S$organism]
stopifnot(length(sp_present) == 14)
lab_sp <- setNames(sprintf('italic("%s")', sp_present), sp_present)
lab_sp["Homo sapiens"] <- 'italic("Homo sapiens")~"(T2T-CHM13)"'
grid_sp <- expand.grid(organism = sp_present, architecture = c("juxtaposed", "interleaved"),
                       stringsAsFactors = FALSE)
B <- merge(grid_sp, S, all.x = TRUE)
B$absent <- is.na(B$arrays)
B$sp <- factor(B$organism, levels = rev(sp_present))
B$arch <- factor(B$architecture, levels = c("juxtaposed", "interleaved"),
                 labels = c("juxtaposed arrays", "interleaved arrays"))
seg <- rbind(
  data.frame(B[!B$absent, c("sp", "arch", "architecture")], xmin = 0,
             xmax = B$arrays_with_inversion[!B$absent], state = "with an inversion"),
  data.frame(B[!B$absent, c("sp", "arch", "architecture")], xmin = B$arrays_with_inversion[!B$absent],
             xmax = B$arrays[!B$absent], state = "homogeneous"))
seg <- seg[seg$xmax > seg$xmin, ]
seg$fillkey <- ifelse(seg$state == "with an inversion", "with an inversion",
                      paste0("homogeneous, ", seg$architecture))
col_b <- c("homogeneous, juxtaposed" = col_architecture[["juxtaposed"]],
           "homogeneous, interleaved" = col_architecture[["interleaved"]],
           "with an inversion" = col_text)
none_b <- B[B$absent, ]
pb <- ggplot() +
  geom_rect(data = seg, aes(xmin = xmin, xmax = xmax, ymin = as.numeric(sp) - 0.32,
                            ymax = as.numeric(sp) + 0.32, fill = fillkey)) +
  geom_text(data = none_b, aes(0, as.numeric(sp), label = "none"), hjust = -0.12, size = ann,
            colour = col_text_secondary) +
  facet_grid(. ~ arch, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = col_b, name = NULL,
                    breaks = c("homogeneous, juxtaposed", "homogeneous, interleaved", "with an inversion"),
                    labels = c("orientation-homogeneous (juxtaposed)", "orientation-homogeneous (interleaved)",
                               "at least one inversion")) +
  scale_y_continuous(breaks = seq_along(levels(B$sp)), labels = parse(text = lab_sp[levels(B$sp)]),
                     expand = expansion(add = c(0.6, 0.6))) +
  scale_x_continuous(name = "classified arrays", breaks = seq(0, 30, 5),
                     expand = expansion(mult = c(0, 0.04))) +
  labs(tag = "b") +
  theme_d4z4_draft(grid_y = FALSE) +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(hjust = 1, colour = col_text),
        strip.text = element_text(colour = col_text_secondary, hjust = 0),
        panel.spacing.x = unit(6, "mm"),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(2.6, "mm"),
        plot.tag = element_text(face = "bold", size = d4z4_pt$panel_letter),
        plot.tag.position = "topleft")

fig <- (pa / pb) + plot_layout(heights = c(0.62, 1))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
W <- 174; H <- 135
save_fig1_panel(fig, "out/figS12", width_mm = W, height_mm = H)
ggsave("out/figS12.png", fig, width = W, height = H, units = "mm", dpi = 450, device = "png", bg = "white")
print(A[order(-A$y), c("lab", "arrays", "arrays_with_inversion", "events", "possible_sites", "rate", "ci_low", "ci_high")])
cat("figS12 written\n")
