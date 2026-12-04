# Figure 4 panel e (DRAFT): fraction of candidate 45S clusters (contigs >= 10 Mb) sharing a contig with a
# classified D4Z4 array, per usable species, Wilson 95% CI, k/N printed. Positional only.
# Reads only figures/draft_2026-10-02/figure4/panel_e/plot_data/e_rdna.tsv (from the Claim B2 table).
# offline package copy: style and draft_root are already set by the caller (fig5_msv9.R)
if (!exists("d4z4_pt")) source("style_d4z4.R")
d <- read_plot_data(file.path(draft_root, "figure4/panel_e/plot_data/e_rdna.tsv"))
ann <- pt2mm(d4z4_pt$annotation)
lev <- c(intersect(species_order, d$species), "pooled")
d$species <- factor(d$species, levels = rev(lev))
d$clade <- ifelse(as.character(d$species) == "pooled", "pooled", species_clade[as.character(d$species)])
d$lab <- sprintf("%d/%d", d$k_with_array, d$n_clusters)
ylab <- setNames(lev, lev)
p <- ggplot(d, aes(100 * fraction, species, colour = clade)) +
  geom_errorbar(aes(xmin = 100 * ci_low, xmax = 100 * ci_high), width = 0, orientation = "y",
                linewidth = d4z4_lw$data) +
  geom_point(size = d4z4_point) +
  geom_hline(yintercept = 1.5, colour = "#D9D9D9", linewidth = 0.3) +
  geom_text(aes(x = 103, label = lab), hjust = 0, size = ann, colour = col_text) +
  annotate("text", x = 103, y = length(lev) + 0.7, label = "k/N", hjust = 0, size = ann,
           colour = col_text_secondary) +
  scale_colour_manual(values = c(col_clade, pooled = col_text), guide = "none") +
  scale_y_discrete(labels = ylab) +
  scale_x_continuous(name = "45S clusters sharing a contig with a classified D4Z4 array (%)",
                     breaks = seq(0, 100, 25), expand = expansion(0)) +
  coord_cartesian(clip = "off", xlim = c(0, 100), ylim = c(0.6, length(lev) + 0.8)) +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.text.y = element_text(face = "italic"),
        axis.ticks.y = element_blank(), plot.margin = margin(1.5, 14, 1.5, 1.5, "mm"))
save_draft_panel(p, "figure4/panel_e/e_rdna", 113, 50, object_id = "fig4_e")
