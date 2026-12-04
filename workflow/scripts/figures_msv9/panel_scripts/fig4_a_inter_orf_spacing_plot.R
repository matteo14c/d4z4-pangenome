# Figure 4 panel a (DRAFT): per-gap inter-ORF spacing per species (small multiples, shared log10 x),
# phylogenetic order, clade colours, dashed 2,500 bp cut, each row labelled by the two-component rule.
# Reads only figures/draft_2026-10-02/figure4/panel_a/plot_data/.
# offline package copy: style and draft_root are already set by the caller (fig5_msv9.R)
if (!exists("d4z4_pt")) source("style_d4z4.R")
dir <- file.path(draft_root, "figure4/panel_a/plot_data")
g <- read_plot_data(file.path(dir, "a_inter_orf_spacing.tsv"))
s <- read_plot_data(file.path(dir, "a_species_structure.tsv"))
ann <- pt2mm(d4z4_pt$annotation)
sp <- species_order
g$organism <- factor(g$organism, levels = sp)
s <- merge(data.frame(organism = sp), s, all.x = TRUE)
s$organism <- factor(s$organism, levels = sp)
s$lab <- ifelse(is.na(s$n_gaps), "no inter-ORF gaps",
                sprintf("%s \u00b7 %s | %s", ifelse(s$structure == "two components", "two", "one"),
                        lab_comma(s$n_short), lab_comma(s$n_long)))
s$bold <- !is.na(s$structure) & s$structure == "two components"
g$clade <- species_clade[as.character(g$organism)]
brk <- 10^seq(log10(400), log10(25000), length.out = 37)
p <- ggplot(g, aes(gap_len_bp, fill = clade)) +
  geom_histogram(breaks = brk, colour = NA) +
  geom_vline(xintercept = 2500, linetype = "dashed", colour = col_reference, linewidth = d4z4_lw$reference) +
  geom_blank(data = data.frame(organism = factor(sp, levels = sp), y = 1), aes(x = 1000, y = y),
             inherit.aes = FALSE) +
  geom_text(data = s, aes(x = 27000, y = 0, label = lab, fontface = ifelse(bold, "bold", "plain"),
                          colour = is.na(n_gaps)),
            hjust = 0, vjust = -0.2, size = ann, inherit.aes = FALSE) +
  scale_colour_manual(values = c(`FALSE` = col_text, `TRUE` = col_text_secondary), guide = "none") +
  geom_text(data = data.frame(organism = factor(sp[1], levels = sp)),
            aes(x = 2550, y = Inf, label = "2,500 bp"), hjust = 0, vjust = 1.2, size = ann,
            colour = col_reference, inherit.aes = FALSE) +
  geom_text(data = data.frame(organism = factor(sp[1], levels = sp)),
            aes(x = 27000, y = Inf, label = "short | long gaps"), hjust = 0, vjust = -0.6,
            size = ann, colour = col_text_secondary, inherit.aes = FALSE) +
  facet_grid(organism ~ ., scales = "free_y", switch = "y", drop = FALSE) +
  scale_fill_manual(values = col_clade, guide = "none") +
  scale_x_log10(name = "Inter-ORF gap length (bp, log scale)",
                breaks = c(500, 1000, 2000, 2500, 5000, 10000, 20000),
                labels = c("500", "1,000", "2,000", "", "5,000", "10,000", "20,000"),
                expand = expansion(0)) +
  scale_y_continuous(breaks = NULL, expand = expansion(mult = c(0, 0.15))) +
  coord_cartesian(xlim = c(400, 25000), clip = "off") +
  labs(y = NULL) +
  theme_d4z4_draft() +
  theme(strip.text.y.left = element_text(angle = 0, hjust = 1, face = "italic", size = d4z4_pt$axis_text),
        strip.placement = "outside", panel.spacing = grid::unit(0.6, "mm"),
        axis.line.y = element_blank(), plot.margin = margin(4, 36, 1.5, 1.5, "mm"))
save_draft_panel(p, "figure4/panel_a/a_inter_orf_spacing", 170, 70, object_id = "fig4_a")
