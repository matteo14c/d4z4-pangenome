# PRE-FINAL 2026-11-03: copy of _stage_/reach_layers_2026-11-02/figure5/fig5_2026-11-02.R in which ONLY panel f changes
# (fold over the matched floor, Amendment 1 of the negative-control design). Run from the repository root.
# Figure 5 (2026-11-02; was Figure 6 of the 2026-10-25 set): D4Z4-like array architecture across primates and its
# relation to the rDNA. Copy of workflow/scripts/figures_2026-10-25/fig6.R in which ONLY panel c changes: flank
# placements by reach layer at D = 30 kb (2026-11-02), instead of "placements reaching".
# (a) inter-ORF spacing [saved object of 2026-10-02], (b) spacer size and composition by architecture,
# (c) flank placements by reach layer, (d) juxtaposed arrays by human-homolog chromosome, (e) 45S clusters sharing
# a contig with an array [saved object of 2026-10-02], (f) rDNA-contact enrichment, HG002 Pore-C, (g) DUX4-like
# loci by chromosome class. Run from the repository root after fig5_2026-11-02_prep.py:
#   Rscript _stage_/prefinal_2026-11-03/figure5/fig5_2026-11-03.R
grDevices::pdf(NULL)   # keep Rplots.pdf out of the tree
# Offline package copy: the two panel scripts that panels a and e are rebuilt from, and their
# plot tables, live inside this package, so draft_root is set before the style file is sourced.
draft_root <- "plot_data/fig5_panels"
source("style_d4z4.R")
suppressPackageStartupMessages({library(patchwork); library(grid)})
PD  <- "plot_data/fig5"
OUT <- "out"
ann <- pt2mm(d4z4_pt$annotation)
mini_theme <- theme(plot.title = element_text(size = d4z4_pt$mini_heading, colour = col_text_secondary, hjust = 0,
                                              margin = margin(0, 0, 1, 0, "mm")))
tag_theme <- theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font),
                   plot.tag.position = c(0, 1), plot.tag.location = "plot")
tagged <- function(p, t) p + labs(tag = t) + tag_theme
it_lab <- function(x) parse(text = sprintf("italic('%s')", x))

short_sp <- function(x) sub("^(\\S)\\S* ", "\\1. ", x)   # "Pan troglodytes" -> "P. troglodytes"

# ---------------------------------------------------------------- a, e: the 2026-10-02 panel scripts, unchanged
# (draft_root = figures/draft_2026-10-02, so they read their own committed plot_data); the export call is skipped.
from_script <- function(path) {
  ex <- parse(path)
  keep <- !vapply(ex, function(e) grepl("^(save_draft_panel|source)\\(", paste(deparse(e), collapse = "")), TRUE)
  env <- new.env(parent = globalenv())
  for (e in ex[keep]) eval(e, env)
  env$p
}
panel_a <- tagged(from_script("panel_scripts/fig4_a_inter_orf_spacing_plot.R"), "a")
# MSv9: panel (e) keeps the dot and the Wilson interval and gains, to the right of the k/N column, a
# thin stacked bar giving the chromosome class of the co-occurring clusters: acrocentric (or homolog of
# a human acrocentric) against non-acrocentric. Classes are read from the hsa suffix of contig in
# Data S24 (workflow/results/figure4/B_cluster_cooccurrence.tsv), contigs >= 10 Mb, acrocentric
# homologs hsa13/14/15/21/22; in T2T-CHM13 the contig is the chromosome itself.
panel_e <- from_script("panel_scripts/fig4_e_rdna_plot.R") +
  scale_x_continuous(name = "45S clusters on a contig with an array (%)",
                     breaks = seq(0, 100, 25), expand = expansion(0))
ecl <- read_plot_data(file.path(PD, "e_chromosome_class_split.tsv"))
stopifnot(sum(ecl$k) == 72, sum(ecl$N) == 125,
          sum(ecl$k[grepl("^Pongo", ecl$organism)]) == 46,
          sum(ecl$k[grepl("^Pongo", ecl$organism) & ecl$chrclass == "non-acrocentric"]) == 17)
e_lev <- rev(c(intersect(species_order, unique(ecl$organism)), "pooled"))
ecl_p <- rbind(ecl[, c("organism", "chrclass", "k")],
               data.frame(organism = "pooled",
                          chrclass = c("acrocentric", "non-acrocentric"),
                          k = c(sum(ecl$k[ecl$chrclass == "acrocentric"]),
                                sum(ecl$k[ecl$chrclass == "non-acrocentric"]))))
ecl_p$species <- factor(ecl_p$organism, levels = e_lev)
stopifnot(!anyNA(ecl_p$species))
ecl_p$chrclass <- factor(ecl_p$chrclass, levels = c("acrocentric", "non-acrocentric"))
col_chrcls <- c(acrocentric = col_accent[["dark"]], `non-acrocentric` = "#F4A582")
# the bar is drawn on the same x axis as the percentages, to the right of the k/N column:
# each species' co-occurring clusters are scaled to a fixed width that starts at x = 118
BAR_X0 <- 118; BAR_W <- 26
ecl_p <- ecl_p[order(ecl_p$species, ecl_p$chrclass), ]
ecl_p$tot <- ave(ecl_p$k, ecl_p$species, FUN = sum)
ecl_p$cum <- ave(ecl_p$k, ecl_p$species, FUN = cumsum)
ecl_p$xmax <- BAR_X0 + BAR_W * ecl_p$cum / pmax(ecl_p$tot, 1)
ecl_p$xmin <- BAR_X0 + BAR_W * (ecl_p$cum - ecl_p$k) / pmax(ecl_p$tot, 1)
ecl_p$yn <- as.integer(ecl_p$species)
enz <- ecl_p[ecl_p$k > 0, ]
panel_e <- panel_e +
  geom_rect(data = enz, aes(xmin = xmin, xmax = xmax, ymin = yn - 0.3, ymax = yn + 0.3, fill = chrclass),
            inherit.aes = FALSE, colour = "white", linewidth = 0.2) +
  geom_text(data = enz[enz$chrclass == "non-acrocentric", ],
            aes(x = xmax + 1, y = yn, label = k), inherit.aes = FALSE, hjust = 0,
            size = pt2mm(d4z4_pt$annotation), colour = col_text) +
  annotate("text", x = BAR_X0, y = length(e_lev) + 0.7, label = "chromosome class",
           hjust = 0, size = pt2mm(d4z4_pt$annotation), colour = col_text_secondary) +
  scale_fill_manual(values = col_chrcls, name = NULL,
                    labels = c("acrocentric or homolog", "non-acrocentric")) +
  coord_cartesian(clip = "off", xlim = c(0, 100), ylim = c(0.6, length(e_lev) + 0.8)) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(2.6, "mm"), legend.justification = "left",
        plot.margin = margin(1.5, 30, 1.5, 1.5, "mm"))
panel_e <- tagged(panel_e, "e")

# ---------------------------------------------------------------- b: spacer size and composition
comp_levels <- c("LSAU/BSAT", "BSR/Beta", "NUMT", "L1", "Alu", "LTR/ERV", "DNA transposon",
                 "simple/low complexity", "other", "lineage-specific unit sequence",
                 "orangutan chromosome-end domain", "unannotated")
col_comp <- c("LSAU/BSAT" = "#B2182B", "BSR/Beta" = "#F4A582", "NUMT" = "#1B7837", "L1" = "#2166AC",
              "Alu" = "#92C5DE", "LTR/ERV" = "#762A83", "DNA transposon" = "#C2A5CF",
              "simple/low complexity" = "#FEE090", "other" = "#8C8C8C",
              "lineage-specific unit sequence" = "#DFC27D", "orangutan chromosome-end domain" = "#80CDC1",
              "unannotated" = "#F0F0F0")
b <- read_plot_data(file.path(PD, "b_composition.tsv"))
u <- read_plot_data(file.path(PD, "b_units.tsv"))
sp <- unique(b[order(b$order), "species"])
b$component <- factor(b$component, levels = rev(comp_levels))
b$species <- factor(b$species, levels = rev(sp)); u$species <- factor(u$species, levels = rev(sp))
none <- data.frame(species = factor(setdiff(sp, u$species[u$architecture == "juxtaposed"]), levels = rev(sp)))
panel_b_one <- function(arch, xmax, show_y) {
  bb <- b[b$architecture == arch, ]; uu <- u[u$architecture == arch, ]
  p <- ggplot(bb, aes(bp_in_bar / 1000, species, fill = component)) +
    geom_col(width = 0.7, colour = NA) +
    geom_text(data = uu, aes(median_spacer_bp / 1000, species, label = label_text),
              inherit.aes = FALSE, hjust = 0, nudge_x = xmax * 0.012, size = ann, colour = col_text_secondary) +
    scale_fill_manual(values = col_comp, breaks = comp_levels, drop = FALSE, name = NULL) +
    scale_y_discrete(drop = FALSE, labels = if (show_y) it_lab(rev(sp)) else NULL) +
    scale_x_continuous(name = "median spacer length (kb)", limits = c(0, xmax), breaks = seq(0, 8, by = 2),
                       expand = expansion(mult = c(0, 0))) +
    labs(title = paste(arch, "arrays")) +
    theme_d4z4_draft() + mini_theme +
    theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = if (show_y) element_text(size = d4z4_pt$axis_text) else element_blank())
  if (arch == "juxtaposed")
    p <- p + geom_text(data = none, aes(0.05, species, label = "no juxtaposed array"), inherit.aes = FALSE,
                       hjust = 0, size = ann, colour = col_text_secondary, fontface = "italic")
  p
}
panel_b <- (tagged(panel_b_one("juxtaposed", 6, TRUE), "b") | panel_b_one("interleaved", 18, FALSE)) +
  plot_layout(widths = c(1, 1.64), guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = d4z4_pt$legend_text),
        legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, 0)) &
  guides(fill = guide_legend(nrow = 3, byrow = TRUE))

# ---------------------------------------------------------------- c: flank placements by reach layer, D = 30 kb
cf <- read_plot_data(file.path(PD, "c_flanks.tsv"))
stopifnot(sum(cf$n[cf$measure == "layer 1" & cf$architecture == "juxtaposed"]) == 16,
          sum(cf$n[cf$measure == "layer 1" & cf$architecture == "interleaved"]) == 0,
          sum(cf$n[cf$measure == "layer 3" & cf$architecture == "juxtaposed"]) == 55,
          sum(cf$n[cf$measure == "layer 3" & cf$architecture == "interleaved"]) == 4)
csp <- unique(cf[order(cf$order), "species_name"])
cf$col <- factor(paste(cf$measure, cf$architecture),
                 levels = c("arrays in the assembly juxtaposed", "arrays in the assembly interleaved",
                            "layer 1 juxtaposed", "layer 1 interleaved", "layer 3 juxtaposed", "layer 3 interleaved"),
                 labels = c("J", "I", "J ", "I ", "J  ", "I  "))
stopifnot(!any(is.na(cf$col)))
cf$species_name <- factor(cf$species_name, levels = rev(csp))
cf$fill <- ifelse(cf$n > 0, cf$architecture, "none")
pl <- unique(cf[, c("species_name", "placements")])
panel_c <- ggplot(cf, aes(col, species_name)) +
  geom_tile(aes(fill = fill), colour = "white", linewidth = 0.4) +
  geom_text(aes(label = n), size = ann, colour = ifelse(cf$n > 0, "white", col_text_secondary)) +
  geom_text(data = pl, aes(x = 6.75, y = species_name, label = lab_comma(placements)), hjust = 0, size = ann,
            colour = col_text_secondary, inherit.aes = FALSE) +
  annotate("text", x = c(1.5, 3.5, 5.5), y = length(csp) + 0.7, label = c("arrays", "layer 1", "layer 3"),
           size = ann, colour = col_text_secondary, vjust = 0, lineheight = 0.9) +
  annotate("text", x = 6.75, y = length(csp) + 0.7, label = "placed", size = ann, colour = col_text_secondary,
           hjust = 0, vjust = 0) +
  annotate("text", x = 4.5, y = length(csp) + 1.25, label = "D = 30 kb", size = ann, colour = col_text_secondary,
           vjust = 0) +
  annotate("segment", x = 2.6, xend = 6.4, y = length(csp) + 1.2, yend = length(csp) + 1.2,
           colour = col_text_secondary, linewidth = 0.25 / pt_per_mm) +
  scale_fill_manual(values = c(col_architecture[c("juxtaposed", "interleaved")], none = "#F2F2F2"), guide = "none") +
  scale_y_discrete(labels = it_lab(short_sp(rev(csp)))) +
  coord_cartesian(clip = "off", ylim = c(0.5, length(csp) + 0.5)) +
  labs(title = "T2T 4q35 and 10q26 flanks") +
  theme_d4z4_draft() + mini_theme +
  theme(axis.title = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        axis.text.x = element_blank(), plot.title = element_text(margin = margin(0, 0, 6, 0, "mm")),
        plot.margin = margin(1.5, 11, 1.5, 1.5, "mm"))
panel_c <- tagged(panel_c, "c")

# ---------------------------------------------------------------- d: juxtaposed arrays by homolog
d <- read_plot_data(file.path(PD, "d_homologs.tsv"))
rows <- unique(d[order(d$order), c("row", "label")])
spn <- sub("^(\\S+ \\S+).*$", "\\1", rows$row); suf <- trimws(sub("^\\S+ \\S+", "", rows$row))
d$row <- factor(d$row, levels = rev(rows$row))
d$column <- factor(d$column, levels = c("hsa3", "hsa4", "hsa10", "other"))
oth <- unique(d[d$other_homologs != "", c("row", "other_homologs")])
oth$txt <- gsub(",", ", ", oth$other_homologs)
panel_d <- ggplot(d, aes(column, row)) +
  geom_tile(aes(fill = n > 0), colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(n > 0, n, "·")), size = ann, colour = ifelse(d$n > 0, "white", col_text_secondary)) +
  scale_fill_manual(values = c(`TRUE` = col_architecture[["juxtaposed"]], `FALSE` = "#F2F2F2"), guide = "none") +
  scale_y_discrete(labels = rev(parse(text = ifelse(rows$label == "T2T", "'T2T-CHM13'",
                                                      sprintf("italic('%s')~'%s'", short_sp(spn), suf))))) +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.5, 0.5))) +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0)) +
  coord_cartesian(clip = "off") +
  labs(title = "juxtaposed arrays") +
  theme_d4z4_draft() + mini_theme +
  theme(axis.title = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0),
        plot.margin = margin(1.5, 4, 1.5, 1.5, "mm"))
panel_d <- tagged(panel_d, "d")

# ---------------------------------------------------------------- f: rDNA contacts, HG002 Pore-C (pre-final 2026-11-03)
# fold over the matched floor (ordinary sequence of the same chromosome), from fig5f_prep_2026-11-03.py
f <- read_plot_data(file.path(PD, "f_contacts_floor.tsv"))
f$feature <- factor(f$feature, levels = rev(f$feature[order(f$order)]))
f$feature <- factor(sprintf("%s (%d)", f$feature, f$regions), levels = rev(sprintf("%s (%d)", f$feature, f$regions)[order(f$order)]))
f$lab <- ifelse(f$P_label == "" | is.na(f$P_label), formatC(f$fold, format = "f", digits = 2),
                sprintf("%s, %s", formatC(f$fold, format = "f", digits = 2), f$P_label))
panel_f <- ggplot(f, aes(fold, feature, colour = kind)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = col_reference, linewidth = d4z4_lw$reference) +
  geom_point(size = d4z4_point * 0.9) +
  geom_text(aes(label = lab), hjust = -0.15, size = ann, colour = col_text, show.legend = FALSE) +
  scale_colour_manual(values = c(control = col_neutral, `D4Z4-like` = col_accent[["dark"]]),
                      labels = c(control = "positive control", `D4Z4-like` = "D4Z4 districts"), name = NULL) +
  scale_x_log10(name = "rDNA contact, fold over floor (log scale)", breaks = c(1, 2, 5, 10),
                limits = c(0.9, 40), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  labs(title = "HG002 Pore-C (regions)") +
  theme_d4z4_draft(grid_y = TRUE) + mini_theme +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0))
panel_S18 <- panel_f   # MSv9: MSv8 panel 5f becomes Fig. S18, unchanged

# ---------------------------------------------------------------- g: loci by chromosome class
g <- read_plot_data(file.path(PD, "g_chromosome_class.tsv"))
cls <- c("NOR-bearing short arms", "acrocentric homolog without 45S", "chr1", "other chromosomes",
         "hsa3-homolog juxtaposed array", "4q35 and 10q26 arrays")
cls_lab <- c("NOR (45S-bearing contig)", "acrocentric, no 45S", "chr1", "other chromosomes",
             "hsa3-homolog juxtaposed", "4q35 and 10q26\n(chimpanzee: hsa4)")
col_cls <- setNames(c(col_accent[["dark"]], col_accent[["mid"]], col_architecture[["interleaved"]], "#D9D9D9",
                      "#F4A582", col_architecture[["juxtaposed"]]), cls)
g$class <- factor(g$class, levels = rev(cls))
g$genome <- factor(g$genome, levels = rev(c("T2T-CHM13", "HG002 maternal", "Pan troglodytes hap2")))
tot <- aggregate(loci ~ genome, g, sum)
gl <- g[g$loci >= 25, ]
panel_g <- ggplot(g, aes(loci, genome, fill = class)) +
  geom_col(width = 0.66, colour = "white", linewidth = 0.2) +
  geom_text(data = gl, aes(label = loci), position = position_stack(vjust = 0.5), size = ann,
            colour = ifelse(gl$class %in% c("other chromosomes", "hsa3-homolog juxtaposed array"), col_text, "white")) +
  geom_text(data = tot, aes(loci, genome, label = loci), inherit.aes = FALSE, hjust = -0.2, size = ann,
            colour = col_text_secondary) +
  scale_fill_manual(values = col_cls, breaks = cls, labels = cls_lab, name = NULL) +
  scale_y_discrete(labels = rev(c("T2T-CHM13", "HG002 maternal", "italic('Pan troglodytes')~'hap2'")) |>
                     (\(x) parse(text = ifelse(grepl("italic", x), x, sprintf("'%s'", x))))()) +
  scale_x_continuous(name = "DUX4-like loci in proto-arrays", expand = expansion(mult = c(0, 0.16))) +
  theme_d4z4_draft() +
  theme(axis.title.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(2.6, "mm"),
        legend.justification = "left", legend.location = "plot",
        legend.text = element_text(lineheight = 0.95),
        plot.margin = margin(1.5, 4, 1.5, 1.5, "mm")) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE))
panel_f <- tagged(panel_g, "f")   # MSv9: MSv8 panel 5g becomes 5f

# ---------------------------------------------------------------- composite, 180 x 225 mm
# each row is wrapped so that the heights are those of the whole row; panel letters are carried by the panels
row3 <- (free(panel_c) | free(panel_d)) + plot_layout(widths = c(1.05, 0.95))
row4 <- (free(panel_e) | free(panel_f)) + plot_layout(widths = c(1.15, 1))
fig <- wrap_elements(full = panel_a) / wrap_elements(full = panel_b) / wrap_elements(full = row3) /
  wrap_elements(full = row4) + plot_layout(heights = c(58, 70, 50, 56))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(fig, file.path(OUT, "Figure5"), width_mm = 180, height_mm = 225)
ggsave(file.path(OUT, "Figure5.png"), fig, width = 180, height = 225, units = "mm", dpi = 450,
       device = "png", bg = "white")
save_fig1_panel(panel_S18 + labs(tag = NULL), file.path(OUT, "FigS18"), width_mm = 120, height_mm = 70)
ggsave(file.path(OUT, "FigS18.png"), panel_S18 + labs(tag = NULL), width = 120, height = 70,
       units = "mm", dpi = 450, device = "png", bg = "white")
cat("MSv9 Figure 5 and Fig. S18 written\n")
cat("45S co-occurrence by chromosome class:\n"); print(ecl)
