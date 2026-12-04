# Fig. S9 (v2, 2026-11-02, no long text in the figure; run from v2/, reads ../plot_data): genome tracks of every HPRC haplotype carrying two or more units compatible with
# full-length DUX4 (two query-disjoint homeodomains, ORF >= 403 aa with residues 327-424 and 405-424 covered,
# strong-tier hexamer within 1 kb of the stop), grouped by their place on the current allele reconstruction.
# One row per contig; x = kb relative to the end of the most distal such unit on the contig, in the contig's own
# orientation (all these units are on the + strand). Inputs: plot_data/figS9_rows.tsv, figS9_elements.tsv,
# figS9_arrays.tsv (figS9_prep.py).
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(grid)})
ann <- pt2mm(d4z4_pt$annotation)
TF <- function(x) x %in% c(TRUE, "True", "TRUE")

r <- read_plot_data("../plot_data/figS9_rows.tsv")
e <- read_plot_data("../plot_data/figS9_elements.tsv")
a <- read_plot_data("../plot_data/figS9_arrays.tsv")
for (k in c("restricted_census", "contig_start_in_window", "contig_end_in_window")) r[[k]] <- TF(r[[k]])
e$full_length_strong <- TF(e$full_length_strong)
stopifnot(nrow(r) == 16, sum(e$full_length_strong) == 19, length(unique(r$haplotype)) == 9)
stopifnot(all(r$contig_end_in_window))  # every row reaches its distal contig end (stated in the legend)

grp_lab <- c(in_cis = "arrays in cis", two_ends = "both chromosome ends",
             not_placed = "not placed", extra_material = "extra material")
order_cls <- names(grp_lab)
r$hap_class <- factor(r$hap_class, levels = order_cls)
r <- r[order(r$hap_class, r$haplotype, r$slot != "4q35 allele", r$slot != "10q26 allele", r$accession), ]
nh <- tapply(r$haplotype, r$hap_class, function(v) length(unique(v)))
# y layout: a header line per group, then one line per contig row
y <- 0; r$y <- NA; hdr <- data.frame()
for (g in order_cls) {
  y <- y + 1.25
  hdr <- rbind(hdr, data.frame(g = g, y = y, lab = grp_lab[[g]]))
  idx <- which(r$hap_class == g)
  for (i in idx) { y <- y + 1; r$y[i] <- y }
  y <- y + 0.25
}
ymax <- y
r$y <- ymax - r$y + 1; hdr$y <- ymax - hdr$y + 1
dag <- ifelse(r$restricted_census, "", "\u2020")
first_of_hap <- !duplicated(r$haplotype)
short_slot <- c(`4q35 allele` = "4q35", `10q26 allele` = "10q26",
                `terminal-array material, not placed` = "unplaced", `extra material` = "extra")
stopifnot(all(r$slot %in% names(short_slot)))
r$label <- sprintf("%s%s  %s  %s", ifelse(first_of_hap, r$haplotype, ""), ifelse(first_of_hap, dag, ""),
                   r$accession, short_slot[r$slot])
e <- merge(e, r[, c("haplotype", "contig", "y")], by = c("haplotype", "contig"))
a <- merge(a, r[, c("haplotype", "contig", "y")], by = c("haplotype", "contig"))

col_comp <- c(`4-type` = "#B2182B", `10-type` = "#2166AC", hybrid = "#F1A340")  # as Figs. 3-4
stopifnot(all(a$array_type %in% names(col_comp)))
# array membership of every element (by coordinates on its contig)
e$array_type <- NA_character_
for (i in seq_len(nrow(e))) {
  hit <- a[a$haplotype == e$haplotype[i] & a$contig == e$contig[i] & a$start <= e$start[i] + 1 & a$end >= e$end[i], ]
  if (nrow(hit) == 1) e$array_type[i] <- hit$array_type
  if (nrow(hit) > 1) stop("element in two arrays")
}
e$complete <- e$len >= 3100
key_lab <- c(`4-type` = "4-type array", `10-type` = "10-type array",
             hybrid = "hybrid array", outside = "outside a terminal array",
             partial = "partial element")
e$key <- ifelse(!e$complete, "partial", ifelse(is.na(e$array_type), "outside", e$array_type))
e$key <- factor(key_lab[e$key], levels = key_lab)
fills <- setNames(c(col_comp[["4-type"]], col_comp[["10-type"]], col_comp[["hybrid"]], "#5A5A5A", "#B5B5B5"), key_lab)
present <- key_lab[key_lab %in% as.character(e$key)]
cat("elements by key:\n"); print(table(e$key))
XL <- -310; XR <- 48
fl <- e[e$full_length_strong, ]
stopifnot(all(fl$complete), all(!is.na(fl$array_type)))
ec <- e[e$complete, ]; ep <- e[!e$complete, ]
p <- ggplot() +
  geom_segment(data = r, aes(x = x_left_kb, xend = x_right_kb, y = y, yend = y), colour = "#A0A0A0",
               linewidth = d4z4_lw$axis) +
  geom_rect(data = ep, aes(xmin = x0, xmax = x1, ymin = y - 0.13, ymax = y + 0.13, fill = key), colour = NA) +
  geom_rect(data = ec, aes(xmin = x0, xmax = x1, ymin = y - 0.24, ymax = y + 0.24, fill = key),
            colour = "white", linewidth = 0.05) +
  geom_segment(data = r[r$contig_start_in_window, ], aes(x = x_left_kb, xend = x_left_kb, y = y - 0.4, yend = y + 0.4),
               colour = col_text, linewidth = d4z4_lw$data) +
  geom_segment(data = r[r$contig_end_in_window, ], aes(x = x_right_kb, xend = x_right_kb, y = y - 0.4, yend = y + 0.4),
               colour = col_text, linewidth = d4z4_lw$data) +
  geom_point(data = fl, aes(x = (x0 + x1) / 2, y = y + 0.5, shape = "full-length-compatible unit"),
             size = 1.5, fill = col_text, colour = col_text) +
  geom_text(data = r, aes(x = XL - 4, y = y, label = label), hjust = 1, size = ann, colour = col_text) +
  geom_text(data = hdr, aes(x = XL - 168, y = y, label = lab), hjust = 0, size = ann, fontface = "bold", colour = col_text) +
  scale_fill_manual(values = fills, breaks = unname(present), name = NULL,
                    guide = guide_legend(nrow = 1, order = 1)) +
  scale_shape_manual(values = c(`full-length-compatible unit` = 25), name = NULL,
                     guide = guide_legend(order = 2)) +
  scale_x_continuous(name = "position (kb)",
                     breaks = seq(-300, 0, 50), expand = expansion(0)) +
  scale_y_continuous(expand = expansion(0)) +
  coord_cartesian(xlim = c(XL, XR), ylim = c(0.3, ymax + 0.4), clip = "off") +
  theme_d4z4_draft() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
        axis.title.y = element_blank(), legend.position = "bottom", legend.box = "vertical",
        legend.box.just = "left", legend.justification = "left", legend.location = "plot",
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = grid::unit(0.5, "mm"),
        legend.key.width = grid::unit(3.2, "mm"),
        plot.margin = margin(2, 2, 1.5, 56, "mm"))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(p, "out/figS9", width_mm = 174, height_mm = 128)
ggsave("out/figS9.png", p, width = 174, height = 128, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS9 written; rows", nrow(r), "units", nrow(fl), "\n")
