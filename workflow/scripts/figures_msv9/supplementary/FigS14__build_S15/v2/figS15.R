# Fig. S15 (redraw 2026-11-02, v2): array span against sub-lineage Shannon entropy, taxonomy v3, by architecture
# (class_t050 of pillar2_cluster_class.tsv: abutting fraction >= 0.5 juxtaposed, otherwise interleaved), full catalog
# (18,001 arrays, T2T-CHM13 included). (a) interleaved arrays; (b) juxtaposed arrays. No explanatory text inside the
# figure: rho, n and P are in the legend (figS15_interleaved_spearman.tsv).
# Input: figS15_span_entropy_bins.tsv, figS15_stats.tsv (figS15_prep.py v2).
source(Find(file.exists, c("style_d4z4.R", "../style_d4z4.R", "../../style_d4z4.R", "../../../style_d4z4.R", "../../../../style_d4z4.R")))
suppressPackageStartupMessages({library(grid); library(patchwork)})
pd_path <- function(f) if (file.exists(file.path("plot_data", f))) file.path("plot_data", f) else f

b  <- read_plot_data(pd_path("figS15_span_entropy_bins.tsv"))
st <- utils::read.delim(pd_path("figS15_stats.tsv"), sep = "\t", stringsAsFactors = FALSE)
sv <- setNames(st$value, st$statistic)
num <- function(k) as.numeric(sv[[k]])
stopifnot(sum(b$arrays) == 18001, num("arrays") == 18001, num("arrays_T2T_CHM13") == 38,
          num("arrays_interleaved") == 16842, num("arrays_juxtaposed") == 1159,
          sum(b$arrays[b$class_t050 == "interleaved"]) == 16842, sum(b$arrays[b$class_t050 == "juxtaposed"]) == 1159,
          abs(num("rho_span_entropy_all_arrays") - 0.7536473133) < 1e-6,
          num("rho_span_entropy_interleaved") > 0.8)

xb <- log10(c(1e4, 2e4, 5e4, 1e5, 2e5, 4e5)); xl <- c("10", "20", "50", "100", "200", "400")
xlim <- c(min(b$xmin), max(b$xmax)); ylim <- c(0, max(b$ymax))
fill_sc <- scale_fill_viridis_c(option = heatmap_option, trans = "log10", limits = c(1, max(b$arrays)),
                                breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1,000"),
                                name = "arrays\nper bin",
                                guide = guide_colourbar(barheight = grid::unit(22, "mm"), barwidth = grid::unit(2.6, "mm")))
panel <- function(cls) {
  ggplot(subset(b, class_t050 == cls)) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = arrays)) +
    fill_sc +
    scale_x_continuous(name = "array span (kb, log scale)", breaks = xb, labels = xl, limits = xlim,
                       expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(name = "sub-lineage Shannon entropy (bits)", breaks = 0:4, limits = ylim,
                       expand = expansion(mult = c(0.01, 0.02))) +
    labs(title = cls) +
    theme_d4z4_draft() +
    theme(plot.title = element_text(size = d4z4_pt$mini_heading, colour = col_text_secondary, hjust = 0,
                                    margin = margin(0, 0, 1.2, 0, "mm")),
          legend.title = element_text(size = d4z4_pt$legend_text))
}
pa <- panel("interleaved")
pb <- panel("juxtaposed") + theme(axis.title.y = element_blank())
p <- (pa | pb) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = d4z4_pt$panel_letter, face = "bold", family = d4z4_font))

dir.create("out", recursive = TRUE, showWarnings = FALSE)
save_fig1_panel(p, "out/figS15", width_mm = 174, height_mm = 72)
ggsave("out/figS15.png", p, width = 174, height = 72, units = "mm", dpi = 450, device = "png", bg = "white")
cat("figS15 written; bins", nrow(b), "\n")
