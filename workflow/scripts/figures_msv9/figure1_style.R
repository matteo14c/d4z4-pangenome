# Figure 1 shared graphical style
# Frozen: 2026-09-17
# Source this file from every Figure 1 panel script. Do not redefine values
# locally unless a documented panel-specific exception is approved.

# Final physical dimensions (millimetres)
fig1_width_mm <- 170
fig1_target_height_mm <- 175
fig1_max_height_mm <- 225
fig1_png_dpi <- 300
fig1_pt_per_mm <- 72.27 / 25.4
fig1_results_root <- "results/figure1"

# Typography at final printed size. Arial and Helvetica are unavailable in the
# current environment; generic sans-serif is used and resolves to DejaVu Sans.
fig1_font_family <- "sans"
fig1_text_pt <- list(
  panel_label = 11.5,
  axis_title = 8,
  axis_text = 7,
  legend_text = 7,
  legend_title = 7.5,
  annotation = 7.5,
  mini_heading = 8.5,
  minimum = 6.5
)

# Lines and points (points, i.e. 1/72 inch)
fig1_line_pt <- list(
  axis = 0.45,
  tick = 0.45,
  data = 0.70,
  reference = 0.50,
  point = 2.0
)

# Fixed semantic colours.
fig1_colours <- list(
  l01 = "#B2182B",
  # Derived from the 464-haplotype element in the manual Figure 1A1 infographic;
  # this is a visual dataset accent, not a biological category.
  haplotype_accent = list(
    light = "#F1E5EC",
    mid = "#B86B9A",
    dark = "#851565"
  ),
  null = "#BDBDBD",
  background = "#F2F2F2",
  text = "#1A1A1A",
  population = c(
    AFR = "#440154FF",
    AMR = "#3B528BFF",
    EAS = "#21908CFF",
    EUR = "#5DC863FF",
    SAS = "#FDE725FF"
  ),
  l01_sublineage = c(
    "L01.s01" = "#3F007D",
    "L01.s02" = "#54278F",
    "L01.s03" = "#6A51A3",
    "L01.s04" = "#807DBA",
    "L01.s05" = "#9E9AC8",
    "L01.s06" = "#BCBDDC",
    "L01.s07" = "#DADAEB",
    "L01.s08" = "#EFEDF5"
  )
)

# Continuous heatmaps use viridis option plasma in standard direction.
fig1_heatmap_option <- "plasma"
fig1_heatmap_direction <- 1

# Shared clean ggplot theme for Figure 1.
theme_d4z4 <- function(
    base_size_pt = fig1_text_pt$axis_text,
    base_family = fig1_font_family) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for theme_d4z4().", call. = FALSE)
  }
  ggplot2::theme_classic(base_size = base_size_pt, base_family = base_family) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(
        colour = fig1_colours$text,
        linewidth = fig1_line_pt$axis / fig1_pt_per_mm
      ),
      axis.ticks = ggplot2::element_line(
        colour = fig1_colours$text,
        linewidth = fig1_line_pt$tick / fig1_pt_per_mm
      ),
      axis.ticks.length = grid::unit(1.3, "mm"),
      axis.title = ggplot2::element_text(size = fig1_text_pt$axis_title),
      axis.text = ggplot2::element_text(size = fig1_text_pt$axis_text),
      legend.title = ggplot2::element_text(size = fig1_text_pt$legend_title),
      legend.text = ggplot2::element_text(size = fig1_text_pt$legend_text),
      plot.title = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2.5, 2.5, 2.5, 2.5, unit = "mm")
    )
}

scale_colour_population_d4z4 <- function(...) {
  ggplot2::scale_colour_manual(values = fig1_colours$population, ...)
}

scale_fill_population_d4z4 <- function(...) {
  ggplot2::scale_fill_manual(values = fig1_colours$population, ...)
}

scale_colour_l01_sublineage_d4z4 <- function(...) {
  ggplot2::scale_colour_manual(values = fig1_colours$l01_sublineage, ...)
}

scale_fill_l01_sublineage_d4z4 <- function(...) {
  ggplot2::scale_fill_manual(values = fig1_colours$l01_sublineage, ...)
}

# Save a Figure 1 component as PDF, SVG, and PNG.
save_fig1_panel <- function(
    plot,
    filename_stem,
    width_mm,
    height_mm,
    dpi = fig1_png_dpi) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for save_fig1_panel().", call. = FALSE)
  }
  if (width_mm <= 0 || height_mm <= 0 || height_mm > fig1_max_height_mm) {
    stop("Use positive dimensions and keep height <= ", fig1_max_height_mm,
         " mm unless an approved exception is documented.", call. = FALSE)
  }

  output_dir <- dirname(filename_stem)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- paste0(filename_stem, ".pdf")
  svg_path <- paste0(filename_stem, ".svg")
  png_path <- paste0(filename_stem, ".png")

  ggplot2::ggsave(
    pdf_path, plot, width = width_mm, height = height_mm, units = "mm",
    device = grDevices::cairo_pdf, bg = "white"
  )
  svg_device <- if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite
  } else {
    grDevices::svg
  }
  ggplot2::ggsave(
    svg_path, plot, width = width_mm, height = height_mm, units = "mm",
    device = svg_device, bg = "white"
  )
  ggplot2::ggsave(
    png_path, plot, width = width_mm, height = height_mm, units = "mm",
    dpi = dpi, bg = "white"
  )
  invisible(c(pdf = pdf_path, svg = svg_path, png = png_path))
}
