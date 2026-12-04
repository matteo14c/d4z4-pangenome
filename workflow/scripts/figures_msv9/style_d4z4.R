# Paper-wide draft figure style (DRAFT, 2026-10-02 figure drafts)
#
# Sources the frozen Figure 1 helper (workflow/scripts/figure1_style.R) and adds
# the paper-wide semantic key of FIGURE_TEMPLATE.md section 5 and the type sizes
# of section 3. Every panel plot script sources this file; no panel script
# hard-codes a colour or a font size.
#
# Departures from the frozen Figure 1 spec are those listed in FIGURE_TEMPLATE.md
# section 0 (D1 lowercase letters, D2 7 pt floor, D3 _objects/, D4 draft tree).

local({
  here <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA)
  candidates <- c(
    "figure1_style.R",                                   # offline package copy, beside this file
    "workflow/scripts/figure1_style.R",
    if (!is.na(here)) file.path(dirname(here), "..", "figure1_style.R")
  )
  hit <- candidates[file.exists(candidates)][1]
  if (is.na(hit)) stop("figure1_style.R not found")
  source(hit, local = globalenv())
  assign("d4z4_style_source", normalizePath(hit), envir = globalenv())
})

suppressPackageStartupMessages({
  library(ggplot2)
})

# ---------------------------------------------------------------- paths
# Offline package copy: draft_root may be overridden before sourcing (used by fig5_msv9.R,
# whose two panel scripts read their own plot tables through it).
if (!exists("draft_root")) draft_root <- "figures/draft_2026-10-02"
draft_objects <- file.path(draft_root, "_objects")

# ---------------------------------------------------------------- type (pt)
# The floor lives in ONE variable. Raising it to 8 pt (FIGURE_TEMPLATE.md 1b)
# is a one-line change: every size below is max(floor, nominal).
text_floor_pt <- 7

.fl <- function(x) max(text_floor_pt, x)
d4z4_pt <- list(
  panel_letter = .fl(11.5),
  axis_title   = .fl(8),
  axis_text    = .fl(7),
  legend_title = .fl(7.5),
  legend_text  = .fl(7),
  annotation   = .fl(7),     # in-plot annotation, 7-7.5 pt
  annotation_l = .fl(7.5),
  mini_heading = .fl(8),     # template 3: 8 pt (frozen fig1 file: 8.5)
  strip_number = .fl(9.5)    # Figure 1a dataset strip numbers (below the 11.5 pt panel letter)
)
pt_per_mm <- fig1_pt_per_mm   # 72.27 / 25.4
# geom_text size argument is in mm; convert from printed pt.
pt2mm <- function(pt) pt / pt_per_mm
# line widths in ggplot linewidth units (mm)
d4z4_lw <- list(
  axis      = fig1_line_pt$axis / pt_per_mm,
  data      = fig1_line_pt$data / pt_per_mm,
  reference = fig1_line_pt$reference / pt_per_mm
)
d4z4_point <- fig1_line_pt$point
d4z4_font <- fig1_font_family

# ---------------------------------------------------------------- colours
# FIGURE_TEMPLATE.md section 5. One meaning per colour across the paper.
col_architecture <- c(
  juxtaposed  = "#B2182B",
  interleaved = "#3C5488",
  unclustered = "#A6A6A6"
)
col_l01_sublineage <- fig1_colours$l01_sublineage
col_population <- c(
  AFR = "#440154", AMR = "#3B528B", EAS = "#21908C",
  EUR = "#5DC863", SAS = "#FDE725"
)
col_allele_group <- c(
  "chr4 permissive"     = "#E64B35",
  "chr4 non-permissive" = "#F39B7F",
  "chr10"               = "#4DBBD5"
)
col_distal <- c(qA = "#00A087", qB = "#7E6148", none = "#BDBDBD")
col_tier <- c(
  COMPLETE      = "#1B7837",
  RECONSTRUCTED = "#A6DBA0",
  AMBIGUOUS     = "#F1A340",
  ZERO_ARRAYS   = "#BDBDBD"
)
col_pas_tier <- c(
  strong = "#08519C", alternative = "#6BAED6",
  weak = "#C6DBEF", none = "#E0E0E0"
)
col_clade <- c(
  Hominini = "#E64B35", Gorillini = "#4DBBD5", Ponginae = "#00A087",
  Hylobatidae = "#3C5488", Cercopithecidae = "#F39B7F",
  Platyrrhini = "#8491B4", Strepsirrhini = "#91D1C2", Dermoptera = "#7E6148"
)
col_accent <- c(dark = "#851565", light = "#F1E5EC", mid = "#B86B9A")
col_null <- "#BDBDBD"
col_reference <- "#7F7F7F"   # dashed reference lines (reference grey)
col_text <- fig1_colours$text
col_text_secondary <- "#595959"   # secondary labels (n, notes)
col_neutral <- "#8C8C8C"          # neutral data fill with no semantic class (not the null grey)
heatmap_option <- fig1_heatmap_option

# Figure 4 phylogenetic order (FIGURE_TEMPLATE.md section 5).
species_order <- c(
  "Homo sapiens", "Pan troglodytes", "Pan paniscus", "Gorilla gorilla",
  "Gorilla beringei", "Pongo abelii", "Pongo pygmaeus",
  "Symphalangus syndactylus", "Macaca mulatta", "Macaca fascicularis",
  "Macaca nemestrina", "Callithrix jacchus", "Microcebus murinus",
  "Lemur catta", "Cynocephalus volans"
)

species_clade <- c(
  "Homo sapiens" = "Hominini", "Pan troglodytes" = "Hominini", "Pan paniscus" = "Hominini",
  "Gorilla gorilla" = "Gorillini", "Gorilla beringei" = "Gorillini",
  "Pongo abelii" = "Ponginae", "Pongo pygmaeus" = "Ponginae",
  "Symphalangus syndactylus" = "Hylobatidae",
  "Macaca mulatta" = "Cercopithecidae", "Macaca fascicularis" = "Cercopithecidae",
  "Macaca nemestrina" = "Cercopithecidae", "Callithrix jacchus" = "Platyrrhini",
  "Microcebus murinus" = "Strepsirrhini", "Lemur catta" = "Strepsirrhini",
  "Cynocephalus volans" = "Dermoptera"
)

# ---------------------------------------------------------------- theme
theme_d4z4_draft <- function(grid_y = FALSE) {
  th <- theme_d4z4(base_size_pt = d4z4_pt$axis_text) +
    theme(
      axis.title   = element_text(size = d4z4_pt$axis_title),
      axis.text    = element_text(size = d4z4_pt$axis_text, colour = col_text),
      legend.title = element_text(size = d4z4_pt$legend_title),
      legend.text  = element_text(size = d4z4_pt$legend_text),
      strip.text   = element_text(size = d4z4_pt$mini_heading),
      strip.background = element_blank(),
      legend.key.size = grid::unit(3, "mm"),
      legend.background = element_blank(),
      plot.margin = margin(1.5, 2, 1.5, 1.5, unit = "mm")
    )
  if (grid_y) {
    th <- th + theme(panel.grid.major.y = element_line(
      colour = "#E6E6E6", linewidth = 0.25 / pt_per_mm))
  }
  th
}

# Thousands separator, no scientific notation.
lab_comma <- scales::label_comma(accuracy = 1)

# ---------------------------------------------------------------- export
# Wraps the frozen save_fig1_panel(); stem is relative to the draft tree,
# e.g. "figure2/panel_b/b_size_ecdf". Also saves the ggplot object for
# composites under _objects/ (FIGURE_TEMPLATE.md D3).
save_draft_panel <- function(plot, stem, width_mm, height_mm, object_id = NULL) {
  full <- file.path(draft_root, stem)
  out <- save_fig1_panel(plot, full, width_mm = width_mm, height_mm = height_mm)
  if (!is.null(object_id)) {
    dir.create(draft_objects, recursive = TRUE, showWarnings = FALSE)
    saveRDS(plot, file.path(draft_objects, paste0(object_id, ".rds")))
  }
  invisible(out)
}

read_plot_data <- function(path) {
  utils::read.delim(path, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE, na.strings = c("NA", ""))
}
