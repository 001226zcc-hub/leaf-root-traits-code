################################################################################
# Integrated R script for plant functional trait analyses
#
# Purpose:
#   This script integrates four analysis modules used in the manuscript:
#   1) Functional-group comparisons of leaf traits between grasses and forbs;
#   2) Principal component analysis (PCA) of growth- and defense-related traits;
#   3) Standardized major axis (SMA) analyses of pairwise trait relationships;
#   4) Phylogenetic tree construction, PVR eigenvector extraction, and variance
#      partitioning of trait variation among climate, soil, and phylogeny.
#
# Notes for reproducibility:
#   - Set all input file paths in Section 1 before running the script.
#   - The script assumes that the main trait data contain a column named
#     "FunctionalGroup" and trait columns named LA, SLA, LNC, LPC, LDMC, ADF, TPh, and Tan.
#   - Functional groups can be coded as Grass/Grasses and Forb/Forbs; they are
#     standardized internally as Grass and Forb.
#   - Continuous trait values used in group comparisons and SMA analyses are
#     log10-transformed after checking that all values are positive.
#   - PCA can be run either on raw standardized traits or on log10-transformed
#     standardized traits; see the option "log10_transform_pca" below.
#
# Author: Changchao Zhang
# Date: 2026-04-31
# R version 4.3.3 
################################################################################

rm(list = ls())

# ==============================================================================
# 1. User settings
# ==============================================================================

# ----------------------------- Input files -------------------------------------
# Main trait data. Required columns: species, FunctionalGroup, LA, SLA, LNC, LPC,
# LDMC, ADF, TPh, Tan. Climate and soil variables are required only for the PVR
# variance partitioning module.
trait_file <- "data/trait_data.csv"

# Species list used to construct the phylogeny. Required column: species.
species_file <- "data/species_list.csv"

# Optional Venn input file for summarizing selected predictors. Set to NULL if not used.
venn_file <- NULL

# ----------------------------- Output folders ---------------------------------
output_root <- "analysis_results"
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)

trait_compare_dir <- file.path(output_root, "01_trait_group_comparison")
pca_dir           <- file.path(output_root, "02_pca")
sma_dir           <- file.path(output_root, "03_sma")
pvr_dir           <- file.path(output_root, "04_phylogeny_pvr")

for (d in c(trait_compare_dir, pca_dir, sma_dir, pvr_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ----------------------------- Variable settings ------------------------------
group_col <- "FunctionalGroup"
species_col <- "species"

growth_traits <- c("LA", "SLA", "LNC", "LPC")
physical_defense_traits <- c("LDMC", "ADF")
chemical_defense_traits <- c("TPh", "Tan")
defense_traits <- c(physical_defense_traits, chemical_defense_traits)
trait_cols <- c(growth_traits, defense_traits)

# Predictor groups used in variance partitioning.
climate_factors <- c("MAT", "MAP")
soil_factors <- c("pH", "TN", "TP", "Clay", "Silt", "Sand")

# PCA setting. Set TRUE if the PCA reported in the manuscript uses log10 traits.
# Set FALSE to run PCA on raw traits after centering and scaling.
log10_transform_pca <- FALSE

# PVR settings.
pvr_alpha <- 0.05
max_pvr_axes <- 10
p_adjust_method <- "none"

# ==============================================================================
# 2. Packages
# ==============================================================================

required_packages <- c(
  "tidyverse", "readr", "dplyr", "tidyr", "tibble", "ggplot2", "gghalves",
  "ggpubr", "car", "patchwork", "factoextra", "ggrepel", "showtext",
  "smatr", "GGally", "ggh4x", "ape", "plantlist", "V.PhyloMaker", "PVR",
  "glmm.hp", "VennDiagram", "grid"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "The following packages are required but not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

invisible(lapply(required_packages, library, character.only = TRUE))
showtext::showtext_auto()

# ==============================================================================
# 3. Helper functions
# ==============================================================================

# Check whether required columns are present in a data frame.
check_required_columns <- function(data, required_cols, data_name = "data") {
  missing_cols <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0) {
    stop(
      data_name, " is missing required columns: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
}

# Standardize functional-group names for consistent plotting and analysis.
standardize_functional_group <- function(x) {
  x <- trimws(as.character(x))
  dplyr::case_when(
    x %in% c("Grass", "Grasses", "grass", "grasses") ~ "Grass",
    x %in% c("Forb", "Forbs", "forb", "forbs") ~ "Forb",
    TRUE ~ x
  )
}

# Standardize species names for matching with phylogenetic tree tip labels.
standardize_species_name <- function(x) {
  x <- trimws(as.character(x))
  gsub("\\s+", "_", x)
}

# Restore spaces in species names when needed for taxonomic name resolution.
restore_species_space <- function(x) {
  trimws(gsub("_", " ", as.character(x)))
}

# Log10-transform a vector after checking positive values.
log10_positive <- function(x, trait_name = "trait") {
  if (any(x <= 0, na.rm = TRUE)) {
    stop("Trait '", trait_name, "' contains zero or negative values; log10 transformation cannot be applied.", call. = FALSE)
  }
  log10(x)
}

# Format P values for tables and figure labels.
format_p <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "P = NA",
    p < 0.001 ~ "P < 0.001",
    TRUE ~ paste0("P = ", sprintf("%.3f", p))
  )
}

# Extract a numeric value from the summary text returned by smatr::sma().
extract_num_from_line <- function(line_vec) {
  if (length(line_vec) == 0) return(NA_real_)
  line <- line_vec[1]
  m <- regmatches(line, regexpr("[0-9]+\\.?[0-9]*([eE][-+]?[0-9]+)?", line))
  if (length(m) == 0 || is.na(m)) return(NA_real_)
  suppressWarnings(as.numeric(m))
}

# Extract SMA intercept, slope, P value, and R2 for one trait pair.
extract_sma_stats <- function(d, x, y) {
  d <- d[complete.cases(d[, c(x, y)]), , drop = FALSE]
  if (nrow(d) < 3) {
    return(data.frame(intercept = NA_real_, slope = NA_real_, p = NA_real_, r2 = NA_real_))
  }

  fit <- smatr::sma(as.formula(sprintf("%s ~ %s", y, x)), data = d)
  cf <- coef(fit)
  sm_txt <- capture.output(summary(fit))

  r2_line <- sm_txt[grepl("R-squared", sm_txt)]
  p_line  <- sm_txt[grepl("P-value", sm_txt)]

  data.frame(
    intercept = unname(cf["elevation"]),
    slope = unname(cf["slope"]),
    p = extract_num_from_line(p_line),
    r2 = extract_num_from_line(r2_line)
  )
}

# Extract SMA statistics and axis limits for a panel plot.
extract_sma_panel_stats <- function(d, x, y) {
  d <- d[complete.cases(d[, c(x, y)]), , drop = FALSE]
  if (nrow(d) < 3) {
    return(data.frame(
      intercept = NA_real_, slope = NA_real_, p = NA_real_, r2 = NA_real_,
      xmin = NA_real_, xmax = NA_real_, ymin = NA_real_, ymax = NA_real_, n = 0L
    ))
  }

  st <- extract_sma_stats(d, x, y)
  data.frame(
    intercept = st$intercept,
    slope = st$slope,
    p = st$p,
    r2 = st$r2,
    xmin = min(d[[x]], na.rm = TRUE),
    xmax = max(d[[x]], na.rm = TRUE),
    ymin = min(d[[y]], na.rm = TRUE),
    ymax = max(d[[y]], na.rm = TRUE),
    n = nrow(d)
  )
}

# Test whether SMA slopes differ between Grass and Forb for one trait pair.
extract_sma_slope_test <- function(d, x, y, group_var) {
  d <- d[complete.cases(d[, c(x, y, group_var)]), , drop = FALSE]
  if (nrow(d) < 6 || length(unique(d[[group_var]])) < 2) {
    return(data.frame(slope_test_p = NA_real_, slope_differs = NA))
  }

  fit <- smatr::sma(as.formula(sprintf("%s ~ %s * %s", y, x, group_var)), data = d)
  sm_txt <- capture.output(summary(fit))

  test_idx <- grep(
    "common slope|common slopes|slope heterogeneity|test for slope|test of slope",
    sm_txt,
    ignore.case = TRUE
  )

  p_line <- character(0)
  if (length(test_idx) > 0) {
    idx1 <- test_idx[1]
    nearby_lines <- sm_txt[idx1:min(length(sm_txt), idx1 + 5)]
    p_line <- nearby_lines[grepl("P-value|P =", nearby_lines, ignore.case = TRUE)]
  }
  if (length(p_line) == 0) {
    p_line <- sm_txt[grepl("P-value|P =", sm_txt, ignore.case = TRUE)]
  }

  slope_p <- extract_num_from_line(p_line)
  data.frame(
    slope_test_p = slope_p,
    slope_differs = ifelse(is.na(slope_p), NA, slope_p < 0.05)
  )
}

# Extract taxonomy information for V.PhyloMaker from species names.
extract_taxonomy_for_phylomaker <- function(species_names) {
  tpl_raw <- as.data.frame(plantlist::TPL(species_names), stringsAsFactors = FALSE)
  original_names <- colnames(tpl_raw)
  lower_names <- tolower(original_names)

  pick_column <- function(candidates) {
    hit <- which(lower_names %in% candidates)
    if (length(hit) == 0) return(NA_character_)
    original_names[hit[1]]
  }

  family_col  <- pick_column(c("family", "accepted_family"))
  genus_col   <- pick_column(c("genus", "accepted_genus"))
  species_col <- pick_column(c("species", "accepted_species", "plant.name", "plant_name"))

  if (is.na(species_col)) {
    tpl_raw$species <- species_names
    species_col <- "species"
  }

  if (is.na(genus_col)) {
    tpl_raw$genus <- sub("\\s+.*$", "", restore_species_space(tpl_raw[[species_col]]))
    genus_col <- "genus"
  }

  if (is.na(family_col)) {
    stop(
      "Family information was not found in the TPL() output. Please provide taxonomy with species, genus, and family.",
      call. = FALSE
    )
  }

  tibble::tibble(
    species = restore_species_space(tpl_raw[[species_col]]),
    genus = tpl_raw[[genus_col]],
    family = tpl_raw[[family_col]]
  ) |>
    dplyr::filter(!is.na(species), !is.na(genus), !is.na(family)) |>
    dplyr::distinct(species, .keep_all = TRUE)
}

# Select PVR eigenvectors associated with a trait.
select_pvr_axes <- function(response, eigenvectors, alpha = 0.05, max_axes = 10, p_adjust = "none") {
  p_values <- vapply(seq_len(ncol(eigenvectors)), function(i) {
    fit <- try(stats::lm(response ~ eigenvectors[[i]]), silent = TRUE)
    if (inherits(fit, "try-error")) return(NA_real_)
    coef_table <- summary(fit)$coefficients
    if (nrow(coef_table) < 2) return(NA_real_)
    coef_table[2, 4]
  }, numeric(1))

  names(p_values) <- colnames(eigenvectors)
  adjusted_p <- if (identical(p_adjust, "none")) p_values else stats::p.adjust(p_values, method = p_adjust)
  selected <- names(adjusted_p)[!is.na(adjusted_p) & adjusted_p < alpha]
  selected <- head(selected, max_axes)

  list(selected_axes = selected, p_values = p_values, adjusted_p_values = adjusted_p)
}

# Save a base R plot to PDF.
save_base_plot <- function(filename, plotting_expression, width = 8, height = 6, pointsize = 12) {
  grDevices::pdf(file = filename, width = width, height = height, pointsize = pointsize, onefile = TRUE)
  tryCatch(
    force(plotting_expression),
    error = function(e) message("Plotting failed for ", filename, ": ", conditionMessage(e)),
    finally = grDevices::dev.off()
  )
}

# ==============================================================================
# 4. Read and prepare the main trait data
# ==============================================================================

trait_data_raw <- readr::read_csv(trait_file, show_col_types = FALSE)
check_required_columns(trait_data_raw, c(species_col, group_col, trait_cols), "trait_file")

trait_data <- trait_data_raw |>
  dplyr::mutate(
    FunctionalGroup_clean = standardize_functional_group(.data[[group_col]]),
    species_clean = standardize_species_name(.data[[species_col]])
  ) |>
  dplyr::filter(.data$FunctionalGroup_clean %in% c("Grass", "Forb")) |>
  dplyr::mutate(FunctionalGroup_clean = factor(.data$FunctionalGroup_clean, levels = c("Grass", "Forb")))

# Convert trait columns to numeric and check that all analysis traits are available.
trait_data[trait_cols] <- lapply(trait_data[trait_cols], function(x) as.numeric(as.character(x)))

# ==============================================================================
# 5. Analysis 1: Functional-group comparisons of individual traits
# ==============================================================================

# This section compares each trait between grasses and forbs. Traits are log10-
# transformed. Assumptions are checked using Shapiro-Wilk tests on residuals and
# Levene's tests for homogeneity of variance. LNC is tested with a t-test, whereas
# other traits are tested with Mann-Whitney U tests, matching the original workflow.

trait_info <- tibble::tribble(
  ~trait, ~plot_label, ~panel_label, ~test_method,
  "LA",   expression(log[10]*"-LA (cm"^2*")"),        "(a)", "wilcox",
  "SLA",  expression(log[10]*"-SLA (cm"^2*"/g)"),     "(b)", "wilcox",
  "LNC",  expression(log[10]*"-LNC (mg/g)"),          "(c)", "t.test",
  "LPC",  expression(log[10]*"-LPC (mg/g)"),          "(d)", "wilcox",
  "LDMC", expression(log[10]*"-LDMC (mg/g)"),         "(e)", "wilcox",
  "ADF",  expression(log[10]*"-ADF (%)"),             "(f)", "wilcox",
  "TPh",  expression(log[10]*"-TPh (mg/g-DW)"),       "(g)", "wilcox",
  "Tan",  expression(log[10]*"-Tan (mg/g-DW)"),       "(h)", "wilcox"
)

plot_data <- trait_data |>
  dplyr::select(Group = FunctionalGroup_clean, dplyr::all_of(trait_cols)) |>
  tidyr::pivot_longer(cols = dplyr::all_of(trait_cols), names_to = "Trait", values_to = "Value_raw") |>
  dplyr::filter(!is.na(Value_raw), Value_raw > 0) |>
  dplyr::mutate(Value_log10 = log10(Value_raw)) |>
  dplyr::left_join(trait_info |> dplyr::select(trait, panel_label, test_method), by = c("Trait" = "trait"))

assumption_results <- plot_data |>
  dplyr::group_by(Trait) |>
  dplyr::group_modify(~ {
    dat <- .x
    lm_fit <- lm(Value_log10 ~ Group, data = dat)
    shapiro_p <- tryCatch(shapiro.test(residuals(lm_fit))$p.value, error = function(e) NA_real_)
    levene_p <- tryCatch(car::leveneTest(Value_log10 ~ Group, data = dat)[1, "Pr(>F)"], error = function(e) NA_real_)
    tibble::tibble(shapiro_p = shapiro_p, levene_p = levene_p)
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(normal_residuals = shapiro_p > 0.05, homogeneous_variance = levene_p > 0.05)

readr::write_csv(assumption_results, file.path(trait_compare_dir, "trait_assumption_tests.csv"))

# -----------------------------
# Statistical comparisons between functional groups
# -----------------------------
# For each trait, this section compares trait values between grasses and forbs.
# LNC is tested using Student's t-test on log10-transformed data.
# Other traits are tested using the Mann-Whitney U test on log10-transformed data.
# P values are converted to significance labels for plotting.

stat_results <- plot_data |>
  dplyr::group_by(Trait) |>
  dplyr::group_modify(~ {
    
    dat <- .x |>
      dplyr::filter(!is.na(Value_log10), !is.na(Group))
    
    method <- unique(as.character(dat$test_method))
    method <- method[!is.na(method)]
    
    if (length(method) != 1) {
      stop("Trait ", unique(dat$Trait), " has zero or multiple test methods.")
    }
    
    if (dplyr::n_distinct(dat$Group) < 2) {
      return(
        tibble::tibble(
          test = NA_character_,
          statistic = NA_real_,
          p_value = NA_real_
        )
      )
    }
    
    if (method == "t.test") {
      
      test_obj <- stats::t.test(Value_log10 ~ Group, data = dat)
      
      test_name <- "Student's t-test on log10-transformed data"
      statistic_value <- unname(test_obj[["statistic"]])
      p_value <- test_obj[["p.value"]]
      
    } else if (method == "wilcox") {
      
      test_obj <- stats::wilcox.test(
        Value_log10 ~ Group,
        data = dat,
        exact = FALSE
      )
      
      test_name <- "Mann-Whitney U test on log10-transformed data"
      statistic_value <- unname(test_obj[["statistic"]])
      p_value <- test_obj[["p.value"]]
      
    } else {
      stop("Unknown test method for trait ", unique(dat$Trait), ": ", method)
    }
    
    tibble::tibble(
      test = test_name,
      statistic = statistic_value,
      p_value = p_value
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    p_label = dplyr::case_when(
      is.na(p_value)  ~ "NA",
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  )

readr::write_csv(
  stat_results,
  file.path(trait_compare_dir, "trait_comparison_tests.csv")
)

bracket_data <- plot_data |>
  dplyr::group_by(Trait) |>
  dplyr::summarise(y.position = max(Value_log10, na.rm = TRUE) + 0.08 * diff(range(Value_log10, na.rm = TRUE)), .groups = "drop") |>
  dplyr::left_join(stat_results, by = "Trait") |>
  dplyr::mutate(group1 = "Grass", group2 = "Forb")

make_trait_plot <- function(trait_name) {
  dat <- plot_data |>
    dplyr::filter(Trait == trait_name) |>
    dplyr::mutate(Group = factor(Group, levels = c("Grass", "Forb")))
  stat_dat <- bracket_data |> dplyr::filter(Trait == trait_name)
  y_lab <- trait_info |>
    dplyr::filter(trait == trait_name) |>
    dplyr::pull(plot_label)
  
  y_lab <- y_lab[[1]]
  
  panel_lab <- trait_info |>
    dplyr::filter(trait == trait_name) |>
    dplyr::pull(panel_label)
  
  panel_lab <- panel_lab[[1]]

  ggplot(dat, aes(x = Group, y = Value_log10)) +
    gghalves::geom_half_violin(aes(fill = Group, color = Group), side = "r", trim = FALSE, alpha = 0.35, linewidth = 0.5, width = 0.75) +
    geom_jitter(aes(color = Group), width = 0.08, height = 0, alpha = 0.55, size = 0.7, show.legend = FALSE) +
    geom_boxplot(aes(fill = Group, color = Group), width = 0.32, alpha = 0.45, outlier.shape = NA, linewidth = 0.45) +
    stat_summary(fun = mean, geom = "point", shape = 15, size = 1.7, color = "grey35", show.legend = FALSE) +
    ggpubr::stat_pvalue_manual(stat_dat, label = "p_label", xmin = "group1", xmax = "group2", y.position = "y.position", tip.length = 0.01, bracket.size = 0.35, size = 4, inherit.aes = FALSE) +
    annotate("text", x = 0.62, y = Inf, label = panel_lab, hjust = 0, vjust = 1.3, size = 4.2) +
    scale_fill_manual(values = c("Grass" = "#4C9AC9", "Forb" = "#F2A340")) +
    scale_color_manual(values = c("Grass" = "#4C9AC9", "Forb" = "#F2A340")) +
    labs(x = NULL, y = y_lab) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "none",
      axis.text = element_text(color = "black"),
      axis.title.y = element_text(color = "black", size = 11),
      axis.line = element_line(linewidth = 0.45, color = "black"),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.45),
      plot.margin = margin(5, 5, 5, 5)
    )
}

p_trait <- (make_trait_plot("LA") | make_trait_plot("LDMC")) /
  (make_trait_plot("SLA") | make_trait_plot("ADF")) /
  (make_trait_plot("LNC") | make_trait_plot("TPh")) /
  (make_trait_plot("LPC") | make_trait_plot("Tan"))

ggsave(file.path(trait_compare_dir, "Figure_trait_group_comparison.pdf"), p_trait, width = 7.2, height = 10, units = "in", device = cairo_pdf)
ggsave(file.path(trait_compare_dir, "Figure_trait_group_comparison.tiff"), p_trait, width = 7.2, height = 10, units = "in", dpi = 600, compression = "lzw")

# ==============================================================================
# 6. Analysis 2: PCA of plant functional traits
# ==============================================================================

# This section runs a PCA to summarize multivariate trait syndromes. Traits are
# centered and scaled. If log10_transform_pca is TRUE, traits are log10-transformed
# before standardization.

pca_data <- trait_data |>
  dplyr::select(Group = FunctionalGroup_clean, dplyr::all_of(trait_cols)) |>
  tidyr::drop_na()

if (log10_transform_pca) {
  for (tr in trait_cols) pca_data[[tr]] <- log10_positive(pca_data[[tr]], tr)
}

pca_result <- prcomp(pca_data[, trait_cols], center = TRUE, scale. = TRUE)
capture.output(summary(pca_result), file = file.path(pca_dir, "PCA_summary.txt"))

pca_importance <- summary(pca_result)$importance
pc1_lab <- paste0("PC1 (", round(pca_importance[2, 1] * 100, 1), "%)")
pc2_lab <- paste0("PC2 (", round(pca_importance[2, 2] * 100, 1), "%)")

ind_coord <- data.frame(pca_result$x[, 1:2], Group = pca_data$Group)
colnames(ind_coord)[1:2] <- c("PC1", "PC2")

var_coord <- data.frame(pca_result$rotation[, 1:2])
colnames(var_coord) <- c("PC1", "PC2")
var_coord$Trait <- rownames(var_coord)

range_ind <- apply(ind_coord[, c("PC1", "PC2")], 2, range)
range_var <- apply(var_coord[, c("PC1", "PC2")], 2, range)
arrow_scale <- min(diff(range_ind[, "PC1"]) / diff(range_var[, "PC1"]), diff(range_ind[, "PC2"]) / diff(range_var[, "PC2"])) * 0.7
var_coord$PC1_arrow <- var_coord$PC1 * arrow_scale
var_coord$PC2_arrow <- var_coord$PC2 * arrow_scale

x_lim <- max(abs(ind_coord$PC1), na.rm = TRUE) * 1.1
y_lim <- max(abs(ind_coord$PC2), na.rm = TRUE) * 1.1

pca_biplot <- ggplot(ind_coord, aes(x = PC1, y = PC2)) +
  stat_ellipse(aes(fill = Group, colour = Group), geom = "polygon", type = "norm", level = 0.95, alpha = 0.18, linewidth = 0.7) +
  geom_point(aes(color = Group), size = 2.6, alpha = 0.5) +
  geom_segment(data = var_coord, aes(x = 0, y = 0, xend = PC1_arrow, yend = PC2_arrow), inherit.aes = FALSE, arrow = arrow(length = unit(0.25, "cm"), type = "open"), linewidth = 0.6, colour = "black") +
  ggrepel::geom_text_repel(data = var_coord, aes(x = PC1_arrow, y = PC2_arrow, label = Trait), inherit.aes = FALSE, size = 4.8, min.segment.length = 0, box.padding = 0.3, point.padding = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  scale_color_manual(values = c("Grass" = "#3E6F97", "Forb" = "#E69F00"), drop = FALSE) +
  scale_fill_manual(values = c("Grass" = "#3E6F97", "Forb" = "#E69F00"), drop = FALSE) +
  labs(x = pc1_lab, y = pc2_lab, color = "Functional group", fill = "Functional group") +
  coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim)) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(size = 12, colour = "black"),
    axis.text = element_text(size = 12, colour = "black"),
    legend.title = element_blank(),
    legend.text = element_text(size = 12),
    legend.position = c(0.90, 0.10),
    legend.background = element_rect(fill = scales::alpha("white", 0.8), colour = NA),
    axis.line = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

ggsave(file.path(pca_dir, "PCA_biplot.pdf"), pca_biplot, width = 6, height = 5, device = cairo_pdf)
ggsave(file.path(pca_dir, "PCA_biplot.png"), pca_biplot, width = 6, height = 5, dpi = 600)

contribution <- as.data.frame(pca_result$rotation[, 1:2]^2)
contribution$PC1_contribution <- contribution$PC1 / sum(contribution$PC1) * 100
contribution$PC2_contribution <- contribution$PC2 / sum(contribution$PC2) * 100
contribution$Trait <- rownames(contribution)
contribution <- contribution[order(-contribution$PC1_contribution), c("Trait", "PC1_contribution", "PC2_contribution")]
readr::write_csv(contribution, file.path(pca_dir, "PCA_trait_contribution.csv"))

scree_plot <- factoextra::fviz_eig(pca_result, addlabels = TRUE, barfill = "grey70", barcolor = "grey30") + theme_classic(base_size = 12)
ggsave(file.path(pca_dir, "PCA_scree_plot.pdf"), scree_plot, width = 6, height = 5, device = cairo_pdf)

# ==============================================================================
# 7. Analysis 3: SMA analyses of pairwise trait relationships
# ==============================================================================

# This section quantifies pairwise trait relationships using standardized major
# axis regression. It produces (i) group-specific SMA slopes, intercepts, R2, and
# P values for all growth-by-defense trait pairs, and (ii) slope comparison tests
# between grasses and forbs. Slope comparison is mainly interpreted for trait pairs
# significant in both groups and with the same direction.

sma_data <- trait_data |>
  dplyr::select(Group = FunctionalGroup_clean, dplyr::all_of(trait_cols)) |>
  tidyr::drop_na()

for (tr in trait_cols) sma_data[[tr]] <- log10_positive(sma_data[[tr]], tr)

sma_data$rowid <- seq_len(nrow(sma_data))

dx <- sma_data |>
  dplyr::select(rowid, Group, dplyr::all_of(growth_traits)) |>
  tidyr::pivot_longer(cols = dplyr::all_of(growth_traits), names_to = "x_trait", values_to = "x")

dy <- sma_data |>
  dplyr::select(rowid, Group, dplyr::all_of(defense_traits)) |>
  tidyr::pivot_longer(cols = dplyr::all_of(defense_traits), names_to = "y_trait", values_to = "y")

# Each observation is expanded to all growth-by-defense trait pairs.
sma_long <- dx |>
  dplyr::inner_join(dy, by = c("rowid", "Group"), relationship = "many-to-many") |>
  dplyr::mutate(
    x_trait = factor(x_trait, levels = growth_traits),
    y_trait = factor(y_trait, levels = defense_traits)
  )

sma_stats <- sma_long |>
  dplyr::group_by(x_trait, y_trait, Group) |>
  dplyr::group_modify(~ extract_sma_panel_stats(.x, "x", "y")) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    equation = ifelse(is.na(slope) | is.na(intercept), NA_character_, paste0("y = ", sprintf("%.2f", slope), "x ", ifelse(intercept >= 0, "+ ", "- "), sprintf("%.2f", abs(intercept)))),
    stat_text = ifelse(is.na(equation), paste0(Group, ": NA"), paste0(Group, ": ", equation, ", R2 = ", ifelse(is.na(r2), "NA", sprintf("%.2f", r2)), ", ", format_p(p)))
  )

readr::write_csv(sma_stats, file.path(sma_dir, "Table_S1_SMA_statistics.csv"))

slope_tests <- sma_long |>
  dplyr::group_by(x_trait, y_trait) |>
  dplyr::group_modify(~ extract_sma_slope_test(.x, "x", "y", "Group")) |>
  dplyr::ungroup()

readr::write_csv(slope_tests, file.path(sma_dir, "Table_S2_SMA_slope_tests_between_groups.csv"))

sma_stats_with_tests <- sma_stats |>
  dplyr::left_join(slope_tests, by = c("x_trait", "y_trait"))

shared_sig_same_dir <- sma_stats_with_tests |>
  dplyr::select(x_trait, y_trait, Group, slope, p, slope_test_p, slope_differs) |>
  tidyr::pivot_wider(names_from = Group, values_from = c(slope, p)) |>
  dplyr::filter(
    !is.na(p_Grass), !is.na(p_Forb),
    p_Grass < 0.05,
    p_Forb < 0.05,
    sign(slope_Grass) == sign(slope_Forb)
  )

readr::write_csv(shared_sig_same_dir, file.path(sma_dir, "Table_S3_shared_significant_same_direction_with_slope_tests.csv"))

# Add a compact table column for supplementary tables: T = slopes differ,
# F = slopes do not differ, NA = comparison is not applicable or not interpretable.
sma_table_for_submission <- sma_stats_with_tests |>
  dplyr::mutate(
    slope_test_label = dplyr::case_when(
      is.na(slope_differs) ~ "NA",
      slope_differs ~ "T",
      TRUE ~ "F"
    )
  ) |>
  dplyr::select(x_trait, y_trait, FG = Group, Intercept = intercept, Slope = slope, P_value = p, R2 = r2, `SMA slope differs between FGs` = slope_test_label)

readr::write_csv(sma_table_for_submission, file.path(sma_dir, "Table_S4_SMA_table_for_submission.csv"))

# Plot growth-by-defense SMA relationships.
line_df <- sma_stats |>
  dplyr::mutate(linetype = ifelse(!is.na(p) & p < 0.05, "solid", "dashed"))

stats_text <- sma_stats |>
  dplyr::select(x_trait, y_trait, Group, stat_text, xmin, xmax, ymin, ymax) |>
  tidyr::pivot_wider(names_from = Group, values_from = stat_text) |>
  dplyr::mutate(x = xmin - 0.04 * (xmax - xmin), y = ymin - 0.30 * (ymax - ymin))

x_labs <- c(LA = "log10(LA)", SLA = "log10(SLA)", LNC = "log10(LNC)", LPC = "log10(LPC)")
y_labs <- c(LDMC = "log10(LDMC)", ADF = "log10(ADF)", TPh = "log10(TPh)", Tan = "log10(Tan)")

p_sma <- ggplot(sma_long, aes(x = x, y = y, color = Group)) +
  geom_point(alpha = 0.30, size = 1.5) +
  geom_abline(data = line_df, aes(intercept = intercept, slope = slope, color = Group, linetype = linetype), linewidth = 1.0, show.legend = FALSE) +
  scale_linetype_identity() +
  geom_text(data = stats_text, aes(x = x, y = y, label = Grass), size = 3.5, hjust = 0, vjust = 1, color = "#3E6F97", inherit.aes = FALSE) +
  geom_text(data = stats_text, aes(x = x, y = y - 0.08 * (ymax - ymin), label = Forb), size = 3.5, hjust = 0, vjust = 1, color = "#E69F00", inherit.aes = FALSE) +
  facet_grid(y_trait ~ x_trait, scales = "free", switch = "both", labeller = labeller(x_trait = x_labs, y_trait = y_labs)) +
  coord_cartesian(clip = "off") +
  scale_color_manual(values = c("Grass" = "#3E6F97", "Forb" = "#E69F00"), name = "Functional group") +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "none",
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 12, color = "black"),
    strip.placement = "outside",
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 10, color = "black"),
    panel.spacing.y = unit(2.2, "lines"),
    plot.margin = margin(10, 10, 35, 10)
  ) +
  labs(x = NULL, y = NULL)

ggsave(file.path(sma_dir, "Figure_SMA_growth_defense_relationships.pdf"), p_sma, width = 10, height = 9, device = cairo_pdf)

# ==============================================================================
# 8. Analysis 4: Phylogeny, PVR, and variance partitioning
# ==============================================================================

# This section constructs a species-level phylogeny using V.PhyloMaker, extracts
# phylogenetic eigenvectors using PVR, and partitions trait variation into climate,
# soil, and phylogenetic components using hierarchical partitioning.

if (file.exists(species_file)) {
  species_table <- readr::read_csv(species_file, show_col_types = FALSE)
  check_required_columns(species_table, "species", "species_file")

  pvr_required_cols <- c(species_col, trait_cols, climate_factors, soil_factors)
  check_required_columns(trait_data_raw, pvr_required_cols, "trait_file for PVR analysis")

  species_names <- species_table$species |>
    unique() |>
    stats::na.omit() |>
    as.character()

  pvr_trait_data <- trait_data_raw |>
    dplyr::mutate(tip.label = standardize_species_name(.data[[species_col]])) |>
    dplyr::distinct(.data$tip.label, .keep_all = TRUE) |>
    tidyr::drop_na(dplyr::all_of(c("tip.label", trait_cols, climate_factors, soil_factors)))

  taxonomy <- extract_taxonomy_for_phylomaker(species_names)
  readr::write_csv(taxonomy, file.path(pvr_dir, "taxonomy_for_phylomaker.csv"))

  phylo_result <- V.PhyloMaker::phylo.maker(taxonomy, scenarios = "S3")
  phylo <- phylo_result$scenario.3
  phylo$tip.label <- standardize_species_name(phylo$tip.label)

  ape::write.tree(phylo, file.path(pvr_dir, "phylogeny_scenario_S3.tre"))
  save_base_plot(file.path(pvr_dir, "phylogeny_scenario_S3.pdf"), plot(phylo, cex = 0.6, main = "Phylogenetic tree generated by V.PhyloMaker"))

  common_species <- intersect(phylo$tip.label, pvr_trait_data$tip.label)
  if (length(common_species) < 3) stop("Fewer than three species are shared by the phylogeny and trait data.", call. = FALSE)

  if (length(setdiff(phylo$tip.label, common_species)) > 0) {
    phylo <- ape::drop.tip(phylo, setdiff(phylo$tip.label, common_species))
  }

  pvr_trait_data <- pvr_trait_data |>
    dplyr::filter(.data$tip.label %in% common_species) |>
    dplyr::slice(match(phylo$tip.label, .data$tip.label))

  stopifnot(identical(phylo$tip.label, pvr_trait_data$tip.label))

  pvr_decomp <- PVR::PVRdecomp(phylo, scale = FALSE)
  pvr_vectors <- as.data.frame(pvr_decomp@Eigen$vectors)
  colnames(pvr_vectors) <- paste0("PVR", seq_len(ncol(pvr_vectors)))

  model_summary <- list()

  for (trait_name in trait_cols) {
    message("Processing PVR variance partitioning for trait: ", trait_name)
    current_trait <- pvr_trait_data[[trait_name]]

    pvr_selection <- select_pvr_axes(
      response = current_trait,
      eigenvectors = pvr_vectors,
      alpha = pvr_alpha,
      max_axes = max_pvr_axes,
      p_adjust = p_adjust_method
    )

    selected_axes <- pvr_selection$selected_axes

    if (length(selected_axes) == 0) {
      warning("No significant PVR axes were selected for trait: ", trait_name)
      model_summary[[trait_name]] <- list(trait = trait_name, selected_pvr_axes = character(0), model = NULL, hp = NULL, commonality = NULL, pvr_selection = pvr_selection)
      next
    }

    model_data <- data.frame(
      trait = current_trait,
      pvr_trait_data[, c(climate_factors, soil_factors), drop = FALSE],
      pvr_vectors[, selected_axes, drop = FALSE],
      check.names = FALSE
    ) |>
      stats::na.omit()

    fitted_model <- stats::lm(trait ~ ., data = model_data)
    predictor_groups <- list(climate = climate_factors, soil = soil_factors, phylogeny = selected_axes)

    hp_result <- glmm.hp::glmm.hp(fitted_model, predictor_groups)
    commonality_result <- glmm.hp::glmm.hp(fitted_model, predictor_groups, commonality = TRUE)

    model_summary[[trait_name]] <- list(
      trait = trait_name,
      selected_pvr_axes = selected_axes,
      model = fitted_model,
      hp = hp_result,
      commonality = commonality_result,
      pvr_selection = pvr_selection
    )

    trait_output_prefix <- file.path(pvr_dir, paste0("trait_", trait_name))
    saveRDS(model_summary[[trait_name]], paste0(trait_output_prefix, "_model_results.rds"))
    capture.output(summary(fitted_model), file = paste0(trait_output_prefix, "_lm_summary.txt"))
    capture.output(hp_result, file = paste0(trait_output_prefix, "_hierarchical_partitioning.txt"))
    capture.output(commonality_result, file = paste0(trait_output_prefix, "_commonality_analysis.txt"))

    save_base_plot(paste0(trait_output_prefix, "_variance_decomposition.pdf"), plot(hp_result, main = paste0("Variance decomposition for ", trait_name), cex.main = 1.2, cex.lab = 1.1, legend.pos = "topright"))
    save_base_plot(paste0(trait_output_prefix, "_commonality_analysis.pdf"), plot(commonality_result, main = paste0("Commonality analysis for ", trait_name), cex.main = 1.2, cex.lab = 1.1))
  }

  saveRDS(model_summary, file.path(pvr_dir, "all_trait_model_results.rds"))

  selected_axis_table <- dplyr::bind_rows(lapply(names(model_summary), function(trait_name) {
    tibble::tibble(trait = trait_name, selected_pvr_axes = paste(model_summary[[trait_name]]$selected_pvr_axes, collapse = ";"))
  }))
  readr::write_csv(selected_axis_table, file.path(pvr_dir, "selected_pvr_axes_by_trait.csv"))

  if (!is.null(venn_file) && file.exists(venn_file)) {
    venn_data <- readr::read_tsv(venn_file, show_col_types = FALSE, col_names = TRUE, progress = FALSE)
    venn_list <- as.list(venn_data)
    venn_list <- lapply(venn_list, function(x) {
      x <- as.character(x)
      x <- x[!is.na(x)]
      x <- trimws(x)
      x[nzchar(x)]
    })

    VennDiagram::venn.diagram(
      x = venn_list,
      filename = file.path(pvr_dir, "venn_diagram.png"),
      imagetype = "png",
      fill = c("#E64B3599", "#F39B7F99", "#0099B499")[seq_along(venn_list)],
      alpha = 0.8,
      color = "black",
      lwd = 3,
      lty = 1,
      cat.cex = 1.5,
      cat.fontfamily = "Arial",
      cat.dist = rep(0.08, length(venn_list)),
      cex = 1.2,
      fontfamily = "Arial",
      main = "Venn diagram",
      main.cex = 2,
      margin = 0.1
    )
  }
} else {
  warning("species_file was not found. Phylogeny and PVR variance partitioning were skipped.")
}

# ==============================================================================
# 9. Reproducibility record
# ==============================================================================

capture.output(sessionInfo(), file = file.path(output_root, "session_info_all_analyses.txt"))
message("All available analyses completed. Results were saved in: ", normalizePath(output_root))
