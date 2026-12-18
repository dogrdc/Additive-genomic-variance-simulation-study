# Usage: Rscript Plot_Figures_Manuscript.R Results_100reps Figures

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1L) args[1L] else "Results"
figure_dir <- if (length(args) >= 2L) args[2L] else "Figures"

if (!dir.exists(results_dir)) {
  stop("Results directory does not exist: ", results_dir)
}

# Find available CSVs in the results directory and in published Rep_<ID> folders.
# Hidden staging directories are skipped.
file_pattern <- "^VCResults_Rep_([0-9]+)[.]csv$"
flat_files <- list.files(results_dir, pattern = file_pattern, full.names = TRUE)
rep_dirs <- list.dirs(results_dir, full.names = TRUE, recursive = FALSE)
rep_dirs <- rep_dirs[grepl("^Rep_[0-9]+$", basename(rep_dirs))]
nested_files <- file.path(rep_dirs, paste0("VCResults_", basename(rep_dirs), ".csv"))
files <- c(flat_files, nested_files[file.exists(nested_files)])

if (!length(files)) {
  stop("No replicate CSV files found in ", results_dir)
}

rep_ids <- as.integer(sub(file_pattern, "\\1", basename(files)))
if (anyDuplicated(rep_ids)) {
  stop("More than one CSV found for a replicate. Keep one copy per replicate.")
}

keys <- c("RepNo", "Cycle", "PopGeneration")
#required <- c(keys, "AdditiveVar", "Estimation_Method", "dataSTR", "GRM_Method")
required <- c(
  keys, "AdditiveVar", "Estimation_Method", "dataSTR", "GRM_Method",
  "LD_decay_r2_0.2", "JaccardCoeff", "nQTL_Fixed"
)

read_replicate <- function(path, id) {
  dat <- read.csv(path, colClasses = c(Estimation_Method = "character"))
  missing_columns <- setdiff(required, names(dat))
  if (length(missing_columns)) {
    stop(basename(path), " lacks columns: ", paste(missing_columns, collapse = ", "))
  }
  if (!nrow(dat) || anyNA(dat$RepNo) || any(dat$RepNo != id)) {
    stop("Empty file or replicate ID mismatch: ", path)
  }
  dat[required]
}

by_rep <- order(rep_ids)
results <- bind_rows(Map(read_replicate, files[by_rep], rep_ids[by_rep]))
message(
  "Loaded ", length(rep_ids), " replicates: ",
  paste(rep_ids[by_rep], collapse = ", ")
)

generations <- c("F2", "F4", "Inbreds")
grm_labels <- c(LDAK = "LDAK", Scaled = "Normalized", VanRaden = "VanRaden")
grm_colors <- c(LDAK = "#F8766D", Scaled = "#00BA38", VanRaden = "#619CFF")
method_labels <- c(
  Conventional_unconditional = "Unconditional",
  Conditional_prediction = "Conditional"
)
method_lines <- c(
  Conventional_unconditional = "solid",
  Conditional_prediction = "dashed"
)

# Match each estimate to the true variance for the same replicate, cycle, and generation.
benchmarks <- results |>
  filter(Estimation_Method == "TRUE", PopGeneration %in% generations) |>
  select(all_of(keys), AdditiveVar_TRUE = AdditiveVar)

estimates <- results |>
  filter(
    dataSTR == "Balanced_unreplicated",
    PopGeneration %in% generations,
    Estimation_Method %in% names(method_labels),
    GRM_Method %in% names(grm_labels)
  )

if (!nrow(estimates)) {
  stop("No balanced unreplicated estimates found for the selected methods.")
}
if (anyDuplicated(benchmarks[keys])) {
  stop("Duplicate simulated benchmarks.")
}
if (anyDuplicated(estimates[c(keys, "GRM_Method", "Estimation_Method")])) {
  stop("Duplicate estimates for a replicate, cycle, generation, GRM, and method.")
}
if (nrow(anti_join(estimates, benchmarks, by = keys))) {
  stop("Some estimates lack a simulated benchmark for the same population.")
}

paired <- inner_join(estimates, benchmarks, by = keys)
valid <- is.finite(paired$AdditiveVar) & is.finite(paired$AdditiveVar_TRUE)
if (any(!valid)) {
  warning("Excluded ", sum(!valid), " pairs with a nonfinite estimate or benchmark.")
}
paired <- paired[valid, ]
if (!nrow(paired)) {
  stop("No finite estimate and benchmark pairs found.")
}

pearson_accuracy <- function(estimate, truth) {
  if (length(truth) < 2L || sd(truth) == 0 || sd(estimate) == 0) {
    return(NA_real_)
  }
  cor(estimate, truth)
}

# Calculate each metric across the available replicate pairs.
metrics_by_cycle <- paired |>
  group_by(Cycle, PopGeneration, GRM_Method, Estimation_Method) |>
  summarise(
    N_Replicates = n_distinct(RepNo),
    Mean_True = mean(AdditiveVar_TRUE),
    Accuracy = pearson_accuracy(AdditiveVar, AdditiveVar_TRUE),
    Bias = if (Mean_True > 0) {
      mean(AdditiveVar - AdditiveVar_TRUE) / Mean_True
    } else {
      NA_real_
    },
    NRMSE = if (Mean_True > 0) {
      sqrt(mean((AdditiveVar - AdditiveVar_TRUE)^2)) / Mean_True
    } else {
      NA_real_
    },
    .groups = "drop"
  )

metrics <- c("Accuracy", "Bias", "NRMSE")
plot_data <- bind_rows(lapply(metrics, function(metric) {
  data.frame(metrics_by_cycle, Metric = metric, Value = metrics_by_cycle[[metric]])
})) |>
  mutate(
    Metric = factor(Metric, levels = metrics),
    PopGeneration = factor(PopGeneration, levels = generations),
    GRM_Method = factor(GRM_Method, levels = names(grm_labels)),
    Estimation_Method = factor(Estimation_Method, levels = names(method_labels))
  ) |>
  group_by(Metric, PopGeneration, GRM_Method, Estimation_Method) |>
  mutate(N_Plot_Cycles = sum(is.finite(Value))) |>
  ungroup()

# Use a point for series with only one finite cycle.
line_data <- filter(plot_data, N_Plot_Cycles >= 2L)
point_data <- filter(plot_data, N_Plot_Cycles == 1L, is.finite(Value))

figure <- ggplot(
  plot_data,
  aes(Cycle, Value, colour = GRM_Method, linetype = Estimation_Method)
) +
  geom_line(
    data = line_data, linewidth = 0.75, na.rm = TRUE, show.legend = TRUE
  ) +
  geom_point(data = point_data, size = 1.8, show.legend = FALSE) +
  facet_grid(
    Metric ~ PopGeneration, scales = "free_y", switch = "y", drop = FALSE
  ) +
  scale_x_continuous(breaks = sort(unique(plot_data$Cycle))) +
  scale_colour_manual(
    name = "GRM formulation",
    values = grm_colors,
    breaks = names(grm_labels),
    labels = unname(grm_labels)
  ) +
  scale_linetype_manual(
    name = "Estimation Method",
    values = method_lines,
    breaks = names(method_labels),
    labels = unname(method_labels)
  ) +
  guides(
    colour = guide_legend(
      order = 1, override.aes = list(linetype = "solid")
    ),
    linetype = guide_legend(
      order = 2, override.aes = list(colour = "black")
    )
  ) +
  labs(x = "Cycle", y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    strip.placement = "outside",
    strip.background.y = element_rect(
      fill = "grey85", colour = "grey20", linewidth = 0.5
    ),
    strip.text.y.left = element_text(
      size = 14, angle = 90, family = "serif", face = "plain", colour = "black",
      margin = margin(t = 5, r = 6, b = 5, l = 6)
    ),
    strip.text.x = element_text(size = 14),
    legend.position = "right",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    legend.spacing.y = grid::unit(0.5, "cm"),
    legend.key.width = grid::unit(1.3, "cm"),
    panel.spacing.y = grid::unit(0.25, "cm")
  )

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  metrics_by_cycle,
  file.path(figure_dir, "AdditiveVar_Balanced_Paper_Summary.csv"),
  row.names = FALSE
)

ggsave(
  file.path(figure_dir, "Fig_AdditiveVar_Balanced_Paper.pdf"),
  plot = figure, width = 11, height = 8.4
)

if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(
    file.path(figure_dir, "Fig_AdditiveVar_Balanced_Paper.svg"),
    plot = figure, width = 11, height = 8.4
  )
}





# Supplemental figure comparing balanced and unbalanced phenotyping designs.
design_labels <- c(
  Balanced_unreplicated = "Balanced",
  Unbalanced = "Unbalanced"
)

supplemental_estimates <- results |>
  filter(
    dataSTR %in% names(design_labels),
    PopGeneration %in% generations,
    Estimation_Method %in% names(method_labels),
    GRM_Method %in% names(grm_labels)
  )

if (!all(names(design_labels) %in% supplemental_estimates$dataSTR)) {
  stop("The supplemental figure requires both balanced and unbalanced estimates.")
}

supplemental_keys <- c(keys, "dataSTR", "GRM_Method", "Estimation_Method")

if (anyDuplicated(supplemental_estimates[supplemental_keys])) {
  stop("Duplicate estimates for a replicate, cycle, generation, design, GRM, and method.")
}
if (nrow(anti_join(supplemental_estimates, benchmarks, by = keys))) {
  stop("Some supplemental estimates lack a simulated benchmark.")
}

# Both designs use the same true variance for each replicate, cycle, and generation.
supplemental_pairs <- supplemental_estimates |>
  inner_join(benchmarks, by = keys) |>
  filter(is.finite(AdditiveVar), is.finite(AdditiveVar_TRUE))

excluded_pairs <- nrow(supplemental_estimates) - nrow(supplemental_pairs)
if (excluded_pairs > 0L) {
  warning("Excluded ", excluded_pairs, " nonfinite pairs from the supplemental figure.")
}
if (!all(names(design_labels) %in% supplemental_pairs$dataSTR)) {
  stop("Both phenotyping designs need finite estimate and benchmark pairs.")
}

# Summarize the available replicate pairs separately for each design.
supplemental_summary <- supplemental_pairs |>
  group_by(Cycle, PopGeneration, dataSTR, GRM_Method, Estimation_Method) |>
  summarise(
    N_Replicates = n_distinct(RepNo),
    Mean_True = mean(AdditiveVar_TRUE),
    Accuracy = pearson_accuracy(AdditiveVar, AdditiveVar_TRUE),
    Bias = if (Mean_True > 0) {
      mean(AdditiveVar - AdditiveVar_TRUE) / Mean_True
    } else {
      NA_real_
    },
    NRMSE = if (Mean_True > 0) {
      sqrt(mean((AdditiveVar - AdditiveVar_TRUE)^2)) / Mean_True
    } else {
      NA_real_
    },
    .groups = "drop"
  )

supplemental_plot_data <- bind_rows(lapply(metrics, function(metric) {
  data.frame(
    supplemental_summary,
    Metric = metric,
    Value = supplemental_summary[[metric]]
  )
})) |>
  mutate(
    Metric = factor(Metric, levels = metrics),
    PopGeneration = factor(PopGeneration, levels = generations),
    Design = factor(
      dataSTR,
      levels = names(design_labels),
      labels = unname(design_labels)
    ),
    GRM_Method = factor(GRM_Method, levels = names(grm_labels)),
    Estimation_Method = factor(Estimation_Method, levels = names(method_labels))
  ) |>
  group_by(Metric, PopGeneration, Design, GRM_Method, Estimation_Method) |>
  mutate(N_Plot_Cycles = sum(is.finite(Value))) |>
  ungroup()

supplemental_lines <- filter(supplemental_plot_data, N_Plot_Cycles >= 2L)
supplemental_points <- filter(
  supplemental_plot_data, N_Plot_Cycles == 1L, is.finite(Value)
)

supplemental_figure <- ggplot(
  supplemental_plot_data,
  aes(Cycle, Value, colour = GRM_Method, linetype = Estimation_Method)
) +
  geom_line(
    data = supplemental_lines,
    linewidth = 0.75,
    na.rm = TRUE,
    show.legend = TRUE
  ) +
  geom_point(data = supplemental_points, size = 1.8, show.legend = FALSE) +
  facet_grid(
    rows = vars(Metric),
    cols = vars(PopGeneration, Design),
    scales = "free_y",
    switch = "y",
    drop = FALSE,
    labeller = label_value
  ) +
  scale_x_continuous(breaks = sort(unique(supplemental_plot_data$Cycle))) +
  scale_colour_manual(
    name = "GRM formulation",
    values = grm_colors,
    breaks = names(grm_labels),
    labels = unname(grm_labels)
  ) +
  scale_linetype_manual(
    name = "Estimation Method",
    values = method_lines,
    breaks = names(method_labels),
    labels = unname(method_labels)
  ) +
  guides(
    colour = guide_legend(order = 1, override.aes = list(linetype = "solid")),
    linetype = guide_legend(order = 2, override.aes = list(colour = "black"))
  ) +
  labs(x = "Cycle", y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    strip.placement = "outside",
    strip.background = element_rect(
      fill = "grey85", colour = "grey20", linewidth = 0.5
    ),
    strip.text.y.left = element_text(
      size = 14, angle = 90, family = "serif", face = "plain", colour = "black",
      margin = margin(t = 5, r = 6, b = 5, l = 6)
    ),
    strip.text.x = element_text(size = 14),
    legend.position = "right",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    legend.spacing.y = grid::unit(0.5, "cm"),
    legend.key.width = grid::unit(1.3, "cm"),
    panel.spacing.y = grid::unit(0.25, "cm")
  )

supplemental_filename <- "Fig_AdditiveVar_Balanced_Unbalanced_Supplemental"

write.csv(
  supplemental_summary,
  file.path(figure_dir, "AdditiveVar_Balanced_Unbalanced_Supplemental_Summary.csv"),
  row.names = FALSE
)

ggsave(
  file.path(figure_dir, paste0(supplemental_filename, ".pdf")),
  plot = supplemental_figure, width = 15, height = 8.4
)

if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(
    file.path(figure_dir, paste0(supplemental_filename, ".svg")),
    plot = supplemental_figure, width = 15, height = 8.4
  )
}






# Supplemental figure for genetic diversity across breeding cycles.
diversity_labels <- c(
  "LD_decay_r2_0.2" = "Linkage disequilibrium",
  "AdditiveVar" = "Genetic variance",
  "JaccardCoeff" = "Jaccard similarity",
  "nQTL_Fixed" = "Fixation at causal loci"
)

diversity_axis_labels <- c(
  "LD_decay_r2_0.2" = "LD decay distance at r-squared = 0.2 (cM)",
  "AdditiveVar" = "Realized additive genetic variance",
  "JaccardCoeff" = "Mean Jaccard similarity",
  "nQTL_Fixed" = "Proportion of fixed causal loci"
)

diversity_simulated <- results |>
  filter(
    Estimation_Method == "TRUE",
    PopGeneration %in% generations
  ) |>
  mutate(PopGeneration = factor(PopGeneration, levels = generations))

if (!nrow(diversity_simulated)) {
  stop("No simulated F2, F4, or Inbreds rows found for the diversity figure.")
}
if (anyDuplicated(diversity_simulated[keys])) {
  stop("Duplicate simulated diversity rows for a replicate, cycle, and generation.")
}

# Each TRUE row describes one population, shared by both phenotyping designs.
diversity_long <- bind_rows(lapply(names(diversity_labels), function(metric) {
  data.frame(
    RepNo = diversity_simulated$RepNo,
    Cycle = diversity_simulated$Cycle,
    PopGeneration = diversity_simulated$PopGeneration,
    Metric = metric,
    Value = diversity_simulated[[metric]]
  )
}))

# Average the finite values across available replicates for each point.
diversity_summary <- diversity_long |>
  group_by(Metric, PopGeneration, Cycle) |>
  summarise(
    N_Replicates = sum(is.finite(Value)),
    Mean = if (N_Replicates > 0L) {
      mean(Value[is.finite(Value)])
    } else {
      NA_real_
    },
    .groups = "drop"
  ) |>
  arrange(Metric, PopGeneration, Cycle)

if (!any(is.finite(diversity_summary$Mean))) {
  stop("No finite diversity summaries are available for plotting.")
}

cycle_breaks <- sort(unique(diversity_simulated$Cycle))

diversity_plots <- lapply(names(diversity_labels), function(metric) {
  metric_data <- filter(diversity_summary, Metric == metric)
  metric_lines <- metric_data |>
    group_by(PopGeneration) |>
    filter(sum(is.finite(Mean)) >= 2L) |>
    ungroup()

  p <- ggplot(metric_data, aes(x = Cycle, y = Mean)) +
    geom_line(data = metric_lines, linewidth = 0.7, na.rm = TRUE) +
    geom_point(size = 2.1, na.rm = TRUE) +
    facet_grid(rows = vars(PopGeneration), drop = FALSE) +
    scale_x_continuous(breaks = cycle_breaks) +
    labs(
      title = diversity_labels[[metric]],
      x = NULL,
      y = diversity_axis_labels[[metric]]
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.tag = element_text(size = 13, face = "bold"),
      strip.background.y = element_rect(
        fill = "grey85", colour = "grey20", linewidth = 0.5
      ),
      strip.text.y.right = element_text(size = 12),
      panel.spacing.y = grid::unit(0.15, "cm")
    )

  if (metric == "nQTL_Fixed") {
    p <- p + scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25)
    )
  }

  p
})

# Arrange the metric columns and shared x-axis label with base R's grid package.
draw_diversity_figure <- function(plots) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(
      nrow = 2L,
      ncol = length(plots),
      heights = grid::unit.c(grid::unit(1, "null"), grid::unit(0.35, "in"))
    )
  ))

  for (i in seq_along(plots)) {
    panel <- plots[[i]] + labs(tag = paste0(LETTERS[i], ")"))
    print(panel, vp = grid::viewport(layout.pos.row = 1L, layout.pos.col = i))
  }

  grid::grid.text(
    "Breeding cycle",
    vp = grid::viewport(
      layout.pos.row = 2L,
      layout.pos.col = seq_along(plots)
    ),
    gp = grid::gpar(fontsize = 13)
  )
  grid::popViewport()
}

save_diversity_figure <- function(filename, device, plots) {
  device(filename, width = 15, height = 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_diversity_figure(plots)
}

diversity_filename <- "Fig_Genetic_Diversity_Supplemental"

write.csv(
  diversity_summary,
  file.path(figure_dir, "Genetic_Diversity_Supplemental_Summary.csv"),
  row.names = FALSE
)

save_diversity_figure(
  file.path(figure_dir, paste0(diversity_filename, ".pdf")),
  grDevices::pdf,
  diversity_plots
)

if (requireNamespace("svglite", quietly = TRUE)) {
  save_diversity_figure(
    file.path(figure_dir, paste0(diversity_filename, ".svg")),
    svglite::svglite,
    diversity_plots
  )
}




# Supplemental comparison of Bayesian posterior sampling and the
# conditional best predictor.
comparison_grm <- "Scaled"

comparison_methods <- c(
  Bayesian_posterior_sampling = "Bayesian",
  Conditional_prediction = "Best Predictor"
)
comparison_designs <- c(
  Balanced_unreplicated = "Balanced",
  Unbalanced = "Unbalanced"
)

if (!comparison_grm %in% names(grm_labels)) {
  stop("Unknown comparison GRM: ", comparison_grm)
}

comparison_estimates <- results |>
  filter(
    GRM_Method == comparison_grm,
    PopGeneration %in% generations,
    dataSTR %in% names(comparison_designs),
    Estimation_Method %in% names(comparison_methods)
  )

comparison_pair_keys <- c(keys, "dataSTR")
comparison_estimate_keys <- c(comparison_pair_keys, "Estimation_Method")

if (anyDuplicated(comparison_estimates[comparison_estimate_keys])) {
  stop("Duplicate Bayesian or Best Predictor estimates for the selected GRM.")
}
if (nrow(anti_join(comparison_estimates, benchmarks, by = keys))) {
  stop("Some Bayesian or Best Predictor estimates lack a simulated benchmark.")
}

# Use the same replicates for both methods within each cycle, generation, and design.
comparison_pairs <- comparison_estimates |>
  inner_join(benchmarks, by = keys) |>
  filter(is.finite(AdditiveVar), is.finite(AdditiveVar_TRUE)) |>
  group_by(across(all_of(comparison_pair_keys))) |>
  filter(n_distinct(Estimation_Method) == length(comparison_methods)) |>
  ungroup()

if (!nrow(comparison_pairs)) {
  stop("No matched Bayesian and Best Predictor estimates for GRM ", comparison_grm)
}

comparison_summary <- comparison_pairs |>
  group_by(Cycle, PopGeneration, dataSTR, GRM_Method, Estimation_Method) |>
  summarise(
    N_Replicates = n_distinct(RepNo),
    Mean_True = mean(AdditiveVar_TRUE),
    Accuracy = pearson_accuracy(AdditiveVar, AdditiveVar_TRUE),
    Bias = if (Mean_True > 0) {
      mean(AdditiveVar - AdditiveVar_TRUE) / Mean_True
    } else {
      NA_real_
    },
    NRMSE = if (Mean_True > 0) {
      sqrt(mean((AdditiveVar - AdditiveVar_TRUE)^2)) / Mean_True
    } else {
      NA_real_
    },
    .groups = "drop"
  )

comparison_plot_data <- bind_rows(lapply(metrics, function(metric) {
  data.frame(
    comparison_summary,
    Metric = metric,
    Value = comparison_summary[[metric]]
  )
})) |>
  mutate(
    Metric = factor(Metric, levels = metrics),
    PopGeneration = factor(PopGeneration, levels = generations),
    Design = factor(
      dataSTR,
      levels = names(comparison_designs),
      labels = unname(comparison_designs)
    ),
    Method = factor(
      Estimation_Method,
      levels = names(comparison_methods),
      labels = unname(comparison_methods)
    )
  ) |>
  group_by(Metric, PopGeneration, Design, Method) |>
  mutate(N_Plot_Cycles = sum(is.finite(Value))) |>
  ungroup()

comparison_lines <- filter(comparison_plot_data, N_Plot_Cycles >= 2L)
comparison_points <- filter(
  comparison_plot_data, N_Plot_Cycles == 1L, is.finite(Value)
)

comparison_figure <- ggplot(comparison_plot_data, aes(Cycle, Value)) +
  (if (nrow(comparison_lines) > 0L) {
    geom_line(
      data = comparison_lines,
      colour = "black", linewidth = 0.65, na.rm = TRUE
    )
  }) +
  (if (nrow(comparison_points) > 0L) {
    geom_point(
      data = comparison_points,
      colour = "black", size = 1.6
    )
  }) +
  facet_grid(
    rows = vars(Metric),
    cols = vars(PopGeneration, Design, Method),
    scales = "free_y",
    switch = "y",
    drop = FALSE,
    labeller = label_value
  ) +
  scale_x_continuous(breaks = sort(unique(comparison_plot_data$Cycle))) +
  labs(
    x = "Cycle",
    y = NULL,
    caption = paste0(grm_labels[[comparison_grm]], " GRM")
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.placement = "outside",
    strip.background = element_rect(
      fill = "grey85", colour = "grey20", linewidth = 0.5
    ),
    strip.text.x = element_text(size = 12),
    strip.text.y.left = element_text(
      size = 14, angle = 90, family = "serif", colour = "black",
      margin = margin(t = 5, r = 6, b = 5, l = 6)
    ),
    axis.text.x = element_text(size = 9),
    panel.spacing.x = grid::unit(0.12, "cm"),
    panel.spacing.y = grid::unit(0.25, "cm")
  )


# Set a common y-axis range across all panels in each metric row.
comparison_figure <- comparison_figure +
  ggh4x::facetted_pos_scales(
    y = list(
      Metric == "Accuracy" ~ ggplot2::scale_y_continuous(
        limits = c(0.8, 1.0),
        breaks = c(0.8, 0.9, 1.0),
        expand = ggplot2::expansion(mult = 0)
      ),
      Metric == "Bias" ~ ggplot2::scale_y_continuous(
        limits = c(-1.0, 1.0),
        breaks = seq(-1.0, 1.0, by = 0.5),
        expand = ggplot2::expansion(mult = 0)
      ),
      Metric == "NRMSE" ~ ggplot2::scale_y_continuous(
        limits = c(0.0, 0.5),
        breaks = seq(0.0, 0.5, by = 0.1),
        expand = ggplot2::expansion(mult = 0)
      )
    )
  )
  
comparison_filename <- paste0(
  "Fig_Bayesian_vs_Best_Predictor_", comparison_grm, "_Supplemental"
)

write.csv(
  comparison_summary,
  file.path(figure_dir, paste0(comparison_filename, "_Summary.csv")),
  row.names = FALSE
)

ggsave(
  file.path(figure_dir, paste0(comparison_filename, ".pdf")),
  plot = comparison_figure,
  width = 18, height = 8.4
)

if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(
    file.path(figure_dir, paste0(comparison_filename, ".svg")),
    plot = comparison_figure,
    width = 18, height = 8.4
  )
}