# Stochastic simulation of additive genomic variance under recurrent selection.
# Run with Rscript VarComponentsSimulation_TraitAdditive_Supplement_v3_InlinePheno.R [replicate] [number_of_cycles] [output_directory]
# Dependencies: AlphaSimR, rrBLUP, BGLR, bigstatsr, bigsnpr, Matrix,
# dplyr, sommer, vegan, ggplot2, and openxlsx.

args <- commandArgs(trailingOnly = TRUE)
Rep <- if (length(args) >= 1L) suppressWarnings(as.integer(args[1L])) else 1L
nCycle <- if (length(args) >= 2L) suppressWarnings(as.integer(args[2L])) else 15L
if (is.na(Rep) || Rep < 1L || is.na(nCycle) || nCycle < 1L) {
  stop("Replicate and number of cycles must be positive integers.")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1L]))) else getwd()
source(file.path(script_dir, "Function_EstimateGeneticParameters_Supplement_v3.R"))

# Simulate Unbalanced records with 0, 1, or 3 observations per genotype.
generate_unbalanced_pheno <- function(PopulationX, varE, maxReps = 3L) {
  if (length(maxReps) != 1L || is.na(maxReps) || maxReps != 3L) {
    stop("The simulation's replication probabilities are defined for maxReps = 3.")
  }
  stopifnot(length(varE) == 1L, is.finite(varE), varE >= 0)
  true_values <- as.numeric(AlphaSimR::gv(PopulationX))
  n_reps <- sample(0:3, length(true_values), replace = TRUE,
                   prob = c(0.35, 0.45, 0, 0.20))
  id <- rep(PopulationX@id, n_reps)
  values <- rep(true_values, n_reps)
  data.frame(ID = id, Rep = sequence(n_reps), TrueGV = values,
             Phen = values + rnorm(length(id), sd = sqrt(varE)),
             IDf = factor(id))
}

library(AlphaSimR)
library(ggplot2)
library(openxlsx)

output_dir <- if (length(args) >= 3L) args[3L] else file.path(script_dir, "Results_Supplement_v3")
output_dir <- file.path(output_dir, paste0("Rep_", Rep))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("Could not create the output directory ", output_dir)
set.seed(Rep)

# Genome and breeding parameters for the supplied wheat scenario.
nChr <- 21L
nQtlPerChr <- 300L
nSnpChip1 <- 600L
initMeanG <- 0
initVarG <- 100
nParents <- 34L
nCrosses <- 100L
nProgeny <- 25L
H2 <- 0.5
TestingAtCycles <- c(1L, 3L, 5L, 10L, 15L, 20L)

# Sample a half-diallel without replacement while covering every parent.
CrossPlan <- function(parent_ids, n_crosses) {
  n_parents <- length(parent_ids)
  if (n_parents < 3L || n_crosses < n_parents || n_crosses > choose(n_parents, 2L)) {
    stop("Choose at least three parents and between nParents and choose(nParents, 2) crosses.")
  }
  if (n_crosses == n_parents) return(cbind(parent_ids, c(parent_ids[-1L], parent_ids[1L])))
  pairs <- t(combn(parent_ids, 2L))
  available <- seq_len(nrow(pairs))
  selected <- integer()
  uncovered <- parent_ids
  while (length(uncovered)) {
    eligible <- available[pairs[available, 1L] %in% uncovered | pairs[available, 2L] %in% uncovered]
    chosen <- eligible[sample.int(length(eligible), 1L)]
    selected <- c(selected, chosen)
    available <- setdiff(available, chosen)
    uncovered <- setdiff(uncovered, pairs[chosen, ])
  }
  extra <- available[sample.int(length(available), n_crosses - length(selected))]
  pairs[c(selected, extra), , drop = FALSE]
}

# Estimate the distance at which mean QTL LD first crosses the target r-squared.
calculate_ld_decay <- function(population, sim_param, target_r2 = 0.2) {
  qtl_map <- getQtlMap(trait = 1, simParam = sim_param)
  qtl_map <- qtl_map[, c(1L, 2L, 4L)]
  qtl_map$pos <- qtl_map$pos * 100
  names(qtl_map) <- c("Locus", "LG", "Position")
  ld <- sommer::LD.decay(markers = pullQtlGeno(population) - 1, map = qtl_map,
                         unlinked = FALSE, gamma = 0.95)$all.LG
  ld <- ld[is.finite(ld$d) & is.finite(ld$r2), , drop = FALSE]
  if (!nrow(ld)) return(NA_real_)
  ld$bin <- pmax(1L, ceiling(ld$d / 0.2))
  bins <- aggregate(r2 ~ bin, data = ld, FUN = mean)
  below <- which(head(bins$r2, -1L) >= target_r2 & tail(bins$r2, -1L) < target_r2)
  if (!length(below)) return(NA_real_)
  j <- below[1L]
  x <- (bins$bin[c(j, j + 1L)] - 0.5) * 0.2
  y <- bins$r2[c(j, j + 1L)]
  x[1L] + (target_r2 - y[1L]) * diff(x) / diff(y)
}

# Record the simulated variance and population diagnostics as benchmarks.
true_results <- function(population, cycle, generation, var_e, unbalanced = NULL) {
  qtl <- pullQtlGeno(population)
  snp <- pullSnpGeno(population, snpChip = 1L)
  qtl_p <- colMeans(qtl) / 2
  snp_p <- colMeans(snp) / 2
  jaccard <- 1 - mean(vegan::vegdist(qtl > 0, method = "jaccard", binary = TRUE))
  pedigree <- getPed(population)
  families <- paste(pmin(pedigree$mother, pedigree$father),
                    pmax(pedigree$mother, pedigree$father), sep = "_")
  n_families <- length(setdiff(unique(families), "0_0"))
  va <- varA(population)[1L]
  vp <- varP(population)[1L]
  avg_reps <- if (is.null(unbalanced)) NA_real_ else mean(table(unbalanced$IDf))
  unbalanced_y <- if (is.null(unbalanced)) NA_real_ else unbalanced$Phen
  unbalanced_vp <- mean((unbalanced_y - mean(unbalanced_y))^2)

  common <- data.frame(RepNo = Rep, Cycle = cycle, PopGeneration = generation,
                       PopSize = nInd(population), Statistical_Inference = "TRUE",
                       Package = NA_character_, Estimation_Method = "TRUE",
                       SNPchip = "TRUE_QTL", Mean_GeneticValue = meanG(population)[1L])
  data.frame(
    common, AdditiveVar = va, TotalGeneticVar = va,
    ErrorVar = var_e, ErrorVar.v2 = vp - va, PhenotypicVar_Balanced = vp,
    h2_Balanced = va / (va + var_e), H2_Balanced = va / (va + var_e),
    h2_Balanced.v2 = va / vp, H2_Balanced.v2 = va / vp,
    PhenotypicVar_Unbalanced = unbalanced_vp,
    h2_Unbalanced = va / (va + var_e), H2_Unbalanced = va / (va + var_e),
    h2_Unbalanced.v2 = va / (va + var_e / avg_reps),
    H2_Unbalanced.v2 = va / (va + var_e / avg_reps),
    h2_Unbalanced.v3 = va / unbalanced_vp, H2_Unbalanced.v3 = va / unbalanced_vp,
    nQtlPerChr = nQtlPerChr, nSnpChip = nSnpChip1,
    nQTL_mac_LT30 = mean(minor_allele_count(qtl) < 30),
    nQTL_Maf_LT0.05 = mean(qtl_p > 0.95 | qtl_p < 0.05),
    nQTL_Fixed = mean(qtl_p == 0 | qtl_p == 1),
    nSNP_mac_LT30 = mean(minor_allele_count(snp) < 30),
    nSNP_Maf_LT0.05 = mean(snp_p > 0.95 | snp_p < 0.05),
    nSNP_Fixed = mean(snp_p == 0 | snp_p == 1),
    nFamilies = n_families, JaccardCoeff = jaccard,
    LD_decay_r2_0.2 = calculate_ld_decay(population, SP)
  )
}

cat(sprintf("Replicate %d | %d breeding cycles | Evaluated cycles: %s\n",
            Rep, nCycle, paste(intersect(seq_len(nCycle), TestingAtCycles), collapse = ", ")))
cat("Simulating the founder population and additive trait\n")
founder_pop <- runMacs(nInd = nParents, nChr = nChr, segSites = nQtlPerChr + nSnpChip1,
                       inbred = TRUE, species = "WHEAT")
SP <- SimParam$new(founder_pop)
SP$restrSegSites(minQtlPerChr = nQtlPerChr, minSnpPerChr = nSnpChip1)
SP$addSnpChip(nSnpChip1)
SP$addTraitA(nQtlPerChr, mean = initMeanG, var = initVarG)
Parents <- newPop(founder_pop, simParam = SP)

# Build population structure in three cycles of crossing and random selection.
for (cycle in seq_len(3L)) {
  cat(sprintf("Burn-in cycle %d/3 | Crossing, producing inbreds, and selecting parents at random\n", cycle))
  F1 <- makeCross(Parents, CrossPlan(Parents@id, nCrosses), nProgeny = 1L)
  Inbreds <- makeDH(F1, nDH = nProgeny)
  candidates <- selectWithinFam(Inbreds, nInd = 1L, use = "rand")
  Parents <- selectInd(candidates, nInd = nParents, use = "rand")
}

# Set residual variance for the target broad-sense heritability in each population.
error_variance <- function(population) varG(population)[1L] * (1 / H2 - 1)
Parents <- setPheno(Parents, varE = error_variance(Parents))
VCResults <- true_results(Parents, 0L, "Founder_Parents", error_variance(Parents))

for (Cycle in seq_len(nCycle)) {
  evaluate <- Cycle %in% TestingAtCycles
  cat(sprintf("\nReplicate %d | Breeding cycle %d/%d | %s\n",
              Rep, Cycle, nCycle, if (evaluate) "Genomic evaluation" else "Breeding only"))
  if (Cycle > 1L) {
    selection_criterion <- if (Cycle > 20L) "bv" else "pheno"
    cat(sprintf("  Selecting parents from the previous cycle's inbreds by %s\n",
                if (selection_criterion == "pheno") "phenotype" else "true breeding value"))
    Parents <- selectInd(Inbreds, nInd = nParents, use = selection_criterion)
    if (evaluate) {
      VCResults <- dplyr::bind_rows(VCResults, true_results(
        Parents, Cycle, "Crossing_Parents", error_variance(Parents)))
    }
  }

  # Use the F1 only to produce the segregating F2.
  cat("  Creating F1 crosses\n")
  F1 <- makeCross(Parents, CrossPlan(Parents@id, nCrosses), nProgeny = 1L)
  cat("  Creating F2 by selfing F1\n")
  F2 <- self(F1, nProgeny = nProgeny)
  cat("  Advancing F2 through F3 to F4 by selfing\n")
  F3 <- self(F2, nProgeny = 1L)
  F4 <- self(F3, nProgeny = 1L)
  cat("  Creating Inbreds from F4 by doubled haploidy\n")
  Inbreds <- makeDH(F4, nDH = 1L)

  populations <- list(F2 = F2, F4 = F4, Inbreds = Inbreds)
  balanced_blups <- unbalanced_blups <- list()
  for (generation in names(populations)) {
    population <- populations[[generation]]
    # DH phenotypes are also needed for selection in the next cycle.
    if (!evaluate && generation != "Inbreds") next
    cat(sprintf("  %s | %s (%d lines)\n", generation,
                if (evaluate) "Simulating phenotypes and evaluating" else "Simulating selection phenotypes",
                nInd(population)))
    var_e <- error_variance(population)
    population <- setPheno(population, varE = var_e)
    if (generation == "Inbreds") Inbreds <- population
    if (!evaluate) next

    unbalanced <- generate_unbalanced_pheno(population, var_e)
    VCResults <- dplyr::bind_rows(VCResults, true_results(
      population, Cycle, generation, var_e, unbalanced))
    fit <- ParametersEstimation_Balanced_Unbalanced_Data(
      population, Rep, Cycle, generation, VCResults, unbalanced)
    VCResults <- fit$VCResults
    balanced_blups[[paste0("BLUPs_", generation)]] <- fit$BLUPs_Balanced
    unbalanced_blups[[paste0("BLUPs_", generation, "_UnbalancedData")]] <- fit$BLUPs_Unbalanced
  }
  if (!evaluate) next

  cat("  Exporting breeding values and correlations for both designs\n")
  for (design in c("Balanced_unreplicated", "Unbalanced")) {
    predictions <- if (design == "Balanced_unreplicated") balanced_blups else unbalanced_blups
    correlations <- lapply(predictions, function(data) cor(data[, -1L]))
    names(correlations) <- sub("^BLUPs_", "BLUPcor_", names(predictions))
    filename <- paste0(design, "_Rep_", Rep, "_Cycle", Cycle, ".xlsx")
    write.xlsx(predictions, file.path(output_dir, paste0("BLUPs_", filename)))
    write.xlsx(lapply(correlations, function(x) {
      data.frame(Model = rownames(x), x, check.names = FALSE)
    }), file.path(output_dir, paste0("BLUP_correlations_", filename)))
  }
}

cat(sprintf("\nReplicate %d | Writing variance results and plots to %s\n", Rep, output_dir))
write.csv(VCResults, file.path(output_dir, paste0("VCResults_Rep_", Rep, ".csv")), row.names = FALSE)
write.xlsx(VCResults, file.path(output_dir, paste0("VCResults_Rep_", Rep, ".xlsx")))

# Retain the population summaries for LD decay and simulated additive variance.
summary_data <- subset(VCResults, Estimation_Method == "TRUE" &
                         PopGeneration %in% c("F2", "F4", "Inbreds"))
summary_data$PopGeneration <- factor(summary_data$PopGeneration, levels = c("F2", "F4", "Inbreds"))
if (nrow(summary_data)) {
  for (metric in c("LD_decay_r2_0.2", "AdditiveVar")) {
    plot_data <- summary_data[is.finite(summary_data[[metric]]), , drop = FALSE]
    if (!nrow(plot_data)) next
    axis_label <- if (metric == "AdditiveVar") "Realized additive genomic variance" else "LD decay distance (cM)"
    figure <- ggplot(plot_data, aes(x = Cycle, y = .data[[metric]])) +
      geom_point() + facet_grid(PopGeneration ~ ., scales = "free_y") +
      labs(y = axis_label) + theme_bw()
    if (length(unique(plot_data$Cycle)) > 1L) figure <- figure + geom_line()
    ggsave(file.path(output_dir, paste0(metric, "_Rep_", Rep, ".pdf")),
           plot = figure, width = 12, height = 7)
  }
}

# Compare both rrBLUP estimators with simulated additive variance for the same population.
estimator_labels <- c(
  "Conventional_unconditional" = "Conventional (unconditional)",
  "Conditional_prediction" = "Conditional prediction"
)
design_labels <- c(
  Balanced_unreplicated = "Balanced (unreplicated)",
  Unbalanced = "Unbalanced"
)
accuracy_data <- subset(VCResults,
                        Statistical_Inference == "Frequentist" &
                          Estimation_Method %in% names(estimator_labels) &
                          dataSTR %in% names(design_labels) &
                          GRM_Method %in% c("VanRaden", "Scaled", "LDAK") &
                          PopGeneration %in% c("F2", "F4", "Inbreds"))

if (nrow(accuracy_data)) {
  # Join on population identifiers to reuse the same benchmark for both designs.
  population_key <- c("RepNo", "Cycle", "PopGeneration")
  benchmark <- summary_data[, c(population_key, "AdditiveVar")]
  names(benchmark)[names(benchmark) == "AdditiveVar"] <- "SimulatedAdditiveVar"
  accuracy_data <- merge(accuracy_data, benchmark, by = population_key, all.x = TRUE)
  if (anyNA(accuracy_data$SimulatedAdditiveVar)) {
    stop("Missing simulated additive variance for a population in the accuracy plot.")
  }

  accuracy_data$Estimator <- factor(estimator_labels[accuracy_data$Estimation_Method],
                                    levels = unname(estimator_labels))
  accuracy_data$GRM_Method <- factor(accuracy_data$GRM_Method,
                                     levels = c("VanRaden", "Scaled", "LDAK"))
  accuracy_data$PopGeneration <- factor(accuracy_data$PopGeneration,
                                        levels = c("F2", "F4", "Inbreds"))

  for (design in intersect(names(design_labels), accuracy_data$dataSTR)) {
    plot_data <- subset(accuracy_data, dataSTR == design)
    reference <- unique(plot_data[, c("Cycle", "PopGeneration", "SimulatedAdditiveVar")])

    # Share the vertical scale across generations within each cycle.
    accuracy_plot <- ggplot(plot_data, aes(GRM_Method, AdditiveVar)) +
      geom_hline(data = reference, aes(yintercept = SimulatedAdditiveVar),
                 linetype = "dashed", colour = "grey35") +
      geom_point(aes(colour = Estimator, shape = GRM_Method, group = Estimator),
                 position = position_dodge(width = 0.42), size = 2.7) +
      facet_grid(Cycle ~ PopGeneration, scales = "free_y",
                 labeller = labeller(Cycle = function(x) paste("Cycle", x))) +
      scale_colour_manual(values = c("#B34F00", "#0072B2")) +
      scale_shape_manual(values = c(VanRaden = 16, Scaled = 17, LDAK = 15),
                         guide = "none") +
      labs(
        title = paste("Additive genomic variance estimates, replicate", Rep),
        subtitle = design_labels[[design]],
        x = "Genomic relationship matrix",
        y = "Estimated additive genomic variance",
        colour = "Estimator",
        caption = "The dashed line marks the true simulated additive genetic variance in each panel."
      ) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank())

    filename <- paste0("Accuracy_AdditiveVar_", design, "_Rep_", Rep, ".pdf")
    ggsave(file.path(output_dir, filename), plot = accuracy_plot,
           width = 10, height = 2.4 + 1.4 * length(unique(plot_data$Cycle)))
  }
}


# Plot the diversity metrics recorded for each simulated population V1
plot_diversity_metrics <- function(VCResults, Rep, output_dir) {
  metric_labels <- c(
    nQTL_Fixed = "Fixed QTL (%)",
    nSNP_Fixed = "Fixed SNPs (%)",
    JaccardCoeff = "Mean Jaccard similarity",
    nFamilies = "Number of families"
  )
  generations <- c("F2", "F4", "Inbreds")
  required <- c("RepNo", "Cycle", "PopGeneration", "Estimation_Method", names(metric_labels))
  missing <- setdiff(required, names(VCResults))
  if (length(missing)) {
    stop("Missing diversity columns: ", paste(missing, collapse = ", "))
  }
  simulated <- subset(VCResults, RepNo == Rep & Estimation_Method == "TRUE" &
                        PopGeneration %in% generations)
  simulated$Population <- factor(simulated$PopGeneration, levels = generations)
  
  plot_data <- do.call(rbind, lapply(names(metric_labels), function(metric) {
    values <- simulated[[metric]]
    if (metric %in% c("nQTL_Fixed", "nSNP_Fixed")) values <- 100 * values
    data.frame(Cycle = simulated$Cycle, Population = simulated$Population,
               Metric = rep(metric, nrow(simulated)), Value = values)
  }))
  plot_data <- subset(plot_data, is.finite(Value))
  if (!nrow(plot_data)) {
    warning("No finite simulated diversity metrics for replicate ", Rep)
    return(invisible(NULL))
  }
  plot_data$Metric <- factor(plot_data$Metric, levels = names(metric_labels),
                             labels = unname(metric_labels))
  line_data <- plot_data[duplicated(plot_data[c("Metric", "Population")]) |
                           duplicated(plot_data[c("Metric", "Population")], fromLast = TRUE), ]
  figure <- ggplot2::ggplot(plot_data, ggplot2::aes(Cycle, Value, colour = Population,
                                                    group = Population)) +
    ggplot2::geom_line(data = line_data, linewidth = 0.65) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::facet_grid(Metric ~ Population, scales = "free_y", switch = "y", drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = sort(unique(plot_data$Cycle))) +
    ggplot2::scale_colour_manual(values = c(F2 = "#0072B2",
                                            F4 = "#A84C00", Inbreds = "#007A59")) +
    ggplot2::labs(
      title = paste("Genetic diversity across breeding cycles, replicate", Rep),
      x = "Breeding cycle", y = NULL
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "none", strip.placement = "outside",
                   panel.grid.minor = ggplot2::element_blank())
  
  filename <- file.path(output_dir, paste0("Diversity_Metrics_Rep_", Rep, ".pdf"))
  ggplot2::ggsave(filename, plot = figure, width = 10, height = 9)
  invisible(figure)
}
#plot_diversity_metrics(VCResults, Rep, output_dir)

# Plot the diversity metrics recorded for each simulated population V2
{
  # Plot diversity metrics from the simulated populations for this replicate.
  simulated <- subset(VCResults, RepNo == Rep & Estimation_Method == "TRUE")
  generations <- c("F2", "F4", "Inbreds")
  
  diversity <- subset(simulated, PopGeneration %in% generations)
  diversity$PopGeneration <- factor(diversity$PopGeneration, levels = generations)
  diversity$QTL_fixation_pct <- 100 * diversity$nQTL_Fixed
  diversity$SNP_fixation_pct <- 100 * diversity$nSNP_Fixed
  
  metric_labels <- c(
    QTL_fixation_pct = "Fixed QTL (%)",
    SNP_fixation_pct = "Fixed SNPs (%)",
    JaccardCoeff = "Mean Jaccard similarity"
  )
  
  diversity_long <- tidyr::pivot_longer(
    diversity,
    cols = dplyr::all_of(names(metric_labels)),
    names_to = "Metric",
    values_to = "Value"
  )
  diversity_long <- subset(diversity_long, is.finite(Value))
  diversity_long$Metric <- factor(
    diversity_long$Metric,
    levels = names(metric_labels),
    labels = unname(metric_labels)
  )
  
  if (nrow(diversity_long)) {
    # Draw lines only for panels with at least two observations.
    panel <- diversity_long[c("Metric", "PopGeneration")]
    line_data <- diversity_long[
      duplicated(panel) | duplicated(panel, fromLast = TRUE), ]
    
    diversity_plot <- ggplot2::ggplot(diversity_long, ggplot2::aes(Cycle, Value)) +
      ggplot2::geom_line(data = line_data, colour = "#0072B2", linewidth = 0.65) +
      ggplot2::geom_point(colour = "#0072B2", size = 2.4) +
      ggplot2::facet_grid(Metric ~ PopGeneration, scales = "free_y",
                          switch = "y", drop = FALSE) +
      ggplot2::scale_x_continuous(breaks = sort(unique(diversity_long$Cycle))) +
      ggplot2::labs(
        title = paste("Genetic diversity across breeding cycles, replicate", Rep),
        x = "Breeding cycle", y = NULL
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(strip.placement = "outside",
                     panel.grid.minor = ggplot2::element_blank())
    
    ggplot2::ggsave(
      file.path(output_dir, paste0("Diversity_Metrics_Rep_", Rep, ".pdf")),
      plot = diversity_plot, width = 10, height = 7.5
    )
  }
  
  # Count families represented among the selected parents used for crossing.
  crossing_parents <- subset(
    simulated,
    PopGeneration == "Crossing_Parents" & is.finite(nFamilies)
  )
  
  if (nrow(crossing_parents)) {
    family_plot <- ggplot2::ggplot(
      crossing_parents, ggplot2::aes(Cycle, nFamilies)
    ) +
      ggplot2::geom_point(colour = "#007A59", size = 2.4) +
      ggplot2::scale_x_continuous(breaks = sort(unique(crossing_parents$Cycle))) +
      ggplot2::labs(
        title = paste("Families represented among crossing parents, replicate", Rep),
        x = "Breeding cycle", y = "Number of families"
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
    
    if (nrow(crossing_parents) > 1L) {
      family_plot <- family_plot +
        ggplot2::geom_line(colour = "#007A59", linewidth = 0.65)
    }
    
    ggplot2::ggsave(
      file.path(output_dir, paste0("Crossing_Parent_Families_Rep_", Rep, ".pdf")),
      plot = family_plot, width = 7.5, height = 4.5
    )
    
  }
  
}


cat(sprintf("Replicate %d | Complete\n", Rep))
