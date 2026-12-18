# Fit additive genomic models for two phenotyping designs using SNP chip 1.
minor_allele_count <- function(genotypes) {
  counts <- colSums(genotypes)
  pmin(counts, 2 * nrow(genotypes) - counts)
}

build_low_density_grms <- function(population) {
  markers <- AlphaSimR::pullSnpGeno(population, snpChip = 1)
  markers <- markers[, minor_allele_count(markers) >= 30, drop = FALSE]
  if (ncol(markers) < 2L) stop("Fewer than two chip 1 markers passed the MAC >= 30 filter.")
  rownames(markers) <- population@id
  p <- colMeans(markers) / 2
  marker_variance <- 2 * p * (1 - p)
  centered <- sweep(markers, 2L, 2 * p, "-")
  crossproduct <- tcrossprod(centered)

  # Retain the original LDAK-style LD weighting on the ordered chip markers.
  # SNP indices serve as positions, so the default window includes all markers.
  backing <- tempfile("chip1_")
  on.exit(unlink(paste0(backing, ".bk")))
  fbm <- bigstatsr::FBM.code256(nrow(markers), ncol(markers), init = markers,
                               code = bigsnpr::CODE_012, backingfile = backing)
  correlations <- bigsnpr::snp_cor(fbm, infos.pos = seq_len(ncol(markers)),
                                  size = 1000 * 1000, thr_r2 = 0, ncores = 4)
  ld_scores <- pmax(Matrix::rowSums(correlations^2) - 1, 1e-4)
  weights <- (p * (1 - p))^(-0.25) / ld_scores
  ldak <- tcrossprod(sweep(centered, 2L, sqrt(weights / marker_variance), "*"))

  list(VanRaden = crossproduct / sum(marker_variance),
       Scaled = crossproduct / (sum(diag(crossproduct)) / (nrow(markers) - 1L)),
       LDAK = ldak / mean(diag(ldak)) + diag(1e-4, nrow(markers)))
}

ParametersEstimation_Balanced_Unbalanced_Data <- function(
    PopulationX, Rep, Cycle, Generation, VCResults, UnbalancedPhenoData,
    nIter = 15000L, burnIn = 5000L, thin = 10L) {
  ids <- PopulationX@id
  true_bv <- as.numeric(AlphaSimR::bv(PopulationX))
  balanced_y <- as.numeric(PopulationX@pheno[, "Trait1"])
  designs <- list(
    Balanced_unreplicated = data.frame(id = ids, yield = balanced_y),
    Unbalanced = data.frame(id = UnbalancedPhenoData$ID, yield = UnbalancedPhenoData$Phen)
  )
  cat(sprintf("    Cycle %d | %s | Building VanRaden, Scaled, and LDAK GRMs\n", Cycle, Generation))
  grms <- build_low_density_grms(PopulationX)
  blups <- lapply(designs, function(records) data.frame(id = ids, True_BVs = true_bv))
  rows <- list(VCResults)

  # Each invocation owns its BGLR files, including when runs execute concurrently.
  chain_dir <- tempfile("bglr_")
  dir.create(chain_dir)
  on.exit(unlink(chain_dir, recursive = TRUE))

  for (design in names(designs)) {
    records <- designs[[design]]
    observed <- match(records$id, ids)
    if (nrow(records) < 2L || anyNA(observed)) stop("Invalid phenotype records for ", design)
    balanced <- design == "Balanced_unreplicated"
    suffix <- if (balanced) "Balanced" else "Unbalanced"
    avg_reps <- mean(as.numeric(table(records$id)))
    y <- records$yield

    for (grm_name in names(grms)) {
      context <- sprintf("    Cycle %d | %s | %s | %s",
                         Cycle, Generation, design, grm_name)
      K <- grms[[grm_name]]
      K_fit <- K
      if (grm_name != "LDAK") diag(K_fit) <- diag(K_fit) + 1e-5
      dimnames(K_fit) <- list(ids, ids)

      cat(sprintf("%s | Fitting rrBLUP GBLUP for conventional unconditional estimation\n", context))
      fit <- rrBLUP::kin.blup(records, geno = "id", pheno = "yield", K = K_fit, PEV = TRUE)
      gebv <- fit$g[ids]
      pev <- mean(fit$PEV[ids])

      # Combine squared predictions with average prediction-error variance.
      cat(sprintf("%s | Computing rrBLUP conditional prediction\n", context))
      pev_variance <- mean(gebv^2) + pev
      eigen_grm <- eigen(K, symmetric = TRUE)
      positive <- eigen_grm$values > 1e-10
      basis <- sweep(eigen_grm$vectors[, positive, drop = FALSE], 2L,
                     sqrt(eigen_grm$values[positive]), "*")
      design_basis <- basis[observed, , drop = FALSE]
      chain_prefix <- file.path(chain_dir, paste0(design, "_", grm_name, "_"))
      cat(sprintf("%s | Fitting BGLR ridge regression for Bayesian posterior sampling\n", context))
      bayes <- BGLR::BGLR(y = y, ETA = list(Additive = list(
        X = design_basis, model = "BRR", saveEffects = TRUE)),
        nIter = nIter, burnIn = burnIn, thin = thin, verbose = FALSE,
        saveAt = chain_prefix)
      samples <- BGLR::readBinMat(paste0(chain_prefix, "ETA_Additive_b.bin"))
      genomic_draws <- basis %*% t(samples)
      posterior_mean <- drop(basis %*% bayes$ETA$Additive$b)
      posterior_pev <- mean(apply(genomic_draws, 1L, var))

      # Compute realized variance across all target genotypes at each MCMC draw.
      # Residual variance and covariance use the observed phenotype records.
      additive_draws <- apply(genomic_draws, 2L, var)
      observed_draws <- genomic_draws[observed, , drop = FALSE]
      residual_draws <- y - observed_draws
      residual_vars <- apply(residual_draws, 2L, var)
      observed_additive_vars <- apply(observed_draws, 2L, var)
      covariances <- (var(y) - observed_additive_vars - residual_vars) / 2

      methods <- data.frame(
        Statistical_Inference = c("Frequentist", "Frequentist", "Bayesian"),
        Package = c("rrBLUP", "rrBLUP", "BGLR"),
        Estimation_Method = c("Conventional_unconditional", "Conditional_prediction",
                              "Bayesian_posterior_sampling"),
        AdditiveVar = c(fit$Vg, pev_variance, mean(additive_draws)),
        ErrorVar = c(fit$Ve, fit$Ve, mean(residual_vars)),
        Mean_GeneticValue = c(rep(mean(fit$pred), 2L), bayes$mu),
        Accuracy_cor.TrueBV.GEBV = c(rep(cor(true_bv, gebv), 2L),
                                     cor(true_bv, posterior_mean)),
        PredicAbility_cor.Pheno.GEBV = c(rep(cor(y, gebv[observed]), 2L),
                                         cor(y, posterior_mean[observed])),
        AvDiagGRM = c(rep(mean(diag(K_fit)), 2L), mean(diag(K))),
        AvGRM = c(rep(mean(K_fit), 2L), mean(K)),
        DIC = c(NA_real_, NA_real_, bayes$fit$DIC),
        check.names = FALSE
      )
      methods[["-2LogLik"]] <- c(NA_real_, NA_real_, -2 * bayes$fit$logLikAtPostMean)
      methods[["Cov(AddEff,ResEff)"]] <- c(NA, NA, mean(covariances))
      methods$TotalGeneticVar <- methods$AdditiveVar
      methods$reliability_GEBV <- methods$Accuracy_cor.TrueBV.GEBV^2
      methods$h2_1.PEV.VA <- 1 - c(rep(pev, 2L), posterior_pev) / methods$AdditiveVar
      total <- methods$AdditiveVar + methods$ErrorVar
      total[3L] <- var(y)
      methods[[paste0("PhenotypicVar_", suffix)]] <- total
      methods[[paste0("Ratio.varPhat.varPsim_", suffix)]] <- total / var(y)
      h2 <- methods$AdditiveVar / (methods$AdditiveVar + methods$ErrorVar)
      h2[3L] <- mean(observed_additive_vars / (observed_additive_vars + residual_vars))
      methods[[paste0("h2_", suffix)]] <- h2
      methods[[paste0("H2_", suffix)]] <- h2
      if (!balanced) {
        h2_mean <- methods$AdditiveVar / (methods$AdditiveVar + methods$ErrorVar / avg_reps)
        h2_mean[3L] <- mean(observed_additive_vars / (observed_additive_vars + residual_vars / avg_reps))
        methods$h2_Unbalanced.v2 <- h2_mean
        methods$H2_Unbalanced.v2 <- h2_mean
      }

      rows[[length(rows) + 1L]] <- data.frame(
        RepNo = Rep, Cycle = Cycle, PopGeneration = Generation, PopSize = length(ids),
        SNPchip = "SNP_Chip", GRM_Method = grm_name, dataSTR = design, methods,
        check.names = FALSE
      )
      model_id <- switch(grm_name, VanRaden = "M2", Scaled = "M5", LDAK = "M7")
      grm_id <- if (grm_name == "Scaled") "scaled" else grm_name
      rr_id <- if (grm_name == "LDAK") "MX" else model_id
      blups[[design]][[paste(rr_id, "RRBLUP", paste0("GRM_", grm_id),
                             "blend", "SNP_Chip", sep = ".")]] <- gebv
      names(blups[[design]])[ncol(blups[[design]])] <-
        sub("\\.blend", "_blend", names(blups[[design]])[ncol(blups[[design]])])
      blups[[design]][[paste(model_id, "BGLR", paste0("GRM_", grm_id),
                             "SNP_Chip", "BRR", sep = ".")]] <- posterior_mean
    }
  }
  list(VCResults = dplyr::bind_rows(rows), BLUPs_Balanced = blups$Balanced_unreplicated,
       BLUPs_Unbalanced = blups$Unbalanced)
}
