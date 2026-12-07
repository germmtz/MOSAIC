tray_interior <- function(tray) {
  tray[-c(1L, nrow(tray)), -c(1L, ncol(tray)), drop = FALSE]
}

simulate_motif_power <- function(best, worst, coefficients, n_sim = 100L) {
  reps <- 2:15
  max_reps <- max(reps)
  arrangements <- c("best", "worst", "random")
  contrasts <- c("Best vs worst", "Best vs random")
  interior <- tray_interior(best)
  n_rows <- nrow(interior)
  n_cols <- ncol(interior)
  n_plants <- length(interior)
  variances <- c(tray = 0.019, row = 0.000566, column = 0.00121, plant = 0.128)
  # Summing the independent Gaussian effects gives exactly this variance
  # for total yield. Each row or column effect is shared by its plants.
  tray_sd <- sqrt(sum(variances * c(n_plants^2, n_rows * n_cols^2,
                                    n_cols * n_rows^2, n_plants)))
  fixed_totals <- vapply(list(best, worst), function(tray) {
    sum(tray_interior(predict_plant_yields(tray, coefficients)))
  }, numeric(1))

  p <- effects <- array(NA_real_, c(n_sim, length(reps), length(contrasts)),
                        dimnames = list(NULL, reps, contrasts))
  for (i in seq_len(n_sim)) {
    random_totals <- replicate(max_reps, {
      random <- matrix(sample(as.vector(best)), nrow(best), ncol(best))
      sum(tray_interior(predict_plant_yields(random, coefficients)))
    })
    totals <- cbind(best = fixed_totals[1L], worst = fixed_totals[2L], random = random_totals)
    totals <- totals + matrix(rnorm(max_reps * length(arrangements), sd = tray_sd),
                              max_reps)

    # Treatment means and pooled residual variance are the sufficient
    # statistics for the balanced linear model total ~ arrangement.
    sums <- apply(totals, 2L, cumsum)[reps, ]
    squares <- apply(totals^2, 2L, cumsum)[reps, ]
    df <- length(arrangements) * (reps - 1L)
    residual_var <- rowSums(squares - sums^2 / reps) / df
    differences <- (sums[, "best"] - sums[, c("worst", "random")]) / reps
    p[i, , ] <- 2 * pt(-abs(differences) / sqrt(2 * residual_var / reps), df)
    effects[i, , ] <- differences
  }
  list(p = p, effects = effects, reps = reps, contrasts = contrasts)
}

summarize_motif_power <- function(simulation) {
  pieces <- lapply(seq_along(simulation$contrasts), function(i) {
    p <- simulation$p[, , i, drop = FALSE]
    log_p <- -log10(pmax(p, .Machine$double.xmin))
    quantiles <- apply(log_p, 2L, quantile, probs = c(0.1, 0.5, 0.9))
    data.frame(
      contrast = simulation$contrasts[i],
      reps = simulation$reps,
      mean_difference_g = as.vector(colMeans(simulation$effects[, , i, drop = FALSE])),
      power = as.vector(colMeans(p < 0.05)),
      low = quantiles[1L, ],
      median = quantiles[2L, ],
      high = quantiles[3L, ]
    )
  })
  do.call(rbind, pieces)
}

run_power_analysis <- function(winners, coefficients, n_sim, seed = 2027L) {
  stopifnot(length(n_sim) == 1L, n_sim >= 2L)
  set.seed(seed)
  lapply(seq_len(nrow(winners)), function(i) {
    entry <- winners[i, ]
    genotypes <- jsonlite::fromJSON(entry$genotypes)
    layouts <- lapply(c("best", "worst"), function(arrangement) {
      tile_tray(decode_motif(entry[[paste0(arrangement, "_layout")]],
                            entry$genotypes, entry$n_rows, entry$n_cols))
    })
    names(layouts) <- c("best", "worst")
    simulation <- simulate_motif_power(layouts$best, layouts$worst, coefficients, n_sim)
    layouts$random <- matrix(sample(as.vector(layouts$best)), nrow(layouts$best))
    list(rows = entry$n_rows, cols = entry$n_cols, genotypes = genotypes,
         layouts = layouts, results = summarize_motif_power(simulation))
  })
}
