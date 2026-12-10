draw_pair_design <- function(solver_dir, seed = 2027L, n_random = 3L) {
  file <- file.path(solver_dir, "RESULTS", "2varieties_upto4x6", "2v_equi_upto4x6.tsv")
  entries <- subset(read.delim(file), n_rows == 4L & n_cols == 4L & constraint == "equiprop")
  panel <- c("117", "476", "35", "233", "402", "184", "198")
  benchmarks <- c("117/476", "117/35", "233/402")
  ids <- lapply(entries$genotypes, jsonlite::fromJSON)
  keys <- vapply(ids, paste, character(1), collapse = "/")
  eligible <- sort(keys[vapply(ids, function(pair) all(pair %in% panel), logical(1))])
  stopifnot(length(eligible) == 21L, all(benchmarks %in% eligible))
  set.seed(seed)
  selected <- c(benchmarks, sample(setdiff(eligible, benchmarks), n_random))
  list(entries = entries[match(selected, keys), ], pairs = selected, seed = seed)
}

simulate_pair_design <- function(design, coefficients, n_sim = 1000L, seed = 2028L,
                                 reps = 5L, reference_reps = 5L, neighbours = 4L) {
  genotypes <- lapply(design$entries$genotypes, jsonlite::fromJSON)
  mono_ids <- unique(unlist(genotypes))
  mono_reps <- setNames(rep(reference_reps, length(mono_ids)), mono_ids)
  if (length(design$pairs) * 2L * reps + sum(mono_reps) > 94L) {
    # Keep five observations for the most widely reused reference.
    use <- table(factor(unlist(genotypes), levels = mono_ids))
    reduce <- sort(names(use)[use == min(use)])[1L]
    mono_reps[reduce] <- reference_reps - 1L
  }
  n_trays <- length(design$pairs) * 2L * reps + sum(mono_reps)
  stopifnot(n_trays <= 94L)
  set.seed(seed)
  variance <- c(tray = 0.019, row = 0.000566, column = 0.00121, plant = 0.128)
  mono_sd <- sqrt(sum(variance * c(252^2, 18 * 14^2, 14 * 18^2, 252)))
  mono_expected <- 252 * (coefficients$baseline[mono_ids] +
                            neighbours * diag(coefficients$interaction)[mono_ids])
  mono <- setNames(lapply(mono_ids, function(id) {
    n <- mono_reps[id]
    matrix(rnorm(n_sim * n, mean = mono_expected[id], sd = mono_sd), n_sim, n)
  }), mono_ids)

  # Conditional covariance of the two genotype harvest totals within a tray.
  # A shared environment effect is multiplied by the number of plants exposed.
  component_distribution <- function(layout, ids) {
    plants <- tray_interior(layout)
    yields <- tray_interior(predict_plant_yields(layout, coefficients, neighbours = neighbours))
    masks <- lapply(ids, function(id) plants == id)
    counts <- vapply(masks, sum, numeric(1))
    stopifnot(all(counts == 126L))
    by_row <- vapply(masks, rowSums, numeric(nrow(plants)))
    by_col <- vapply(masks, colSums, numeric(ncol(plants)))
    covariance <- variance["tray"] * tcrossprod(counts) +
      variance["row"] * crossprod(by_row) + variance["column"] * crossprod(by_col) +
      variance["plant"] * diag(counts)
    list(mean = vapply(masks, function(mask) sum(yields[mask]), numeric(1)),
         factor = chol(covariance))
  }

  shuffle_tray <- function(layout) {
    interior <- matrix(FALSE, nrow(layout), ncol(layout))
    interior[2:19, 2:15] <- TRUE
    layout[interior] <- sample(layout[interior])
    layout[!interior] <- sample(layout[!interior])
    layout
  }

  fit_ryt <- function(mixture, references) {
    means <- colMeans(mixture)
    denominators <- vapply(references, mean, numeric(1))
    stopifnot(all(denominators > 0))
    estimate <- sum(means / denominators)
    # Project the two mixture components jointly to retain their covariance.
    mix_term <- var(drop(mixture %*% (1 / denominators))) / nrow(mixture)
    n_ref <- lengths(references)
    ref_terms <- (means / denominators^2)^2 *
      vapply(references, var, numeric(1)) / n_ref
    terms <- c(mix_term, ref_terms)
    df <- sum(terms)^2 / sum(terms^2 / (c(nrow(mixture), n_ref) - 1L))
    c(estimate = estimate, p = 2 * pt(-abs(estimate - 1) / sqrt(sum(terms)), df))
  }

  results <- lapply(seq_along(design$pairs), function(i) {
    entry <- design$entries[i, ]
    ids <- genotypes[[i]]
    valid_ryt <- all(mono_expected[ids] > 0)
    best <- tile_tray(decode_motif(entry$best_layout, entry$genotypes, 4L, 4L))
    best_dist <- component_distribution(best, ids)
    estimates <- p <- matrix(NA_real_, n_sim, 3L)
    for (j in seq_len(n_sim)) {
      best_sample <- sweep(matrix(rnorm(2L * reps), reps) %*% best_dist$factor,
                           2L, best_dist$mean, "+")
      random_sample <- t(replicate(reps, {
        distribution <- component_distribution(shuffle_tray(best), ids)
        distribution$mean + drop(rnorm(2L) %*% distribution$factor)
      }))
      difference <- rowSums(best_sample) - rowSums(random_sample)
      estimates[j, 1L] <- mean(difference)
      p[j, 1L] <- 2 * pt(-abs(mean(difference)) / (sd(difference) / sqrt(reps)), reps - 1L)
      if (valid_ryt) {
        references <- lapply(mono[ids], function(values) values[j, ])
        best_ryt <- fit_ryt(best_sample, references)
        random_ryt <- fit_ryt(random_sample, references)
        estimates[j, 2:3] <- c(best_ryt["estimate"], random_ryt["estimate"])
        p[j, 2:3] <- c(best_ryt["p"], random_ryt["p"])
      }
    }
    list(pair = design$pairs[i], ids = ids, best = best, random = shuffle_tray(best),
         summary = data.frame(
           contrast = c("Best - random (g/tray)", "Best RYT vs 1", "Random RYT vs 1"),
           estimate = colMeans(estimates), power = colMeans(p < 0.05)
         ))
  })
  list(pairs = results, monoculture_reps = mono_reps,
       monoculture_expected_g = mono_expected, n_trays = n_trays)
}
