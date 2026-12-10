tray_genotype_colors <- c("117" = "#E16A86", "35" = "#50A315", "476" = "#009ADE",
                          "233" = "#D88A00", "402" = "#8055B5", "372" = "#00AD9A")

read_solver_winners <- function(solver_dir, criterion = c("best_yield", "interval_gap")) {
  criterion <- match.arg(criterion)
  results <- read.delim(file.path(solver_dir, "RESULTS", "2varieties_upto4x6",
                                 "2v_equi_upto4x6.tsv"))
  if (criterion == "interval_gap") {
    results$best_lower <- results$best_yield - 1.96 * results$best_se
    results$worst_upper <- results$worst_yield + 1.96 * results$worst_se
    results$interval_gap <- results$best_lower - results$worst_upper
    stopifnot(all(is.finite(results$interval_gap)))
    results <- results[order(-results$interval_gap), ]
  } else {
    results <- results[order(-results$best_yield), ]
  }
  winners <- results[!duplicated(results[c("n_rows", "n_cols")]), ]
  winners[order(winners$n_rows * winners$n_cols, winners$n_rows), ]
}

read_yield_coefficients <- function(input_dir) {
  baseline <- read.csv2(file.path(input_dir, "yields.csv"),
                        colClasses = c(genotype = "character"))
  interactions <- read.csv2(file.path(input_dir, "interactions.csv"),
                            colClasses = c(genotype = "character", neighbour = "character"))
  ids <- baseline$genotype
  effects <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
  effects[cbind(match(interactions$genotype, ids),
                match(interactions$neighbour, ids))] <- interactions$interaction
  stopifnot(!anyNA(effects))
  list(baseline = setNames(baseline$prediction, ids), interaction = effects)
}

decode_motif <- function(layout, genotypes, n_rows, n_cols) {
  ids <- jsonlite::fromJSON(genotypes)
  labels <- jsonlite::fromJSON(layout)
  stopifnot(length(labels) == n_rows * n_cols, all(labels %in% seq_along(ids)))
  matrix(ids[labels], n_rows, n_cols, byrow = TRUE)
}

tile_tray <- function(motif, n_rows = 20L, n_cols = 16L) {
  motif[(seq_len(n_rows) - 1L) %% nrow(motif) + 1L,
        (seq_len(n_cols) - 1L) %% ncol(motif) + 1L, drop = FALSE]
}

tiled_pattern_key <- function(motif) {
  # Reduce to the smallest rectangular repeat before comparing orientations.
  heights <- which(nrow(motif) %% seq_len(nrow(motif)) == 0L)
  widths <- which(ncol(motif) %% seq_len(ncol(motif)) == 0L)
  for (height in heights) {
    for (width in widths) {
      repeat_tile <- motif[seq_len(height), seq_len(width), drop = FALSE]
      if (identical(tile_tray(repeat_tile, nrow(motif), ncol(motif)), motif)) {
        keys <- character(4L)
        for (i in seq_along(keys)) {
          keys[i] <- paste(c(dim(repeat_tile), as.vector(repeat_tile)), collapse = "/")
          repeat_tile <- t(repeat_tile[rev(seq_len(nrow(repeat_tile))), , drop = FALSE])
        }
        return(sort(keys, method = "radix")[1L])
      }
    }
  }
}

predict_plant_yields <- function(layout, coefficients, periodic = FALSE, neighbours = 4L) {
  stopifnot(length(neighbours) == 1L, neighbours %in% c(4L, 8L))
  ids <- names(coefficients$baseline)
  focal <- match(as.vector(layout), ids)
  stopifnot(!anyNA(focal))
  yields <- unname(coefficients$baseline[focal])
  height <- nrow(layout)
  width <- ncol(layout)
  rows <- as.vector(row(layout))
  cols <- as.vector(col(layout))
  offsets <- rbind(c(-1L, 0L), c(1L, 0L), c(0L, -1L), c(0L, 1L))
  if (neighbours == 8L) {
    offsets <- rbind(offsets, c(-1L, -1L), c(-1L, 1L), c(1L, -1L), c(1L, 1L))
  }
  for (direction in seq_len(nrow(offsets))) {
    neighbour_row <- rows + offsets[direction, 1L]
    neighbour_col <- cols + offsets[direction, 2L]
    if (periodic) {
      neighbour_row <- (neighbour_row - 1L) %% height + 1L
      neighbour_col <- (neighbour_col - 1L) %% width + 1L
    }
    inside <- neighbour_row >= 1L & neighbour_row <= height &
      neighbour_col >= 1L & neighbour_col <= width
    neighbour <- focal[neighbour_row[inside] + (neighbour_col[inside] - 1L) * height]
    yields[inside] <- yields[inside] +
      coefficients$interaction[cbind(focal[inside], neighbour)]
  }
  matrix(yields, height, width)
}

check_solver_yields <- function(winners, coefficients) {
  # The solver rounds each input coefficient to integer milligrams.
  integer_coefficients <- lapply(coefficients, function(x) {
    sign(x) * floor(abs(x) * 1000 + 0.5)
  })
  for (i in seq_len(nrow(winners))) {
    entry <- winners[i, ]
    for (arrangement in c("best", "worst")) {
      motif <- decode_motif(entry[[paste0(arrangement, "_layout")]],
                            entry$genotypes, entry$n_rows, entry$n_cols)
      numerator <- sum(predict_plant_yields(motif, integer_coefficients, periodic = TRUE))
      stopifnot(numerator == entry[[paste0(arrangement, "_numerator")]])
    }
  }
  invisible(TRUE)
}
