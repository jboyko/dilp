#' Reconstruct leaf mass per area with phylogenetically informed prediction
#'
#' @description
#' `lma_pgls()` estimates leaf mass per area (LMA) from petiole width squared
#' divided by leaf area (PW^2/A), using the same measurement columns as [lma()].
#' It averages the ratio across specimens within each morphotype and then
#' across morphotypes within each species-by-site occurrence. The fitted
#' regression and phylogenetic correction predict log10(LMA). Site estimates
#' average the log10 predictions before converting back to g/m^2.
#'
#' @param specimen_data A data frame with site, morphotype, and petiole
#'   measurements (see [calc_lma()]). Supply `petiole_metric`, or petiole width
#'   and leaf area, or petiole width and blade area with optional petiole area.
#'   Also include `genus`, `family`, `order`, and `age_ma` (site age in Ma).
#'   As in [dilp_pgls()], the `species` epithet is optional and the morphotype
#'   identifies unnamed occurrences. Quoted ranks and ranks with a trailing
#'   question mark are skipped in placement.
#'
#' @return A list containing:
#' * `results`: site and age, `LMA.PIP` in g/m^2, the number of contributing
#'   occurrences (`n_occurrences`), and the number with an unusable petiole
#'   metric (`n_missing_petiole`). Sites without a prediction have `NA` LMA.
#' * `species_predictions`: one row per predicted species-by-site occurrence,
#'   with its identity, site, age, petiole metric, and `LMA.PIP` in g/m^2.
#' * `missing_occurrences` and `missing_sites`: occurrences without a finite
#'   positive mean petiole metric and sites with no such qualifying occurrence.
#' * `placement_log` and `unmatched_taxa`: placement outcomes for occurrences
#'   with usable petiole measurements, including root placements and failures.
#'
#' @examples
#' fossil <- McAbeeExample
#' fossil$genus <- "Betula"
#' fossil$family <- "Betulaceae"
#' fossil$order <- "Fagales"
#' ages <- c("McAbee H1" = 52, "McAbee H2" = 52)
#' fossil$age_ma <- unname(ages[fossil$Site])
#' lma_pgls(fossil)$results
#'
#' @export
lma_pgls <- function(specimen_data) {
  specimen_data <- .pgls_validate_specimens(specimen_data)
  specimens <- .lma_petiole_data(specimen_data)
  morphotypes <- .dilp_morphotype_means(
    specimens[, c("site", "morphotype", "age_ma", "petiole_metric")]
  )
  occurrences <- .pgls_occurrences(specimen_data, morphotypes, "petiole_metric",
                                   "formal_only")
  missing <- !is.finite(occurrences$petiole_metric) | occurrences$petiole_metric <= 0
  eligible <- occurrences[!missing, , drop = FALSE]
  columns <- c("fossil_name", "site", "species", "morphotype", "age_ma",
               "petiole_metric")

  calibration <- readRDS(system.file("extdata", "lma_pgls_calibration.rds",
                                    package = "dilp", mustWork = TRUE))
  placement <- .pgls_place_fossils(calibration$tree, eligible, pgls_name_table)
  .pgls_warn_placement(placement$log)
  tips <- placement$log$fossil_name[placement$log$placed]
  predictions <- eligible[match(tips, eligible$fossil_name), columns, drop = FALSE]
  log_lma <- numeric(length(tips))
  if (length(tips)) {
    extant <- names(calibration$weights)
    # Use the submitted LMA tree and covariance calculation from script 04b.
    prediction_tree <- ape::keep.tip(placement$tree, c(extant, tips))
    covariance <- ape::vcv(prediction_tree)
    cross <- covariance[tips, extant, drop = FALSE] * calibration$lambda
    X <- cbind(1, log10(predictions$petiole_metric))
    log_lma <- drop(X %*% calibration$beta + cross %*% calibration$weights)
  }

  predictions$LMA.PIP <- 10^log_lma
  occurrences$log_lma <- log_lma[match(occurrences$fossil_name, tips)]
  occurrences$missing_petiole <- missing
  summaries <- occurrences %>%
    dplyr::group_by(.data$site, .data$age_ma) %>%
    dplyr::summarize(
      n_occurrences = sum(!is.na(.data$log_lma)),
      n_missing_petiole = sum(.data$missing_petiole),
      all_missing = all(.data$missing_petiole),
      LMA.PIP = if (.data$n_occurrences > 0L) {
        10^mean(.data$log_lma, na.rm = TRUE)
      } else {
        NA_real_
      },
      .groups = "drop"
    )
  summaries <- as.data.frame(summaries)
  missing_sites <- summaries[summaries$all_missing,
                             c("site", "age_ma", "n_missing_petiole"), drop = FALSE]
  summaries$all_missing <- NULL

  list(results = summaries, species_predictions = predictions,
       missing_occurrences = occurrences[missing, columns, drop = FALSE],
       missing_sites = missing_sites, placement_log = placement$log,
       unmatched_taxa = .pgls_unmatched_taxa(eligible, placement$log))
}
