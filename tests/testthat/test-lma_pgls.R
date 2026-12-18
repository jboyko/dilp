test_that("phylogenetic LMA averages occurrence estimates on the log scale", {
  leaves <- data.frame(
    Site = c("A", "A", "A", "B", "C"),
    Morphotype = c("A1", "A1", "A2", "B1", "C1"),
    genus = "Betula", family = "Betulaceae", order = "Fagales",
    species = c("sp1", "sp1", "sp2", "sp1", "sp1"),
    age_ma = c(45, 45, 45, 55, 50),
    Petiole.Width = c(.1, .2, .14, .2, NA),
    Blade.Area = c(1, 2, 1, 1, 1),
    Petiole.Area = NA_real_
  )
  result <- lma_pgls(leaves)
  predicted <- result$species_predictions
  at_a <- predicted$site == "A"
  site_a <- result$results[result$results$site == "A", ]
  expect_equal(site_a$n_occurrences, 2L)
  expect_equal(site_a$LMA.PIP, 10^mean(log10(predicted$LMA.PIP[at_a])))
  expect_equal(predicted$petiole_metric[predicted$site == "A" &
                                        predicted$species == "Betula sp1"], .015)
  repeated <- result$placement_log[result$placement_log$species == "Betula sp1", ]
  expect_equal(sort(repeated$age_ma), c(45, 55))
  expect_equal(length(unique(repeated$fossil_name)), 2L)
  expect_equal(result$missing_occurrences$site, "C")
  expect_equal(result$missing_sites$site, "C")
  expect_true(is.na(result$results$LMA.PIP[result$results$site == "C"]))
})

test_that("an input with no usable petioles returns missing sites and occurrences", {
  leaves <- data.frame(site = "A", morphotype = "M1", age_ma = 52,
                       genus = "Betula", family = "Betulaceae", order = "Fagales",
                       petiole_metric = NA_real_)
  result <- lma_pgls(leaves)
  expect_equal(nrow(result$species_predictions), 0L)
  expect_equal(nrow(result$placement_log), 0L)
  expect_equal(result$results$n_occurrences, 0L)
  expect_true(is.na(result$results$LMA.PIP))
  expect_equal(result$missing_occurrences$morphotype, "M1")
  expect_equal(result$missing_sites$site, "A")
})
