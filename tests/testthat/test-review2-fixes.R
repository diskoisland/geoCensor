# Tests for the round-2 review fixes (pmf_cv element partitions; share-range open flags).

cv_pair_data <- function() {
  set.seed(3); n <- 600; m <- 10
  F <- rbind(c(5, 5, 5, 5, 5, 1, 1, 1, 0.01, 0.01), c(1, 1, 1, 5, 5, 5, 5, 5, 0.01, 0.01),
             c(rep(0.01, 8), 8, 8))
  colnames(F) <- paste0("E", 1:m)
  G <- cbind(rlnorm(n, 0, .5), rlnorm(n, 0, .5), rlnorm(n, 0, 1))
  x <- G %*% F * exp(matrix(rnorm(n * m, 0, 0.1), n)); rownames(x) <- sprintf("r%03d", 1:n)
  list(inp = list(x = x, s = 0.1 * x + 0.01),
       xy = data.frame(record_id = rownames(x), x_m = runif(n, 0, 4e5), y_m = runif(n, 0, 4e5)))
}

test_that("pmf_cv: a factor traced by two elements held out together no longer decides the score", {
  d <- cv_pair_data()
  # seed 3 puts E9 and E10, the only tracers of the third factor, in the same element group
  one <- pmf_cv(d$inp, d$xy, p = 2:4, folds = 3, element_folds = 4, cell_size = 50000, seed = 3, element_repeats = 1)
  expect_equal(unname(one$element_groups["E9"]), unname(one$element_groups["E10"]))
  many <- pmf_cv(d$inp, d$xy, p = 2:4, folds = 3, element_folds = 4, cell_size = 50000, seed = 3, element_repeats = 8)
  # the first partition, the folds and the training fits are unchanged by element_repeats
  expect_identical(one$folds, many$folds)
  expect_identical(one$element_groups, many$element_groups)
  expect_identical(unname(many$element_partitions[, 1]), unname(one$element_groups))
  expect_identical(one$scores$iterations, many$scores$iterations)
  expect_equal(ncol(many$element_partitions), 8L)
  # the pair dominates the single-partition score and is named by element_scores
  es <- one$element_scores[one$element_scores$p == 3, ]
  expect_setequal(es$element[order(-es$score)][1:2], c("E9", "E10"))
  expect_lt(mean(many$summary$mean), mean(one$summary$mean) / 3)
  expect_true(all(is.finite(many$scores$score_sd_partitions)))
  expect_equal(nrow(many$element_scores), 3L * 10L)
})

test_that(".pmf_range_from_scan: reaching multiplier 0 inside the threshold is a closed end", {
  rr <- getFromNamespace(".pmf_range_from_scan", "geoCensor")
  scan <- data.frame(multiplier = c(0, 0.5, 1, 2), share = c(0, 20, 40, 60),
                     Q_rise_percent = c(0.2, 0.05, 0, 2), rebuilt = FALSE)
  g <- rr(scan, 0.5)
  expect_equal(unname(g$range), c(0, 45))
  expect_false(g$open[["low"]])
  expect_false(g$open[["high"]])
  # but a walk that stops at a rebuilt point is still open
  scan$rebuilt[1] <- TRUE
  g <- rr(scan, 0.5)
  expect_equal(g$range[["low"]], 20)
  expect_true(g$open[["low"]])
})

test_that(".pmf_range_from_scan: an extreme inside a walk that ran off the scan is open", {
  rr <- getFromNamespace(".pmf_range_from_scan", "geoCensor")
  # share peaks at 1.5 and falls by 2, all within the threshold: beyond 2 is unexplored
  scan <- data.frame(multiplier = c(0.5, 1, 1.5, 2), share = c(10, 40, 50, 45),
                     Q_rise_percent = c(1, 0, 0.1, 0.2), rebuilt = FALSE)
  g <- rr(scan, 0.5)
  expect_equal(g$range[["high"]], 50)
  expect_true(g$open[["high"]])
  expect_false(g$open[["low"]])
})
