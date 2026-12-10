# Review 3: competing starts are visible in pmf(); bootstrap refits report their sweeps.

r3_data <- function(seed = 11, n = 240) {
  set.seed(seed)
  F <- rbind(a = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15, Zn = 60),
             b = c(Ag = 5, Fe = 2000, Ti = 50, Cu = 400, Pb = 600, Zn = 900),
             c = c(Ag = 0.5, Fe = 500, Ti = 10, Cu = 5, Pb = 40, Zn = 10))
  G <- cbind(rlnorm(n, 0, 0.4), rlnorm(n, -2, 1), rlnorm(n, -1, 0.7))
  x <- G %*% F * exp(rnorm(n * 6, 0, 0.05))
  rownames(x) <- sprintf("r%03d", seq_len(n))
  list(x = x, s = 0.1 * x + 0.01)
}

test_that("pmf() aligns every start's apportionment to the reported factors", {
  d <- r3_data()
  fit <- pmf(d$x, d$s, p = 3, n_starts = 4, seed = 2)
  expect_equal(dim(fit$start_percent), c(4L, 3L, 6L))
  expect_identical(dimnames(fit$start_percent)[2:3], dimnames(fit$percent_of_element))
  best <- which.min(fit$starts$Q_robust)
  expect_equal(fit$start_percent[best, , ], fit$percent_of_element, tolerance = 1e-10)
  expect_equal(fit$starts$max_share_difference[best], 0, tolerance = 1e-10)
  expect_equal(fit$starts$min_r_to_best[best], 1, tolerance = 1e-10)
  ok <- !is.na(fit$starts$max_share_difference)
  expect_true(all(fit$starts$max_share_difference[ok] >= 0))
  # shares of every aligned start still sum to 100 per element
  for (k in which(ok)) expect_equal(unname(colSums(fit$start_percent[k, , ])), rep(100, 6), tolerance = 1e-8)
})

test_that("print() flags starts with almost the same Q but a different split", {
  d <- r3_data()
  fit <- pmf(d$x, d$s, p = 3, n_starts = 2, seed = 2)
  fake <- fit
  fake$starts$Q_robust <- rep(min(fit$starts$Q_robust), 2)
  # Use valid controlled shares with a unique largest change; +/-20 on two
  # fitted shares creates a tie whose floating-point winner varies by platform.
  fake$percent_of_element[, "Ag"] <- c(20, 30, 50)
  sp <- fake$start_percent; other <- if (which.min(fit$starts$Q_robust) == 1) 2 else 1
  for (k in seq_len(dim(sp)[1])) sp[k, , ] <- fake$percent_of_element
  sp[other, , "Ag"] <- c(40, 20, 40)
  fake$start_percent <- sp
  expect_output(print(fake), "differ by up to 20 points in an element's share \\(Ag in F1\\): competing solutions")
  same <- fake; same$start_percent[other, , ] <- fake$percent_of_element
  expect_false(any(grepl("competing", capture.output(print(same)))))
  one <- pmf(d$x, d$s, p = 3, n_starts = 1, seed = 2)
  expect_equal(dim(one$start_percent), c(1L, 3L, 6L))
  expect_false(any(grepl("competing", capture.output(print(one)))))
})

test_that("pmf() with one factor still returns aligned starts", {
  d <- r3_data()
  fit <- pmf(d$x, d$s, p = 1, n_starts = 2, max_iter = 200)
  expect_equal(dim(fit$start_percent), c(2L, 1L, 6L))
  expect_true(all(abs(fit$start_percent - 100) < 1e-8))
})

test_that("pmf_bootstrap() reports the sweeps of every refit", {
  d <- r3_data(n = 200)
  set.seed(4)
  xy <- data.frame(record_id = rownames(d$x), x_m = runif(200, 0, 2e5), y_m = runif(200, 0, 2e5))
  fit <- pmf(d$x, d$s, p = 3, n_starts = 2)
  loose <- pmf_bootstrap(d, fit, xy, cell_size = 40000, n_boot = 4, tol = 1e-4, seed = 3)
  tight <- pmf_bootstrap(d, fit, xy, cell_size = 40000, n_boot = 4, tol = 1e-10, max_iter = 4000, seed = 3)
  expect_true(is.integer(loose$replicates$iterations))
  expect_true(all(loose$replicates$iterations >= 1))
  expect_true(all(tight$replicates$iterations >= loose$replicates$iterations))
  expect_true(all(tight$replicates$iterations <= 4000))
})
