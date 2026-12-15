# Regression tests for the independent-review fixes on top of the v6 PMF patch.

review_sim <- function(n = 300, seed = 1) {
  set.seed(seed)
  F <- rbind(c(0.1, 30000, 3000, 20, 15, 50, 5, 2), c(5, 2000, 50, 400, 600, 900, 1, 30),
             c(0.02, 500, 10, 3, 2, 5, 80, 0.5))
  colnames(F) <- c("Ag", "Fe", "Ti", "Cu", "Pb", "Zn", "Se", "Sb")
  G <- cbind(stats::rlnorm(n, 0, 0.4), stats::rlnorm(n, -2, 1), stats::rlnorm(n, -1, 0.8))
  x0 <- G %*% F; x <- x0 * exp(stats::rnorm(length(x0), 0, 0.1))
  o <- sample(length(x), round(0.03 * length(x))); x[o] <- x[o] * 30      # gross outliers
  L <- stats::quantile(x[, "Se"], 0.4); lc <- x[, "Se"] < L
  lo <- hi <- x; lo[lc, "Se"] <- 0; hi[lc, "Se"] <- L
  xi <- x; xi[lc, "Se"] <- L / 2
  list(x = x, xi = xi, s = 0.1 * x0 + 1e-3, lims = list(lower = lo, upper = hi))
}

test_that("robust sweeps never raise the objective they are judged on, with and without limits", {
  for (seed in 1:2) {
    d <- review_sim(seed = seed)
    set.seed(seed)
    a <- geoCensor:::.pmf_fit(d$x, d$s, 3, TRUE, 4, 300, 1e-14, accelerate = FALSE, trace = TRUE)
    expect_true(all(diff(a$path) <= 1e-10 * abs(a$path[-1])))
    set.seed(seed)
    b <- geoCensor:::.pmf_fit(d$xi, d$s, 3, TRUE, 4, 300, 1e-14, lims = d$lims, trace = TRUE)
    expect_true(all(diff(b$path) <= 1e-10 * abs(b$path[-1])))
    # Q_robust is still EPA's definition (alpha |r| beyond alpha)
    r <- (d$x - a$G %*% a$F) / d$s; v <- r^2; big <- abs(r) > 4; v[big] <- 4 * abs(r[big])
    expect_equal(a$Q_robust, sum(v))
  }
})

test_that("records outside the boundary do not take ground from records inside it", {
  skip_if_not_installed("sf")
  set.seed(4)
  co <- data.frame(record_id = 1:40, medium = "soil", x_m = stats::runif(40, 0, 1e5), y_m = stats::runif(40, 0, 1e5))
  bnd <- sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(6e4, 0), c(6e4, 1e5), c(0, 1e5), c(0, 0)))))
  inside <- co$x_m <= 6e4
  all_ <- suppressWarnings(voronoi_weights(co, max_radius = Inf, boundary = bnd))
  only <- voronoi_weights(co[inside, ], max_radius = Inf, boundary = bnd)
  expect_equal(all_$weights$weight[inside], only$weights$weight)
  expect_equal(sum(all_$weights$area_km2[inside]), 6000, tolerance = 1e-6)
  expect_true(all(all_$weights$weight[!inside] == 0))
  expect_true(all(all_$weights$trimmed[!inside]))
})

test_that("interval-mode tuning rebuilds censored uncertainties with the tuned error fraction", {
  set.seed(4)
  ids <- as.character(1:150)
  base <- stats::rlnorm(150, 0, 0.5)
  cohort <- data.frame(record_id = ids, medium = "soil", target = 0.1 * base, target_status = "exact")
  el <- c(Cu = 20, Zn = 60, Pb = 15, Se = 0.3)
  # Se is noisy enough that its tuned fraction rises (with the MAD constant
  # applied once; 0.4 sufficed only while the constant was doubled)
  noise <- c(Cu = 0.1, Zn = 0.1, Pb = 0.1, Se = 1)
  pairs <- do.call(rbind, lapply(names(el), function(e) data.frame(record_id = ids, element = e,
    value = el[[e]] * base * exp(stats::rnorm(150, 0, noise[[e]])), status = "exact")))
  lc <- pairs$element == "Se" & pairs$value < 0.25
  pairs$value[lc] <- 0.25; pairs$status[lc] <- "left"
  inp <- pmf_inputs(cohort, pairs, elements = names(el), censored = "interval")
  tu <- pmf_tune_uncertainty(inp, p = 1, n_iter = 2, n_starts = 1, max_iter = 300)
  ef <- tu$inputs$error_fraction[["Se"]]
  expect_gt(ef, 0.1)
  i <- tu$inputs$status[, "Se"] == "left"
  want <- sqrt((ef * tu$inputs$limits$upper[i, "Se"])^2 + (0.5 * tu$inputs$mdl[["Se"]])^2)
  expect_equal(unname(tu$inputs$s[i, "Se"]), unname(want))
})

test_that("a rebuilt scan point ends the share-range walk instead of being stepped over", {
  set.seed(3)
  F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15), ore = c(Ag = 5, Fe = 2000, Ti = 50, Cu = 400, Pb = 600))
  G <- cbind(stats::rlnorm(300, 0, 0.4), stats::rlnorm(300, -2, 1)); x <- G %*% F * exp(stats::rnorm(1500, 0, 0.05)); rownames(x) <- paste0("s", seq_len(nrow(x)))
  inp <- list(x = x, s = 0.1 * x + 0.01); fit <- pmf(inp$x, inp$s, p = 2, n_starts = 2)
  ore <- rownames(fit$profiles)[which.max(fit$profiles[, "Pb"])]
  r0 <- fit$profiles[ore, "Ag"] / fit$profiles[ore, "Pb"]
  mk <- function(mult, Q, swap) {
    Fm <- fit$profiles; Gm <- fit$contributions; Fm[ore, "Ag"] <- Fm[ore, "Ag"] * mult
    if (swap) { Fm <- Fm[2:1, ]; Gm <- Gm[, 2:1] }
    list(G = Gm, F = Fm, Q_robust = Q, converged = TRUE, iterations = 1L)
  }
  # multipliers 0, 0.5, 2: the point at 0.5 is rebuilt and 5% above the base Q
  Qs <- c(100.2, 105, 100.1); sw <- c(FALSE, TRUE, FALSE)
  local_mocked_bindings(.package = "geoCensor", .pmf_lapply = function(X, FUN, cores) lapply(seq_along(X), function(i)
    if (is.null(X[[i]])) mk(1, 100, FALSE) else mk(X[[i]]$r / r0, Qs[i - 1], sw[i - 1])))
  r <- pmf_share_range(inp, fit, factor = ore, element = "Ag", reference = "Pb", multipliers = c(0, 0.5, 2))
  base <- r$scan$share[r$scan$multiplier == 1]
  expect_equal(r$range[["low"]], base)          # the walk stops before the rebuilt point
  expect_true(r$open[["low"]])
  expect_gt(r$range[["high"]], base)
})
