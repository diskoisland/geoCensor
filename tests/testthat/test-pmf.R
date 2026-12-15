sim_pmf <- function(n = 400, seed = 3, noise = 0.1) {
  set.seed(seed)
  F <- rbind(dust = c(Ag = 0.05, Fe = 30000, Ti = 3000, Cu = 20, Pb = 10, Zn = 50, Ca = 5000, Sr = 100),
             ore  = c(Ag = 5, Fe = 3000, Ti = 10, Cu = 300, Pb = 600, Zn = 900, Ca = 100, Sr = 5),
             carb = c(Ag = 0.01, Fe = 300, Ti = 5, Cu = 2, Pb = 2, Zn = 5, Ca = 150000, Sr = 1500))
  G <- cbind(rlnorm(n, 0, 0.4), rlnorm(n, -2, 1), rlnorm(n, -1, 0.8))
  x0 <- G %*% F
  s <- 0.1 * x0 + 0.001
  list(x = x0 * exp(rnorm(length(x0), 0, noise)), s = s, F = F, G = G)
}

test_that("pmf recovers known sources", {
  d <- sim_pmf()
  fit <- pmf(d$x, d$s, p = 3, n_starts = 3)
  expect_s3_class(fit, "geocensor_pmf")
  r <- stats::cor(d$G, fit$contributions)
  match <- apply(r, 1, which.max)
  expect_setequal(match, 1:3)                         # one fitted factor per true source
  expect_true(all(apply(r, 1, max) > 0.95))
  truth <- sweep(d$F * colSums(d$G), 2, colSums(d$F * colSums(d$G)), `/`) * 100
  # each element's main source; Q is nearly flat along some rotations, so
  # shares are recovered only approximately even with exact uncertainties
  main <- truth > 50
  expect_lt(max(abs(fit$percent_of_element[match, ][main] - truth[main])), 20)
  expect_true(all(fit$profiles >= 0) && all(fit$contributions >= 0))
  expect_equal(unname(colMeans(fit$contributions)), rep(1, 3), tolerance = 1e-10)
  expect_equal(unname(colSums(fit$percent_of_element)), rep(100, 8), tolerance = 1e-10)
  # with honest uncertainties Q is close to its expected value
  expect_gt(fit$Q_ratio, 0.8); expect_lt(fit$Q_ratio, 1.3)
  expect_equal(fit$Q_expected, 400 * 8 - 3 * (400 + 8))
})

test_that("fitted values and residuals are consistent", {
  d <- sim_pmf(n = 150)
  fit <- pmf(d$x, d$s, p = 3, n_starts = 2, robust = FALSE)
  res <- (d$x - fit$contributions %*% fit$profiles) / d$s
  expect_equal(unname(fit$scaled_residuals), unname(res), tolerance = 1e-10)
  expect_equal(fit$Q_true, sum(res^2), tolerance = 1e-10)
  expect_equal(fit$Q_robust, fit$Q_true, tolerance = 1e-6)  # no down-weighting when not robust
})

test_that("robust mode limits the pull of gross single-value outliers", {
  d <- sim_pmf(n = 300)
  bad <- d$x
  set.seed(7); cells <- cbind(sample(300, 15), sample(8, 15, TRUE))
  bad[cells] <- bad[cells] * 50
  clean <- pmf(d$x, d$s, p = 3, n_starts = 2)
  plain <- pmf(bad, d$s, p = 3, n_starts = 2, robust = FALSE)
  # The default linear-tail ranking (select = "Q_robust") keeps the clean
  # structure; here the lower-Huber start dedicates a factor to the
  # contaminated values, which is why it is not the default.
  rob <- pmf(bad, d$s, p = 3, n_starts = 2, robust = TRUE)
  hub <- pmf(bad, d$s, p = 3, n_starts = 2, robust = TRUE, select = "Q_huber")
  expect_lte(hub$Q_huber, rob$Q_huber)
  aligned <- function(f) {
    r <- stats::cor(clean$contributions, f$contributions)
    f$percent_of_element[apply(r, 1, which.max), ]
  }
  main <- clean$percent_of_element > 50
  dev_rob <- max(abs(aligned(rob)[main] - clean$percent_of_element[main]))
  dev_plain <- max(abs(aligned(plain)[main] - clean$percent_of_element[main]))
  expect_lt(dev_rob, 20)
  expect_lt(dev_rob, dev_plain)
  expect_lt(rob$Q_robust, rob$Q_true)
})

test_that("results are reproducible and leave the caller's RNG alone", {
  d <- sim_pmf(n = 120)
  set.seed(99); before <- .Random.seed
  a <- pmf(d$x, d$s, p = 2, n_starts = 2, seed = 5)
  expect_identical(.Random.seed, before)
  b <- pmf(d$x, d$s, p = 2, n_starts = 2, seed = 5)
  expect_identical(a$profiles, b$profiles)
  expect_equal(nrow(a$starts), 2)
  expect_output(print(a), "PMF, 2 factors, 120 samples x 8 elements")
})

test_that("weak elements get tripled uncertainty", {
  d <- sim_pmf(n = 120)
  w <- pmf(d$x, d$s, p = 3, n_starts = 1, weak = "Cu", robust = FALSE)
  s3 <- d$s; s3[, "Cu"] <- 3 * s3[, "Cu"]
  expect_equal(unname(w$scaled_residuals), unname((d$x - w$contributions %*% w$profiles) / s3),
               tolerance = 1e-10)
  expect_error(pmf(d$x, d$s, p = 3, weak = "Xx"), "Unknown weak")
})

test_that("bad input is refused", {
  d <- sim_pmf(n = 50)
  expect_error(pmf(d$x, d$s[-1, ], p = 2), "same shape")
  neg <- d$x; neg[1] <- -1
  expect_error(pmf(neg, d$s, p = 2), "non-negative")
  zero <- d$s; zero[1] <- 0
  expect_error(pmf(d$x, zero, p = 2), "positive")
  expect_error(pmf(d$x, d$s, p = 8), "from 1 to")
  expect_error(pmf(d$x, d$s, p = 1.5), "whole number")
  expect_error(pmf(d$x, d$s, p = 2, n_starts = 0), "n_starts")
  expect_error(pmf(d$x, d$s, p = 2, alpha = -1), "alpha")
  expect_error(pmf(d$x[1:2, ], d$s[1:2, ], p = 2), "Too few samples")
})

test_that("pmf_inputs applies the censoring and uncertainty rules", {
  cohort <- data.frame(record_id = sprintf("r%02d", 1:12), medium = rep(c("soil", "sediment"), 6),
                       target = c(0.2, 0.1, 0.3, 0.5, 0.05, 0.4, 0.6, 0.2, 0.3, 0.1, 0.2, 0.3),
                       target_status = c("exact", "exact", "exact", "exact", "left", rep("exact", 7)))
  el <- c("Cu", "Pb", "Zn")
  pairs <- expand.grid(record_id = cohort$record_id, element = el, stringsAsFactors = FALSE)
  set.seed(1); pairs$value <- round(runif(nrow(pairs), 5, 50)); pairs$status <- "exact"
  pairs$status[pairs$record_id == "r03" & pairs$element == "Pb"] <- "right"
  pairs$value[pairs$record_id == "r07" & pairs$element == "Zn"] <- NA
  pairs$status[pairs$record_id == "r07" & pairs$element == "Zn"] <- "missing"
  z <- pmf_inputs(cohort, pairs, min_exact_fraction = 0.9, error_fraction = 0.1)
  expect_s3_class(z, "geocensor_pmf_inputs")
  expect_identical(colnames(z$x), c("Ag", "Cu", "Pb", "Zn"))
  expect_false("r07" %in% rownames(z$x))                 # dropped: missing Zn
  expect_equal(nrow(z$x), 11)
  # nondetect: half the limit, uncertainty 5/6 of it; MDL capped by the exact values' 5th percentile
  expect_equal(z$x["r05", "Ag"], 0.025)
  expect_equal(z$s["r05", "Ag"], 5 / 6 * 0.05)
  expect_equal(unname(z$mdl["Ag"]), min(0.05, stats::quantile(cohort$target[-5], 0.05, names = FALSE)))
  # over-range: value kept, uncertainty equal to it
  expect_equal(z$s["r03", "Pb"], z$x["r03", "Pb"])
  # exact: sqrt((0.1 x)^2 + (MDL / 2)^2), MDL = smallest exact value when no nondetects
  cu <- z$x[, "Cu"]
  expect_equal(unname(z$mdl["Cu"]), min(pairs$value[pairs$element == "Cu"]))
  expect_equal(unname(z$s[, "Cu"]), unname(sqrt((0.1 * cu)^2 + (0.5 * z$mdl[["Cu"]])^2)))
  expect_true(all(z$signal_to_noise >= 0))
  expect_equal(unname(z$error_fraction), rep(0.1, 4))
  # medium selection and missing = "median"
  soil <- pmf_inputs(cohort, pairs, medium = "soil", min_exact_fraction = 0.8)
  expect_true(all(soil$medium == "soil"))
  med <- pmf_inputs(cohort, pairs, min_exact_fraction = 0.8, missing = "median")
  expect_equal(nrow(med$x), 12)
  expect_equal(med$s["r07", "Zn"], 4 * med$x["r07", "Zn"])
  # supplied limits and elements
  lim <- pmf_inputs(cohort, pairs, elements = c("Cu", "Zn"), mdl = c(Ag = 0.01, Cu = 1, Zn = 1))
  expect_identical(colnames(lim$x), c("Ag", "Cu", "Zn"))
  expect_equal(unname(lim$mdl), c(0.01, 1, 1))
  # the inputs feed pmf() directly
  expect_s3_class(pmf(z, p = 1, n_starts = 1, max_iter = 50), "geocensor_pmf")
})

test_that("pmf_inputs refuses ambiguous input", {
  ids <- letters[1:6]
  cohort <- data.frame(record_id = ids, medium = "soil", target = 1:6, target_status = "exact")
  pairs <- data.frame(record_id = rep(ids, 2), element = rep(c("Cu", "Pb"), each = 6),
                      value = 1:12, status = "exact")
  expect_error(pmf_inputs(cohort[, -4], pairs), "target_status")
  expect_error(pmf_inputs(rbind(cohort, cohort[1, ]), pairs), "unique")
  expect_error(pmf_inputs(cohort, rbind(pairs, pairs[1, ])), "repeated")
  expect_error(pmf_inputs(cohort, pairs, elements = "Cu"), "two companion")
  expect_error(pmf_inputs(cohort, pairs, medium = "sediment"), "No records")
  expect_error(pmf_inputs(cohort, pairs, elements = c("Cu", "Hg")), "No results for: Hg")
  expect_error(pmf_inputs(cohort, pairs, mdl = c(Ag = 1)), "mdl must")
  expect_error(pmf_inputs(cohort, pairs, error_fraction = 0), "positive")
  expect_error(pmf(pmf_inputs(cohort, pairs), cbind(1), p = 1), "not both")
  expect_error(pmf_inputs(cohort[1:3, ], pairs), "Too few complete samples")
})

test_that("a sample weight of 2 is the same as repeating the sample", {
  d <- sim_pmf(n = 80)
  set.seed(11)
  F0 <- d$F * runif(length(d$F), 0.7, 1.3); G0 <- d$G * runif(length(d$G), 0.7, 1.3)
  w <- rep(1, 80); w[1:10] <- 2
  a <- geoCensor:::.pmf_fit(d$x, d$s, 3, FALSE, 4, 3, 1e-12, w, start = list(G = G0, F = F0))
  dup <- c(1:80, 1:10)
  b <- geoCensor:::.pmf_fit(d$x[dup, ], d$s[dup, ], 3, FALSE, 4, 3, 1e-12, rep(1, 90),
                            start = list(G = G0[dup, ], F = F0))
  expect_equal(a$F, b$F, tolerance = 1e-10)
  expect_equal(a$G, b$G[1:80, ], tolerance = 1e-10)
  expect_equal(a$Q_robust, b$Q_robust, tolerance = 1e-10)
})

test_that("pmf weights shape the apportionment and are validated", {
  d <- sim_pmf(n = 200)
  w <- rep(1, 200); w[d$G[, 2] > stats::quantile(d$G[, 2], 0.9)] <- 0.05   # down-weight ore-rich samples
  u <- pmf(d$x, d$s, p = 3, n_starts = 2)
  wt <- pmf(d$x, d$s, p = 3, n_starts = 2, weights = w)
  expect_equal(mean(wt$weights), 1)
  expect_null(u$weights)
  ore_u <- max(u$percent_of_element[, "Pb"]); ore_w <- max(wt$percent_of_element[, "Pb"])
  expect_lt(ore_w, ore_u)                          # less of Pb attributed once ore-rich samples count less
  expect_equal(unname(colSums(wt$percent_of_element)), rep(100, 8), tolerance = 1e-10)
  expect_error(pmf(d$x, d$s, p = 3, weights = w[-1]), "one per sample")
  expect_error(pmf(d$x, d$s, p = 3, weights = replace(w, 1, 0)), "positive")
  expect_error(pmf(d$x, d$s, p = 3, cores = 0), "cores")
})

test_that("starts do not depend on the number of cores", {
  skip_on_os("windows")
  d <- sim_pmf(n = 120)
  a <- pmf(d$x, d$s, p = 3, n_starts = 3, cores = 1)
  b <- pmf(d$x, d$s, p = 3, n_starts = 3, cores = 2)
  expect_identical(a$profiles, b$profiles)
  expect_identical(a$starts, b$starts)
})

boot_setup <- function(n = 300) {
  d <- sim_pmf(n = n, seed = 5)
  set.seed(5)
  xy <- data.frame(record_id = sprintf("r%03d", seq_len(n)), x_m = runif(n, 0, 3e5), y_m = runif(n, 0, 3e5))
  rownames(d$x) <- xy$record_id; rownames(d$s) <- xy$record_id
  list(d = d, xy = xy, fit = pmf(d$x, d$s, p = 3, n_starts = 2))
}

test_that("the cell bootstrap matches factors and gives intervals around the base", {
  z <- boot_setup()
  bs <- pmf_bootstrap(list(x = z$d$x, s = z$d$s), z$fit, z$xy, cell_size = 40000, n_boot = 20)
  expect_s3_class(bs, "geocensor_pmf_bootstrap")
  expect_equal(bs$mapping$times_matched, rep(20L, 3))
  expect_true(all(bs$complete))
  expect_equal(dim(bs$percent), c(20L, 3L, 8L))
  expect_equal(nrow(bs$summary), 24)
  dom <- bs$summary[bs$summary$base > 50, ]           # each element's main factor
  expect_true(all(dom$lower <= dom$base + 1e-8 & dom$base <= dom$upper + 1e-8))
  expect_true(all(dom$upper - dom$lower < 15))
  # every replicate uses whole cells: drawn samples equal the cells' members
  geo <- geoCensor:::.sr_geometry(z$xy$x_m, z$xy$y_m, 40000, bs$grid_origins)
  b <- 1; o <- bs$draws$origin_id[b]
  k <- bs$draws$counts[[b]][geo$index[, o]]
  expect_equal(bs$replicates$samples[b], sum(k > 0))
  expect_equal(sum(bs$draws$counts[[b]]), length(geo$cell_keys[[o]]))
  expect_output(print(bs), "20 replicates, 40 km cells, 20 complete")
})

test_that("the cell bootstrap is reproducible and independent of cores", {
  skip_on_os("windows")
  z <- boot_setup(n = 150)
  inp <- list(x = z$d$x, s = z$d$s)
  set.seed(1); before <- .Random.seed
  a <- pmf_bootstrap(inp, z$fit, z$xy, cell_size = 50000, n_boot = 6, cores = 1, seed = 9)
  expect_identical(.Random.seed, before)
  b <- pmf_bootstrap(inp, z$fit, z$xy, cell_size = 50000, n_boot = 6, cores = 2, seed = 9)
  expect_identical(a$percent, b$percent)
  expect_identical(a$draws, b$draws)
})

test_that("the cell bootstrap refuses mismatched input", {
  z <- boot_setup(n = 120)
  inp <- list(x = z$d$x, s = z$d$s)
  expect_error(pmf_bootstrap(inp, list(), z$xy), "pmf\\(\\) result")
  expect_error(pmf_bootstrap(list(x = z$d$x[-1, ], s = z$d$s[-1, ]), z$fit, z$xy), "do not match")
  expect_error(pmf_bootstrap(inp, z$fit, z$xy[-1, ]), "1 samples have no coordinates")
  expect_error(pmf_bootstrap(inp, z$fit, z$xy[, -2]), "record_id, x_m and y_m")
  expect_error(pmf_bootstrap(inp, z$fit, z$xy, n_boot = 0), "n_boot")
  expect_error(pmf_bootstrap(inp, z$fit, z$xy, min_r = 1), "min_r")
})

test_that("pinning a profile entry is exact and its cost in Q is reported", {
  set.seed(3)
  F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
             ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
  G <- cbind(rlnorm(300, 0, 0.4), rlnorm(300, -2, 1))
  x <- G %*% F * exp(rnorm(1500, 0, 0.05)); rownames(x) <- paste0("s", seq_len(nrow(x)))
  inp <- list(x = x, s = 0.1 * x + 0.01)
  fit <- pmf(inp$x, inp$s, p = 2, n_starts = 2)
  ore <- rownames(fit$profiles)[which.max(fit$profiles[, "Pb"])]
  dust <- setdiff(rownames(fit$profiles), ore)
  hard <- pmf_constrained(inp, fit, stats::setNames(list("Ag"), ore))
  soft <- pmf_constrained(inp, fit, stats::setNames(list("Ag"), dust))
  expect_s3_class(hard, "geocensor_pmf_constrained")
  expect_identical(unname(hard$profiles$constrained[ore, "Ag"]), 0)      # exactly zero, not a penalty
  expect_identical(unname(soft$profiles$constrained[dust, "Ag"]), 0)
  expect_gt(hard$dQ_percent, 100)                 # Ag must sit in the ore factor
  expect_lt(abs(soft$dQ_percent), 0.5)            # a small Ag share in dust is rotationally free
  expect_equal(soft$Q_constrained - soft$Q_control, soft$dQ)
  qe <- hard$Q_by_element
  expect_equal(sum(qe$constrained) - sum(qe$control), hard$dQ, tolerance = 1e-6)
  expect_gt(qe$change_percent[qe$element == "Ag"], 1000)
  ag <- soft$moved[soft$moved$element == "Ag", ]
  expect_equal(sum(ag$constrained), 100, tolerance = 1e-8)
  expect_equal(ag$constrained[ag$factor == ore], 100, tolerance = 1e-8)
  # the control refit is the unconstrained solution again
  expect_equal(soft$Q_control, hard$Q_control)
  expect_output(print(soft), "held at zero: Q rises by")
  expect_false(soft$relabelled)
  expect_true(all(soft$factor_match$r_with_same_factor > 0.8))
  expect_identical(soft$factor_match$best_match, soft$factor_match$factor)
  expect_error(pmf_constrained(inp, fit, list(F9 = "Ag")), "named by factor")
  expect_error(pmf_constrained(inp, fit, stats::setNames(list("Hg"), ore)), "Unknown elements")
  expect_error(pmf_constrained(inp, fit, stats::setNames(list(colnames(x)), ore)), "every element")
  expect_error(pmf_constrained(list(x = x[-1, ], s = inp$s[-1, ]), fit, list(F1 = "Ag")), "do not match")
})

tune_setup <- function(n = 300) {
  set.seed(3)
  F <- rbind(dust = c(Ag = 0.05, Fe = 30000, Ti = 3000, Cu = 20, Pb = 10, Zn = 50),
             ore  = c(Ag = 5, Fe = 3000, Ti = 10, Cu = 300, Pb = 600, Zn = 900))
  G <- cbind(rlnorm(n, 0, 0.4), rlnorm(n, -2, 1))
  x0 <- G %*% F
  noise <- c(Ag = 0.1, Fe = 0.1, Ti = 0.1, Cu = 0.35, Pb = 0.1, Zn = 0.1)
  x <- x0 * exp(sweep(matrix(rnorm(length(x0)), nrow(x0)), 2, noise, `*`))
  dimnames(x) <- list(sprintf("r%03d", seq_len(n)), colnames(F))
  st <- matrix("exact", nrow(x), ncol(x), dimnames = dimnames(x))
  st[1:5, "Ag"] <- "left"
  s <- 0.1 * x; s[1:5, "Ag"] <- 5 / 6 * 2 * x[1:5, "Ag"]
  structure(list(x = x, s = s, status = st, mdl = stats::setNames(rep(1e-6, 6), colnames(x)),
                 error_fraction = stats::setNames(rep(0.1, 6), colnames(x)), rules = "test"),
            class = "geocensor_pmf_inputs")
}

test_that("tuning raises the error fraction of a noisier element only", {
  inp <- tune_setup()
  tu <- pmf_tune_uncertainty(inp, p = 2, n_starts = 2)
  expect_s3_class(tu, "geocensor_pmf_tuning")
  ef <- tu$inputs$error_fraction
  expect_gt(ef[["Cu"]], 0.25)                               # true noise 0.35
  expect_true(all(ef[c("Fe", "Ti", "Pb", "Zn")] < 0.2))
  expect_true(all(ef >= 0.1))                              # raise only
  h <- tu$history
  expect_equal(sort(unique(h$round)), 0:3)
  # The tuned element ends at unit spread; raise-only leaves the others at or
  # below 1 (before 1.3.1.9001 a doubled MAD constant pushed them to ~1).
  expect_lt(abs(h$spread[h$round == 3 & h$element == "Cu"] - 1), 0.05)
  expect_true(all(h$spread[h$round == 3] < 1.05))
  expect_lt(h$Q_ratio[h$round == 3][1], h$Q_ratio[h$round == 0][1])
  # nondetect uncertainties are kept; exact ones follow the formula
  expect_equal(tu$inputs$s[1:5, "Ag"], inp$s[1:5, "Ag"])
  expect_equal(unname(tu$inputs$s[6:20, "Cu"]), unname(sqrt((ef[["Cu"]] * inp$x[6:20, "Cu"])^2 + (0.5e-6)^2)))
  # tuned inputs feed pmf() and the fit stored is the one with the final uncertainties
  expect_equal(tu$fit$Q_ratio, h$Q_ratio[h$round == 3][1])
  expect_s3_class(pmf(tu$inputs, p = 2, n_starts = 1, max_iter = 50), "geocensor_pmf")
  expect_output(print(tu), "round 3: Q/Qexp")
})

test_that("tuning options and validation", {
  inp <- tune_setup(n = 150)
  both <- pmf_tune_uncertainty(inp, p = 2, n_iter = 2, inflate_only = FALSE, n_starts = 1)
  expect_true(any(both$inputs$error_fraction < 0.1))      # lowering allowed
  sub <- pmf_tune_uncertainty(inp, p = 2, n_iter = 1, subset = "Fe", max_error_fraction = 0.2, n_starts = 1)
  expect_identical(colnames(sub$inputs$x), c("Ag", "Ti", "Cu", "Pb", "Zn"))
  expect_true(all(sub$inputs$error_fraction <= 0.2))
  expect_match(sub$inputs$rules[length(sub$inputs$rules)], "Dropped: Fe")
  expect_error(pmf_tune_uncertainty(list(x = 1), p = 2), "pmf_inputs")
  expect_error(pmf_tune_uncertainty(inp, p = 2, n_iter = 0), "n_iter")
  expect_error(pmf_tune_uncertainty(inp, p = 2, subset = "Hg"), "Unknown elements")
  expect_error(pmf_tune_uncertainty(inp, p = 2, subset = c("Fe", "Ti", "Cu", "Pb")), "three elements")
  expect_error(pmf_tune_uncertainty(inp, p = 2, max_error_fraction = 0), "max_error_fraction")
})

test_that("extrapolation reaches the same fit in fewer sweeps and keeps pinned zeros", {
  d <- sim_pmf(n = 300)
  set.seed(1); a <- geoCensor:::.pmf_fit(d$x, d$s, 3, TRUE, 4, 3000, 1e-9, accelerate = FALSE)
  set.seed(1); b <- geoCensor:::.pmf_fit(d$x, d$s, 3, TRUE, 4, 3000, 1e-9, accelerate = TRUE)
  expect_true(a$converged && b$converged)
  expect_equal(b$Q_robust, a$Q_robust, tolerance = 1e-4)
  expect_lt(b$iterations, a$iterations)
  expect_gt(b$accepted_steps, 0)
  zero <- matrix(FALSE, 3, 8); zero[2, 1] <- TRUE
  set.seed(2); z <- geoCensor:::.pmf_fit(d$x, d$s, 3, TRUE, 4, 500, 1e-8, zero = zero)
  expect_identical(unname(z$F[2, 1]), 0)
  set.seed(3); tr <- geoCensor:::.pmf_fit(d$x, d$s, 3, FALSE, 4, 200, 1e-12, trace = TRUE)
  expect_true(all(diff(tr$path) <= 1e-8 * tr$path[-1]))   # Q never rises (non-robust)
})

cv_setup <- function(n = 400) {
  set.seed(3)
  F <- rbind(dust = c(Ag = 0.05, Fe = 30000, Ti = 3000, Cu = 20, Pb = 10, Zn = 50, Ca = 5000, Sr = 100),
             ore  = c(Ag = 5, Fe = 3000, Ti = 10, Cu = 300, Pb = 600, Zn = 900, Ca = 100, Sr = 5),
             carb = c(Ag = 0.01, Fe = 300, Ti = 5, Cu = 2, Pb = 2, Zn = 5, Ca = 150000, Sr = 1500))
  F <- cbind(F, F[, c("Fe", "Ti", "Pb", "Zn", "Ca", "Sr")] * matrix(stats::runif(18, 0.5, 2), 3))
  colnames(F)[9:14] <- c("Mn", "V", "Bi", "Cd", "Mg", "Ba")
  xy <- data.frame(record_id = sprintf("r%03d", seq_len(n)), x_m = stats::runif(n, 0, 4e5), y_m = stats::runif(n, 0, 4e5))
  G <- cbind(stats::rlnorm(n, 0, 0.4), stats::rlnorm(n, -2, 1), stats::rlnorm(n, -1, 0.8))
  x0 <- G %*% F
  x <- x0 * exp(stats::rnorm(length(x0), 0, 0.1)); rownames(x) <- xy$record_id
  list(inp = list(x = x, s = 0.1 * x0), xy = xy)
}

test_that("cell-blocked cross-validation finds the true number of factors", {
  z <- cv_setup()
  cv <- pmf_cv(z$inp, z$xy, p = 2:5, folds = 4, cell_size = 50000)
  expect_s3_class(cv, "geocensor_pmf_cv")
  expect_equal(nrow(cv$scores), 16)
  expect_equal(cv$summary$p[cv$summary$best], 3L)
  expect_equal(cv$summary$p[cv$summary$one_se], 3L)
  expect_lt(cv$summary$mean[cv$summary$p == 3], 2)          # close to the uncertainty level
  # whole cells are held out together
  cell <- paste(floor(z$xy$x_m / 50000), floor(z$xy$y_m / 50000))
  expect_true(all(tapply(cv$folds, cell, function(f) length(unique(f))) == 1))
  expect_setequal(unique(cv$element_groups), 1:4)
  expect_output(print(cv), "p =  3: score")
})

test_that("cross-validation is reproducible and validates input", {
  skip_on_os("windows")
  z <- cv_setup(n = 200)
  set.seed(5); before <- .Random.seed
  a <- pmf_cv(z$inp, z$xy, p = 2:3, folds = 3, cell_size = 60000, seed = 4, cores = 1)
  expect_identical(.Random.seed, before)
  b <- pmf_cv(z$inp, z$xy, p = 2:3, folds = 3, cell_size = 60000, seed = 4, cores = 2)
  expect_identical(a$scores, b$scores)
  expect_error(pmf_cv(z$inp, z$xy, p = 12), "smaller than the number of elements")
  expect_error(pmf_cv(z$inp, z$xy, p = 2, folds = 1), "at least 2")
  expect_error(pmf_cv(z$inp, z$xy, p = 2, element_folds = 1), "element_folds")
  expect_error(pmf_cv(z$inp, z$xy[-1, ], p = 2), "no coordinates")
  expect_error(pmf_cv(z$inp, z$xy, p = 2, folds = 3, cell_size = 1e7), "Fewer occupied cells")
})

range_setup <- function() {
  set.seed(3)
  F <- rbind(dust = c(Ag = 0.1, Fe = 30000, Ti = 3000, Cu = 20, Pb = 15),
             ore  = c(Ag = 5,   Fe = 2000,  Ti = 50,   Cu = 400, Pb = 600))
  G <- cbind(stats::rlnorm(300, 0, 0.4), stats::rlnorm(300, -2, 1))
  x <- G %*% F * exp(stats::rnorm(1500, 0, 0.05)); rownames(x) <- paste0("s", seq_len(nrow(x)))
  inp <- list(x = x, s = 0.1 * x + 0.01)
  fit <- pmf(inp$x, inp$s, p = 2, n_starts = 2)
  list(inp = inp, fit = fit,
       ore = rownames(fit$profiles)[which.max(fit$profiles[, "Pb"])],
       dust = rownames(fit$profiles)[which.max(fit$profiles[, "Ti"])])
}

test_that("a ratio constraint is exact and scale-free", {
  z <- range_setup()
  k <- match(z$dust, rownames(z$fit$profiles))
  rt <- list(k = k, e = 5L, ref = 3L, r = 0.002)                # Pb tied to Ti
  f <- geoCensor:::.pmf_fit(z$inp$x, z$inp$s, 2, TRUE, 4, 500, 1e-9,
                            start = list(G = z$fit$contributions, F = z$fit$profiles), ratio = rt)
  expect_equal(unname(f$F[k, 5] / f$F[k, 3]), 0.002, tolerance = 1e-12)
})

test_that("the share range is tight where the data decide and wide where they do not", {
  z <- range_setup()
  tight <- pmf_share_range(z$inp, z$fit, factor = z$ore, element = "Ag")
  loose <- pmf_share_range(z$inp, z$fit, factor = z$dust, element = "Pb")
  expect_s3_class(tight, "geocensor_pmf_share_range")
  expect_lt(diff(tight$range), 5)
  expect_gt(diff(loose$range), 5)
  expect_true(loose$range[["low"]] <= loose$base_share && loose$base_share <= loose$range[["high"]])
  expect_identical(loose$reference, "Ti")                       # largest share in dust other than Pb
  sc <- tight$scan
  expect_equal(sc$Q_rise_percent[sc$multiplier == 1], 0)
  expect_equal(sc$share[sc$multiplier == 0], 0)
  expect_true(all(sc$Q_rise_percent[sc$multiplier != 1] > -1e-6))
  expect_output(print(loose), "tied to Ti")
  expect_error(pmf_share_range(z$inp, z$fit, "F9", "Ag"), "factor must be")
  expect_error(pmf_share_range(z$inp, z$fit, z$ore, "Hg"), "element must be")
  expect_error(pmf_share_range(z$inp, z$fit, z$ore, "Ag", reference = "Ag"), "reference must be")
  expect_error(pmf_share_range(z$inp, z$fit, z$ore, "Ag", threshold = 0), "threshold")
})

cens_setup <- function(frac = 0.6) {
  set.seed(21)
  F <- rbind(a = c(Fe = 30000, Ti = 3000, Cs = 5, Pb = 15, Se = 0.2),
             b = c(Fe = 2000, Ti = 50, Cs = 0.5, Pb = 600, Se = 4))
  G <- cbind(stats::rlnorm(400, 0, 0.3), stats::rlnorm(400, -3, 1))
  x <- G %*% F * exp(stats::rnorm(2000, 0, 0.05)); dimnames(x) <- list(1:400, colnames(F))
  L <- stats::quantile(x[, "Se"], frac); lc <- x[, "Se"] < L
  xi <- x; xi[lc, "Se"] <- L / 2
  lo <- hi <- xi; lo[lc, "Se"] <- 0; hi[lc, "Se"] <- L
  s <- 0.1 * x; s[lc, "Se"] <- 0.1 * L
  list(x = x, xi = xi, s = s, lims = list(lower = lo, upper = hi), lc = lc, L = L)
}

test_that("interval censoring lowers the objective every sweep and ignores placeholder values", {
  z <- cens_setup()
  set.seed(1)
  f <- geoCensor:::.pmf_fit(z$xi, z$s, 2, TRUE, 4, 300, 1e-12, lims = z$lims, trace = TRUE)
  expect_true(all(diff(f$path) <= 1e-9 * abs(f$path[-1])))
  x2 <- z$xi; x2[z$lc, "Se"] <- z$L / 7                     # a different placeholder inside the interval
  a <- pmf(z$xi, z$s, p = 2, n_starts = 2, limits = z$lims)
  b <- pmf(x2, z$s, p = 2, n_starts = 2, limits = list(lower = z$lims$lower,
           upper = z$lims$upper))
  expect_equal(a$Q_robust, b$Q_robust, tolerance = 1e-3)
  expect_equal(a$censored, sum(z$lc))
  expect_output(print(a), "Censored values fitted as intervals")
  r <- a$scaled_residuals[z$lc, "Se"]
  fitted <- (a$contributions %*% a$profiles)[z$lc, "Se"]
  expect_equal(unname(r[fitted <= z$L]), rep(0, sum(fitted <= z$L)))   # inside the interval: no misfit
  pred <- (a$contributions %*% a$profiles)[z$lc, "Se"]
  expect_lt(abs(mean(log(pred / z$x[z$lc, "Se"]))), 0.15)        # hidden values recovered
})

test_that("limits are validated", {
  z <- cens_setup()
  expect_error(pmf(z$xi, z$s, p = 2, limits = list(lower = z$lims$lower)), "list\\(lower, upper\\)")
  bad <- z$lims; bad$upper[1, 1] <- bad$lower[1, 1] / 2
  expect_error(pmf(z$xi, z$s, p = 2, limits = bad), "upper >= lower")
  bad <- z$lims; bad$lower[1, 1] <- bad$upper[1, 1] <- z$xi[1, 1] * 2
  expect_error(pmf(z$xi, z$s, p = 2, limits = bad), "must equal x")
  ex <- list(lower = z$x, upper = z$x)
  expect_equal(pmf(z$x, z$s, p = 2, n_starts = 1, limits = ex)$censored, 0L)
})

test_that("pmf_inputs builds intervals, and the refitting helpers carry them", {
  set.seed(4)
  ids <- as.character(1:150)
  base <- stats::rlnorm(150, 0, 0.5)
  cohort <- data.frame(record_id = ids, medium = "soil", target = 0.1 * base, target_status = "exact")
  el <- c(Cu = 20, Zn = 60, Pb = 15, Se = 0.3)
  pairs <- do.call(rbind, lapply(names(el), function(e) data.frame(record_id = ids, element = e,
    value = el[[e]] * base * exp(stats::rnorm(150, 0, 0.1)), status = "exact")))
  se <- pairs$element == "Se"; lc <- se & pairs$value < 0.25
  pairs$value[lc] <- 0.25; pairs$status[lc] <- "left"
  pairs <- pairs[!(pairs$element == "Cu" & pairs$record_id == "7"), ]          # one missing value
  inp <- pmf_inputs(cohort, pairs, elements = names(el), censored = "interval", missing = "median")
  expect_false(is.null(inp$limits))
  expect_equal(unname(inp$limits$upper[inp$status[, "Se"] == "left", "Se"]), rep(0.25, sum(lc)))
  expect_equal(unname(inp$limits$lower["7", "Cu"]), 0); expect_equal(unname(inp$limits$upper["7", "Cu"]), Inf)
  expect_match(paste(inp$rules, collapse = " "), "intervals")
  sub <- pmf_inputs(cohort, pairs, elements = names(el), missing = "median")
  expect_null(sub$limits)
  fit <- pmf(inp, p = 2, n_starts = 2)
  expect_gt(fit$censored, 0)
  coords <- data.frame(record_id = ids, x_m = stats::runif(150, 0, 2e5), y_m = stats::runif(150, 0, 2e5))
  bt <- pmf_bootstrap(inp, fit, coords, n_boot = 3, max_iter = 100)
  expect_s3_class(bt, "geocensor_pmf_bootstrap")
  k <- rownames(fit$profiles)[which.min(fit$profiles[, "Se"] / fit$profiles[, "Pb"])]
  ct <- suppressWarnings(pmf_constrained(inp, fit, zero = stats::setNames(list("Se"), k), max_iter = 200))
  expect_true(ct$dQ_percent >= -1e-6)
  cv <- pmf_cv(inp, coords, p = 1, folds = 2, element_folds = 2, cell_size = 50000, max_iter = 100)
  expect_true(all(is.finite(cv$scores$score)))
  tu <- pmf_tune_uncertainty(inp, p = 2, n_iter = 1, n_starts = 1, max_iter = 200)
  expect_equal(dim(tu$inputs$limits$lower), dim(tu$inputs$x))
  expect_gt(tu$fit$censored, 0)
})

test_that("pmf_cv accepts weak elements and scores them with tripled uncertainty", {
  set.seed(8)
  F <- rbind(a = c(Fe = 300, Ti = 30, Cu = 2, Pb = 1, Zn = 5), b = c(Fe = 20, Ti = 1, Cu = 40, Pb = 60, Zn = 90))
  G <- cbind(stats::rlnorm(240, 0, 0.3), stats::rlnorm(240, -1, 0.8))
  x <- G %*% F * exp(stats::rnorm(1200, 0, 0.05)); dimnames(x) <- list(1:240, colnames(F))
  inp <- list(x = x, s = 0.1 * x)
  coords <- data.frame(record_id = rownames(x), x_m = stats::runif(240, 0, 2e5), y_m = stats::runif(240, 0, 2e5))
  a <- pmf_cv(inp, coords, p = 1, folds = 2, element_folds = 2, cell_size = 50000, max_iter = 200)
  b <- pmf_cv(inp, coords, p = 1, folds = 2, element_folds = 2, cell_size = 50000, max_iter = 200, weak = "Zn")
  expect_false(isTRUE(all.equal(a$scores$score, b$scores$score)))
  expect_error(pmf_cv(inp, coords, p = 1, folds = 2, element_folds = 2, cell_size = 50000, weak = "Hg"), "Unknown weak")
})

test_that("the share range counts every scan point passed, not only where Q crosses", {
  # Shares peak at x1.25 and fall again before Q crosses the threshold (as for Ag in the 7-factor model).
  scan <- data.frame(multiplier = c(0, 0.25, 0.5, 0.75, 0.9, 1, 1.1, 1.25, 1.5, 2, 3),
                     share = c(0, 12.6, 35.9, 49.7, 54.2, 57.0, 58.6, 59.8, 59.6, 56.2, 53.1),
                     Q_rise_percent = c(0.008, 1.323, 0.532, 0.097, 0.013, 0, 0.008, 0.047, 0.145, 0.324, 0.578),
                     rebuilt = c(TRUE, rep(FALSE, 10)))
  r <- geoCensor:::.pmf_range_from_scan(scan, 0.5)
  expect_equal(r$range[["high"]], 59.8)
  expect_equal(r$range[["low"]], 35.9 + (0.5 - 0.532) / (0.097 - 0.532) * (49.7 - 35.9))
  expect_false(any(r$open))
  expect_true(r$range[["low"]] <= 57 && 57 <= r$range[["high"]])
  # A walk that runs out of points without crossing leaves that end open.
  scan2 <- scan; scan2$Q_rise_percent[scan2$multiplier > 1] <- 0.01
  # max 59.8 is interior, but the walk never crossed the threshold, so the path beyond x3 is unexplored: open
  expect_true(geoCensor:::.pmf_range_from_scan(scan2, 0.5)$open[["high"]])
  scan3 <- scan; scan3$share[scan3$multiplier > 1] <- c(58, 59, 60, 61, 62); scan3$Q_rise_percent[scan3$multiplier > 1] <- 0.01
  r3 <- geoCensor:::.pmf_range_from_scan(scan3, 0.5)
  expect_equal(r3$range[["high"]], 62); expect_true(r3$open[["high"]])
})
