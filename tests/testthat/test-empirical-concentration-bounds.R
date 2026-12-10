empirical_fixture <- function() {
  data.frame(detected_val = c(3, NA, NA), left_cen = c(FALSE, TRUE, FALSE),
    left_limit = c(NA, 2, NA), right_cen = c(FALSE, FALSE, TRUE),
    right_limit = c(NA, NA, 4), w = c(.2, .5, .3))
}

test_that("band bounds use entire containment and possible overlap at open limits", {
  x <- empirical_fixture()
  b <- censored_band_bounds(x, c(0, 1, 2, 3, 4, 5, Inf), "w")$bands
  expect_equal(b$fraction_lower, c(0, 0, 0, .2, 0, 0))
  expect_equal(b$fraction_upper, c(.5, .5, 0, .2, .3, .3))
  expect_equal(censored_band_bounds(x, c(0, 2, 4, Inf), "w")$bands$fraction_lower,
               c(.5, .2, .3))
  whole <- censored_band_bounds(x, c(0, Inf), "w")$bands
  expect_equal(whole$fraction_lower, 1)
  expect_equal(whole$fraction_upper, 1)
  # The point 3 is in [3,4), never [2,3); <2 cannot be in [2,3).
  expect_equal(b$n_upper, c(1, 1, 0, 1, 1, 1))
})

test_that("band ranges enclose all admissible allocations without double counting", {
  x <- empirical_fixture(); edges <- c(0, 1, 2, 3, 4, 5, Inf)
  bounds <- censored_band_bounds(x, edges, "w")$bands
  for (left in c(.01, .9, 1, 1.99)) for (right in c(4.001, 4.9, 5, 100)) {
    value <- c(3, left, right)
    actual <- vapply(seq_len(length(edges)-1L), function(j)
      sum(x$w[value >= edges[j] & value < edges[j+1L]]), numeric(1))
    expect_true(all(actual >= bounds$fraction_lower - 1e-14))
    expect_true(all(actual <= bounds$fraction_upper + 1e-14))
  }
  all_left <- x[2, ]
  expect_equal(censored_band_bounds(all_left, c(0, 2, Inf))$bands$n_lower, c(1, 0))
  expect_equal(censored_band_bounds(all_left, c(0, 2, Inf))$bands$n_upper, c(1, 0))
})

test_that("quantile endpoints bound every admissible empirical quantile", {
  x <- empirical_fixture(); p <- c(0, .1, .5, .6, .7, .9, 1)
  q <- censored_quantile_bounds(x, p, "w")$quantiles
  expect_equal(q$lower, c(0, 0, 0, 3, 3, 4, 4))
  expect_equal(q$upper, c(2, 2, 2, 3, 3, Inf, Inf))
  expect_equal(q$bound_status, c(rep("censoring_range",3),rep("identified",2),rep("unbounded",2)))
  literal_quantile <- function(value, mass, probability) {
    expanded <- rep(value, as.integer(round(mass * 10)))
    sorted <- sort(expanded)
    sorted[pmax(1, ceiling(probability * length(sorted)))]
  }
  for (left in c(.001, .9, 1.99)) for (right in c(4.01, 5, 100)) {
    actual <- literal_quantile(c(3,left,right),x$w,p)
    expect_true(all(actual >= q$lower - 1e-14))
    expect_true(all(actual <= q$upper + 1e-14))
  }
  repeated <- censored_quantile_bounds(x, c(.9,.1,.9), "w")$quantiles
  expect_equal(repeated$probability,c(.9,.1,.9))
  expect_equal(repeated$lower,c(4,0,4))
})

test_that("unusable or zero-weight inputs stay missing and methods stay visible", {
  x <- empirical_fixture(); x$amethod <- c("ES_SQ","MS_HF_UT",NA)
  out <- censored_band_bounds(x,c(0,2,Inf),"w")
  expect_equal(out$support$n_total,3)
  expect_equal(out$support$n_semiquantitative_used,1)
  expect_true(out$support$review_semiquantitative)
  expect_equal(censored_quantile_bounds(x,.5,"w")$support,out$support)
  x$left_limit[2] <- NA; x$w[3] <- 0
  expect_equal(censored_band_bounds(x,c(0,Inf),"w")$support$n_excluded,2)
  x$w[] <- 0
  b <- censored_band_bounds(x,c(0,1,Inf),"w")
  q <- censored_quantile_bounds(x,c(0,.5,1),"w")
  expect_true(all(is.na(b$bands$fraction_lower)))
  expect_true(all(is.na(q$quantiles$lower)))
  expect_true(all(is.na(q$quantiles$identified)))
  expect_true(all(q$quantiles$bound_status=="no_usable_data"))
  expect_equal(b$bands$n_lower,c(0,0))
  expect_equal(b$support$method_review_status,"no_usable_data")
  expect_equal(censored_band_bounds(x[FALSE,],c(0,Inf))$support$n_total,0)
})

test_that("bounds validate weights and boundaries and tolerate extreme finite weights", {
  x <- empirical_fixture()
  for (bad in list(c(0,1,1),c(0,Inf,Inf),c(-1,0),c(0,NA),1,numeric()))
    expect_error(censored_band_bounds(x,bad),"breaks")
  for (bad in list(c(-.1,.5),c(.5,Inf),NA_real_,numeric()))
    expect_error(censored_quantile_bounds(x,bad),"probs")
  expect_error(censored_band_bounds(x,c(0,Inf),"bad"),"weight column")
  x$w[1]<-NA;expect_error(censored_quantile_bounds(x,.5,"w"),"finite")
  x$w[1]<--1;expect_error(censored_band_bounds(x,c(0,Inf),"w"),"nonnegative")
  x<-empirical_fixture();ref<-censored_band_bounds(x,c(0,2,Inf),"w")$bands
  x$w<-x$w*1e300
  expect_equal(censored_band_bounds(x,c(0,2,Inf),"w")$bands,ref)
  x<-empirical_fixture();x$w[]<-1e308
  expect_equal(censored_quantile_bounds(x,c(.2,.5,.9),"w")$quantiles,
               censored_quantile_bounds(x,c(.2,.5,.9))$quantiles)
  names(x)[1:5]<-c("v","lf","ll","rf","rl")
  expect_equal(censored_band_bounds(x,c(0,Inf),NULL,"v","lf","ll","rf","rl")$bands$fraction_lower,1)
})

test_that("spatial cell weights preserve parent geometry and separate media", {
  x<-data.frame(record_id=letters[1:5],medium=c(rep("soil",4),"sediment"),
    x_m=c(0,1,2,30000,0),y_m=0)
  origins<-data.frame(dx=0,dy=0)
  z<-spatial_cell_weights(x,grid_origins=origins)
  expect_equal(z$weights$weight,c(rep(1/6,3),.5,1))
  expect_equal(z$origin_audit$occupied_parent_cells,c(1,2))
  x$source<-"A";x$target<-c(1,2,3,4,5);x$target_status<-"exact"
  p<-data.frame(record_id=x$record_id,element="Cu",value=x$target,status="exact")
  rank_fit<-spatial_rank_correlations(x,p,n_boot=0,min_pairs=3,min_sources=1)
  expect_equal(spatial_cell_weights(x)$weights,rank_fit$weights)
  x$record_id[1]<-x$record_id[2];expect_error(spatial_cell_weights(x),"unique")
  x$record_id<-letters[1:5];x$x_m[1]<-NA
  expect_error(spatial_cell_weights(x),"finite")
})

test_that("empirical quantiles retain exact count boundaries despite floating summation", {
  for (n in 2:60) {
    x <- data.frame(detected_val = seq_len(n), left_cen = FALSE,
      left_limit = NA_real_, right_cen = FALSE, right_limit = NA_real_)
    q <- censored_quantile_bounds(x, seq_len(n) / n)$quantiles
    expect_equal(q$lower, as.numeric(seq_len(n)))
    expect_equal(q$upper, as.numeric(seq_len(n)))
  }
  x <- data.frame(detected_val = 1:6, left_cen = FALSE,
    left_limit = NA_real_, right_cen = FALSE, right_limit = NA_real_)
  expect_equal(censored_quantile_bounds(x, c(5/6, 5/6 + 1e-12))$quantiles$lower,
    c(5, 6))
})

test_that("quantile boundary tolerance remains relative at small probabilities", {
  x <- data.frame(detected_val = 1:3, left_cen = FALSE,
    left_limit = NA_real_, right_cen = FALSE, right_limit = NA_real_,
    w = c(1e-25, 1, 1))
  expect_equal(censored_quantile_bounds(x, c(1e-26, 1e-20), "w")$quantiles$lower,
    c(1, 2))
})
