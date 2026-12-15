rank_fixture <- function() {
  cohort <- data.frame(record_id = sprintf("%03d", 1:12), medium = "soil",
    source = rep(c("A", "B"), 6),
    x_m = c(1000, 1000, 13000, 13000, 23000, 23000, 33000, 33000,
            43000, 43000, 53000, 53000), y_m = rep(c(1000, 11000), 6),
    target = c(1, 1, 2, 2, 3, 5, 5, 7, 8, 9, 9, 12),
    target_status = "exact", stringsAsFactors = FALSE)
  pairs <- data.frame(record_id = cohort$record_id, element = "Cu",
    value = c(2, 4, 3, 3, 6, 8, 7, 7, 8, 12, 10, 9), status = "exact")
  list(cohort = cohort, pairs = pairs,
       origins = data.frame(dx = c(0, 10000), dy = c(0, 10000)))
}

rank_run <- function(x, ...) spatial_rank_correlations(x$cohort, x$pairs,
  grid_origins = x$origins, min_pairs = 3, min_sources = 2, min_cells = 2, ...)

test_that("ordinary-rank weighting has the specified tied-rank definition", {
  x <- c(1, 1, 3, 6, 9); y <- c(4, 2, 5, 5, 8); w <- c(1, 2, 3, 4, 5)
  rx <- rank(x); ry <- rank(y); wn <- w/sum(w)
  dx <- rx-sum(wn*rx); dy <- ry-sum(wn*ry)
  reference <- sum(wn*dx*dy)/sqrt(sum(wn*dx^2)*sum(wn*dy^2))
  expect_equal(weighted_rank_correlation(x,y,w),reference,tolerance=1e-14)
  expect_equal(weighted_rank_correlation(x,y),cor(x,y,method="spearman"),tolerance=1e-14)
  expect_equal(weighted_rank_correlation(x,y,w*1e100),reference,tolerance=1e-14)
  expect_true(is.na(weighted_rank_correlation(rep(1,5),y,w)))
  expect_true(is.na(weighted_rank_correlation(x,y,w*0)))
  expect_error(weighted_rank_correlation(c(1,NA),c(1,2)),"finite")
  expect_error(weighted_rank_correlation(matrix(x),y),"vectors")
  expect_error(weighted_rank_correlation(x,y,-w),"nonnegative")
})

test_that("explicit projected grids reproduce manual equal-cell weights", {
  x <- rank_fixture(); r <- rank_run(x,n_boot=0)
  manual <- numeric(nrow(x$cohort))
  for(o in 1:2){
    keys <- paste(floor((x$cohort$x_m-x$origins$dx[o])/20000),
      floor((x$cohort$y_m-x$origins$dy[o])/20000),sep=":")
    n <- table(keys);manual <- manual+1/(2*length(n)*as.numeric(n[keys]))
  }
  expect_equal(r$weights$weight,manual/sum(manual),tolerance=1e-14)
  expect_identical(r$weights$record_id,x$cohort$record_id)
  expect_true(all(r$intervals$interval_status=="not_requested"))
  # A fractional change in the coordinate origin changes these explicitly fixed
  # partitions; silently recentering the coordinates would defeat this check.
  y <- x;y$cohort$x_m <- y$cohort$x_m+7000
  s <- rank_run(y,n_boot=0)
  expect_false(isTRUE(all.equal(r$weights$weight,s$weights$weight)))
})

test_that("saved whole-cell draws agree with literal replicated-row ranks", {
  x <- rank_fixture();r <- rank_run(x,n_boot=23,seed=13,batch_size=4)
  d <- r$cell_draws$groups$soil
  expect_setequal(d$origin_id,1:2)
  literal <- vapply(seq_along(d$origin_id),function(b){
    o <- d$origin_id[b]
    keys <- paste(floor((x$cohort$x_m-x$origins$dx[o])/20000),
      floor((x$cohort$y_m-x$origins$dy[o])/20000),sep=":")
    counts <- d$counts[[b]][match(keys,d$cell_keys[[o]])]
    ix <- rep(seq_len(nrow(x$cohort)),counts)
    weighted_rank_correlation(x$cohort$target[ix],x$pairs$value[ix],r$weights$weight[ix])
  },numeric(1))
  expect_equal(r$bootstrap_coefficients$weighted_rs,literal,tolerance=1e-12)
  expect_equal(unname(quantile(literal,c(.025,.975),type=7)),
    unname(unlist(r$intervals[c("lower_95","upper_95")])),tolerance=1e-12)
  replay <- rank_run(x,n_boot=23,seed=999,cell_draws=r$cell_draws,batch_size=7)
  expect_equal(replay$bootstrap_coefficients$weighted_rs,literal,tolerance=1e-12)
  # Stored cell-key order is not an analytical choice.
  reversed <- r$cell_draws
  reversed$groups$soil$cell_keys <- lapply(d$cell_keys,rev)
  reversed$groups$soil$counts <- lapply(d$counts,rev)
  other <- rank_run(x,n_boot=23,cell_draws=reversed)
  expect_equal(other$bootstrap_coefficients$weighted_rs,literal,tolerance=1e-12)
  fixed <- rank_run(x,n_boot=9,seed=13,bootstrap_origin="fixed",fixed_origin=2)
  expect_true(all(fixed$cell_draws$groups$soil$origin_id==2L))
})

test_that("numerical pairs and censor percentages have distinct denominators", {
  x <- rank_fixture()
  x$cohort$target_status[1] <- "left"
  x$pairs$status[2:5] <- c("left","right","ambiguous","missing")
  before <- serialize(x,NULL)
  r <- rank_run(x,n_boot=0)
  a <- r$coefficients
  expect_equal(a$n_pairs,7)
  expect_equal(a$companion_censored,2)
  expect_equal(a$companion_censored_percent,100*2/9)
  expect_equal(a$target_censored_records,1)
  expect_equal(a$other_pair_exclusions,2)
  expect_equal(a$n_pairs+a$companion_censored+a$target_censored_records+
    a$target_other_excluded+a$other_pair_exclusions,12)
  expect_identical(serialize(x,NULL),before)
  x$cohort$target_status[] <- "left"
  unavailable <- rank_run(x,n_boot=5)
  expect_equal(unavailable$coefficients$n_pairs,0)
  expect_true(is.na(unavailable$coefficients$weighted_rs))
  expect_true(is.na(unavailable$coefficients$companion_censored_percent))
  expect_true(is.na(unavailable$intervals$lower_95))
  expect_identical(unavailable$intervals$interval_status,"not_display_supported")
})

test_that("parent-frame cell draws include cells without a numerical companion", {
  x <- rank_fixture();x$pairs$status[10:12] <- "missing"
  r <- rank_run(x,n_boot=11,seed=2)
  expect_equal(r$origin_audit$occupied_parent_cells,c(3,8))
  for(b in seq_len(11)){
    d <- r$cell_draws$groups$soil;o <- d$origin_id[b]
    expect_equal(sum(d$counts[[b]]),length(d$cell_keys[[o]]))
  }
  y <- x;y$cohort$x_m[] <- 0;y$cohort$y_m[] <- 0
  no_interval <- rank_run(y,n_boot=11)
  expect_true(no_interval$coefficients$display_supported)
  expect_identical(no_interval$intervals$interval_status,"insufficient_occupied_cells")
  expect_true(is.na(no_interval$intervals$upper_95))
})

test_that("draws are shared across elements and caller RNG state is preserved", {
  x <- rank_fixture()
  twice <- x$pairs;twice$element <- "Zn";twice$value <- twice$value*10
  x$pairs <- rbind(x$pairs,twice)
  set.seed(743);before <- .Random.seed;kind <- RNGkind()
  r <- rank_run(x,n_boot=12,seed=81)
  expect_identical(.Random.seed,before)
  expect_identical(RNGkind(),kind)
  a <- r$bootstrap_coefficients
  expect_equal(a$weighted_rs[a$element=="Cu"],a$weighted_rs[a$element=="Zn"])
  repeat_run <- rank_run(x,n_boot=12,seed=81)
  expect_identical(r$cell_draws,repeat_run$cell_draws)
  expect_equal(r$bootstrap_coefficients,repeat_run$bootstrap_coefficients)
})

test_that("invalid lineage, geometry and supplied counts fail explicitly", {
  x <- rank_fixture();bad <- x;bad$cohort$record_id[2] <- bad$cohort$record_id[1]
  expect_error(rank_run(bad,n_boot=0),"unique")
  bad <- x;bad$pairs <- rbind(bad$pairs,bad$pairs[1,])
  expect_error(rank_run(bad,n_boot=0),"reconciliation")
  bad <- x;bad$pairs$record_id[1] <- "not-in-frame"
  expect_error(rank_run(bad,n_boot=0),"belong")
  bad <- x;bad$pairs$status[1] <- NA
  expect_error(rank_run(bad,n_boot=0),"explicit")
  bad <- x;bad$cohort$x_m[1] <- NA
  expect_error(rank_run(bad,n_boot=0),"coordinates")
  bad <- x;bad$origins <- bad$origins[c(1,1),]
  expect_error(rank_run(bad,n_boot=0),"unique")
  r <- rank_run(x,n_boot=8,seed=1)
  broken <- r$cell_draws;broken$groups$soil$counts[[1]][1] <- -1L
  expect_error(rank_run(x,n_boot=8,cell_draws=broken),"multiplicities")
  broken <- r$cell_draws;broken$groups$soil$cell_keys[[1]][1] <- "999:999"
  expect_error(rank_run(x,n_boot=8,cell_draws=broken),"cell keys")
  expect_error(rank_run(x,n_boot=8,min_valid_boot=9),"exceeds")
})
