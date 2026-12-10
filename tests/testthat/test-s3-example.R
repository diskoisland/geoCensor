test_that("installed native R S3 example saves replayable synthetic results", {
  root <- tempfile("native_s3_");dir.create(root)
  out <- file.path(root,"first")
  run <- run_analysis_example("s3_ag_associations.R",c(out,"--n-boot=7"))
  expect_equal(run$status,0L,info=paste(run$log,collapse="\n"))
  if(run$status!=0L)return(invisible(NULL))
  result <- readRDS(file.path(out,"analysis.rds"))
  input <- readRDS(file.path(out,"inputs.rds"))
  expect_identical(input$provenance$data_kind,"simulated")
  expect_equal(result$input_audit$cohort_records,1280)
  expect_true(all(result$intervals$valid_replicates[result$coefficients$display_supported]==7))
  expect_true(file.exists(file.path(out,"Figure_S3_part1.png")))
  expect_true(file.exists(file.path(out,"output_manifest.csv")))
  prov <- readRDS(file.path(out,"provenance.rds"))
  expect_identical(prov$reference_weight_check$status,"not_run")
  expect_identical(prov$reference_weight_check$reason,"reference_column_absent")
  expect_true(any(grepl("Reference weight check: not_run",run$log,fixed=TRUE)))
  expect_true(file.exists(file.path(out,"Figure_S3_methods.txt")))
  expect_true(file.exists(file.path(out,"Figure_S3_display_policy.rds")))
  expect_true(any(grepl("both soil and sediment",readLines(file.path(out,"Figure_S3_caption.txt")),fixed=TRUE)))
  before <- tools::md5sum(list.files(out,full.names=TRUE))
  again <- run_analysis_example("s3_ag_associations.R",c(out,"--n-boot=7"))
  expect_true(again$status!=0L)
  expect_identical(tools::md5sum(list.files(out,full.names=TRUE)),before)
  replay <- file.path(root,"replay")
  run <- run_analysis_example("s3_ag_associations.R",c(replay,"--n-boot=7",
    paste0("--input=",file.path(out,"inputs.rds")),
    paste0("--draws=",file.path(out,"cell_draws.rds"))))
  expect_equal(run$status,0L,info=paste(run$log,collapse="\n"))
  if(run$status==0L){
    actual <- readRDS(file.path(replay,"analysis.rds"))
    expect_equal(actual$coefficients,result$coefficients)
    expect_equal(actual$bootstrap_coefficients,result$bootstrap_coefficients)
  }
})

s3_test_functions <- function() {
  script <- system.file("examples","s3_ag_associations.R",package="geoCensor")
  if(!nzchar(script))script <- testthat::test_path("..","..","inst","examples","s3_ag_associations.R")
  e <- new.env(parent=globalenv());sys.source(script,e);e
}

s3_test_ledgers <- function() {
  cohort <- data.frame(source_chem_row=1:8,medium=rep(c("soil","sediment"),each=4),
    project_label=rep(c("A","B"),4),x_m=(1:8)*20000,y_m=0,
    value_or_actual_bound_mgkg=c(.1,.2,.3,.4,.1,.2,.3,.4),kind=c(0,0,0,0,1,0,0,0),
    original_qualifier=c("","","","","<","","",""),original_field="000123")
  pairs <- data.frame(Ag_source_row=c(rep(1:8,2),99),
    element=c(rep("Cu",8),rep("Zn",8),"Cu"),metal_value_or_bound_mgkg=1,
    metal_kind=c(1,rep(0,16)),pair_status="selected_unique",Ag_context_unambiguous=TRUE,
    original_qualifier=c("<",rep("",16)),candidate_count=1L)
  list(format="reviewed_source_ledger",cohort=cohort,pairs=pairs,
       provenance=list(original_marker="retained"))
}

test_that("reviewed ledger RDS mapping needs no Arrow and preserves bounds", {
  e <- s3_test_functions()
  # This path must not even consult the optional-package reader.
  e$requireNamespace <- function(...)stop("Arrow must not be consulted")
  x <- s3_test_ledgers();before <- serialize(x,NULL)
  path <- tempfile(fileext=".rds");saveRDS(x,path)
  mapped <- e$s3_read_input(path)
  expect_identical(mapped$format,"canonical")
  expect_identical(mapped$cohort$original_field,x$cohort$original_field)
  expect_identical(mapped$cohort$original_qualifier,x$cohort$original_qualifier)
  expect_equal(mapped$provenance$excluded_pair_rows_outside_reconciled_cohort,1)
  expect_equal(nrow(mapped$pairs),16)
  expect_identical(mapped$cohort$target_status[5],"left")
  expect_identical(mapped$cohort$target[5],.1)
  expect_identical(mapped$pairs$status[1],"left")
  expect_identical(mapped$pairs$value[1],1)
  expect_identical(mapped$provenance$original_provenance,x$provenance)
  expect_identical(serialize(x,NULL),before)
  x$cohort$target <- 7;saveRDS(x,path)
  expect_error(e$s3_read_input(path),"Canonical column names")
  x <- s3_test_ledgers();x$pairs$Ag_context_unambiguous[1] <- FALSE;saveRDS(x,path)
  expect_error(e$s3_read_input(path),"ambiguous Ag contexts")
  x <- s3_test_ledgers();x$format <- "unknown";saveRDS(x,path)
  expect_error(e$s3_read_input(path),"RDS format")
})

test_that("weight checks distinguish absence, aligned success and invalid references", {
  e <- s3_test_functions();x <- e$s3_demo_data()
  point <- spatial_rank_correlations(x$cohort,x$pairs,n_boot=0)
  missing <- e$s3_reference_weight_check(x$cohort,point$weights)
  expect_identical(missing$status,"not_run")
  expect_equal(missing$n_compared,0)
  x$cohort$weight_20km_common_medium <- point$weights$weight
  canonical <- tempfile(fileext=".rds");saveRDS(x,canonical)
  input <- e$s3_read_input(canonical)
  expect_identical(input$cohort$weight_20km_common_medium,x$cohort$weight_20km_common_medium)
  good <- e$s3_reference_weight_check(input$cohort,point$weights[nrow(point$weights):1,])
  expect_identical(good$status,"passed")
  expect_equal(good$n_compared,1280)
  expect_equal(good$max_abs_difference,0)
  x$cohort$weight_20km_common_medium[1] <- x$cohort$weight_20km_common_medium[1]+.02
  bad <- e$s3_reference_weight_check(x$cohort,point$weights)
  expect_identical(bad$status,"failed")
  expect_identical(bad$reason,"difference_exceeds_tolerance")
  x$cohort$weight_20km_common_medium[1] <- NA_real_
  invalid <- e$s3_reference_weight_check(x$cohort,point$weights)
  expect_identical(invalid$status,"failed")
  expect_identical(invalid$reason,"reference_not_finite_nonnegative_numeric")
})

test_that("failed and passed RDS weight checks are printed and persisted", {
  root <- tempfile("s3_weights_");dir.create(root)
  e <- s3_test_functions();x <- e$s3_demo_data()
  expected <- spatial_rank_correlations(x$cohort,x$pairs,n_boot=0)
  x$cohort$weight_20km_common_medium <- expected$weights$weight
  path <- file.path(root,"input.rds");saveRDS(x,path)
  good <- file.path(root,"passed")
  run <- run_analysis_example("s3_ag_associations.R",c(good,paste0("--input=",path),"--n-boot=0"))
  expect_equal(run$status,0L,info=paste(run$log,collapse="\n"))
  if(run$status!=0L)return(invisible(NULL))
  p <- readRDS(file.path(good,"provenance.rds"))
  expect_identical(p$reference_weight_check$status,"passed")
  expect_identical(p$run_status,"complete")
  expect_true(any(grepl("Reference weight check: passed",run$log,fixed=TRUE)))
  x$cohort$weight_20km_common_medium[1] <- x$cohort$weight_20km_common_medium[1]+.1
  saveRDS(x,path);failed <- file.path(root,"failed")
  run <- run_analysis_example("s3_ag_associations.R",c(failed,paste0("--input=",path),"--n-boot=0"))
  expect_true(run$status!=0L)
  p <- readRDS(file.path(failed,"provenance.rds"))
  expect_identical(p$reference_weight_check$status,"failed")
  expect_identical(p$run_status,"failed_reference_weight_check")
  expect_true(any(grepl("Reference weight check: failed",run$log,fixed=TRUE)))
  expect_false(file.exists(file.path(failed,"analysis.rds")))
  expect_true(file.exists(file.path(failed,"weight_check.txt")))
})

test_that("caption discloses joint-media display and source labels retain their meaning", {
  e <- s3_test_functions();x <- e$s3_demo_data()
  result <- spatial_rank_correlations(x$cohort,x$pairs,n_boot=0)
  result$coefficients$display_supported[result$coefficients$element=="Cu" &
    result$coefficients$medium=="sediment"] <- FALSE
  display <- e$s3_display_policy(result)
  expect_false("Cu"%in%display$plot_elements)
  expect_true("Cu"%in%display$supported_in_only_one_medium)
  expect_equal(sum(result$coefficients$element=="Cu"),2)
  policy <- e$s3_source_label_policy(x$cohort,2)
  text <- e$s3_figure_text(result,"Simulated data","Ag",display,policy)
  expect_match(text$caption,"both soil and sediment",fixed=TRUE)
  expect_identical(text$panel_titles,c(soil="Soil",sediment="Sediment"))
  expect_identical(text$negative_legend,"Unweighted (\u2212)")
  with_intervals <- result
  with_intervals$settings$n_boot <- 1000L
  with_intervals$intervals$lower_95[] <- .1
  text <- e$s3_figure_text(with_intervals,"Example","Ag",display,policy)
  expect_identical(text$weighted_legend,"20 km weighted + 95% interval")
  expect_lt(nchar(text$caption),nchar(paste(text$methods,collapse=" ")))
  x$cohort$source <- rep(c("RTX TAA NURE Reanalysis","TAA NURE Reanalysis"),640)
  policy <- e$s3_source_label_policy(x$cohort,2)
  expect_true(policy$shared_NURE_archive_labels_present)
  expect_false(policy$independent_campaigns_assessed)
  expect_match(policy$note,"same NURE archive",fixed=TRUE)
  expect_identical(policy$counting_unit,"recorded_source_label")
})

test_that("S3 Parquet mapping retains source columns and refuses name collisions", {
  skip_if_not_installed("arrow")
  root <- tempfile("s3_ledger_");dir.create(root)
  cpath <- file.path(root,"COMMON_AG_COHORT_AND_20KM_WEIGHTS.parquet")
  ppath <- file.path(root,"ALL_CONCENTRATIONS_ELEMENT_PAIRS.parquet")
  fixture <- s3_test_ledgers();cohort <- fixture$cohort;pairs <- fixture$pairs
  arrow::write_parquet(cohort,cpath);arrow::write_parquet(pairs,ppath)
  script <- system.file("examples","s3_ag_associations.R",package="geoCensor")
  if(!nzchar(script))script <- testthat::test_path("..","..","inst","examples","s3_ag_associations.R")
  e <- new.env(parent=globalenv());sys.source(script,e)
  converted <- e$s3_read_input(root)
  expect_true(all(names(cohort)%in%names(converted$cohort)))
  expect_identical(converted$cohort$original_field,cohort$original_field)
  expect_identical(converted$cohort$original_qualifier,cohort$original_qualifier)
  expect_equal(converted$provenance$excluded_pair_rows_outside_reconciled_cohort,1)
  expect_equal(nrow(converted$pairs),16)
  expect_identical(converted$cohort$target_status[5],"left")
  expect_identical(converted$pairs$status[1],"left")
  expect_identical(converted$pairs$value[1],1)
  cohort$target <- 7
  # Arrow can retain a memory map of the first fixture on Windows. Keep the
  # collision fixture separate rather than overwriting the data just read.
  collision_root <- tempfile("s3_collision_");dir.create(collision_root)
  arrow::write_parquet(cohort,file.path(collision_root,basename(cpath)))
  arrow::write_parquet(pairs,file.path(collision_root,basename(ppath)))
  expect_error(e$s3_read_input(collision_root),"Canonical column names")
})
