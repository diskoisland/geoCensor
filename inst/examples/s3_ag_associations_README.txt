Spatial Ag association example in native R

Use geoCensor 1.3.0 or later, exporting spatial_rank_correlations() and
weighted_rank_correlation(). Restart R after installing a new build.

Find the installed example:
  example <- system.file("examples", "s3_ag_associations.R", package="geoCensor")
  source(example)
  run_s3(c("new_demo_output", "--n-boot=1000"))

To use Au as the target on the same parent frame:
  run_s3(c("new_gold_output", "--target=Au", "--n-boot=1000"))
The default saved figure label is SZ for Au and S3 otherwise. --figure=SX
selects another safe figure label. Only reviewed unique companion matches are
used as a new target; censoring, missingness, source columns and parent weights
are preserved. The former target becomes a companion. This does not select
every archive assay for the new target or infer new duplicate relationships.

Or from a terminal, using the example's actual path:
  Rscript s3_ag_associations.R new_demo_output --n-boot=1000

With no input this runs deterministic simulated soil/sediment data, not USGS
observations. No manuscript data, private file paths or data downloads are
included in the installed example.

For a reviewed real-data input:
  Rscript s3_ag_associations.R new_real_output --input=reviewed_inputs.rds

The RDS contains list(cohort, pairs, provenance). Required columns:
  cohort: record_id, medium, source, x_m, y_m, target, target_status
  pairs:  record_id, element, value, status
Statuses are exact, left, right, missing, ambiguous or unresolved. A censored
value retains its archive bound. Concentrations must already use consistent
units. record_id identifies an analysis, not necessarily an independent field
site. Reconcile documented analytical duplicates and analytical-method choices
before preparing the input. Multiple rows per record/element cause an error.
Extra source columns are retained in the saved inputs.rds.

An RDS can retain weight_20km_common_medium just like a Parquet source. The
reference-weight comparison is based on whether that column is present, not
on the file format. Each run prints and records reference_weight_check in
provenance.rds and weight_check.txt: passed, failed, or not_run. The record
includes the reason, tolerance, number compared and maximum differences.
Absent reference columns are explicitly not_run. Mismatched or invalid
reference weights stop the run; a new audit-only directory retains the failed
check in provenance.rds, without accepted analysis outputs. Existing output
directories are never overwritten.

A raw reviewed-ledger RDS can instead contain list(format =
"reviewed_source_ledger", cohort = raw_cohort, pairs = raw_pairs, provenance =
source_provenance). The same pure mapping function used for Parquet then runs
without Arrow. Canonical RDS files omit format or set format = "canonical".

The example can also read a directory containing these previously reviewed files:
  COMMON_AG_COHORT_AND_20KM_WEIGHTS.parquet
  ALL_CONCENTRATIONS_ELEMENT_PAIRS.parquet
Both files must be together in the single directory passed to --input. They
may come from different processing runs or output folders: copy (or link) each
into a new shared input directory before running the command. The cohort is
the reconciled frame; the companion ledger may predate reconciliation.
This optional path needs the arrow package. It explicitly selects companion
rows belonging to the reconciled cohort, counts excluded source rows, preserves
source columns and uses the ledger's existing analytical/pairing decisions.
The computed excluded_pair_rows_outside_reconciled_cohort is recorded in input
provenance; the code does not assume a fixed exclusion count.
It does not reconstruct the earlier source-curation work from raw USGS files.

The example recalculates common weights in R using explicit stored-coordinate
origins: (0, 2, ..., 18 km) along each axis on 20 km cells. It does not recenter
coordinates on the data extent. This convention differs from the existing
extent-anchored cell_declustering_weights() helper. Saved S3 weights, if present,
are checked against the recalculated weights before output is written.
The check's passed/failed/not_run status is explicit in every run, including
RDS inputs and runs where no reference column is available.

Within each medium, average ranks are computed on each positive numerical pair
set and correlated with weighted Pearson covariance. Bootstrap samples draw an
origin uniformly from the weighting-origin set, then C occupied parent-frame
cells with replacement and equal probability. Fixed common observation weights
are multiplied by cell counts; ordinary ranks are recalculated per sample.
The same draws are reused across elements. Nondetect bounds are never used as
numerical detections. Pair/censor counts and unavailable intervals are explicit.

The figure uses the intersection of elements that pass the reporting gates in
soil and sediment. An element passing in only one medium is absent from both
panels, but its rows remain in coefficients.csv. The short figure caption
states this rule, and Figure_S3_display_policy.rds records the plotted and
one-medium-only element sets. Full methods are in Figure_S3_methods.txt,
separate from the concise Figure_S3_caption.txt. Full supplied source citations
are retained in data_sources.txt and the methods; an optional provenance field
dataset_citation_short supplies a short caption citation.

For a fixed-origin reference use --origin=fixed --fixed-origin=1. Origin indices
are one-based; index 1 is (0,0), index 56 is (10000,10000) at the default width.
Point weights still average all 100 origins in either bootstrap mode.

Every run saves cell_draws.rds. Replay it in R with:
  Rscript s3_ag_associations.R replay_output --input=first_output/inputs.rds \
    --draws=first_output/cell_draws.rds --n-boot=1000

Native R random-number draws are reproducible from the recorded R seed/kind.
They need not match NumPy or another language using the same numeric seed.
For exact comparison with another implementation supply the same recorded cell
keys and counts; the API validates the origin set, parent cells and counts.

Outputs include coefficients.csv, intervals.csv, weights.csv, source_counts.csv,
origin_audit.csv, target_support.csv, all bootstrap coefficients, analysis.rds, original input
frames, cell draws, source fingerprints, session information and PNG/PDF figures
(SVG where Cairo is available). An optional ragg installation improves raster
rendering. The example refuses to overwrite an existing output directory.

The minimum-pair and source-label gates are reporting conventions, not proof
of reliability or independent field campaigns. Resampling intervals are
pointwise, exploratory and conditional on the observed cohort, fixed weights
and resampling scheme. Confidence coverage is not calibrated. No tests against
zero, geological source attribution or correction of preferential sampling are
claimed. Other censor-aware analyses in geoCensor keep their existing behavior.

The source field can hold recorded project labels rather than independent
sampling campaigns. Different labels can refer to reanalyses of the same
archive and still count separately under the reporting rule. Review that
relationship in the source metadata. The source-label gate does not establish
independent archive or campaign replication and has not been redefined to do so.
Input-specific cautions emitted by the workflow remain part of its provenance.

For the empirical concentration-band/percentile workflow, see the installed
ag_empirical_bands_README.txt. Its censor-allocation ranges are not bootstrap
intervals. The manuscript_examples.R entry point runs S2 and S3 together,
optionally adding the Au extension, and saves a batch completion record.

Read RDS inputs and saved draws only from sources you trust. RDS files are
serialized R objects and are not a safe format for untrusted input. Review the
source and provenance before using --input or --draws; a checksum alone does
not establish trust.
