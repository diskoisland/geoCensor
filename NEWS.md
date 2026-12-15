# geoCensor (development version)

* Simplify the README; example pages are no longer linked from it.

# geoCensor 1.3.1

PCA, PMF and review-workflow updates developed through 1.3.1.9006.

## Report output and repository checks

* Escape report titles, labels and provenance as HTML text. Generated map
  filenames are flat and unique; ordinary names such as `map_Ag.png` are
  preserved. Existing output-file symbolic links are refused on macOS and
  Linux. This changes report rendering and file handling, not anomaly calculations.
* On Windows, R cannot detect symbolic links; use a fresh output folder with
  `write_anomaly_report()` and `export_usgs_chemistry()`.
* Disable public CI uploads of full check directories and snapshots. Test
  output can still appear in public job logs, so those jobs use public or
  synthetic inputs only.
* Keep dependency-installation credentials empty and check their presence
  without printing values. Stage and upload environment diagnostics before
  package tests or example scripts run. Records produced by a pull request
  remain diagnostics; release evidence needs independent verification.
* Document that RDS inputs and saved draws must come from trusted sources.

## Compositional PCA and maps

* Add `pca_coda()`: principal component analysis of element concentrations as
  compositions, fitted in isometric log-ratio coordinates with loadings
  reported on the centred log-ratio (clr) scale. The robust option uses the
  minimum covariance determinant (Filzmoser, Hron and Reimann 2009) and needs
  `robustbase` (Suggests). Full-covariance distances require identifiable
  covariance. Chi-squared outlier flags are screening conventions, unsuitable
  as calibrated flags for regional data that mix geological populations.
* Add `declustered_cell_map()`: maps occupied cells for one grid origin,
  filled by record count, summed weight, fraction exact, or a weighted
  geometric mean or median of exact values. State borders and a combined-media
  panel are optional. Record identities, coordinates and supplied weights are
  checked; supplied weights stay on their recorded scale. Censored and
  otherwise unavailable records remain distinct.
* Add `pca_coda_map()` for scores, distances, outlier flags and clr-relative
  reconstruction ratios, as points or cell summaries, with optional state
  borders, state labels, extent frames and spacing between medium panels.
  Component directions are labelled using the signs of their loadings.
  `value = "residual"` reports observed/predicted ratios for chosen elements
  after reconstruction from the first `n_components`; the cell value is
  `exp(median(log residual))`, with counts beyond `ratio_threshold`.
  `element`, `n_components` and `ratio_threshold` follow the earlier arguments
  so existing positional calls keep their meaning.
* Add the installed `s3_clr_sensitivity.R` example, with row-level support
  audits, classical and robust symmetric-balance associations (Kynclova, Hron
  and Filzmoser 2017), and clr correlations for comparison. Scientific
  selection, substitution, MCD and symmetric-balance settings are preserved.

## Positive matrix factorization

* Add `pmf()` and `pmf_inputs()` for non-negative factorization with analytical
  uncertainty weighting, optional sample weights, robust fitting and multiple
  starts. Sample weights can come from `spatial_cell_weights()`. Starts can
  run in parallel on macOS and Linux. The accelerated hierarchical alternating
  least-squares implementation follows the published methods, including Ang
  and Gillis (2019); it is independent of EPA PMF 5.0 and PMF2/ME-2 and uses
  none of their code.
* Robust sweeps and convergence use the Huber objective, returned as
  `Q_huber`. The default start-selection score is `Q_robust`, the documented
  linear-tail score, rather than the objective itself; `select = "Q_huber"`
  selects on the minimized objective. `selection` records the choice, and
  print output names it. `Q_epa` and `Q_ratio_epa` separately use the EPA
  exclusion convention; they are EPA-comparable only at `alpha = 4`.
  Exact fits with objective zero count as converged.
* Return every start's aligned element shares in `start_percent`, with
  `min_r_to_best` and `max_share_difference` diagnostics in `starts`.
  Print output flags starts within 0.5% of the lowest Q that allocate an
  element differently by at least 5 percentage points. Alternative solutions
  remain a model-interpretation issue, even when their objectives are close.
* `pmf_inputs()` defaults to the documented EPA PMF 5.0 substitution and
  uncertainty conventions for nondetects, over-range and missing values.
  Optional `censored = "interval"` carries nondetects as `[0, L]`, over-range
  values as `[U, Inf)`, and median-filled missing entries as `[0, Inf)`.
  With `limits`, `pmf()` penalizes predictions only outside their intervals.
  This is an experimental interval-distance penalty, not a Tobit likelihood.
  The bootstrap, constraints, share-range scans, cross-validation and
  uncertainty tuning carry these intervals through their refits.
* Add `pmf_bootstrap()` to resample whole grid cells, refit from the base
  solution, align factors by contribution correlation and report percentile
  intervals for element shares. Replicate records include iterations and
  `Q_huber`. Incomplete convergence warns; `require_converged` can omit those
  refits from intervals. Loose stopping tolerances can keep refits close to
  the base solution; these intervals do not establish calibrated coverage.
* Add `pmf_constrained()` to pin profile entries to zero and report the rise
  in Q overall and by element. Its relabelling check covers every factor.
  Add `pmf_share_range()` to scan a scale-free ratio constraint for one
  element's share while Q stays within a specified threshold. The range is
  along that ratio path, not over all admissible solutions. Scans stop on a
  rebuilt point, count every passed point for nonmonotonic paths, treat a
  reached zero multiplier as closed, and retain an open extreme when the
  walk runs off the scan.
* Add `pmf_cv()` for cell-blocked bi-cross-validation of factor counts. It
  accepts `select` and `weak`, repeats element partitions (`element_repeats`,
  default 5), and returns held-out `element_scores`. Repeated partitions
  reduce dependence on one grouping of elements that uniquely trace a factor.
* Add `pmf_tune_uncertainty()` to adjust element error fractions using the
  spread of scaled residuals. MAD uses its normal-consistency constant once;
  results produced by the earlier double-constant development tuner require
  refitting. `min_error_fraction` (default 0.01) is used and validated only
  when lowering is allowed (`inflate_only = FALSE`). Raise-only tuning keeps
  its earlier rule, and the sixth positional argument remains `subset`.
  Interval-mode tuning rebuilds censored uncertainties using the tuned
  fractions. Elevated Q/Qexp can reflect heavy tails, uncaptured structure
  or misspecified uncertainties; tuning does not distinguish them.
* Tuning records arguments, its rule and seed mode in `settings` and
  `inputs$rules`. An omitted seed is the fixed default 1, a supplied whole
  number is explicit, and `seed = NULL` uses the caller's RNG stream. Caller
  mode records the starting RNG kind and state; if none exists it initializes
  one. A serial run replays from the recorded state. The RNG regression
  checks initialization and replay even when the caller began without a state.
* Reject named weights that cannot be checked against row names or whose
  order differs from the input. `pmf_constrained()`, `pmf_share_range()` and
  `pmf_bootstrap()` require identical, unique, non-missing record names in
  fit order. `pmf_map()` checks fit record names before matching coordinates.
* Add `pmf_map()` for factor contributions and each factor's modelled share
  of an element, using the PCA map layout. The installed
  `pmf_basemetal_workflow.R` runs inputs, declustering, tuning, fitting,
  cell bootstrap, constraints and maps. It chooses three factors for its
  simulated data, retains the stated real-data default and checks that the
  retained element count supports it. Unrounded objects, inputs, record IDs,
  weights, settings and input fingerprints are saved in `workflow_objects.rds`.
  The installed guard accepts final 1.3.1 while checking required PMF exports,
  so an earlier package with the same version label cannot silently pass.

## Declustering alternatives

* Add `voronoi_weights()` for polygonal declustering by medium (requires `sf`).
  Tiles are trimmed to a radius and an optional study boundary; records at
  one location share their tile. Records outside the boundary are excluded.
* Add `declustering_method_sensitivity()` to compare square cells with tiles
  at matched equal-area scales. It reports censored-lognormal geometric means,
  empirical percentile bounds, tiles/grid ratios and ranges over weightings,
  with a plot method. A supplied boundary excludes outside records from every
  method; `outside_boundary` records them. Both functions reject geographic
  longitude/latitude boundaries where projected geometry is required.

## Anomaly reports

* `anomaly_report()` handles elements without anomalies and empty site tables
  with zero-row outputs instead of stopping a multi-element report. Quiet
  maps omit unused anomaly layers and scales, avoiding ggplot2 4 warnings.
* Batch offsets use within-cell median contrasts only where a batch and
  other known batches each have at least three samples. Those contrasts are
  summarized across cells. Without shared support the offset is unassessed,
  with `batch_offset_cells = 0`, rather than confounded with sampled location.
  Blank batch IDs are missing; an unknown batch gets no other-batch support.
  General neighbour agreement is reported separately.
* The possible-batch-artefact rule requires a nearby other-batch sample.
  Permutation p-values use `(1 + b) / (1 + n_perm)`. Commodity matching uses
  the element symbol as a whole word and warns if no site matches. Residuals
  are aligned by `record_id`; AUCs use one common set reported as `auc_records`.
  Settings retain permutation parameters, geology/site counts, source
  attributes, the batch-offset rule and package version.
* HTML, print output and maps describe clr-relative reconstruction ratios.
  They name the fitted PCA method, call a zero-component reconstruction the
  compositional centre, and keep the batch/location limitation beside the
  permutation table. `min_unit_samples` must be a whole number of at least
  one; `n_perm` is validated.

## Repository input and workflow safety

* Pin direct GitHub Actions to reviewed full upstream commits and retain
  read-only workflow permissions. Disable persisted checkout credentials,
  restrict dependency credentials to setup, and bound check duration.
* Record observed validation environments and partial dependency inventories.
  Credential-scan metadata and verify exact upload membership and hashes;
  these records do not establish a fully reproducible build environment.
* Validate the existing HF map example's input manifest and reviewed serialized
  roles before reading captured verified bytes. Unreviewed or changed bundles
  fail validation. The standalone REE plot command now requires an explicit
  input file instead of a developer-specific fallback path.

## Documentation, provenance and compatibility

* Rewrite help and comments in plain language and add runnable PCA/cell-map
  examples. Clarify that `robust_corr_vs_Ag()` and `robust_cor_table()` use
  ordinary Spearman coefficients with bootstrap intervals, and that
  `run_pca_robust()` is ordinary PCA on log10 values.
* Add citations for Huber (1964), EPA PMF 5.0, Aitchison (1986), `robustbase`,
  `survival` (Therneau) and Kish (1965) where those methods are used.
  `citation("geoCensor")` includes both the package and the USGS data release
  (Granitto et al. 2026, <https://doi.org/10.5066/P1FXE9GK>).
* The README explains the independent implementation, data credit, AI-assisted
  development and author responsibility. Installation uses the supplied
  source archive; restart R after installation to clear cached help from an
  earlier build. Separate real-data bundles are not installed with the package.
* Help-text tests also read source `man/` files under `testthat::test_local()`.
  Statistical selection rules and scientific limitations remain explicit;
  software checks do not establish representative sampling, physical source
  identities or calibrated spatial confidence intervals.

# geoCensor 1.3.0 development history (included in 1.3.1)

* Use a separate Parquet fixture for the S3 column-collision test so that it
  also runs on Windows while Arrow retains the original file's memory map.
* Address the independent release review: use portable left-censor encoding
  for positive-support survival fits, retain unassessed reasons when density
  makes an enrichment threshold unattainable, and expose tied dominant projects
  under the single-project convention. Stabilize empirical quantile boundaries
  and select a compatible ggplot2 border API. Record dependency/session evidence
  and source-snapshot fingerprints with the separate data example.
* Add `censored_band_bounds()` and `censored_quantile_bounds()` for empirical
  concentration summaries with censor-allocation bounds. Preserve unavailable
  results and method flags; neither nondetect substitution nor a distribution
  fit is used.
* Add explicit-origin `spatial_cell_weights()`, ordinary-rank
  `weighted_rank_correlation()` and `spatial_rank_correlations()`. Keep the
  existing extent-anchored weighting behavior unchanged. Rank workflows record
  pair exclusions, source-label support and random-origin whole-cell draws;
  their pointwise bootstrap intervals remain exploratory and uncalibrated.
* Install synthetic S2/S3 examples, an optional Au/SZ target and a batch entry
  point with provenance and overwrite protection. Reference-weight checks
  explicitly pass, fail or report that no reference was supplied.
* Add generic input schemas and provenance handling for user-supplied
  reviewed element cohorts. Preserve original source/qualifier/unit fields and
  analytical-role decisions. The public release supplies synthetic demonstrations,
  not manuscript cohorts, numerical reference results or recorded manuscript
  draws. The Au extension retains the supplied parent frame.
* Extend `declustering_sensitivity()` and `analyze_elements()` with configurable
  review reasons for detection-weight loss, concentrated detections, reporting
  limits and separate baseline/scale sensitivity. Preserve legacy estimates,
  weights and count/method statuses. Missing context is explicitly unassessed;
  these descriptive flags do not certify reliability or remove observations.
  Add an installed synthetic `review_declustering.R` example.

# geoCensor 1.2.0

## Installed workflows and worked examples

* Add an Upper Illinois River Basin vignette and installed case-study script.
  Select all reported species by the project metadata, retain original source
  fields and record ordinals, audit support, compare 5/10/20 km declustering,
  and save results, figures, provenance and unavailable fits. The actual source
  data are downloaded separately.
* Accept version 1.2.0 in installed commands, while checking the required
  exported functions and arguments to reject incomplete builds with the same
  version label. Restart R after upgrading.
* Spatial intervals remain experimental, and routine declustering-weighted
  confidence limits remain absent. The case study does not validate geological
  background, ore probabilities or contamination attribution.

## Disk exports

* Add optional `export_usgs_chemistry()` and an installed `export_chemistry.R`
  command for batch exports without retaining selected data frames. All original
  text columns and separate source-record ordinals are written to a new directory.
  Source checksums, import provenance and output checksums accompany the export.
* Reserve destinations for cooperating calls, reject existing outputs, and publish
  only after complete parsing and matching before/after source fingerprints.
  Existing readers and analysis defaults are unchanged.

## Species-selective imports

* Add optional `read_usgs_chemistry_select()` to scan all input batches while
  retaining requested species, original text fields and separate source-record
  ordinals. Malformed unselected or late records still abort the read. Parser
  batches are bounded; retained output still grows with selected-record count.
* Add explicit `--chunk-size=10000` to the single-element analysis command,
  with a separate input-record index. Its default whole-file reader is unchanged.

## Lossless CSV import

* Read chemistry CSV columns as text with `read_usgs_chemistry()`, shared by
  `build_ag_from_csv()` and both installed analysis commands. Preserve rare
  qualifiers, upper-limit suffixes, lexical numeric precision and identifier
  formatting. Reject malformed CSV structure and duplicate/empty headers.
* Fix a sparse-column import failure that could drop a rare positive-value G/L
  qualifier and turn a censoring limit into an apparent detection. Source-review
  exports now retain character source fields; in-memory APIs are unchanged.
* Require installed 1.2.0 for the analysis commands. Read command metadata
  as text and explicitly parse only requested projected coordinates; invalid
  coordinate text stops before saving output. Explicit nonfinite coordinates
  remain unlocated. No CRS, units or missing data inferred.

## Saved sampling-support audits

* Add `audit_sampling_file()` and installed `audit_sampling_support.R` for
  reproducible metadata audits and optional position memberships. Export raw
  metadata, review tables, coordinate-conversion provenance, RDS and run/session
  records. Preserve raw text and leading-zero IDs; declare analysis missing markers.
* Parse only explicit numeric coordinate text, retaining nonfinite/missing values
  as unlocated and rejecting invalid text before output creation. Preserve
  nonempty destinations and check input fingerprints before saving. No coordinate
  system, units, dates, physical identity, weights or dilution factors inferred.

## Recorded-position memberships

* Add optional `sampling_support_audit(..., include_memberships = TRUE)` with
  original-row memberships and exact-coordinate groups across analysis domains.
  Preserve raw IDs/fields and unlocated rows. Missing coordinates never form
  one artificial group, and unavailable group sizes remain NA.
* Keep the four default components unchanged. New cohort-specific position IDs
  do not establish physical sites, replicates or independence; no observations
  are collapsed or weighted. Exact numeric grouping avoids text-rounding merges.

## Guarded upper-limit recovery

* Require a known matching analytical method, well-formed first entry and
  compatible usable coding before recovering rounded summary upper limits.
  Missing/UNKNOWN methods, mismatches and conflicting or malformed evidence
  now block recovery. Original qvalue and qualifier are retained and parsed
  according to their own coding; another method's limit is never borrowed.
* Add `summary_recovery_status` to builder observations to distinguish recovery,
  original upper coding, absent evidence and specific blocking reasons. This
  intentional compatibility change can alter previous unguarded recoveries;
  correctly associated recovery and source-precision auditing remain available.
  No dilution correction or analytical-QA certification is inferred.
* Require installed 1.2.0 for both command workflows, including runs without
  source auditing, so new scripts cannot silently use an older unguarded parser.

## Batch source-summary review

* Integrate the source-summary precision audit into the active package. Add
  opt-in `analyze_elements(..., audit_source_precision = TRUE)` row-level review
  and element/domain/status counts. Retain original requested chemistry rows,
  native units and raw IDs; preserve all existing estimation outputs.
* Expose `--audit-source-precision` in both installed analysis commands, exporting
  the two additional tables and RDS components only when requested.
* Treat literal UNKNOWN method labels as unresolved association in the audit,
  including when both reported and summary labels say UNKNOWN. No source-value
  candidate is exposed from unspecified method identity.

## Source-summary precision audit

* Add `audit_summary_precision()` to expose first-entry source numeric differences and upper-limit evidence only when method association and censoring checks permit. Preserve every input row and value; candidates are review evidence and never replace estimator inputs.

## Analytical methods and geographic support

* Add `flag_analytical_methods()` and retain review counts/status through parsed
  observations, estimates, quantiles, plots, empirical CDF support and distribution
  diagnostics. Documented USGS ES_SQ and ES_H2O_P codes are flagged; missing,
  unspecified and other supplied codes remain unresolved or unreviewed. Raw
  labels and chemistry are retained; no reporting-class bounds are inferred.
* Add a `methods` component to `analyze_elements()` and optional
  `stratify_methods = TRUE` summaries within each element/domain. Missing and
  UNKNOWN labels remain separate unresolved buckets, including insufficient
  and failed groups. Method contrasts are descriptive, not calibrations.
* Add `method_spatial_overlap()` and optional
  `analyze_elements(..., audit_method_overlap = TRUE)` with projected geometry.
  Return availability, method coverage and shared/union-cell/Jaccard summaries
  across fixed grid placements. Missing comparisons remain NA; observed zero
  overlap requires spatial data for both labels. Shared cells do not establish
  paired samples, analytical agreement or comparable geological support.
* Expose method stratification in the single/all-element commands and geographic
  auditing in the all-element command. Both commands require geoCensor 1.2.0 or
  newer. Optional output tables appear only when requested; existing output
  directories are preserved rather than reused or overwritten.

## Numerical safety and interpretation

* Reject zero-scale likelihood boundaries explicitly. When all usable intervals
  include a single uncensored-coded value, the model has no finite positive-scale
  maximum. Estimates/quantiles remain missing and fitted curves are unavailable,
  even if numerical roundoff could otherwise report a tiny positive scale.
  Counts, raw records and method review are retained.
* Exclude these boundaries from estimated-scale distribution comparisons with
  an explicit message. Fixed-scale exponential/Rayleigh models and empirical
  censoring bounds retain their ordinary rules. No precision tolerance is used.
* Preserve distinct representable integer grid cells at very large indices;
  default numeric-to-text rounding could previously combine neighboring cells.
* Preserve method-review cautions in saved plots. Older saved empirical-CDF
  objects report method review unavailable rather than reconstructing counts.
* Extend the runnable USGS vignette with available, all-left, constant-coded and
  missing-method examples. Method-specific declustering remains separate research
  outside the installed API. Weighted routine confidence limits stay missing;
  spatial confidence limits remain experimental.

## Compatibility

Existing numerical results are preserved apart from the explicit fitting-boundary
and large-grid corrections. Review columns and the default `methods` component
are additive; code should select named columns/components. Optional method and
geographic tables do not select records, methods or a preferred spatial scale.
“Uncensored” and “exact” refer to input coding, not verified measurement precision.
An available fit or cleared count-review flag does not establish model adequacy,
independence, a reporting design or a geological population.

# geoCensor 1.1.0

Released November 1, 2026. This version focuses on USGS National Geochemical
Database workflows.

## Censoring and data integrity

* Parse left and right censoring consistently across estimation and plotting,
  including the USGS `N` qualifier. Preserve observed bounds rather than
  substituting concentrations in censored-model workflows.
* Retain raw values and provenance when recovering rounded upper-limit suffixes
  from the first compatible analysis in a best-value summary.
* Record exclusion reasons for invalid values/limits, conflicting or unknown
  qualifiers, and unsupported concentration units. Normalize equivalent ppm,
  mg/kg, ppb, ug/kg, micro-symbol and percent units.
* Preserve leading zeroes in sample identifiers. Reject duplicate/missing
  metadata keys and prevent joins from multiplying observations. Report
  unmatched and repeated chemistry identifiers.
* Reject duplicate sample/element pairs when widening rather than averaging.
  **Compatibility change:** callers must explicitly select an appropriate
  analysis before creating a wide metals table.

## Estimation and diagnostics

* Support uncensored and right-censored samples in the lognormal estimator.
  Fits require six usable records and two exact detections; count minima are
  computational guards, not evidence of reliable inference.
* Reject fitting warnings and invalid estimates; exclude failed distribution
  fits from AIC rankings.
* Bring `fit_lognorm_with_quants()` under the same interval and numerical fit
  guards as `fit_cen_lognorm()`. Return requested custom quantiles and always
  include the model median. Concentration summaries remain in mg/kg.
  **Compatibility change:** insufficient/failed summaries now have explicit
  `insufficient_data`/`failed_fit` methods instead of an unqualified `MLE` label.
  The successful default output names/order are preserved.
* Add configurable information-review flags without deleting estimates or
  treating their thresholds as validated reliability criteria.
* Add `censored_cdf_bounds()` and `plot_censored_cdf_bounds()` for empirical
  distribution bounds using exact and censored observations, optionally weighted.
  These describe the supplied observations; they are not population confidence
  bands, fitted distributions or significance tests.

## Clustering and sample support

* Add cell-declustering weights averaged over deterministic grid placements and
  a cell-size sensitivity analysis. Report raw exact fractions and the shares
  of weight carried by exact, left-censored and right-censored observations.
* Omit routine confidence limits from declustering-weighted fits. Weight
  effective sample size does not measure independent spatial replication.
* Add `sampling_support_audit()` for metadata coverage, support combinations
  and exact-coordinate review flags. Shared coordinates do not establish
  common physical sites or sample support.
* Retain `spatial_block_bootstrap()` as an explicitly experimental, opt-in
  sensitivity procedure with failure diagnostics and local random-seed
  restoration. Simulations exposed undercoverage and preferential-sampling
  failures; it is not automatically applied to NGDB analyses.
* Keep the covariance-estimation, spatial HAC/calibration and site-block
  spatial-order research outside the installed API. No routine spatial
  confidence procedure or automatic real-NGDB spatial test is introduced.

## Workflows and packaging

* Add `analyze_elements()` and installed command-line examples for single- and
  all-element analyses, with element/domain validation and optional declustering.
* Add a self-contained USGS workflow vignette and cross-platform GitHub Actions
  checks. Full local data runs remain research artifacts, not bundled data.
* Remove active PFAS integration and exclude sibling packages, local research,
  papers and generated outputs from the installed package.
* Correct factor-coordinate parsing in spatial coverage diagnostics and exclude
  blank state labels while preserving numeric coordinate precision.

Ordinary model confidence limits assume independent observations and an
appropriate lognormal model. Spatial confidence limits remain experimental.
