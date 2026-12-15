Empirical concentration bands and percentile bounds in native R

Requires geoCensor 1.3.0 or later. Restart R after upgrading.

Quick simulated example:
  source(system.file("examples","ag_empirical_bands.R",package="geoCensor"))
  run_ag_bands("new_band_output")

Reviewed real data:
  run_ag_bands(c("new_real_band_output","--input=path/to/data.RDS"))

Use --figure=SX to change the saved figure label. The default is S2.
Input RDS: list(cohort,pairs,provenance), as documented by the installed
s3_ag_associations_README.txt. The shared input reader preserves source fields.
Only cohort is needed for Ag summaries, but the shared bundle also holds the
companion ledger for the association examples. RDS input needs no Arrow.

The workflow calculates 20 km equal-cell weights over 100 explicit coordinate
origins, separately by medium. The parent geometry stays fixed. Existing
weight_20km_common_medium values, if supplied, are checked; passed, failed or
not_run is printed and saved in provenance.rds. A mismatch stops with an audit.

censored_band_bounds() assigns each record to a definite band only when its
whole point/interval lies inside it, and to a possible band when it overlaps.
Each record counts once per bound. Bands include lower and exclude upper edges.
censored_quantile_bounds() reads endpoint quantiles without interpolation.
Endpoint distributions compute bounds only; no zero/half-limit substitution,
concentration fit or bootstrap is performed. Intervals are open at censoring
limits and endpoints need not be attainable concentrations. No usable data
gives missing summaries, not zero concentration.

Outputs: bands.csv, percentiles.csv, support.csv, weights.csv, origin_audit.csv,
analysis.rds, preserved input frames, figure PNG/PDF/SVG, caption, input/code
fingerprints, weight-check status and session information. Existing outputs
are refused. Red ranges are censor-allocation bounds, not confidence intervals.
Orange is used only when one band's definite weight exceeds every other
band's possible weight. Percentages are not concentration densities.

Real-data inputs must be supplied and reviewed by the user; this generic
example does not distribute manuscript cohorts, results, figures or draws.
Record selection rules, source rights, preparation and analytical methods with
your input. Selected archive records need not represent a national probability
sample or bulk background. Analytical-method concerns remain visible even where
empirical bounds coincide.

To run both manuscript workflows through one entry point:
  source(system.file("examples","manuscript_examples.R",package="geoCensor"))
  run_manuscript_examples(out="new_demo",n_boot=100)

For replay of your own recorded run, supply its input and saved draws and use
the original settings. include_au=TRUE also runs the gold-target extension on
the same supplied parent frame. New targets do not imply new archive-wide
selections. See s3_ag_associations_README.txt for the input/draw schema.

Read RDS inputs only from sources you trust. RDS files are serialized R
objects and are not a safe format for untrusted input. Review the source and
provenance before using --input; a checksum alone does not establish trust.
