# geoCensor

[![R CMD check](https://github.com/diskoisland/geoCensor/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/diskoisland/geoCensor/actions/workflows/R-CMD-check.yaml)
[![Release](https://img.shields.io/github/v/release/diskoisland/geoCensor)](https://github.com/diskoisland/geoCensor/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE.md)

**Geochemical analysis that keeps detection limits, sampling context and uncertainty visible.**

geoCensor is an R package for USGS National Geochemical Database soil and sediment
exports. It retains results reported below or above analytical limits, fits
censoring-aware concentration models, and shows how spatial clustering changes
descriptive estimates. Analytical-method flags, missing metadata and unavailable
estimates remain visible throughout the workflow.

## Lead in Upper Illinois sediments

![For 439 Upper Illinois sediment records, the lead geometric mean is 52.7 mg/kg unweighted, and 46.4, 42.2 and 40.2 mg/kg after declustering at 5, 10 and 20 km. No spatial confidence intervals are shown.](https://raw.githubusercontent.com/diskoisland/geoCensor/main/docs/figures/illinois-lead.png)

The same 439 usable records give different descriptive Pb estimates when dense
sampling clusters receive less influence. Sampling fractions vary within the
project, and analytical methods need review. These summaries describe the selected
records; they do not establish concentrations across unsampled terrain.

[Follow the Illinois lead and metals example](https://github.com/diskoisland/geoCensor/blob/main/docs/examples/illinois-metals.md),
including cadmium, whose reporting limits leave much of its distribution unresolved.
The separate [Wisconsin sediment example](https://github.com/diskoisland/geoCensor/blob/main/docs/examples/wisconsin-metals.md)
shows why semiquantitative methods and all-censored elements need explicit review.

## Silver across the US

The [national and state silver example](https://github.com/diskoisland/geoCensor/blob/main/docs/examples/national-state-silver.md)
compares soil and sediment geometric means across declustering cell widths.
It includes downloadable aggregate results, figures and a reproduction script.
The national comparison uses 20, 40 and 80 km cells; state summaries retain
5, 10 and 20 km sensitivity. Missing estimates remain missing, and the guide
explains the limits imposed by censoring, analytical methods and sampling support.
This is a separate demonstration; it is not the cohort or the estimates reported
in the authors' manuscript.

The [HF ICP-MS silver maps](https://github.com/diskoisland/geoCensor/blob/main/docs/examples/hf-icpms-ag-maps/README.md) provide a
downloadable CC0 cohort RDS and R code for pooled, soil and sediment maps in
fixed 20 km cells, with western close-ups. All six maps use the same
blue–yellow–red 0.05–0.30 mg/kg scale. Hollow cells keep unavailable local
estimates visible; no concentrations are predicted in unsampled areas.

The installed [empirical bounds and rank-association workflows](vignettes/manuscript-examples.Rmd)
run on deterministic simulated soil and sediment data. They demonstrate
concentration bands, percentiles, spatially weighted Ag or Au associations and
exploratory whole-cell bootstrap intervals. With your own reviewed inputs, retain
the original censoring, source and analytical-role fields. Manuscript datasets,
reference results and figures are not supplied with these generic workflows.

![Combined soil and sediment Ag geometric means in occupied 20 km cells, using the full HF ICP-MS and residue-sintering cohort](https://raw.githubusercontent.com/diskoisland/geoCensor/main/docs/figures/ag-hf-pooled-conus.png)

## Start here

| Your task | Guide |
| --- | --- |
| Try the package without downloading data | [Small synthetic example below](#try-a-small-example) |
| Reproduce the sediment figures | [Inputs, script and output guide](https://github.com/diskoisland/geoCensor/blob/main/docs/examples/README.md) |
| Compare national and state Ag estimates with spatial weights (separate demonstration, not the manuscript analysis) | [Silver declustering example](https://github.com/diskoisland/geoCensor/blob/main/docs/examples/national-state-silver.md) |
| Explore 20 km Ag maps with a bundled, licensed data cohort | [HF ICP-MS map example](https://github.com/diskoisland/geoCensor/blob/main/docs/examples/hf-icpms-ag-maps/README.md) |
| Try empirical bands and weighted Ag/Au associations | [Synthetic examples and input guide](vignettes/manuscript-examples.Rmd) |
| Explore compositional PCA and positive matrix factorization | [PCA and PMF entry points below](#explore-pca-and-pmf) |
| Run the full installed USGS workflow | [Synthetic workflow vignette](vignettes/usgs-workflow.Rmd) |
| Audit the Upper Illinois project across all species | [Installed case-study vignette](vignettes/illinois-case-study.Rmd) |
| Choose estimators and review assumptions | [Methods and function guide](https://github.com/diskoisland/geoCensor/blob/main/docs/methods.md) |
| Inspect software checks and scientific limits | [Validation](https://github.com/diskoisland/geoCensor/blob/main/docs/validation.md) |

## Install

Install **1.3.1** from its GitHub release tag:

```r
install.packages("remotes") # once, if remotes is not already installed
remotes::install_github("diskoisland/geoCensor@v1.3.1", upgrade = "never")
```

Alternatively, download `geoCensor_1.3.1.tar.gz` from the
[GitHub Releases page](https://github.com/diskoisland/geoCensor/releases)
and install the source package:

```r
path <- file.choose() # select geoCensor_1.3.1.tar.gz
install.packages(path, repos = NULL, type = "source")
```

The source package does not install missing dependencies automatically when
`repos = NULL`; install any dependencies named in an installation error first.

Restart R **after either installation route** (RStudio: Session > Restart R),
then load the package. This clears cached help and lazy-load data from the
previous build.

```r
library(geoCensor)
packageVersion("geoCensor") # 1.3.1
```

See the [1.3.1 release notes and installation guide](docs/releases/v1.3.1.md).

## Try a small example

This is **synthetic chemistry**, provided only to demonstrate the API. Negative
`qvalue` values encode results below their absolute value; the `.1111` suffix encodes an
upper limit in this NGDB convention.

```r
library(geoCensor)

chemistry <- data.frame(
  lab_id = sprintf("sample_%02d", 1:12),
  species = "Pb", unit = "ppm", amethod = "MS_HF",
  qvalue = c("-5", "-5", "7", "10", "12", "15",
             "18", "21", "25", "30", "40", "45.1111")
)

lead <- build_element(chemistry, "Pb") # supported units converted to ug/kg
estimate <- fit_cen_lognorm(lead)
estimate[c("n_total", "n_left", "n_right", "geomean")]
```

With your own exports, use `read_usgs_chemistry()` to preserve identifiers,
qualifiers and reported numeric text. `analyze_elements()` runs across all reported
species. Spatial analysis additionally needs reviewed metadata and projected
coordinates. The [methods guide](https://github.com/diskoisland/geoCensor/blob/main/docs/methods.md) covers joins, declustering,
distribution checks and installed command-line workflows.

## Explore PCA and PMF

`?pca_coda` provides small classical and robust compositional PCA examples;
the robust option needs `robustbase`. `pca_coda_map()` maps scores, distances
and clr-relative reconstruction ratios. PCA is unweighted, and its outlier
flags are screening conventions rather than evidence of mineralization.

`?pmf` describes uncertainty-weighted positive matrix factorization, robust
losses, start-selection scores and censoring choices. The installed workflow
uses simulated data when no input is supplied:

```r
source(system.file("examples", "pmf_basemetal_workflow.R", package = "geoCensor"))
run_pmf_basemetal_workflow("my_pmf_demo", borders = FALSE)
```

Use a new output directory for each run. With real data, review the factor
count, analytical uncertainties, censoring choices, convergence and alternative
solutions before interpreting a factor. Interval mode uses an experimental
interval-distance penalty; the default follows the documented substitution
conventions. Factor labels do not establish physical sources, and bootstrap
intervals do not by themselves establish model adequacy.

## What the package supports

- Preserve left- and right-censoring instead of replacing nondetects with zero or
  a fraction of the limit. Retain the source text and the origin of recovered limits.
- Fit descriptive censored lognormal models and inspect alternative distributions.
- Audit analytical methods, sampling support, coordinate groups and join coverage.
- Compare cell-declustering scales on the same usable observations.
- Bound empirical bands and quantiles without substituting for censored results.
- Compare unweighted and spatially weighted rank associations with explicitly
  exploratory whole-cell bootstrap intervals.
- Explore compositional PCA, weighted PMF and alternative declustering methods
  while retaining their assumptions and diagnostics.
- Retain all reported species, missing information and unavailable estimates.

Ordinary model confidence intervals require the stated distributional and
independence assumptions. **Routine declustering-weighted confidence limits are
absent; spatial confidence procedures remain experimental.** Declustering alone
does not correct every preferential sampling mechanism. Concentration patterns
also need geological, sampling, analytical and human-activity context before
anomaly or source interpretation. See [validation](https://github.com/diskoisland/geoCensor/blob/main/docs/validation.md).

## Data and reproducibility

Download the original sediment or soil exports separately from the
[USGS NGDB portal](https://mrdata.usgs.gov/ngdb/). The package contains no raw
geochemical database. The repository's HF ICP-MS map example separately includes
a selected CC0 cohort, with data rights, original qualifiers and source-row
identifiers. The generic empirical-bounds and association workflows accept
user-supplied reviewed data; they do not provide a manuscript cohort or its
results. Confirm the rights and provenance of any input you supply, and retain
analytical-role decisions, qualifiers and native companion-element methods.
Cite the USGS data you analyse; for the current unified release, cite
Granitto, M., Goldman, M.A., Labay, K., San Juan, C.A., Azain, J.S. and
Rozinek, T.R. (2026), *Geochemical data for rock, sediment, soil, and mineral
samples, United States and territories, 1962 to 2023*, U.S. Geological Survey
data release, <https://doi.org/10.5066/P1FXE9GK> (CC0). Earlier portal exports
and data series have their own citations.
The examples identify their inputs, selection rules, methods and
limitations; their reproduction scripts save source-record indices,
configuration, software versions and checksums. The HF ICP-MS map example shows
soil and sediment separately and in an explicitly labelled pool; the other
workflows keep media separate.

## Citation and license

Use `citation("geoCensor")` for the installed package; it also lists the USGS
data release. Repository citation metadata are in [CITATION.cff](CITATION.cff);
changes are recorded in [NEWS.md](NEWS.md). The methods each function uses are
cited in its help page.

The positive matrix factorization (`pmf()`) and other methods are independent
implementations written from the published literature. They are not affiliated
with or derived from EPA PMF 5.0, the PMF2/ME-2 programs or any other software,
and the package R code includes no third-party code. Packages the functions
call are used as declared dependencies, under their own licenses.

## Acknowledgements

Development was assisted by AI coding assistants: Claude (Anthropic) and
ChatGPT (OpenAI), the latter also as an independent reviewer of development
revisions. All code was directed, reviewed and tested by the author, who is
responsible for it.

MIT license · Ross Edwards
