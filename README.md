# geoCensor

[![R CMD check](https://github.com/diskoisland/geoCensor/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/diskoisland/geoCensor/actions/workflows/R-CMD-check.yaml)
[![Release](https://img.shields.io/github/v/release/diskoisland/geoCensor)](https://github.com/diskoisland/geoCensor/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25240753.svg)](https://doi.org/10.5281/zenodo.25240753)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE.md)

**Geochemical analysis that keeps detection limits, sampling context and uncertainty visible.**

geoCensor is an R package for use with geochemical database, for example the USGS National Geochemical Database soil and sediment exports and similar geochemical data. It retains,analytical-method flags, missing metadata, results reported below or above analytical detection limits, fits censoring-aware concentration models, and supports spatial declustering of geospatial datasets. The package includes methods for unweighted and spatially weighted rank associations, principal component analysis and positive matrix factorization (experimental).

## Install

Install **1.3.1** from its GitHub release tag:

```r
install.packages("remotes") # once, if needed
remotes::install_github("diskoisland/geoCensor@v1.3.1", upgrade = "never")
```

Alternatively, download `geoCensor_1.3.1.tar.gz` from the
[Releases page](https://github.com/diskoisland/geoCensor/releases), check it against
the published SHA-256, and install it with
`install.packages(path, repos = NULL, type = "source")`. That route does not install
missing dependencies; install any that R reports first.

Restart R after installing, then:

```r
library(geoCensor)
packageVersion("geoCensor") # 1.3.1
```

## A small example

This uses **synthetic chemistry**, only to demonstrate the interface. Negative
`qvalue` values encode results below their absolute value; the `.1111` suffix
encodes an upper limit in the NGDB convention.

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

With your own exports, start with `read_usgs_chemistry()`, which preserves
identifiers, qualifiers and reported numeric text. Every exported function has a
help page with a runnable example; `help(package = "geoCensor")` lists them.

## The package supports

- Preserves source text, left- and right-censoring instead of replacing nondetects with zero or
  a fraction of the detection limit.
- Fits censored lognormal models and alternative statistical distributions.
- Audits analytical methods, sampling support, spatial coordinate groups and join coverage.
- Compares  spatial cell-declustering scales.
- Bound empirical bands and quantiles without substituting for censored results.
- Compare unweighted and spatially weighted rank associations.
- Explores data with compositional principal component analysis and uncertainty-weighted positive matrix
  factorization with diagnostics.

## Data

The package was created to analyse geochemical databases. For example the USGS 
[USGS NGDB portal](https://mrdata.usgs.gov/ngdb/) or the current unified USGS
release, and cite the data you analyse: Granitto, M., Goldman, M.A., Labay, K.,
San Juan, C.A., Azain, J.S. and Rozinek, T.R. (2026), *Geochemical data for rock,
sediment, soil, and mineral samples, United States and territories, 1962 to 2023*,
U.S. Geological Survey data release, <https://doi.org/10.5066/P1FXE9GK>. Note that the geoCensor package is not affiliated with the U.S. Geological Survey or its data releases.

## Citation

Please cite the version you used. For 1.3.1:

> Edwards, R. (2026). *geoCensor: Censoring-Aware Analysis of USGS National
> Geochemical Database Data* (version 1.3.1). Zenodo.
> https://doi.org/10.5281/zenodo.25240753

`citation("geoCensor")` gives the installed version's citation. Changes are
recorded in [NEWS.md](NEWS.md); the methods each function uses are cited in its
help page.

`pmf()` and the other methods are independent implementations written from the
published literature. They are not affiliated with or derived from EPA PMF 5.0,
the PMF2/ME-2 programs or any other software.

## Acknowledgements

Development was assisted by AI coding assistants: Claude (Anthropic) and
ChatGPT (OpenAI), the latter also as an independent reviewer of development
revisions. All code was directed, reviewed and tested by the author, who is
responsible for it. 

MIT license · Ross Edwards
