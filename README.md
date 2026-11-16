# slicescreen: slice-based Gehan screening for censored survival data

Code accompanying the manuscript *Slice-Based Variable Screening for Ultrahigh-Dimensional
Survival Data with Heterogeneous Censoring* by Qinying He and Jinfeng Xu (under review).

The method extends the Gehan rank screening (GR) of
Xu, Li and Ying (2020), *Variable screening for survival data in the presence of
heterogeneous censoring*, Scandinavian Journal of Statistics 47, 1171–1191
([doi:10.1111/sjos.12458](https://doi.org/10.1111/sjos.12458)).

* **SCS** (sliced Gehan screening) splits the time axis into `K` slices at quantiles of
  the observed event times and adds up the *squared* Gehan statistic of each slice.
  It detects covariates whose effect changes sign over follow-up (crossing survival
  curves) or is confined to part of it, which the unsliced GR utility can miss.
  With `K = 1` it is exactly GR.
* **SCS+** ranks covariates by the larger of the GR and SCS utilities after both are
  standardised by their permutation null moments; it keeps the power of GR for
  effects that act in one direction and adds the sensitivity of SCS to time-varying
  effects.
* Neither needs a model for the censoring distribution, so censoring may depend on the
  covariates, as in Xu, Li and Ying (2020).
* Each utility costs `O(n log n + nK)` operations per covariate.

## Repository layout

| Path | Contents |
|---|---|
| `slicescreen/` | R package (C++ core via Rcpp, unit tests) |
| `simulations/` | data-generating models, simulation driver, table builder |
| `realdata/` | analysis of two public lymphoma data sets |

## Installation

```r
# install.packages(c("Rcpp", "remotes"))
remotes::install_github("xr2020/slicescreen", subdir = "slicescreen")
```

or, from a clone of this repository, `R CMD INSTALL slicescreen`.

## Example

```r
library(slicescreen)
data(chop, package = "bujar")          # Lenz et al. (2008) CHOP cohort
time <- chop$survtime; status <- chop$status
Z <- as.matrix(chop[, -(1:2)])
fit <- screen_surv(time, status, Z, method = "scsplus", K = 4)
colnames(Z)[fit$selected[1:10]]
```

## Reproducing the paper

```sh
Rscript simulations/run_sims.R      # about 5 minutes on 10 cores
Rscript simulations/make_tables.R   # LaTeX tables -> paper/tables/
Rscript realdata/lymphoma_analysis.R
```

Both data sets come from CRAN packages: `bujar` (`chop`, Lenz et al. 2008) and
`HCmodelSets` (`LymphomaData`, Rosenwald et al. 2002).

The scripts write LaTeX tables to `paper/tables/` and the figure to `paper/figures/`;
the manuscript itself is not included in this repository.

## Citation

He, Q. and Xu, J. Slice-based variable screening for ultrahigh-dimensional survival
data with heterogeneous censoring. Manuscript under review, 2026.

## Contact

Jinfeng Xu, Department of Biostatistics, City University of Hong Kong
(jinfenxu@cityu.edu.hk).

## Funding

Supported by the Guangdong Basic and Applied Basic Research Foundation (2024A1515010360).

## License

MIT.
