# slicescreen: slice-based Gehan screening for censored survival data

Code accompanying the paper *Slice-Based Variable Screening for Ultrahigh-Dimensional
Survival Data with Heterogeneous Censoring* by Qinying He and Jinfeng Xu (*Mathematics*, accepted).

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
  effects. Covariates with few distinct values (such as mutation indicators or
  genotypes) are standardised by the null moments of their own tie pattern.
* Neither needs a model for the censoring distribution, so censoring may depend on the
  covariates, as in Xu, Li and Ying (2020).
* Each utility costs `O(n log n + nK)` operations per covariate.

## Repository layout

| Path | Contents |
|---|---|
| `slicescreen/` | R package (C++ core via Rcpp, unit tests) |
| `simulations/` | data-generating models, simulation scripts, table builders, saved results |
| `realdata/` | analyses of two public lymphoma data sets, saved results |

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

Install `slicescreen` first; the real-data scripts also need `survival`, `glmnet`,
`bujar` and `HCmodelSets`. Run everything from the repository root. The saved results are
included, so the tables can be rebuilt without rerunning the simulations. Run
`make_tables.R` first, because it creates `paper/tables/`.

| Study | Run | Build tables |
|---|---|---|
| Examples 1–4 | `simulations/run_sims.R` | `simulations/make_tables.R`, `simulations/make_table_summary.R` |
| Number of slices `K` | `simulations/run_sensK.R` | `simulations/make_tables_sensK.R` |
| Change points inside a slice | `simulations/run_misalign.R` | `simulations/make_table_misalign.R` |
| Discrete covariates and global null | `simulations/run_discrete.R` (see below) | `simulations/make_table_discrete.R` |
| Stability of the null moments | `simulations/run_null_stability.R` | `simulations/make_table_nullstab.R` |
| Lymphoma data: rankings, Kaplan–Meier figure, C-index | `realdata/lymphoma_analysis.R` | – |
| Lymphoma data: time-varying effects, time-dependent AUC | `realdata/revision_analyses.R` | `realdata/make_tables_revision.R` |

For example:

```sh
Rscript simulations/run_sims.R      # about 5 minutes on 10 cores
Rscript simulations/make_tables.R   # LaTeX tables -> paper/tables/
```

The discrete-covariate study has two parts, and both are needed for its tables:

```sh
Rscript simulations/run_discrete.R 200              # mixed active covariates, global null
Rscript simulations/run_discrete.R 200 contactive   # all active covariates continuous
```

Both data sets come from CRAN packages: `bujar` (`chop`, Lenz et al. 2008) and
`HCmodelSets` (`LymphomaData`, Rosenwald et al. 2002).

The scripts write LaTeX tables to `paper/tables/` and the figure to `paper/figures/`;
the manuscript itself is not included in this repository.

## Citation

He, Q. and Xu, J. Slice-based variable screening for ultrahigh-dimensional survival
data with heterogeneous censoring. *Mathematics*, accepted 25 December 2026.

## Contact

Jinfeng Xu, Department of Biostatistics, City University of Hong Kong
(jinfenxu@cityu.edu.hk).

## Funding

Supported by the Guangdong Basic and Applied Basic Research Foundation (2024A1515010360).

## License

MIT.
