source("simulations/sim_functions.R")
library(parallel)
pilot <- function(example, error, censoring, cp, n, p = 2000, R = 60,
                  rho = if (example %in% 1:2) 0.8 else 0.5) {
  theta <- calibrate_theta(example, error, censoring, cp, rho)
  act <- active_set(example)
  res <- mclapply(seq_len(R), function(r) {
    set.seed(1000 + r)
    dat <- gen_data(n, p, example, error, censoring, theta, rho)
    rks <- screen_all(dat)
    c(cens = 1 - mean(dat$status),
      sapply(rks, function(rk) max(rk[act])),
      setNames(sapply(rks, function(rk) all(rk[act] <= floor(n / log(n)))),
               paste0("all_", names(rks))))
  }, mc.cores = 10)
  M <- do.call(rbind, res)
  mms <- M[, setdiff(colnames(M), c("cens", grep("^all_", colnames(M), value = TRUE)))]
  cat(sprintf("Ex%d %s %s cp=%.0f%% n=%d (realised %.2f)\n", example, error,
              censoring, 100 * cp, n, mean(M[, "cens"])))
  print(rbind(MMS_median = apply(mms, 2, median),
              All = colMeans(M[, grep("^all_", colnames(M))])), digits = 3)
}
args <- commandArgs(TRUE)
pilot(1, "normal", "heterogeneous", 0.4, 100)
pilot(1, "normal", "homogeneous", 0.2, 100)
pilot(2, "normal", "heterogeneous", 0.4, 200)
pilot(3, "none", "homogeneous", 0.2, 200)
pilot(3, "none", "heterogeneous", 0.4, 200)
pilot(4, "none", "homogeneous", 0.2, 200)
