source("simulations/sim_functions.R"); library(parallel)
pilot <- function(example, censoring, cp, n, p = 2000, R = 100, rho = 0.5) {
  cal <- calibrate_tv(example, censoring, cp, rho)
  act <- active_set(example)
  res <- mclapply(seq_len(R), function(r) {
    set.seed(1000 + r)
    dat <- gen_data(n, p, example, "none", censoring, cal$theta, rho, cal$t0)
    rks <- screen_all(dat, Ks_inc = 4, Ks_cum = c(2, 4, 10))
    c(cens = 1 - mean(dat$status), sapply(rks, function(rk) max(rk[act])),
      setNames(sapply(rks, function(rk) all(rk[act] <= floor(n / log(n)))), paste0("all_", names(rks))),
      setNames(sapply(rks, function(rk) all(rk[c(21,22)] <= floor(n / log(n)))), paste0("x_", names(rks))))
  }, mc.cores = 10)
  M <- do.call(rbind, res)
  cat(sprintf("Ex%d %s cp=%.0f%% n=%d t0=%.3f (realised %.2f)\n", example, censoring, 100*cp, n, cal$t0, mean(M[, "cens"])))
  nm <- names(screen_all)
  mm <- M[, !grepl("^(all_|x_|cens)", colnames(M))]
  print(rbind(MMS = apply(mm, 2, median), All = colMeans(M[, grepl("^all_", colnames(M))]),
              Cross = colMeans(M[, grepl("^x_", colnames(M))])), digits = 3)
}
for (ex in 3:4) for (n in c(100, 200)) for (ce in c("homogeneous","heterogeneous")) pilot(ex, ce, 0.4, n)
