source("simulations/sim_functions.R"); library(parallel)
rk <- function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r }
# null standardisation: the null law of each utility depends only on (X, Delta)
# when Z_k is continuous and independent of (Y, C); estimate it from B random
# permutations used as pseudo-covariates.
null_std <- function(time, status, K, B = 200) {
  n <- length(time); P <- sapply(seq_len(B), function(b) sample.int(n))
  u <- scs_utility(time, status, P, K = K)
  list(gr = c(mean(u$gr), sd(u$gr)), scs = c(mean(u$scs), sd(u$scs)), cum = c(mean(u$cum), sd(u$cum)))
}
screen_comb <- function(dat, K = 4) {
  u <- scs_utility(dat$time, dat$status, dat$Z, K = K)
  ns <- null_std(dat$time, dat$status, K)
  zg <- (u$gr - ns$gr[1]) / ns$gr[2]; zs <- (u$scs - ns$scs[1]) / ns$scs[2]; zc <- (u$cum - ns$cum[1]) / ns$cum[2]
  list(GR = rk(u$gr), SCS = rk(u$scs), CUM = rk(u$cum), MAXs = rk(pmax(zg, zs)), MAXc = rk(pmax(zg, zc)))
}
pilot <- function(example, error, censoring, cp, n, p = 2000, R = 100, rho = if (example <= 2) 0.8 else 0.5) {
  if (example <= 2) { cal <- list(theta = calibrate_theta(example, error, censoring, cp, rho), t0 = 0.5) } else cal <- calibrate_tv(example, censoring, cp, rho)
  act <- active_set(example); d <- floor(n / log(n))
  res <- mclapply(seq_len(R), function(r) { set.seed(1000 + r)
    dat <- gen_data(n, p, example, error, censoring, cal$theta, rho, cal$t0)
    rks <- screen_comb(dat)
    c(sapply(rks, function(x) max(x[act])), setNames(sapply(rks, function(x) all(x[act] <= d)), paste0("all_", names(rks)))) }, mc.cores = 10)
  M <- do.call(rbind, res)
  cat(sprintf("Ex%d %s %s cp=%.0f%% n=%d\n", example, error, censoring, 100*cp, n))
  print(rbind(MMS = apply(M[, !grepl("^all_", colnames(M))], 2, median), All = colMeans(M[, grepl("^all_", colnames(M))])), digits = 3)
}
pilot(1, "normal", "homogeneous", 0.2, 100); pilot(1, "extreme", "homogeneous", 0.4, 100)
pilot(1, "normal", "heterogeneous", 0.4, 100); pilot(2, "logistic", "heterogeneous", 0.4, 200)
pilot(3, "none", "heterogeneous", 0.4, 100)
pilot(4, "none", "homogeneous", 0.4, 100); pilot(4, "none", "heterogeneous", 0.4, 200)
