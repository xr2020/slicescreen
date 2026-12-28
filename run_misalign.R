# Misaligned change points (revision, round 1). Run from the repository root:
#   Rscript simulations/run_misalign.R [R_REP]
# Example 3 design (two constant, two crossing, two transient covariates) with
# the change point t0 placed at the q-th quantile of the observed event times,
# q = 1/8, 2/8, ..., 7/8, jointly calibrated with the censoring scale theta.
# The slice boundaries are the empirical event-time quantiles m/K, so the
# change point lies on a boundary (K = 2: q = 4/8; K = 4: q = 2/8, 4/8, 6/8)
# or inside a slice. Every data set is screened with all K (paired).
source("simulations/sim_functions.R")
library(parallel)
args <- commandArgs(trailingOnly = TRUE)
R_REP <- if (length(args)) as.integer(args[1]) else 200
P <- 2000; B_NULL <- 200; KS <- c(2, 3, 4, 6); QS <- (1:7) / 8
CORES <- max(1, detectCores() - 1)
rank_desc <- function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r }
grp <- list(constant = 1:2, crossing = 21:22, transient = 41:42)

# t0 such that Pr(X <= t0 | Delta = 1) = q at censoring proportion cp
calibrate_q <- function(q, censoring, cp, rho = 0.5, N = 2e5) {
  t0 <- 0.5
  for (it in 1:6) {
    theta <- calibrate_theta(3, "none", censoring, cp, rho, N, seed = 1, t0 = t0)
    set.seed(2)
    Z <- gen_Z(N, 45, rho)
    Y <- gen_tv_times(Z, 3, t0)
    C <- runif(N) * theta * cens_scale(Z, 3, censoring)
    ev <- pmin(Y, C)[Y <= C]
    t0_new <- unname(quantile(ev, q, type = 1))
    if (abs(log(t0_new / t0)) < 1e-3) break
    t0 <- t0_new
  }
  list(theta = theta, t0 = t0)
}

run_setting <- function(q, censoring, cp, n, seed = 5150) {
  cal <- calibrate_q(q, censoring, cp)
  act <- active_set(3); d <- floor(n / log(n))
  res <- mclapply(seq_len(R_REP), function(r) {
    set.seed(seed * 1000 + r)
    dat <- gen_data(n, P, 3, "none", censoring, cal$theta, 0.5, cal$t0)
    out <- list(); tz <- list()
    for (K in KS) {
      edges <- slice_edges(dat$time, dat$status, K)
      u <- scs_utility(dat$time, dat$status, dat$Z, edges = edges)
      nm <- null_moments(dat$time, dat$status, edges = edges, B = B_NULL)
      t_gr <- (u$gr - nm$gr[["mean"]]) / nm$gr[["sd"]]
      t_scs <- (u$scs - nm$scs[["mean"]]) / nm$scs[["sd"]]
      if (K == KS[1]) out$GR <- rank_desc(u$gr)
      out[[paste0("SCS_", K)]] <- rank_desc(u$scs)
      out[[paste0("SCS+_", K)]] <- rank_desc(pmax(t_gr, t_scs))
    }
    do.call(rbind, lapply(names(out), function(m) {
      rk <- out[[m]]
      data.frame(rep = r, method = m, q_emp = mean(dat$time[dat$status == 1] <= cal$t0),
                 mms = max(rk[act]), all = all(rk[act] <= d),
                 sel_crossing = mean(rk[grp$crossing] <= d),
                 sel_transient = mean(rk[grp$transient] <= d),
                 sel_constant = mean(rk[grp$constant] <= d))
    }))
  }, mc.cores = CORES)
  cbind(q = q, censoring = censoring, cp = cp, n = n, t0 = cal$t0, do.call(rbind, res))
}

settings <- expand.grid(q = QS, censoring = c("homogeneous", "heterogeneous"), cp = 0.4,
                        n = 200, stringsAsFactors = FALSE)
t_start <- Sys.time()
out <- lapply(seq_len(nrow(settings)), function(i) {
  s <- settings[i, ]
  r <- run_setting(s$q, s$censoring, s$cp, s$n)
  cat(sprintf("[%d/%d] q=%.3f %s t0=%.3f (%.1f min)\n", i, nrow(settings), s$q, s$censoring,
              r$t0[1], as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  r
})
mis <- do.call(rbind, out)
saveRDS(mis, sprintf("simulations/results/misalign%s.rds", if (R_REP < 200) "_pilot" else ""))
writeLines(capture.output(sessionInfo()), "simulations/results/sessionInfo_misalign.txt")
cat("Total time:", format(Sys.time() - t_start), "\n")
