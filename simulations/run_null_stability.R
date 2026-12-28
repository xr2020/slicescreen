# Stability of the permutation null moments used by SCS+ (revision, round 1).
# Run from the repository root:  Rscript simulations/run_null_stability.R
# For each data set the utilities are computed once; the null moments are then
# re-estimated M times with independent permutations for each B. We record the
# Monte Carlo coefficient of variation of the four null moments, the overlap
# of the top-d SCS+ sets across re-estimations, and the proportion All.
source("simulations/sim_functions.R")
library(parallel)
P <- 2000; K <- 4; R_DATA <- 50; M <- 10; BS <- c(50, 100, 200, 500, 1000)
CORES <- 3

one_setting <- function(example, censoring, cp, n, seed = 99) {
  error <- if (example == 1) "normal" else "none"
  rho <- if (example <= 2) 0.8 else 0.5
  cal <- if (example <= 2) list(theta = calibrate_theta(example, error, censoring, cp, rho), t0 = 0.5)
         else calibrate_tv(example, censoring, cp, rho)
  act <- active_set(example); d <- floor(n / log(n))
  res <- mclapply(seq_len(R_DATA), function(r) {
    set.seed(seed * 1000 + r)
    dat <- gen_data(n, P, example, error, censoring, cal$theta, rho, cal$t0)
    edges <- slice_edges(dat$time, dat$status, K)
    u <- scs_utility(dat$time, dat$status, dat$Z, edges = edges)
    do.call(rbind, lapply(BS, function(B) {
      mom <- matrix(NA, M, 4); tops <- vector("list", M); allv <- logical(M)
      for (m in seq_len(M)) {
        nm <- null_moments(dat$time, dat$status, edges = edges, B = B)
        mom[m, ] <- c(nm$gr, nm$scs)
        tt <- pmax((u$gr - nm$gr[["mean"]]) / nm$gr[["sd"]], (u$scs - nm$scs[["mean"]]) / nm$scs[["sd"]])
        tops[[m]] <- order(tt, decreasing = TRUE)[1:d]
        allv[m] <- all(act %in% tops[[m]])
      }
      ov <- combn(M, 2, function(ij) length(intersect(tops[[ij[1]]], tops[[ij[2]]])) / d)
      cv <- apply(mom, 2, sd) / abs(colMeans(mom))
      data.frame(rep = r, B = B, cv_gr_mean = cv[1], cv_gr_sd = cv[2], cv_scs_mean = cv[3],
                 cv_scs_sd = cv[4], overlap = mean(ov), min_overlap = min(ov),
                 all = mean(allv), all_varies = length(unique(allv)) > 1)
    }))
  }, mc.cores = CORES)
  cbind(example = example, censoring = censoring, cp = cp, n = n, do.call(rbind, res))
}

st <- rbind(one_setting(1, "heterogeneous", 0.4, 100),
            one_setting(4, "heterogeneous", 0.4, 200),
            one_setting(4, "homogeneous", 0.4, 100))
saveRDS(st, "simulations/results/null_stability.rds")
print(aggregate(cbind(cv_gr_mean, cv_gr_sd, cv_scs_mean, cv_scs_sd, overlap, min_overlap, all, all_varies) ~
                  example + censoring + n + B, data = st, FUN = mean), digits = 3)
