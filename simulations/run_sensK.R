# Extended sensitivity study for the number of slices K (revision, round 1).
# Run from the repository root:  Rscript simulations/run_sensK.R
# Every data set is screened with all K, so comparisons across K are paired.
# Methods per data set:
#   GR (= SCS with K = 1); SCS_K and SCS+_K for K in KS;
#   SCS+ad: max of the null-standardised GR, SCS_2, SCS_3 and SCS_4 utilities
#   (a data-adaptive choice of K among 2-4).
# Output: simulations/results/sensitivity_K2.rds
source("simulations/sim_functions.R")
library(parallel)
args <- commandArgs(trailingOnly = TRUE)
R_REP <- if (length(args)) as.integer(args[1]) else 200
P <- 2000; B_NULL <- 200; KS <- c(2, 3, 4, 6, 8); K_AD <- c(2, 3, 4)
CORES <- max(1, detectCores() - 1)
dir.create("simulations/results", showWarnings = FALSE)

rank_desc <- function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r }
effect_groups <- function(example) switch(as.character(example),
  "3" = list(constant = 1:2, crossing = 21:22, transient = 41:42),
  "4" = list(constant = 1, crossing = 21:22, transient = 41), NULL)

screen_K <- function(dat) {
  out <- list(); tz <- list()
  for (K in KS) {
    edges <- slice_edges(dat$time, dat$status, K)
    u <- scs_utility(dat$time, dat$status, dat$Z, edges = edges)
    nm <- null_moments(dat$time, dat$status, edges = edges, B = B_NULL)
    t_gr <- (u$gr - nm$gr[["mean"]]) / nm$gr[["sd"]]
    t_scs <- (u$scs - nm$scs[["mean"]]) / nm$scs[["sd"]]
    if (K == KS[1]) { out$GR <- rank_desc(u$gr); tz$GR <- t_gr }
    out[[paste0("SCS_", K)]] <- rank_desc(u$scs)
    out[[paste0("SCS+_", K)]] <- rank_desc(pmax(t_gr, t_scs))
    tz[[paste0("SCS_", K)]] <- t_scs
  }
  out[["SCS+ad"]] <- rank_desc(do.call(pmax, tz[c("GR", paste0("SCS_", K_AD))]))
  out
}

run_setting <- function(example, censoring, cp, n, seed = 4242) {
  error <- if (example == 1) "normal" else "none"
  rho <- if (example <= 2) 0.8 else 0.5
  cal <- if (example <= 2)
    list(theta = calibrate_theta(example, error, censoring, cp, rho), t0 = 0.5)
  else calibrate_tv(example, censoring, cp, rho, t0_range = c(0.005, 5))
  act <- active_set(example); d <- floor(n / log(n)); grp <- effect_groups(example)
  res <- mclapply(seq_len(R_REP), function(r) {
    set.seed(seed * 1000 + r)
    dat <- gen_data(n, P, example, error, censoring, cal$theta, rho, cal$t0)
    rks <- screen_K(dat)
    do.call(rbind, lapply(names(rks), function(m) {
      rk <- rks[[m]]
      row <- data.frame(rep = r, method = m, events = sum(dat$status),
                        cens = 1 - mean(dat$status), mms = max(rk[act]),
                        all = all(rk[act] <= d))
      for (g in c("constant", "crossing", "transient"))
        row[[paste0("sel_", g)]] <- if (is.null(grp)) NA_real_ else mean(rk[grp[[g]]] <= d)
      row
    }))
  }, mc.cores = CORES)
  cbind(example = example, censoring = censoring, cp = cp, n = n, t0 = cal$t0,
        do.call(rbind, res))
}

settings <- expand.grid(example = c(1, 3, 4), censoring = c("homogeneous", "heterogeneous"),
                        cp = c(0.2, 0.4, 0.6), n = c(100, 200), stringsAsFactors = FALSE)
t_start <- Sys.time()
out <- vector("list", nrow(settings))
for (i in seq_len(nrow(settings))) {
  s <- settings[i, ]
  out[[i]] <- tryCatch(run_setting(s$example, s$censoring, s$cp, s$n),
                       error = function(e) { message("FAILED ", i, ": ", conditionMessage(e)); NULL })
  cat(sprintf("[%d/%d] Ex%d %s cp=%.1f n=%d (%.1f min)\n", i, nrow(settings), s$example,
              s$censoring, s$cp, s$n, as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}
sens2 <- do.call(rbind, out)
saveRDS(sens2, sprintf("simulations/results/sensitivity_K2%s.rds", if (R_REP < 200) "_pilot" else ""))
writeLines(capture.output(sessionInfo()), "simulations/results/sessionInfo_sensK2.txt")
cat("Total time:", format(Sys.time() - t_start), "\n")
