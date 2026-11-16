# Full simulation study. Run from the repository root:
#   Rscript simulations/run_sims.R
# Results are written to simulations/results/.
source("simulations/sim_functions.R")
library(parallel)
R_REP <- 200; P <- 2000; K_DEFAULT <- 4; B_NULL <- 200
CORES <- max(1, detectCores() - 1)
dir.create("simulations/results", showWarnings = FALSE)

rank_desc <- function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r }

methods_ranks <- function(dat, K) {
  sp <- scs_plus_utility(dat$time, dat$status, dat$Z, K = K, B = B_NULL)
  list(GR = rank_desc(sp$gr), SCS = rank_desc(sp$scs),
       `SCS+` = rank_desc(sp$utility),
       PL = rank_desc(slicescreen:::cox_score_screen(dat$Z, dat$time, dat$status)))
}

effect_groups <- function(example) {
  switch(as.character(example),
    "3" = list(constant = 1:2, crossing = 21:22, transient = 41:42),
    "4" = list(constant = 1, crossing = 21:22, transient = 41),
    NULL)
}

run_setting <- function(example, error, censoring, cp, n, K = K_DEFAULT,
                        seed = 2026) {
  rho <- if (example <= 2) 0.8 else 0.5
  cal <- if (example <= 2)
    list(theta = calibrate_theta(example, error, censoring, cp, rho), t0 = 0.5)
  else calibrate_tv(example, censoring, cp, rho)
  act <- active_set(example); d <- floor(n / log(n)); grp <- effect_groups(example)
  res <- mclapply(seq_len(R_REP), function(r) {
    set.seed(seed * 1000 + r)
    dat <- gen_data(n, P, example, error, censoring, cal$theta, rho, cal$t0)
    rks <- methods_ranks(dat, K)
    do.call(rbind, lapply(names(rks), function(m) {
      rk <- rks[[m]]
      row <- data.frame(rep = r, method = m, cens = 1 - mean(dat$status),
                        mms = max(rk[act]), all = all(rk[act] <= d))
      for (g in c("constant", "crossing", "transient"))
        row[[paste0("sel_", g)]] <- if (is.null(grp)) NA_real_ else mean(rk[grp[[g]]] <= d)
      row
    }))
  }, mc.cores = CORES)
  out <- do.call(rbind, res)
  cbind(example = example, error = error, censoring = censoring, cp = cp,
        n = n, K = K, t0 = cal$t0, out)
}

settings <- rbind(
  expand.grid(example = 1, error = c("normal", "extreme", "logistic"),
              censoring = c("homogeneous", "heterogeneous"), cp = c(0.2, 0.4),
              n = c(100, 200), stringsAsFactors = FALSE),
  expand.grid(example = 2, error = c("normal", "extreme", "logistic"),
              censoring = c("homogeneous", "heterogeneous"), cp = c(0.2, 0.4),
              n = 200, stringsAsFactors = FALSE),
  expand.grid(example = 3:4, error = "none",
              censoring = c("homogeneous", "heterogeneous"), cp = c(0.2, 0.4),
              n = c(100, 200), stringsAsFactors = FALSE))

t_start <- Sys.time()
all_res <- vector("list", nrow(settings))
for (i in seq_len(nrow(settings))) {
  s <- settings[i, ]
  all_res[[i]] <- run_setting(s$example, s$error, s$censoring, s$cp, s$n)
  cat(sprintf("[%d/%d] Ex%d %s %s cp=%.1f n=%d done (%.1f min)\n", i,
              nrow(settings), s$example, s$error, s$censoring, s$cp, s$n,
              as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}
main <- do.call(rbind, all_res)
saveRDS(main, "simulations/results/main.rds")

# Sensitivity to the number of slices K for SCS and SCS+
sens_set <- expand.grid(example = c(1, 4), censoring = c("homogeneous", "heterogeneous"),
                        K = c(2, 3, 4, 6, 8), stringsAsFactors = FALSE)
sens <- do.call(rbind, lapply(seq_len(nrow(sens_set)), function(i) {
  s <- sens_set[i, ]
  run_setting(s$example, if (s$example == 1) "normal" else "none", s$censoring,
              0.4, if (s$example == 1) 100 else 200, K = s$K)
}))
saveRDS(sens, "simulations/results/sensitivity_K.rds")
writeLines(capture.output(sessionInfo()), "simulations/results/sessionInfo.txt")
cat("Total time:", format(Sys.time() - t_start), "\n")
