# Discrete covariates (revision, round 1). Run from the repository root:
#   Rscript simulations/run_discrete.R [R_REP]
# Covariates are generated as in Examples 3 and 4 and then discretised by
# column: j %% 3 == 1 binary (prevalence 0.1-0.5, varying with j), j %% 3 == 2
# ternary (genotype-like, frequencies 0.50/0.35/0.15), j %% 3 == 0 continuous.
# Survival times are generated from the discretised covariates, so the active
# set (Ex 3D: 1 bin, 2 tern, 21 cont, 22 bin, 41 tern, 42 cont;
# Ex 4D: 1 bin, 21 cont, 22 bin, 41 tern) mixes all three types.
# A global-null design (no active covariates) checks whether a method favours
# one covariate type.
source("simulations/sim_functions.R")
library(parallel)
args <- commandArgs(trailingOnly = TRUE)
R_REP <- if (length(args)) as.integer(args[1]) else 200
# second argument "contactive": Example 4 with all active covariates kept
# continuous, among the same mixed inactive covariates
MODE <- if (length(args) > 1) args[2] else "main"
KEEP_CONT <- if (MODE == "contactive") c(1, 21, 22, 41) else integer(0)
P <- 2000; K <- 4; B_NULL <- 200
CORES <- max(1, detectCores() - 1)

col_type <- function(p) c("continuous", "binary", "ternary")[(seq_len(p) %% 3) + 1]
prev <- function(j) 0.1 + 0.4 * ((j * 0.618034) %% 1)
discretise <- function(Z) {
  p <- ncol(Z); ty <- col_type(p); ty[intersect(KEEP_CONT, seq_len(p))] <- "continuous"
  for (j in which(ty == "binary")) Z[, j] <- as.numeric(Z[, j] > qnorm(1 - prev(j)))
  for (j in which(ty == "ternary")) Z[, j] <- as.numeric(cut(Z[, j], c(-Inf, qnorm(c(0.5, 0.85)), Inf))) - 1
  Z
}
gen_Z_cont <- gen_Z
gen_Z <- function(n, p, rho) discretise(gen_Z_cont(n, p, rho))   # used by calibration and gen_data

rank_desc <- function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r }
methods_ranks <- function(dat) {
  common <- scs_plus_utility(dat$time, dat$status, dat$Z, K = K, B = B_NULL, null = "common")
  patt <- scs_plus_utility(dat$time, dat$status, dat$Z, K = K, B = B_NULL, null = "pattern")
  list(GR = rank_desc(common$gr), SCS = rank_desc(common$scs),
       `SCS+ common` = rank_desc(common$utility), `SCS+ pattern` = rank_desc(patt$utility),
       PL = rank_desc(slicescreen:::cox_score_screen(dat$Z, dat$time, dat$status)))
}
groups <- function(example) switch(as.character(example),
  "3" = list(constant = 1:2, crossing = 21:22, transient = 41:42),
  "4" = list(constant = 1, crossing = 21:22, transient = 41))

run_setting <- function(example, censoring, cp, n, seed = 777) {
  rho <- 0.5; ty <- col_type(P); ty[KEEP_CONT] <- "continuous"
  if (example == 0) {                         # global null: Y ~ Exp(1), independent of Z
    act <- integer(0)
    kap <- if (censoring == "homogeneous") 0 else 1
    theta <- uniroot(function(lt) { set.seed(1); Z <- gen_Z(2e5, 9, rho); Y <- rexp(2e5)
      mean(runif(2e5) * exp(lt) * exp(kap * (Z[, 1] + Z[, 4] + Z[, 9])) < Y) - cp }, c(-10, 10))$root
    cal <- list(theta = exp(theta), t0 = NA)
  } else {
    cal <- calibrate_tv(example, censoring, cp, rho, t0_range = c(0.005, 5))
    act <- active_set(example)
  }
  d <- floor(n / log(n))
  res <- mclapply(seq_len(R_REP), function(r) {
    set.seed(seed * 1000 + r)
    if (example == 0) {
      Z <- gen_Z(n, P, rho); Y <- rexp(n)
      kap <- if (censoring == "homogeneous") 0 else 1
      C <- runif(n) * cal$theta * exp(kap * (Z[, 1] + Z[, 4] + Z[, 9]))
      dat <- list(time = pmin(Y, C), status = as.integer(Y <= C), Z = Z)
    } else dat <- gen_data(n, P, example, "none", censoring, cal$theta, rho, cal$t0)
    rks <- methods_ranks(dat)
    do.call(rbind, lapply(names(rks), function(m) {
      rk <- rks[[m]]; top <- rk <= d
      row <- data.frame(rep = r, method = m, cens = 1 - mean(dat$status),
                        mms = if (length(act)) max(rk[act]) else NA,
                        all = if (length(act)) all(top[act]) else NA,
                        share_bin = mean(ty[top] == "binary"),
                        share_tern = mean(ty[top] == "ternary"),
                        share_cont = mean(ty[top] == "continuous"))
      if (example > 0) {
        for (g in names(groups(example))) row[[paste0("sel_", g)]] <- mean(top[groups(example)[[g]]])
        for (t in c("binary", "ternary", "continuous")) row[[paste0("sel_", t)]] <- mean(top[act[ty[act] == t]])
      }
      row
    }))
  }, mc.cores = CORES)
  out <- do.call(rbind, res)
  cbind(example = example, censoring = censoring, cp = cp, n = n, t0 = cal$t0, out)
}

settings <- if (MODE == "contactive")
  expand.grid(example = 4, censoring = c("homogeneous", "heterogeneous"), cp = 0.4,
              n = c(100, 200), stringsAsFactors = FALSE) else rbind(
  expand.grid(example = c(3, 4), censoring = c("homogeneous", "heterogeneous"),
              cp = c(0.2, 0.4), n = c(100, 200), stringsAsFactors = FALSE),
  expand.grid(example = 0, censoring = c("homogeneous", "heterogeneous"),
              cp = 0.4, n = c(100, 200), stringsAsFactors = FALSE))
t_start <- Sys.time()
out <- lapply(seq_len(nrow(settings)), function(i) {
  s <- settings[i, ]
  r <- run_setting(s$example, s$censoring, s$cp, s$n)
  cat(sprintf("[%d/%d] Ex%d %s cp=%.1f n=%d (%.1f min)\n", i, nrow(settings), s$example,
              s$censoring, s$cp, s$n, as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  r
})
dsc <- do.call(rbind, lapply(out, function(x) { for (v in c("sel_constant", "sel_crossing", "sel_transient",
  "sel_binary", "sel_ternary", "sel_continuous")) if (is.null(x[[v]])) x[[v]] <- NA; x }))
saveRDS(dsc, sprintf("simulations/results/discrete%s%s.rds", if (MODE == "contactive") "_contactive" else "",
                     if (R_REP < 200) "_pilot" else ""))
writeLines(capture.output(sessionInfo()), "simulations/results/sessionInfo_discrete.txt")
cat("Total time:", format(Sys.time() - t_start), "\n")
