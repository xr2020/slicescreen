# Data-generating mechanisms and evaluation for the simulation studies.
# Examples 1 and 2 reproduce the designs of Xu, Li and Ying (2020, SJS,
# Section 5); Examples 3 and 4 add time-varying (crossing / transient)
# covariate effects, the situation flagged in Section 7 of that paper.
suppressPackageStartupMessages(library(slicescreen))

# AR(1)-correlated standard normal covariates, corr(Z_i, Z_j) = rho^|i-j|
gen_Z <- function(n, p, rho) {
  Z <- matrix(rnorm(n * p), n, p)
  if (rho != 0) {
    s <- sqrt(1 - rho^2)
    for (j in 2:p) Z[, j] <- rho * Z[, j - 1] + s * Z[, j]
  }
  Z
}

gen_error <- function(n, error) {
  switch(error,
    normal  = rnorm(n),
    extreme = log(rexp(n)),          # standard (minimum) extreme value
    logistic = rlogis(n))
}

# H(t) = log{0.5 (e^{2t} - 1)}  =>  H^{-1}(u) = 0.5 log(2 e^u + 1)
Hinv <- function(u) 0.5 * log(2 * exp(u) + 1)

# ---------------------------------------------------------------------------
# Example 1 (SJS Example 1): linear transformation model
#   H(Y) = -beta'Z + 0.5 eps, beta = (1.8 x5, 0 x5, -1.8 x5, 0, ...)
# Example 2 (SJS Example 2): nonlinear transformation model
#   H(Y) = -Z1^2 - cos(Z2) - Z6^3 - sin(Z7) - Z8 + 0.5 eps
# Censoring C ~ U[0, theta exp(kappa'Z)], kappa = 0 (homogeneous) or the
# heterogeneous vectors of SJS.
# ---------------------------------------------------------------------------
lin_pred_survival <- function(Z, example) {
  if (example == 1) {
    beta <- c(rep(1.8, 5), rep(0, 5), rep(-1.8, 5))
    -drop(Z[, 1:15] %*% beta)
  } else {
    -(Z[, 1]^2 + cos(Z[, 2]) + Z[, 6]^3 + sin(Z[, 7]) + Z[, 8])
  }
}

kappa_vec <- function(example, censoring) {
  if (censoring == "homogeneous") return(numeric(0))
  if (example == 1) c(rep(3, 3), rep(0, 4), 3, -3, 0, rep(-3, 3))
  else c(1, rep(0, 6), 1, 1)
}

active_set <- function(example) {
  switch(as.character(example),
    "1" = c(1:5, 11:15),
    "2" = c(1, 2, 6, 7, 8),
    "3" = c(1, 2, 21, 22, 41, 42),
    "4" = c(1, 21, 22, 41))
}

# ---------------------------------------------------------------------------
# Example 3: Cox model with time-varying coefficients (piecewise constant,
# change point t0). Covariates 1-2: constant effect b; 21-22: crossing effect
# (+b before t0, -b after); 41-42: transient effect (b before t0, 0 after).
# Example 4: one covariate of each type, with the crossing effect tuned so
# that the overall Gehan contrast is close to zero.
# Baseline hazard 1.
# ---------------------------------------------------------------------------
tv_coef <- function(example, p) {
  early <- late <- numeric(p)
  if (example == 3) {
    early[c(1, 2)] <- 0.7;  late[c(1, 2)] <- 0.7     # constant effects
    early[c(21, 22)] <- 1;  late[c(21, 22)] <- -1    # crossing effects
    early[c(41, 42)] <- 1;  late[c(41, 42)] <- 0     # transient effects
  } else {
    early[1] <- 0.7;  late[1] <- 0.7
    early[c(21, 22)] <- 1; late[c(21, 22)] <- -1     # cancelling crossing
    early[41] <- 1; late[41] <- 0
  }
  list(early = early, late = late)
}

gen_tv_times_E <- function(Z, example, t0, E) {
  cf <- tv_coef(example, ncol(Z))
  idx <- which(cf$early != 0 | cf$late != 0)
  h1 <- exp(drop(Z[, idx, drop = FALSE] %*% cf$early[idx]))
  h2 <- exp(drop(Z[, idx, drop = FALSE] %*% cf$late[idx]))
  ifelse(E <= h1 * t0, E / h1, t0 + (E - h1 * t0) / h2)
}
gen_tv_times <- function(Z, example, t0) gen_tv_times_E(Z, example, t0, rexp(nrow(Z)))

kappa_tv <- function(censoring) {
  if (censoring == "homogeneous") numeric(0) else c(1, 0, 0, 1, 0, 0, 0, 0, 1)
}

# survival times for any example, using only the first `q` columns needed
gen_survival <- function(Z, example, error, t0 = 0.5) {
  if (example %in% 1:2) {
    Hinv(lin_pred_survival(Z, example) + 0.5 * gen_error(nrow(Z), error))
  } else gen_tv_times(Z, example, t0)
}

cens_scale <- function(Z, example, censoring) {
  kap <- if (example %in% 1:2) kappa_vec(example, censoring) else
    kappa_tv(censoring)
  if (length(kap) == 0) rep(1, nrow(Z)) else
    exp(drop(Z[, seq_along(kap), drop = FALSE] %*% kap))
}

# Population Gehan contrast S_k(0) = E[Delta_1 I(X_1 <= X_2){I(Z_1k <= 0) -
# I(Z_2k <= 0)}], estimated from a large sample in O(N log N).
gehan_at_zero <- function(time, status, z) {
  b <- as.numeric(z <= 0)
  o <- order(time, decreasing = TRUE)
  A <- cumsum(b[o]); R <- seq_along(o)          # risk-set sums (no ties)
  Ao <- numeric(length(b)); Ro <- numeric(length(b))
  Ao[o] <- A; Ro[o] <- R
  sum(status * (b * Ro - Ao)) / length(b)^2
}

# For Example 4 choose the change point t0 (and theta jointly) so that the
# Gehan contrast of the crossing covariates vanishes: their effect is then
# invisible to any statistic that integrates over the whole time axis.
calibrate_tv <- function(example, censoring, cp, rho, N = 2e5, seed = 1,
                         t0_range = c(0.05, 5)) {
  t0 <- 0.5
  for (it in 1:4) {
    theta <- calibrate_theta(example, "none", censoring, cp, rho, N, seed, t0)
    if (example != 4) break
    set.seed(seed + 1)
    Z <- gen_Z(N, 45, rho)
    E <- rexp(N); U <- runif(N); a <- cens_scale(Z, example, censoring)
    f <- function(lt) {
      Y <- gen_tv_times_E(Z, example, exp(lt), E)
      C <- U * theta * a
      gehan_at_zero(pmin(Y, C), as.integer(Y <= C), Z[, 21])
    }
    t0 <- exp(uniroot(f, log(t0_range), tol = 1e-6)$root)
  }
  list(theta = theta, t0 = t0)
}

# Calibrate theta so that the censoring proportion is `cp`, using a large
# Monte Carlo sample of the covariates that matter.
calibrate_theta <- function(example, error, censoring, cp, rho,
                            N = 2e5, seed = 1, t0 = 0.5) {
  set.seed(seed)
  q <- if (example %in% 1:2) 15 else 45
  Z <- gen_Z(N, q, rho)
  Y <- gen_survival(Z, example, error, t0)
  a <- cens_scale(Z, example, censoring)
  U <- runif(N)
  f <- function(lt) mean(U * exp(lt) * a < Y) - cp
  exp(uniroot(f, c(-15, 15), tol = 1e-8)$root)
}

gen_data <- function(n, p, example, error, censoring, theta, rho, t0 = 0.5) {
  Z <- gen_Z(n, p, rho)
  Y <- gen_survival(Z, example, error, t0)
  C <- runif(n) * theta * cens_scale(Z, example, censoring)
  list(time = pmin(Y, C), status = as.integer(Y <= C), Z = Z)
}

# Ranks under every method for one data set.
screen_all <- function(dat, Ks_inc = c(2, 3, 4), Ks_cum = c(4, 10)) {
  rk <- function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r }
  out <- list()
  base <- scs_utility(dat$time, dat$status, dat$Z, K = 1)
  out$GR <- rk(base$gr)
  for (K in Ks_inc) {
    u <- scs_utility(dat$time, dat$status, dat$Z, K = K)
    out[[paste0("SCS", K)]] <- rk(u$scs)
  }
  for (K in Ks_cum) {
    u <- scs_utility(dat$time, dat$status, dat$Z, K = K)
    out[[paste0("CUM", K)]] <- rk(u$cum)
  }
  out$PL <- rk(slicescreen:::cox_score_screen(dat$Z, dat$time, dat$status))
  out
}
