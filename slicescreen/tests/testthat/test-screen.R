test_that("fast utilities match the brute-force definition", {
  set.seed(1)
  n <- 30
  time <- round(rexp(n), 1)          # ties in time
  status <- rbinom(n, 1, 0.6)
  Z <- cbind(rnorm(n), round(rnorm(n)), rbinom(n, 1, 0.5))  # ties in Z
  for (K in 1:4) {
    edges <- slice_edges(time, status, K)
    fast <- scs_utility(time, status, Z, edges = edges)
    for (k in seq_len(ncol(Z))) {
      ref <- slicescreen:::scs_bruteforce(time, status, Z[, k], edges)
      expect_equal(fast$scs[[k]], ref[["scs"]], tolerance = 1e-12)
      expect_equal(fast$gr[[k]], ref[["gr"]], tolerance = 1e-12)
      expect_equal(fast$cum[[k]], ref[["cum"]], tolerance = 1e-12)
    }
  }
})

test_that("K = 1 sliced utility equals the Gehan rank utility", {
  set.seed(2)
  n <- 50
  time <- rexp(n); status <- rbinom(n, 1, 0.7); Z <- matrix(rnorm(n * 5), n)
  u <- scs_utility(time, status, Z, K = 1)
  expect_equal(u$scs, u$gr)
  expect_equal(u$cum, u$gr)
})

test_that("utilities are invariant to monotone transformations", {
  set.seed(3)
  n <- 60
  time <- rexp(n); status <- rbinom(n, 1, 0.7); Z <- matrix(rnorm(n * 4), n)
  a <- scs_utility(time, status, Z, K = 3)
  b <- scs_utility(log(time) * 2 + 5, status, exp(Z), K = 3)
  expect_equal(a$scs, b$scs)
  expect_equal(a$gr, b$gr)
})

test_that("Cox score screening matches survival::coxph score test", {
  skip_if_not_installed("survival")
  set.seed(4)
  n <- 80
  time <- round(rexp(n), 2); status <- rbinom(n, 1, 0.7)
  Z <- matrix(rnorm(n * 3), n)
  fast <- slicescreen:::cox_score_screen(Z, time, status)
  for (k in 1:3) {
    fit <- survival::coxph(survival::Surv(time, status) ~ Z[, k],
                           ties = "breslow")
    expect_equal(fast[k], unname(fit$score), tolerance = 1e-8)
  }
})

test_that("screen_surv returns d indices and consistent ranks", {
  set.seed(5)
  n <- 100; p <- 50
  Z <- matrix(rnorm(n * p), n)
  time <- rexp(n, exp(Z[, 1])); status <- rbinom(n, 1, 0.8)
  s <- screen_surv(time, status, Z, "scs", K = 3, d = 10)
  expect_length(s$selected, 10)
  expect_equal(s$rank[s$selected], 1:10)
  expect_equal(min_model_size(s$rank, 1), s$rank[1])
})

test_that("SCS+ combines standardised utilities", {
  set.seed(6)
  n <- 120; p <- 40
  Z <- matrix(rnorm(n * p), n)
  time <- rexp(n, exp(Z[, 1])); status <- rbinom(n, 1, 0.8)
  u <- scs_plus_utility(time, status, Z, K = 4, B = 100)
  expect_equal(u$utility, pmax(u$t_gr, u$t_scs))
  s <- screen_surv(time, status, Z, "scsplus", K = 4, d = 5)
  expect_true(1 %in% s$selected)
})

test_that("screen_surv warns about too few events per slice and K = 2", {
  set.seed(7)
  n <- 60
  time <- rexp(n); status <- rbinom(n, 1, 0.5); Z <- matrix(rnorm(n * 20), n)
  expect_warning(screen_surv(time, status, Z, method = "scs", K = 4),
                 "events per slice")
  expect_warning(screen_surv(time, status, Z, method = "scsplus", K = 2, B = 20),
                 "K = 2")
  expect_silent(screen_surv(time, status, Z, method = "scsplus", K = 3, B = 20))
})

test_that("tie-pattern null: auto equals common for continuous covariates", {
  set.seed(11)
  n <- 80; time <- rexp(n); status <- rbinom(n, 1, 0.7); Z <- matrix(rnorm(n * 10), n)
  set.seed(1); a <- scs_plus_utility(time, status, Z, K = 4, B = 50)
  set.seed(1); b <- scs_plus_utility(time, status, Z, K = 4, B = 50, null = "common")
  expect_equal(a$null, "common")
  expect_equal(a$utility, b$utility)
})

test_that("tie-pattern null moments match direct permutation of the covariate", {
  set.seed(12)
  n <- 60; time <- rexp(n); status <- rbinom(n, 1, 0.7)
  z <- rbinom(n, 1, 0.3)
  edges <- slice_edges(time, status, 3)
  set.seed(2)
  nm <- null_moments_pattern(time, status, cbind(z), edges = edges, B = 4000)
  set.seed(3)
  P <- replicate(4000, sample(z))
  u <- scs_utility(time, status, P, edges = edges)
  expect_equal(nm$scs_mean, mean(u$scs), tolerance = 0.05)
  expect_equal(nm$scs_sd, sd(u$scs), tolerance = 0.08)
  expect_equal(nm$gr_mean, mean(u$gr), tolerance = 0.05)
})

test_that("pattern standardisation centres discrete null covariates", {
  set.seed(13)
  n <- 100; time <- rexp(n); status <- rbinom(n, 1, 0.6)
  Z <- cbind(matrix(rbinom(n * 100, 1, 0.15), n), matrix(rnorm(n * 100), n),
             rep(1, n))
  sp <- scs_plus_utility(time, status, Z, K = 4, B = 200, null = "pattern")
  cm <- scs_plus_utility(time, status, Z, K = 4, B = 200, null = "common")
  expect_true(all(is.finite(sp$utility[1:200])))
  expect_equal(sp$utility[201], -Inf)
  # pattern-standardised binary columns have mean near 0; common-standardised do not
  expect_lt(abs(mean(sp$t_scs[1:100])), 0.35)
  expect_gt(abs(mean(cm$t_scs[1:100])), 0.35)
})
