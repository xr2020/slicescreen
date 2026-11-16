#' Slice edges from quantiles of the observed event times
#'
#' Partitions the time axis into \code{K} slices whose interior edges are the
#' \eqn{m/K} quantiles (\eqn{m = 1, \ldots, K-1}) of the uncensored observed
#' times, so that each slice contains about the same number of events.
#'
#' @param time observed times \eqn{X_i = \min(Y_i, C_i)}.
#' @param status event indicators \eqn{\Delta_i}.
#' @param K number of slices (\code{K = 1} gives a single slice).
#' @return numeric vector of the \code{K - 1} interior edges.
#' @export
slice_edges <- function(time, status, K) {
  stopifnot(K >= 1)
  if (K == 1) return(numeric(0))
  ev <- time[status == 1]
  as.numeric(stats::quantile(ev, probs = seq_len(K - 1) / K, type = 1,
                             names = FALSE))
}

#' Assign observations to time slices
#'
#' @param time observed times.
#' @param edges interior slice edges (increasing).
#' @return integer slice labels in \code{1, ..., length(edges) + 1}; slice
#'   \eqn{m} is \eqn{(t_{m-1}, t_m]} with \eqn{t_0 = -\infty},
#'   \eqn{t_K = \infty}.
#' @keywords internal
slice_index <- function(time, edges) {
  if (length(edges) == 0) return(rep.int(1L, length(time)))
  as.integer(findInterval(time, edges, left.open = TRUE) + 1L)
}

check_inputs <- function(time, status, Z) {
  Z <- as.matrix(Z)
  storage.mode(Z) <- "double"
  if (nrow(Z) != length(time) || length(time) != length(status))
    stop("'time', 'status' and the rows of 'Z' must have the same length.")
  if (anyNA(Z) || anyNA(time) || anyNA(status))
    stop("missing values are not allowed.")
  if (!all(status %in% c(0, 1))) stop("'status' must be 0/1.")
  list(time = as.numeric(time), status = as.integer(status), Z = Z)
}

#' Sliced Gehan screening utilities
#'
#' Computes, for every covariate, the sliced Gehan screening utility
#' \deqn{\hat D_k^{(K)} = n^{-1}\sum_{l=1}^n \sum_{m=1}^K
#'   \hat\Psi_{km}^2(Z_{lk}),}
#' where \eqn{\hat\Psi_{km}(z)} is the Gehan statistic of Xu, Li and Ying
#' (2020) restricted to failures in the \eqn{m}-th time slice. With
#' \code{K = 1} it reduces to the Gehan rank screening utility of Xu, Li and
#' Ying (2020).
#'
#' @param time observed times.
#' @param status event indicators (1 = event, 0 = censored).
#' @param Z \eqn{n \times p} covariate matrix.
#' @param K number of time slices.
#' @param edges optional interior slice edges; by default the event-time
#'   quantiles from \code{\link{slice_edges}}.
#' @return a list with components \code{scs} (sliced utility), \code{gr}
#'   (Gehan rank utility, identical for every \code{K}), \code{edges} and
#'   \code{K}.
#' @references Xu, J., Li, W. K. and Ying, Z. (2020). Variable screening for
#'   survival data in the presence of heterogeneous censoring.
#'   \emph{Scandinavian Journal of Statistics}, 47, 1171--1191.
#' @export
scs_utility <- function(time, status, Z, K = 3, edges = NULL) {
  d <- check_inputs(time, status, Z)
  if (is.null(edges)) edges <- slice_edges(d$time, d$status, K)
  K <- length(edges) + 1L
  sl <- slice_index(d$time, edges)
  inc <- gehan_increments(d$time, d$status, sl, K)
  u <- slice_utilities(d$Z, inc)
  nm <- colnames(d$Z)
  scs <- u[, 1]; gr <- u[, 2]; cum <- u[, 3]
  names(scs) <- names(gr) <- names(cum) <- nm
  list(scs = scs, cum = cum, gr = gr, edges = edges, K = K)
}

#' Variable screening for censored survival data
#'
#' Ranks covariates by a marginal screening utility and keeps the top
#' \code{d}.
#'
#' @inheritParams scs_utility
#' @param method \code{"scsplus"} (combined rule, default), \code{"scs"}
#'   (sliced Gehan screening), \code{"gr"} (Gehan rank screening of Xu, Li
#'   and Ying, 2020) or \code{"pl"} (marginal Cox partial-likelihood score
#'   screening).
#' @param d number of covariates to keep; default \eqn{\lfloor n/\log n
#'   \rfloor}.
#' @param B number of permutations for the null standardisation used by
#'   \code{"scsplus"}.
#' @return a list with \code{selected} (column indices, best first),
#'   \code{utility} and \code{rank} (rank of each covariate, 1 = best).
#' @export
screen_surv <- function(time, status, Z,
                        method = c("scsplus", "scs", "gr", "pl"),
                        K = 4, d = NULL, edges = NULL, B = 200) {
  method <- match.arg(method)
  dat <- check_inputs(time, status, Z)
  n <- length(dat$time)
  if (is.null(d)) d <- floor(n / log(n))
  util <- switch(method,
    scsplus = scs_plus_utility(dat$time, dat$status, dat$Z, K, edges, B)$utility,
    scs = scs_utility(dat$time, dat$status, dat$Z, K, edges)$scs,
    gr  = scs_utility(dat$time, dat$status, dat$Z, K = 1)$gr,
    pl  = cox_score_screen(dat$Z, dat$time, dat$status))
  names(util) <- colnames(dat$Z)
  ord <- order(util, decreasing = TRUE)
  rk <- integer(length(util)); rk[ord] <- seq_along(ord)
  list(selected = ord[seq_len(min(d, length(ord)))], utility = util,
       rank = rk, method = method, d = d)
}

#' Null standardisation of the Gehan-type utilities
#'
#' If \eqn{Z_k} is continuous and independent of \eqn{(Y, C)}, the ranks of
#' \eqn{Z_{1k}, \ldots, Z_{nk}} are a uniform random permutation independent
#' of \eqn{(X_i, \Delta_i)}, so the null distribution of every utility is the
#' same for all covariates and depends only on the observed
#' \eqn{(X_i, \Delta_i)}. Its mean and standard deviation are estimated from
#' \code{B} random permutations used as pseudo-covariates.
#'
#' @inheritParams scs_utility
#' @param B number of permutations.
#' @return list with the null means and standard deviations of the sliced
#'   (\code{scs}) and unsliced (\code{gr}) utilities.
#' @export
null_moments <- function(time, status, K = 4, edges = NULL, B = 200) {
  n <- length(time)
  P <- vapply(seq_len(B), function(b) as.numeric(sample.int(n)), numeric(n))
  u <- scs_utility(time, status, P, K = K, edges = edges)
  list(scs = c(mean = mean(u$scs), sd = stats::sd(u$scs)),
       gr = c(mean = mean(u$gr), sd = stats::sd(u$gr)))
}

#' Combined sliced and unsliced Gehan screening (SCS+)
#'
#' Ranks covariates by \eqn{\max\{T_k^{GR}, T_k^{SCS}\}}, where each
#' \eqn{T} is the utility centred and scaled by its permutation null moments
#' (\code{\link{null_moments}}). The unsliced Gehan utility of Xu, Li and
#' Ying (2020) is most powerful for effects that act in one direction
#' throughout follow-up, the sliced utility for effects that change sign or
#' are confined to part of the follow-up; the combined rule keeps both.
#'
#' @inheritParams null_moments
#' @param Z \eqn{n \times p} covariate matrix.
#' @return list with the combined \code{utility}, the standardised
#'   components \code{t_gr} and \code{t_scs}, and the raw utilities.
#' @export
scs_plus_utility <- function(time, status, Z, K = 4, edges = NULL, B = 200) {
  d <- check_inputs(time, status, Z)
  if (is.null(edges)) edges <- slice_edges(d$time, d$status, K)
  u <- scs_utility(d$time, d$status, d$Z, edges = edges)
  nm <- null_moments(d$time, d$status, edges = edges, B = B)
  t_gr <- (u$gr - nm$gr[["mean"]]) / nm$gr[["sd"]]
  t_scs <- (u$scs - nm$scs[["mean"]]) / nm$scs[["sd"]]
  list(utility = pmax(t_gr, t_scs), t_gr = t_gr, t_scs = t_scs,
       scs = u$scs, gr = u$gr, edges = edges)
}

#' Minimum model size
#'
#' Smallest number of top-ranked covariates that contains every active
#' covariate.
#'
#' @param rank ranks of all covariates (1 = best).
#' @param active indices of the active covariates.
#' @export
min_model_size <- function(rank, active) max(rank[active])

#' Brute-force reference implementation (for testing)
#'
#' Direct \eqn{O(n^3)} evaluation of the sliced and unsliced Gehan utilities
#' for a single covariate, following the definitions literally.
#' @keywords internal
scs_bruteforce <- function(time, status, z, edges) {
  n <- length(time)
  sl <- slice_index(time, edges); K <- length(edges) + 1L
  scs <- 0; gr <- 0; cum <- 0
  for (l in seq_len(n)) {
    b <- as.numeric(z <= z[l])
    psi <- numeric(K)
    for (i in which(status == 1)) {
      for (j in seq_len(n)) {
        if (time[i] <= time[j])
          psi[sl[i]] <- psi[sl[i]] + (b[i] - b[j])
      }
    }
    psi <- psi / n^2
    scs <- scs + sum(psi^2)
    gr <- gr + sum(psi)^2
    cum <- cum + mean(cumsum(psi)^2)
  }
  c(scs = scs / n, gr = gr / n, cum = cum / n)
}
