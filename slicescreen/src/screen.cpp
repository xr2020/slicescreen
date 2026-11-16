// Core routines for sliced Gehan screening (SCS) and Gehan rank screening (GR).
//
// Notation (Xu, Li and Ying, 2020, Scand. J. Statist.):
//   observed time X_i, event indicator Delta_i, covariates Z_ik.
//   Dichotomised covariate Z_ik(z) = I(Z_ik <= z).
//
// For a partition of the time axis into K slices I_1, ..., I_K the
// within-slice Gehan statistic is
//   Psi_km(z) = n^{-2} sum_i sum_j Delta_i I(X_i in I_m) I(X_i <= X_j)
//                                  {Z_ik(z) - Z_jk(z)},
// so that sum_m Psi_km(z) = S_k(z), the Gehan statistic of Xu et al.
// The two screening utilities evaluated at z = Z_lk, l = 1, ..., n, are
//   GR : D_k   = n^{-1} sum_l { sum_m Psi_km(Z_lk) }^2
//   SCS: D_k^K = n^{-1} sum_l   sum_m Psi_km(Z_lk)^2
// Both are computed in O(n log n + nK) operations per covariate using
// the update  Psi_km(z) = sum_{s: Z_sk <= z} inc_{sm},  where
//   inc_{sm} = n^{-2} [ Delta_s I(X_s in I_m) R_s - #{i: Delta_i = 1,
//                       X_i in I_m, X_i <= X_s} ],
//   R_s = #{j : X_j >= X_s}.
#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix gehan_increments(NumericVector X, IntegerVector delta,
                               IntegerVector slice, int K) {
  // slice[i] in 1..K gives the slice of X_i (used only when delta[i] == 1).
  const int n = X.size();
  NumericMatrix inc(n, K);
  std::vector<int> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(),
            [&](int a, int b) { return X[a] < X[b]; });
  // risk-set sizes R_s = #{j: X_j >= X_s}, with ties handled exactly
  std::vector<double> R(n);
  // cnt[m] for subject s: events in slice m with X_i <= X_s (ties included)
  std::vector<double> cum(K, 0.0);
  int pos = 0;
  while (pos < n) {
    int end = pos;
    while (end + 1 < n && X[ord[end + 1]] == X[ord[pos]]) ++end;
    // add events of this tie group first (X_i <= X_s includes ties)
    for (int q = pos; q <= end; ++q) {
      int i = ord[q];
      if (delta[i] == 1) cum[slice[i] - 1] += 1.0;
    }
    double risk = static_cast<double>(n - pos);
    for (int q = pos; q <= end; ++q) {
      int s = ord[q];
      R[s] = risk;
      for (int m = 0; m < K; ++m) inc(s, m) = -cum[m];
      if (delta[s] == 1) inc(s, slice[s] - 1) += risk;
    }
    pos = end + 1;
  }
  const double scale = 1.0 / (static_cast<double>(n) * n);
  for (int s = 0; s < n; ++s)
    for (int m = 0; m < K; ++m) inc(s, m) *= scale;
  return inc;
}

// [[Rcpp::export]]
NumericMatrix slice_utilities(NumericMatrix Z, NumericMatrix inc) {
  // Returns a p x 3 matrix:
  //   column 1 = incremental sliced utility  n^{-1} sum_l sum_m Psi_km^2,
  //   column 2 = GR utility                  n^{-1} sum_l (sum_m Psi_km)^2,
  //   column 3 = cumulative sliced utility   n^{-1} sum_l K^{-1} sum_M
  //                                          (sum_{m <= M} Psi_km)^2.
  // With K = 1 all three coincide.
  const int n = Z.nrow(), p = Z.ncol(), K = inc.ncol();
  NumericMatrix out(p, 3);
  std::vector<int> ord(n);
  std::vector<double> psi(K);
  for (int k = 0; k < p; ++k) {
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(),
              [&](int a, int b) { return Z(a, k) < Z(b, k); });
    std::fill(psi.begin(), psi.end(), 0.0);
    double scs = 0.0, gr = 0.0, cum = 0.0;
    int pos = 0;
    while (pos < n) {
      int end = pos;
      while (end + 1 < n && Z(ord[end + 1], k) == Z(ord[pos], k)) ++end;
      for (int q = pos; q <= end; ++q) {
        int s = ord[q];
        for (int m = 0; m < K; ++m) psi[m] += inc(s, m);
      }
      double g = static_cast<double>(end - pos + 1), ss = 0.0, tot = 0.0,
             cs = 0.0;
      for (int m = 0; m < K; ++m) {
        ss += psi[m] * psi[m];
        tot += psi[m];
        cs += tot * tot;
      }
      scs += g * ss;
      gr += g * tot * tot;
      cum += g * cs / K;
      pos = end + 1;
    }
    out(k, 0) = scs / n;
    out(k, 1) = gr / n;
    out(k, 2) = cum / n;
  }
  return out;
}

// [[Rcpp::export]]
NumericVector cox_score_screen(NumericMatrix Z, NumericVector X,
                               IntegerVector delta) {
  // Marginal Cox partial-likelihood score statistics U_k^2 / I_k
  // (Breslow handling of ties), evaluated at beta = 0.
  const int n = Z.nrow(), p = Z.ncol();
  std::vector<int> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(),
            [&](int a, int b) { return X[a] > X[b]; });  // decreasing
  NumericVector out(p);
  for (int k = 0; k < p; ++k) {
    double s1 = 0.0, s2 = 0.0, U = 0.0, I = 0.0;
    int pos = 0;
    while (pos < n) {
      int end = pos;
      while (end + 1 < n && X[ord[end + 1]] == X[ord[pos]]) ++end;
      for (int q = pos; q <= end; ++q) {
        double z = Z(ord[q], k);
        s1 += z;
        s2 += z * z;
      }
      double r = static_cast<double>(end + 1);  // risk set {X_j >= X_i}
      double mean = s1 / r, var = s2 / r - mean * mean;
      for (int q = pos; q <= end; ++q) {
        int i = ord[q];
        if (delta[i] == 1) {
          U += Z(i, k) - mean;
          I += var;
        }
      }
      pos = end + 1;
    }
    out[k] = (I > 0) ? U * U / I : 0.0;
  }
  return out;
}
