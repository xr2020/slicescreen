# Additional real-data analyses for the revision (round 1).
# Run from the repository root:  Rscript realdata/revision_analyses.R
#  (1) Genes selected by SCS but not GR: marginal Cox and proportional-hazards
#      (PH) tests with Benjamini-Hochberg adjustment, early/late hazard ratios,
#      and the PH rejection rate among all genes as a reference.
#  (2) The same for the Rosenwald data, and diagnostics for the lower C-index
#      of SCS there.
#  (3) Repeated cross-validation as in lymphoma_analysis.R (same folds and
#      seeds), adding the time-dependent AUC at several horizons, both for the
#      Cox-LASSO fitted to the whole follow-up and for one fitted to follow-up
#      truncated at the horizon.
suppressPackageStartupMessages({
  library(slicescreen); library(survival); library(glmnet); library(parallel)
})
K <- 4; B <- 200
rank_desc <- function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r }

ph_tests <- function(time, status, z) {
  fit <- coxph(Surv(time, status) ~ z)
  c(hr = unname(exp(coef(fit))), cox_p = summary(fit)$coefficients[1, "Pr(>|z|)"],
    zph_p = cox.zph(fit)$table[1, "p"])
}
# hazard ratios per SD before and after the median event time (piecewise Cox)
early_late <- function(time, status, z, cut) {
  d <- data.frame(time = time, status = status, z = as.numeric(scale(z)))
  s <- survSplit(Surv(time, status) ~ z, data = d, cut = cut, episode = "per", zero = -1)
  fit <- coxph(Surv(tstart, time, status) ~ z:strata(per), data = s)
  unname(exp(coef(fit)))
}

gene_table <- function(time, status, Z, d, seed) {
  set.seed(seed)
  sp <- scs_plus_utility(time, status, Z, K = K, B = B, null = "common")
  rk <- list(GR = rank_desc(sp$gr), SCS = rank_desc(sp$scs), SCSplus = rank_desc(sp$utility))
  sel_gr <- which(rk$GR <= d); sel_scs <- which(rk$SCS <= d)
  only <- setdiff(sel_scs, sel_gr)
  cut <- median(time[status == 1])
  one <- function(j) c(ph_tests(time, status, Z[, j]), early_late(time, status, Z[, j], cut))
  tab_only <- data.frame(probe = colnames(Z)[only], rank_GR = rk$GR[only],
                         rank_SCS = rk$SCS[only], rank_SCSplus = rk$SCSplus[only],
                         t(sapply(only, one)), check.names = FALSE)
  names(tab_only)[8:9] <- c("hr_early", "hr_late")
  tab_only$zph_q <- p.adjust(tab_only$zph_p, "BH")
  tab_only <- tab_only[order(tab_only$rank_SCS), ]
  gr_ph <- sapply(sel_gr, function(j) ph_tests(time, status, Z[, j])["zph_p"])
  all_ph <- apply(Z, 2, function(z) ph_tests(time, status, z)["zph_p"])
  list(tab_only = tab_only, gr_ph = gr_ph, all_ph = all_ph, rk = rk, d = d, cut = cut,
       n_only = length(only),
       q_joint = p.adjust(c(tab_only$zph_p, gr_ph), "BH"))
}

# --- time-dependent AUC (cumulative cases / dynamic controls, IPCW) ----------
# AUC(t) = sum_i sum_j w_i I(T_i <= t, D_i = 1) I(T_j > t) I(r_i > r_j)
#          / sum_i sum_j w_i I(T_i <= t, D_i = 1) I(T_j > t),
# w_i = 1 / G(T_i-), G the Kaplan-Meier estimate of the censoring survival
# function from the training fold (Uno et al., 2007).  Ties in r count 1/2.
auc_t <- function(time, status, r, t, Gfun) {
  case <- time <= t & status == 1; ctrl <- time > t
  if (!any(case) || !any(ctrl)) return(NA)
  w <- 1 / pmax(Gfun(time[case] - 1e-8), 1e-3)
  rc <- r[case]; rn <- r[ctrl]
  cmp <- outer(rc, rn, function(a, b) (a > b) + 0.5 * (a == b))
  sum(w * rowSums(cmp)) / (sum(w) * length(rn))
}
cens_km <- function(time, status) {
  f <- survfit(Surv(time, 1 - status) ~ 1)
  stepfun(f$time, c(1, f$surv))
}

cv_eval <- function(time, status, Z, horizons, reps = 20, folds = 5) {
  time <- ifelse(time > 0, time, min(time[time > 0]) / 2)
  n <- length(time); d <- floor(n * (folds - 1) / folds / log(n * (folds - 1) / folds))
  res <- mclapply(seq_len(reps), function(r) {
    set.seed(1000 + r)                                  # same folds as lymphoma_analysis.R
    f <- sample(rep(seq_len(folds), length.out = n))
    meths <- c("GR", "SCS", "SCS+", "PL")
    cidx <- matrix(NA, folds, 4, dimnames = list(NULL, meths))
    auc_full <- auc_win <- array(NA, c(folds, 4, length(horizons)),
                                 dimnames = list(NULL, meths, horizons))
    for (k in seq_len(folds)) {
      tr <- f != k; te <- !tr
      sp <- scs_plus_utility(time[tr], status[tr], Z[tr, ], K = K, B = 200, null = "common")
      us <- list(GR = sp$gr, SCS = sp$scs, `SCS+` = sp$utility,
                 PL = slicescreen:::cox_score_screen(Z[tr, ], time[tr], status[tr]))
      G <- cens_km(time[tr], status[tr])
      g_sel <- list(); lp_all <- list()
      for (m in meths) {                     # exactly as in lymphoma_analysis.R
        g <- order(us[[m]], decreasing = TRUE)[1:d]
        fit <- cv.glmnet(Z[tr, g], Surv(time[tr], status[tr]), family = "cox", nfolds = 5,
                         cox.ties = "breslow")
        lp <- drop(predict(fit, Z[te, g], s = "lambda.min"))
        cidx[k, m] <- concordance(Surv(time[te], status[te]) ~ lp, reverse = TRUE)$concordance
        for (h in seq_along(horizons)) auc_full[k, m, h] <- auc_t(time[te], status[te], lp, horizons[h], G)
        g_sel[[m]] <- g
      }
      # window models: follow-up administratively censored at each horizon.
      # The RNG state is restored afterwards so that the folds and penalties
      # above coincide with those of lymphoma_analysis.R.
      rng <- get(".Random.seed", envir = .GlobalEnv)
      for (m in meths) for (h in seq_along(horizons)) {
        tau <- horizons[h]; g <- g_sel[[m]]
        tt <- pmin(time[tr], tau); st <- status[tr] * (time[tr] <= tau)
        fw <- tryCatch(cv.glmnet(Z[tr, g], Surv(tt, st), family = "cox", nfolds = 5,
                                 cox.ties = "breslow"), error = function(e) NULL)
        if (!is.null(fw)) {
          lw <- drop(predict(fw, Z[te, g], s = "lambda.min"))
          auc_win[k, m, h] <- auc_t(time[te], status[te], lw, tau, G)
        }
      }
      assign(".Random.seed", rng, envir = .GlobalEnv)
    }
    list(cidx = colMeans(cidx), auc_full = apply(auc_full, 2:3, mean, na.rm = TRUE),
         auc_win = apply(auc_win, 2:3, mean, na.rm = TRUE))
  }, mc.cores = max(1, detectCores() - 1))
  res
}

summ_cv <- function(res, label) {
  cidx <- do.call(rbind, lapply(res, `[[`, "cidx"))
  cat("\n==", label, "C-index: mean (sd) and paired difference vs GR\n")
  print(rbind(mean = colMeans(cidx), sd = apply(cidx, 2, sd),
              diff = colMeans(cidx - cidx[, "GR"]),
              lo = apply(cidx - cidx[, "GR"], 2, min), hi = apply(cidx - cidx[, "GR"], 2, max)), digits = 3)
  for (nm in c("auc_full", "auc_win")) {
    a <- simplify2array(lapply(res, `[[`, nm))          # method x horizon x rep
    cat("\n==", label, nm, "mean over repetitions (rows methods, cols horizons)\n")
    print(apply(a, 1:2, mean), digits = 3)
    cat("   paired difference vs GR: mean [min, max]\n")
    dd <- sweep(a, c(2, 3), a["GR", , ], "-")
    print(apply(dd, 1:2, function(v) sprintf("%.3f [%.3f, %.3f]", mean(v), min(v), max(v))))
  }
  invisible(cidx)
}

# ============================== CHOP ========================================
data(chop, package = "bujar")
time <- chop$survtime; status <- chop$status; Z <- as.matrix(chop[, -(1:2)])
n <- nrow(Z); d <- floor(n / log(n))
gt <- gene_table(time, status, Z, d, seed = 20261116)
cat("CHOP: d =", d, "; SCS-only genes:", gt$n_only, "; median event time", round(gt$cut, 2), "\n")
print(gt$tab_only, digits = 3, row.names = FALSE)
cat("PH p<0.05: SCS-only", sum(gt$tab_only$zph_p < 0.05), "/", gt$n_only,
    "; GR top-d", sum(gt$gr_ph < 0.05), "/", d,
    "; all genes", round(mean(gt$all_ph < 0.05), 3), "(", sum(gt$all_ph < 0.05), "/", length(gt$all_ph), ")\n")
cat("BH q<0.10 within SCS-only:", sum(gt$tab_only$zph_q < 0.10),
    "; BH over all", length(gt$q_joint), "tests, q<0.10:", sum(gt$q_joint < 0.10), "\n")
cat("Binomial test vs all-gene rate:", signif(binom.test(sum(gt$tab_only$zph_p < 0.05), gt$n_only,
    mean(gt$all_ph < 0.05), alternative = "greater")$p.value, 3), "\n")
cat("SCS-only genes with early and late HR on opposite sides of 1:",
    sum((gt$tab_only$hr_early - 1) * (gt$tab_only$hr_late - 1) < 0), "/", gt$n_only, "\n")

# ============================== Rosenwald ====================================
data(LymphomaData, package = "HCmodelSets")
Zr <- t(patient.data$x); tr_ <- patient.data$time; sr <- patient.data$status
keep <- tr_ > 0; Zr <- Zr[keep, ]; tr_ <- tr_[keep]; sr <- sr[keep]
colnames(Zr) <- paste0("g", seq_len(ncol(Zr)))
dr <- floor(nrow(Zr) / log(nrow(Zr)))
gr_ <- gene_table(tr_, sr, Zr, dr, seed = 20261116)
cat("\nRosenwald: d =", dr, "; SCS-only genes:", gr_$n_only, "; median event time", round(gr_$cut, 2),
    "; events", sum(sr), "(", round(sum(sr) / K, 1), "per slice)\n")
print(gr_$tab_only, digits = 3, row.names = FALSE)
cat("PH p<0.05: SCS-only", sum(gr_$tab_only$zph_p < 0.05), "/", gr_$n_only,
    "; GR top-d", sum(gr_$gr_ph < 0.05), "/", dr,
    "; all genes", round(mean(gr_$all_ph < 0.05), 3), "\n")
cat("BH q<0.10 within SCS-only:", sum(gr_$tab_only$zph_q < 0.10),
    "; joint:", sum(gr_$q_joint < 0.10), "of", length(gr_$q_joint), "\n")
selgr <- which(gr_$rk$GR <= dr)
cat("Ranks under SCS of the GR top-d genes: median", median(gr_$rk$SCS[selgr]),
    "; number beyond SCS top-d:", sum(gr_$rk$SCS[selgr] > dr), "\n")
cat("Marginal Cox p of SCS-only vs GR-only genes (median):",
    signif(median(gr_$tab_only$cox_p), 3), "vs",
    signif(median(sapply(setdiff(selgr, which(gr_$rk$SCS <= dr)),
      function(j) ph_tests(tr_, sr, Zr[, j])["cox_p"])), 3), "\n")

# ========================= Cross-validation ===================================
hz <- c(1, 2, 3, 5)
cv_chop <- cv_eval(time, status, Z, hz)
summ_cv(cv_chop, "CHOP")
cv_ros <- cv_eval(tr_, sr, Zr, hz)
summ_cv(cv_ros, "Rosenwald")

saveRDS(list(chop = gt, ros = gr_, cv_chop = cv_chop, cv_ros = cv_ros, horizons = hz),
        "realdata/results/revision_results.rds")
writeLines(capture.output(sessionInfo()), "realdata/results/sessionInfo_revision.txt")
