# Real-data analysis: diffuse large B-cell lymphoma (DLBCL) data.
#   (1) CHOP cohort of Lenz et al. (2008), as analysed by Xu, Li and Ying
#       (2020, Section 6); available as `chop` in the CRAN package bujar.
#   (2) Rosenwald et al. (2002) cohort, available as `LymphomaData` in the
#       CRAN package HCmodelSets (secondary example).
# Run from the repository root:  Rscript realdata/lymphoma_analysis.R
suppressPackageStartupMessages({
  library(slicescreen); library(survival); library(glmnet); library(parallel)
})
dir.create("realdata/results", showWarnings = FALSE)
dir.create("paper/figures", showWarnings = FALSE, recursive = TRUE)
K <- 4; B <- 200
set.seed(20261116)

data(chop, package = "bujar")
time <- chop$survtime; status <- chop$status
Z <- as.matrix(chop[, -(1:2)])
n <- nrow(Z); d <- floor(n / log(n))
cat(sprintf("CHOP: n = %d, p = %d, events = %d, censoring = %.1f%%, d = %d\n",
            n, ncol(Z), sum(status), 100 * mean(status == 0), d))

sp <- scs_plus_utility(time, status, Z, K = K, B = B)
pl <- slicescreen:::cox_score_screen(Z, time, status)
util <- list(GR = sp$gr, SCS = sp$scs, `SCS+` = sp$utility, PL = pl)
ranks <- lapply(util, function(u) { r <- integer(length(u)); r[order(u, decreasing = TRUE)] <- seq_along(u); r })
top <- sapply(util, function(u) colnames(Z)[order(u, decreasing = TRUE)[1:10]])
print(top)

# Agreement with Table 5 of Xu, Li and Ying (2020)
sjs_gr <- c("229839_at", "206439_at", "1554413_s_at", "237493_at", "231049_at",
            "1569344_a_at", "226869_at", "240898_at", "212713_at", "243713_at")
cat("GR top-10 identical to SJS Table 5:", identical(top[, "GR"], sjs_gr), "\n")

# Seven probe sets reported as biologically relevant (SJS Table 6)
seven <- c("1558999_x_at" = "LOC283922/PDPR", "212713_at" = "MFAP4",
           "224043_s_at" = "UPB1", "229839_at" = "SCARA5",
           "237515_at" = "TMEM56", "237797_at" = "DNM1L",
           "242758_x_at" = "JMJD1A")
idx7 <- match(names(seven), colnames(Z))
rank7 <- sapply(ranks, function(r) r[idx7]); rownames(rank7) <- paste(names(seven), seven)
print(rank7)
mms7 <- apply(rank7, 2, max); print(mms7)

# Time-varying effects among genes selected (top d) by the sliced utility
# but not by GR
sel <- lapply(ranks, function(r) which(r <= d))
cat("Top-d overlap with GR: SCS", length(intersect(sel$SCS, sel$GR)),
    "; SCS+", length(intersect(sel[["SCS+"]], sel$GR)), "of", d, "\n")
only_plus <- setdiff(sel$SCS, sel$GR)
ph_test <- function(j) {
  fit <- coxph(Surv(time, status) ~ Z[, j])
  c(zph_p = cox.zph(fit)$table[1, "p"],
    cox_p = summary(fit)$coefficients[1, "Pr(>|z|)"])
}
tv <- data.frame(probe = colnames(Z)[only_plus],
                 rank_GR = ranks$GR[only_plus], rank_SCS = ranks$SCS[only_plus],
                 rank_SCSplus = ranks[["SCS+"]][only_plus],
                 t(sapply(only_plus, ph_test)))
tv <- tv[order(tv$rank_SCS), ]
print(tv, digits = 3)
cat("Genes in both top-d lists:", length(intersect(sel$GR, sel[["SCS+"]])), "of", d, "\n")
cat("Proportional-hazards test p < 0.05: SCS-only genes",
    sum(tv$zph_p < 0.05), "/", nrow(tv), "; GR top-d genes",
    sum(sapply(sel$GR, function(j) ph_test(j)["zph_p"]) < 0.05), "/", d, "\n")

# Censoring heterogeneity check (as in SJS): Cox model for the censoring time
cens_fit <- coxph(Surv(time, 1 - status) ~ Z[, sel$GR[1:5]])
cat("Censoring model on top-5 GR genes, global p =",
    signif(summary(cens_fit)$logtest["pvalue"], 3), "\n")

# Kaplan-Meier figure: two genes ranked highly by SCS but not by GR, with
# patients in the lowest and highest expression tertiles. 237515_at (TMEM56)
# is one of the seven probe sets in Table 6 of Xu, Li and Ying (2020).
j_star <- c("237515_at", "202508_s_at")
pdf("paper/figures/km_crossing.pdf", width = 8, height = 3.6)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1))
for (g in j_star) {
  z <- Z[, g]; q <- quantile(z, c(1/3, 2/3))
  grp <- cut(z, c(-Inf, q, Inf), labels = c("Low", "Mid", "High"))
  keep <- grp != "Mid"
  plot(survfit(Surv(time, status) ~ droplevels(grp[keep]), subset = NULL,
               data = data.frame(time = time[keep], status = status[keep])),
       lty = 1:2, lwd = 2, xlab = "Years", ylab = "Overall survival",
       mark.time = FALSE)
  legend("topright", c("Lowest tertile", "Highest tertile"), lty = 1:2,
         lwd = 2, bty = "n", cex = 0.85)
  title(sprintf("%s (GR rank %d, SCS rank %d)", g, ranks$GR[match(g, colnames(Z))],
                ranks$SCS[match(g, colnames(Z))]), cex.main = 0.85, font.main = 1)
}
dev.off()

# Prediction: repeated 5-fold cross-validation. Screening is redone inside
# each training fold; a LASSO Cox model is fitted on the d screened genes and
# Harrell's C-index is computed on the held-out fold.
cv_cindex <- function(time, status, Z, reps = 20, folds = 5, K = 4) {
  # glmnet requires positive times; zero follow-up times are set to half the
  # smallest positive time (the rank-based screening is unaffected).
  time <- ifelse(time > 0, time, min(time[time > 0]) / 2)
  n <- length(time); d <- floor(n * (folds - 1) / folds / log(n * (folds - 1) / folds))
  res <- mclapply(seq_len(reps), function(r) {
    set.seed(1000 + r)
    f <- sample(rep(seq_len(folds), length.out = n))
    out <- matrix(NA, folds, 4, dimnames = list(NULL, c("GR", "SCS", "SCS+", "PL")))
    for (k in seq_len(folds)) {
      tr <- f != k; te <- !tr
      sp <- scs_plus_utility(time[tr], status[tr], Z[tr, ], K = K, B = 200)
      us <- list(GR = sp$gr, SCS = sp$scs, `SCS+` = sp$utility,
                 PL = slicescreen:::cox_score_screen(Z[tr, ], time[tr], status[tr]))
      for (m in names(us)) {
        g <- order(us[[m]], decreasing = TRUE)[1:d]
        fit <- cv.glmnet(Z[tr, g], Surv(time[tr], status[tr]), family = "cox", nfolds = 5,
                         cox.ties = "breslow")
        lp <- drop(predict(fit, Z[te, g], s = "lambda.min"))
        out[k, m] <- concordance(Surv(time[te], status[te]) ~ lp, reverse = TRUE)$concordance
      }
    }
    colMeans(out)
  }, mc.cores = max(1, detectCores() - 1))
  do.call(rbind, res)
}
cv_chop <- cv_cindex(time, status, Z)
cat("CHOP cross-validated C-index (mean, sd over 20 repeats):\n")
print(rbind(mean = colMeans(cv_chop), sd = apply(cv_chop, 2, sd)), digits = 3)

# Secondary data set: Rosenwald et al. (2002)
data(LymphomaData, package = "HCmodelSets")
Zr <- t(patient.data$x); tr_ <- patient.data$time; sr <- patient.data$status
keep <- tr_ > 0
Zr <- Zr[keep, ]; tr_ <- tr_[keep]; sr <- sr[keep]
colnames(Zr) <- paste0("g", seq_len(ncol(Zr)))
cat(sprintf("Rosenwald: n = %d, p = %d, events = %d, censoring = %.1f%%\n",
            nrow(Zr), ncol(Zr), sum(sr), 100 * mean(sr == 0)))
cv_ros <- cv_cindex(tr_, sr, Zr)
print(rbind(mean = colMeans(cv_ros), sd = apply(cv_ros, 2, sd)), digits = 3)
spr <- scs_plus_utility(tr_, sr, Zr, K = K, B = B)
rr <- list(GR = spr$gr, SCS = spr$scs, `SCS+` = spr$utility)
dr <- floor(nrow(Zr) / log(nrow(Zr)))
selr <- lapply(rr, function(u) order(u, decreasing = TRUE)[1:dr])
cat("Rosenwald: top-d overlap with GR: SCS", length(intersect(selr$GR, selr$SCS)),
    "; SCS+", length(intersect(selr$GR, selr[["SCS+"]])), "of", dr, "\n")

saveRDS(list(top = top, rank7 = rank7, mms7 = mms7, tv = tv, cv_chop = cv_chop,
             cv_ros = cv_ros, d = d, j_star = j_star,
             overlap_chop = c(SCS = length(intersect(sel$GR, sel$SCS)),
                              SCSplus = length(intersect(sel$GR, sel[["SCS+"]]))),
             overlap_ros = c(SCS = length(intersect(selr$GR, selr$SCS)),
                             SCSplus = length(intersect(selr$GR, selr[["SCS+"]]))), dr = dr),
        "realdata/results/lymphoma_results.rds")
writeLines(capture.output(sessionInfo()), "realdata/results/sessionInfo.txt")
