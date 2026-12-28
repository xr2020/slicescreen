# LaTeX tables for the revision real-data analyses.
r <- readRDS("realdata/results/revision_results.rds")
f <- function(x, k = 2) formatC(x, format = "f", digits = k)
fp <- function(p) ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))

gene_tab <- function(g, file, label, caption, probe_lab = function(x) gsub("_", "\\\\_", x)) {
  t <- g$tab_only
  L <- c("\\begin{table}[H]", paste0("\\caption{", caption, "\\label{", label, "}}"),
    "\\centering\\footnotesize", "\\begin{tabular}{lrrrrrrrr}", "\\toprule",
    "& \\multicolumn{3}{c}{Rank} & & & \\multicolumn{2}{c}{HR per SD} & \\\\",
    "\\cmidrule(lr){2-4}\\cmidrule(lr){7-8}",
    "Probe & GR & SCS & SCS+ & Cox $p$ & PH $p$ & Early & Late & PH $q$\\\\", "\\midrule")
  for (i in seq_len(nrow(t)))
    L <- c(L, paste0(paste(c(probe_lab(t$probe[i]), t$rank_GR[i], t$rank_SCS[i], t$rank_SCSplus[i],
      fp(t$cox_p[i]), fp(t$zph_p[i]), f(t$hr_early[i]), f(t$hr_late[i]), fp(t$zph_q[i])), collapse = " & "), "\\\\"))
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file.path("paper/tables", file))
}
cap_common <- "Cox $p$: Wald test of the marginal Cox model; PH $p$: test of proportional hazards based on scaled Schoenfeld residuals; Early/Late: hazard ratios per standard deviation of expression before and after the median event time (%s years), from a piecewise Cox model; PH $q$: Benjamini--Hochberg adjusted PH $p$-value over the %d genes in the table."
gene_tab(r$chop, "tab_chop_scsonly.tex", "tab:chopscs",
  paste0("CHOP data: the ", r$chop$n_only, " probe sets among the top $d=", r$chop$d,
         "$ of SCS but not of GR. ", sprintf(cap_common, f(r$chop$cut, 1), r$chop$n_only)))
gene_tab(r$ros, "tab_ros_scsonly.tex", "tab:rosscs",
  paste0("Rosenwald data: the ", r$ros$n_only, " genes (numbered by row of the data matrix) among the top $d=",
         r$ros$d, "$ of SCS but not of GR. ", sprintf(cap_common, f(r$ros$cut, 1), r$ros$n_only)),
  probe_lab = function(x) x)

# Time-dependent AUC table
hz <- r$horizons; meths <- c("GR", "SCS", "SCS+", "PL")
block <- function(res, nm) {
  a <- simplify2array(lapply(res, `[[`, nm))   # method x horizon x rep
  m <- apply(a, 1:2, mean); s <- apply(a, 1:2, sd); list(m = m, s = s)
}
L <- c("\\begin{table}[H]",
  "\\caption{Cross-validated time-dependent AUC (cumulative cases, dynamic controls, inverse probability of censoring weighting) at horizons of 1, 2, 3 and 5 years; mean (standard deviation) over the 20 repetitions of five-fold cross-validation, with the same folds as for the C-index. Full: Cox-LASSO fitted to the whole follow-up; Window: Cox-LASSO fitted to follow-up truncated at the horizon. The Rosenwald data contain only five deaths within one year, so that horizon is omitted.\\label{tab:tdauc}}",
  "\\centering\\footnotesize", "\\begin{tabular}{lllrrrr}", "\\toprule",
  paste0("Data & Model & Method & ", paste(paste0("$t=", hz, "$"), collapse = " & "), "\\\\"), "\\midrule")
for (ds in c("chop", "ros")) {
  res <- r[[paste0("cv_", ds)]]
  for (nm in c("auc_full", "auc_win")) {
    b <- block(res, nm)
    for (m in meths) L <- c(L, paste0(paste(c(
      if (nm == "auc_full" && m == "GR") (if (ds == "chop") "CHOP" else "Rosenwald") else "",
      if (m == "GR") (if (nm == "auc_full") "Full" else "Window") else "", m,
      ifelse(ds == "ros" & hz == 1, "--", paste0(f(b$m[m, ]), " (", f(b$s[m, ]), ")"))), collapse = " & "), "\\\\"))
    if (!(ds == "ros" && nm == "auc_win")) L <- c(L, if (nm == "auc_full") "\\cmidrule(lr){2-7}" else "\\midrule")
  }
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/tables/tab_tdauc.tex")
cat("tables written\n")
