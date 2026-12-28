# Summary of SCS and SCS+ relative to GR across all settings of Examples 1-4.
m <- readRDS("simulations/results/main.rds")
f <- function(x, k = 2) formatC(x, format = "f", digits = k)
key <- c("example", "error", "censoring", "cp", "n")
a <- aggregate(all ~ example + error + censoring + cp + n + method, data = m, FUN = mean)
md <- aggregate(mms ~ example + error + censoring + cp + n + method, data = m, FUN = median)
cr <- aggregate(sel_crossing ~ example + error + censoring + cp + n + method,
                data = m[m$example >= 3, ], FUN = mean)
w <- reshape(merge(a, md), idvar = key, timevar = "method", direction = "wide")
wc <- reshape(cr, idvar = key, timevar = "method", direction = "wide")
labs <- c(`1` = "1 (monotone, linear)", `2` = "2 (monotone, nonlinear)",
          `3` = "3 (crossing, partial cancellation)", `4` = "4 (crossing, full cancellation)")
L <- c("\\begin{table}[H]",
  "\\caption{Performance of SCS and SCS+ ($K=4$) relative to GR, summarised over the settings of Tables~\\ref{tab:ex1hom}--\\ref{tab:ex34} and~\\ref{tab:ex34cp20}. $\\Delta$All: difference in the proportion All from GR, mean and range over settings; Worse: number of settings in which All is lower than for GR by more than 0.05; MMS ratio: median over settings of the ratio of the median minimum model size to that of GR; Cross.: range over settings of the proportion of crossing covariates retained.\\label{tab:summary}}",
  "\\centering\\footnotesize", "\\begin{tabular}{lrlrrl}", "\\toprule",
  "Example & Settings & Method & $\\Delta$All, mean [range] & Worse & MMS ratio / Cross.\\\\", "\\midrule")
for (ex in 1:4) {
  d <- w[w$example == ex, ]; dc <- wc[wc$example == ex, ]
  for (mm in c("GR", "SCS", "SCS+")) {
    if (mm == "GR") {
      cell4 <- "--"; cell5 <- "--"
      cell6 <- if (ex >= 3) paste0("Cross. ", f(min(dc$sel_crossing.GR)), "--", f(max(dc$sel_crossing.GR))) else "--"
    } else {
      df <- d[[paste0("all.", mm)]] - d$all.GR
      cell4 <- sprintf("%s [%s, %s]", f(mean(df), 3), f(min(df), 3), f(max(df), 3))
      cell5 <- sum(df < -0.05)
      cell6 <- if (ex >= 3) paste0("Cross. ", f(min(dc[[paste0("sel_crossing.", mm)]])), "--",
                                  f(max(dc[[paste0("sel_crossing.", mm)]])))
               else paste0("MMS ", f(median(d[[paste0("mms.", mm)]] / d$mms.GR)))
    }
    L <- c(L, paste0(paste(c(if (mm == "GR") labs[as.character(ex)] else "",
                             if (mm == "GR") nrow(d) else "", mm, cell4, cell5, cell6), collapse = " & "), "\\\\"))
  }
  if (ex < 4) L <- c(L, "\\midrule")
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/tables/tab_summary.tex")
