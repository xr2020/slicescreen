# Table for the misaligned change-point study.
x <- readRDS("simulations/results/misalign.rds")
f <- function(v, k = 2) formatC(v, format = "f", digits = k)
a <- aggregate(cbind(sel_crossing, all) ~ q + method, data = x, FUN = mean)
qe <- aggregate(q_emp ~ q, data = x[x$method == "GR", ], FUN = mean)
ms <- c("GR", paste0("SCS_", c(2, 3, 4, 6)), paste0("SCS+_", c(2, 3, 4, 6)))
g <- function(q, m, v) a[[v]][a$q == q & a$method == m]
L <- c("\\begin{table}[H]",
  "\\caption{Change points not aligned with the slice boundaries: Example~3 with the change point at the $q$th quantile of the observed event times ($n=200$, $p=2000$, censoring proportion 40\\%, averaged over homogeneous and heterogeneous censoring, 200 replications each). Slice boundaries are at the event-time quantiles $m/K$, so the change point lies on a boundary for $K=2$ at $q=4/8$ and for $K=4$ at $q=2/8,4/8,6/8$, and inside a slice otherwise. $\\hat q$: realised quantile. Upper part: proportion All; lower part: proportion of crossing covariates retained among the top $\\lfloor n/\\log n\\rfloor$.\\label{tab:misalign}}",
  "\\centering\\footnotesize", "\\begin{tabular}{rrrrrrrrrr}", "\\toprule",
  "& & & \\multicolumn{4}{c}{SCS, $K=$} & \\multicolumn{3}{c}{SCS+, $K=$}\\\\",
  "\\cmidrule(lr){4-7}\\cmidrule(lr){8-10}",
  "$q$ & $\\hat q$ & GR & 2 & 3 & 4 & 6 & 2 & 3 & 4\\\\", "\\midrule",
  "\\multicolumn{10}{l}{\\emph{All}}\\\\")
row <- function(v) for (q in sort(unique(a$q))) L <<- c(L, paste0(paste(c(
  paste0(round(q * 8), "/8"), f(qe$q_emp[qe$q == q]),
  sapply(ms[ms != "SCS+_6"], function(m) f(g(q, m, v)))), collapse = " & "), "\\\\"))
row("all")
L <- c(L, "\\midrule", "\\multicolumn{10}{l}{\\emph{Crossing covariates retained}}\\\\")
row("sel_crossing")
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/tables/tab_misalign.tex")
