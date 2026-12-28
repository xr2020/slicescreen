# Tables for the extended K-sensitivity study (revision, round 1).
# Run from the repository root after simulations/run_sensK.R.
s <- readRDS("simulations/results/sensitivity_K2.rds")
fmt <- function(x, k = 2) ifelse(is.na(x), "--", formatC(x, format = "f", digits = k))
meth_rows <- c("GR", paste0("SCS_", c(2, 3, 4, 6, 8)), paste0("SCS+_", c(2, 3, 4, 6, 8)), "SCS+ad")
lab <- function(m) {
  if (m == "GR") return(c("GR", "--"))
  if (m == "SCS+ad") return(c("SCS+ad", "2--4"))
  p <- strsplit(m, "_")[[1]]; c(p[1], p[2])
}
cols <- expand.grid(cp = c(0.2, 0.4, 0.6), n = c(100, 200))
ex_lab <- c(`1` = "Example 1 (monotone effects, normal errors)",
            `3` = "Example 3 (constant, crossing and transient effects)",
            `4` = "Example 4 (cancelling crossing effects)")

# Full table: All, averaged over homogeneous and heterogeneous censoring
L <- c("\\begin{table}[H]",
  "\\caption{Sensitivity to the number of slices $K$: proportion All of replications in which every active covariate is among the top $\\lfloor n/\\log n\\rfloor$, averaged over homogeneous and heterogeneous censoring (200 replications each). $\\bar e$ is the average number of events; $\\bar e/K$ events fall in each slice. SCS+ad maximises the standardised GR, SCS$_2$, SCS$_3$ and SCS$_4$ utilities. In Example~4 the change point is recalibrated for each censoring proportion.\\label{tab:sensKfull}}",
  "\\centering\\footnotesize", "\\begin{tabular}{llrrrrrr}", "\\toprule",
  "& & \\multicolumn{3}{c}{$n=100$} & \\multicolumn{3}{c}{$n=200$}\\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
  "Method & $K$ & CP 20\\% & 40\\% & 60\\% & 20\\% & 40\\% & 60\\%\\\\")
for (ex in c(1, 3, 4)) {
  ev <- sapply(seq_len(nrow(cols)), function(j) {
    d <- s[s$example == ex & s$cp == cols$cp[j] & s$n == cols$n[j] & s$method == "GR", ]
    if (nrow(d)) mean(d$events) else NA })
  L <- c(L, "\\midrule", paste0("\\multicolumn{8}{l}{\\emph{", ex_lab[as.character(ex)], "}}\\\\"),
         paste0("& $\\bar e$ & ", paste(fmt(ev, 0), collapse = " & "), "\\\\"))
  for (m in meth_rows) {
    v <- sapply(seq_len(nrow(cols)), function(j) {
      d <- s[s$example == ex & s$cp == cols$cp[j] & s$n == cols$n[j] & s$method == m, ]
      if (nrow(d)) mean(d$all) else NA })
    L <- c(L, paste0(paste(c(lab(m), fmt(v)), collapse = " & "), "\\\\"))
  }
}
L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(L, "paper/tables/tab_sensK_full.tex")

# Compact summary for the main text: All by events per slice
s$K <- ifelse(s$method == "GR", 1, suppressWarnings(as.numeric(sub(".*_", "", s$method))))
s$fam <- sub("_.*", "", s$method)
agg <- aggregate(cbind(all, events) ~ example + cp + n + fam + K, data = s[s$fam != "SCS+ad", ], FUN = mean)
agg$eps <- agg$events / agg$K
saveRDS(agg, "simulations/results/sensitivity_K2_summary.rds")
print(agg[order(agg$example, agg$n, agg$cp, agg$fam, agg$K), ], digits = 3, row.names = FALSE)
cat("Written paper/tables/tab_sensK_full.tex\n")
