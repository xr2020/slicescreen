# Appendix table for the null-moment stability study.
st <- readRDS("simulations/results/null_stability.rds")
a <- aggregate(cbind(cv_gr_sd, cv_scs_sd, overlap, all, all_varies) ~ example + censoring + n + B,
               data = st, FUN = mean)
f <- function(x, k = 2) formatC(x, format = "f", digits = k)
lab <- c("1.heterogeneous.100" = "Ex.\\ 1, Het., $n=100$", "4.homogeneous.100" = "Ex.\\ 4, Hom., $n=100$",
         "4.heterogeneous.200" = "Ex.\\ 4, Het., $n=200$")
L <- c("\\begin{table}[H]",
 "\\caption{Stability of the permutation null moments of SCS+ ($K=4$, censoring proportion 40\\%). For each of 50 data sets the null moments were estimated ten times with independent permutations. CV: Monte Carlo coefficient of variation of the estimated null standard deviation of the GR and SCS utilities; Overlap: average proportion of the top $\\lfloor n/\\log n\\rfloor$ covariates shared by two re-estimations; All: as in Table~\\ref{tab:ex1hom}; Varies: proportion of data sets for which All changed across re-estimations.\\label{tab:nullstab}}",
 "\\centering\\small", "\\begin{tabular}{lrrrrrr}", "\\toprule",
 "Setting & $B$ & CV($\\hat\\sigma$) & CV($\\hat\\sigma^{(K)}$) & Overlap & All & Varies\\\\", "\\midrule")
keys <- names(lab)
for (k in keys) {
  d <- a[paste(a$example, a$censoring, a$n, sep = ".") == k, ]; d <- d[order(d$B), ]
  for (i in seq_len(nrow(d)))
    L <- c(L, paste0(paste(c(if (i == 1) lab[k] else "", d$B[i], f(d$cv_gr_sd[i]), f(d$cv_scs_sd[i]),
      f(d$overlap[i]), f(d$all[i]), f(d$all_varies[i])), collapse = " & "), "\\\\"))
  if (k != keys[length(keys)]) L <- c(L, "\\midrule")
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/tables/tab_nullstab.tex")
