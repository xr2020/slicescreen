# Tables for the discrete-covariate study (revision, round 1).
x <- readRDS("simulations/results/discrete.rds")
f <- function(v, k = 2) formatC(v, format = "f", digits = k)
meth <- c("GR", "SCS", "SCS+ common", "SCS+ pattern", "PL")
mlab <- c(GR = "GR", SCS = "SCS", `SCS+ common` = "SCS+ (common)", `SCS+ pattern` = "SCS+ (pattern)", PL = "PL")

tab_alt <- function(cp, file, label) {
  L <- c("\\begin{table}[H]",
    paste0("\\caption{Mixed binary, ternary and continuous covariates (Examples~3 and~4 with discretised covariates, $p=2000$, $K=4$, censoring proportion ", 100 * cp,
      "\\%, 200 replications): median minimum model size, the proportion All, and the proportions of active binary (Bin.), ternary (Tern.) and continuous (Cont.) covariates retained among the top $\\lfloor n/\\log n\\rfloor$. SCS+ (common) standardises every covariate with the null moments of a continuous covariate, SCS+ (pattern) uses the moments of its tie pattern.\\label{", label, "}}"),
    "\\centering\\footnotesize", "\\begin{tabular}{lllrrrrrr}", "\\toprule",
    "Ex. & Cens. & Method & $n$ & Median & All & Bin. & Tern. & Cont.\\\\", "\\midrule")
  for (ex in c(3, 4)) for (ce in c("homogeneous", "heterogeneous")) {
    for (nn in c(100, 200)) for (m in meth) {
      d <- x[x$example == ex & x$censoring == ce & x$cp == cp & x$n == nn & x$method == m, ]
      L <- c(L, paste0(paste(c(if (m == meth[1] && nn == 100 && ce == "homogeneous") ex else "",
        if (m == meth[1] && nn == 100) (if (ce == "homogeneous") "Hom." else "Het.") else "",
        mlab[m], nn, f(median(d$mms), 1), f(mean(d$all)), f(mean(d$sel_binary)),
        f(mean(d$sel_ternary)), f(mean(d$sel_continuous))), collapse = " & "), "\\\\"))
    }
    if (!(ex == 4 && ce == "heterogeneous")) L <- c(L, "\\midrule")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file.path("paper/tables", file))
}
tab_alt(0.4, "tab_discrete.tex", "tab:discrete")
tab_alt(0.2, "tab_discrete_cp20.tex", "tab:discretecp20")

# Global null: composition of the selected set
L <- c("\\begin{table}[H]",
  "\\caption{Global null with mixed covariate types ($p=2000$, one third each binary, ternary and continuous; no active covariates; censoring proportion 40\\%, 200 replications): average proportions of binary, ternary and continuous covariates among the top $\\lfloor n/\\log n\\rfloor$. A method that treats the types alike selects about one third of each. Under heterogeneous censoring the censoring time depends on two binary and one continuous inactive covariate.\\label{tab:globalnull}}",
  "\\centering\\small", "\\begin{tabular}{llrrrrrr}", "\\toprule",
  "& & \\multicolumn{3}{c}{$n=100$} & \\multicolumn{3}{c}{$n=200$}\\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
  "Censoring & Method & Bin. & Tern. & Cont. & Bin. & Tern. & Cont.\\\\", "\\midrule")
for (ce in c("homogeneous", "heterogeneous")) {
  for (m in meth) {
    cells <- c()
    for (nn in c(100, 200)) {
      d <- x[x$example == 0 & x$censoring == ce & x$n == nn & x$method == m, ]
      cells <- c(cells, f(mean(d$share_bin)), f(mean(d$share_tern)), f(mean(d$share_cont)))
    }
    L <- c(L, paste0(paste(c(if (m == meth[1]) (if (ce == "homogeneous") "Hom." else "Het.") else "", mlab[m], cells), collapse = " & "), "\\\\"))
  }
  if (ce == "homogeneous") L <- c(L, "\\midrule")
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/tables/tab_globalnull.tex")

# Console summary
a <- aggregate(cbind(all, sel_binary, sel_ternary, sel_continuous) ~ example + cp + n + method,
               data = x[x$example > 0, ], FUN = mean)
print(a[order(a$example, a$cp, a$n, a$method), ], digits = 2, row.names = FALSE)
print(aggregate(cbind(share_bin, share_tern, share_cont) ~ censoring + n + method, data = x[x$example == 0, ], FUN = mean), digits = 2)

# Compact summary for the main text: common versus tie-pattern standardisation
xc <- readRDS("simulations/results/discrete_contactive.rds")
avg <- function(d, v) mean(d[[v]])
rowvals <- function(dd, v, filt) sapply(c(100, 200), function(nn) sapply(c("SCS+ common", "SCS+ pattern"),
  function(m) avg(dd[filt(dd) & dd$n == nn & dd$method == m, ], v)))
L <- c("\\begin{table}[H]",
  "\\caption{Standardisation of SCS+ with mixed binary, ternary and continuous covariates ($p=2000$, $K=4$, censoring proportion 40\\%, averaged over homogeneous and heterogeneous censoring, 200 replications each). Common: null moments of a continuous covariate for every covariate; Pattern: null moments of the covariate's tie pattern. First row: share of continuous covariates among the top $\\lfloor n/\\log n\\rfloor$ when no covariate is active (one third is fair). Other rows: the proportion All. Details are in Tables~\\ref{tab:discrete}--\\ref{tab:globalnull}.\\label{tab:discsum}}",
  "\\centering\\small", "\\begin{tabular}{lrrrr}", "\\toprule",
  "& \\multicolumn{2}{c}{$n=100$} & \\multicolumn{2}{c}{$n=200$}\\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  "Design & Common & Pattern & Common & Pattern\\\\", "\\midrule")
add <- function(lab, m) L <<- c(L, paste0(lab, " & ", paste(f(as.vector(m)), collapse = " & "), "\\\\"))
add("Global null: share of continuous", rowvals(x, "share_cont", function(d) d$example == 0))
add("Example 3, mixed actives: All", rowvals(x, "all", function(d) d$example == 3 & d$cp == 0.4))
add("Example 4, mixed actives: All", rowvals(x, "all", function(d) d$example == 4 & d$cp == 0.4))
add("Example 4, continuous actives: All", rowvals(xc, "all", function(d) d$example == 4))
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/tables/tab_discsum.tex")
