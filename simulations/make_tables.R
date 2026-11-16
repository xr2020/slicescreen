# Build LaTeX tables for the paper from simulations/results/*.rds
main <- readRDS("simulations/results/main.rds")
sens <- readRDS("simulations/results/sensitivity_K.rds")
dir.create("paper/tables", showWarnings = FALSE, recursive = TRUE)
meth <- c("GR", "SCS", "SCS+", "PL")
err_lab <- c(normal = "Normal", extreme = "Extreme value", logistic = "Logistic")

summ <- function(df) {
  c(med = median(df$mms), iqr = IQR(df$mms), all = mean(df$all),
    cens = mean(df$cens))
}
fmt <- function(x, k = 0) formatC(x, format = "f", digits = k)

# Tables for Examples 1 (by censoring type) and 2 -----------------------------
table_ex12 <- function(ex, cens_type, col_var, col_levels, col_labels, file, caption, label) {
  sub <- main[main$example == ex, ]
  lines <- c("\\begin{table}[H]", paste0("\\caption{", caption, "\\label{", label, "}}"),
             "\\centering\\small", "\\begin{tabular}{lllrrrrrr}", "\\toprule",
             paste0("& & & \\multicolumn{3}{c}{", col_labels[1], "} & \\multicolumn{3}{c}{", col_labels[2], "}\\\\"),
             "\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}",
             "Error & CP & Method & Median & IQR & All & Median & IQR & All\\\\", "\\midrule")
  for (e in names(err_lab)) for (cp in c(0.2, 0.4)) {
    for (m in meth) {
      cells <- c()
      for (lv in col_levels) {
        d <- sub[sub$error == e & sub$cp == cp & sub$method == m, ]
        d <- if (col_var == "n") d[d$n == lv & d$censoring == cens_type, ] else d[d$censoring == lv, ]
        s <- summ(d)
        cells <- c(cells, fmt(s["med"], 1), fmt(s["iqr"], 1), fmt(s["all"], 2))
      }
      first <- if (m == meth[1] && cp == 0.2) err_lab[e] else ""
      cpl <- if (m == meth[1]) paste0(100 * cp, "\\%") else ""
      lines <- c(lines, paste(c(first, cpl, m, cells), collapse = " & "), "\\\\")
      lines[length(lines) - 1] <- paste0(lines[length(lines) - 1], "\\\\"); lines <- lines[-length(lines)]
    }
    if (!(e == "logistic" && cp == 0.4)) lines <- c(lines, "\\midrule")
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file.path("paper/tables", file))
}
table_ex12(1, "homogeneous", "n", c(100, 200), c("$n=100$", "$n=200$"), "tab_ex1_hom.tex",
  "Example 1 (linear transformation model) with homogeneous censoring, $p=2000$, true model size 10: median and interquartile range (IQR) of the minimum model size, and the proportion All of 200 replications in which every active covariate is among the top $\\lfloor n/\\log n\\rfloor$. CP, censoring proportion.",
  "tab:ex1hom")
table_ex12(1, "heterogeneous", "n", c(100, 200), c("$n=100$", "$n=200$"), "tab_ex1_het.tex",
  "Example 1 (linear transformation model) with heterogeneous censoring; see Table~\\ref{tab:ex1hom} for the notation.",
  "tab:ex1het")
table_ex12(2, NA, "censoring", c("homogeneous", "heterogeneous"),
  c("Homogeneous censoring", "Heterogeneous censoring"), "tab_ex2.tex",
  "Example 2 (nonlinear transformation model), $n=200$, $p=2000$, true model size 5; see Table~\\ref{tab:ex1hom} for the notation.",
  "tab:ex2")

# Table for Examples 3 and 4 --------------------------------------------------
lines <- c("\\begin{table}[H]",
  "\\caption{Examples 3 and 4 (time-varying effects), $p=2000$, censoring proportion 40\\%: median and IQR of the minimum model size, the proportion All, and the proportions of constant (Const.), crossing (Cross.) and transient (Trans.) covariates retained among the top $\\lfloor n/\\log n\\rfloor$, over 200 replications.\\label{tab:ex34}}",
  "\\centering\\small", "\\begin{tabular}{lllrrrrrrr}", "\\toprule",
  "Example & Censoring & Method & $n$ & Median & IQR & All & Const. & Cross. & Trans.\\\\", "\\midrule")
for (ex in 3:4) for (ce in c("homogeneous", "heterogeneous")) {
  for (nn in c(100, 200)) for (m in meth) {
    d <- main[main$example == ex & main$censoring == ce & main$cp == 0.4 & main$n == nn & main$method == m, ]
    s <- summ(d)
    first <- if (m == meth[1] && nn == 100 && ce == "homogeneous") as.character(ex) else ""
    cel <- if (m == meth[1] && nn == 100) (if (ce == "homogeneous") "Hom." else "Het.") else ""
    lines <- c(lines, paste0(paste(c(first, cel, m, nn, fmt(s["med"], 1), fmt(s["iqr"], 1), fmt(s["all"], 2),
      fmt(mean(d$sel_constant), 2), fmt(mean(d$sel_crossing), 2), fmt(mean(d$sel_transient), 2)), collapse = " & "), "\\\\"))
  }
  if (!(ex == 4 && ce == "heterogeneous")) lines <- c(lines, "\\midrule")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(lines, "paper/tables/tab_ex34.tex")

# 20% censoring version for the supplementary material
lines2 <- sub("censoring proportion 40", "censoring proportion 20", lines)
lines2 <- sub("tab:ex34", "tab:ex34cp20", lines2)
body <- c()
for (ex in 3:4) for (ce in c("homogeneous", "heterogeneous")) {
  for (nn in c(100, 200)) for (m in meth) {
    d <- main[main$example == ex & main$censoring == ce & main$cp == 0.2 & main$n == nn & main$method == m, ]
    s <- summ(d)
    first <- if (m == meth[1] && nn == 100 && ce == "homogeneous") as.character(ex) else ""
    cel <- if (m == meth[1] && nn == 100) (if (ce == "homogeneous") "Hom." else "Het.") else ""
    body <- c(body, paste0(paste(c(first, cel, m, nn, fmt(s["med"], 1), fmt(s["iqr"], 1), fmt(s["all"], 2),
      fmt(mean(d$sel_constant), 2), fmt(mean(d$sel_crossing), 2), fmt(mean(d$sel_transient), 2)), collapse = " & "), "\\\\"))
  }
  if (!(ex == 4 && ce == "heterogeneous")) body <- c(body, "\\midrule")
}
writeLines(c(lines2[1:7], body, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "paper/tables/tab_ex34_cp20.tex")

# Sensitivity to K -------------------------------------------------------------
lines <- c("\\begin{table}[H]",
  "\\caption{Sensitivity to the number of slices $K$ (censoring proportion 40\\%; Example 1 with normal errors and $n=100$, Example 4 with $n=200$): median minimum model size and All for SCS and SCS+. GR does not depend on $K$.\\label{tab:sensK}}",
  "\\centering\\small", "\\begin{tabular}{llrrrrrrrr}", "\\toprule",
  "& & \\multicolumn{2}{c}{Ex.\\ 1, Hom.} & \\multicolumn{2}{c}{Ex.\\ 1, Het.} & \\multicolumn{2}{c}{Ex.\\ 4, Hom.} & \\multicolumn{2}{c}{Ex.\\ 4, Het.}\\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}",
  "Method & $K$ & Median & All & Median & All & Median & All & Median & All\\\\", "\\midrule")
for (m in c("GR", "SCS", "SCS+")) {
  Ks <- if (m == "GR") 4 else c(2, 3, 4, 6, 8)
  for (k in Ks) {
    cells <- c()
    for (ex in c(1, 4)) for (ce in c("homogeneous", "heterogeneous")) {
      d <- sens[sens$example == ex & sens$censoring == ce & sens$K == k & sens$method == m, ]
      cells <- c(cells, fmt(median(d$mms), 1), fmt(mean(d$all), 2))
    }
    lines <- c(lines, paste0(paste(c(if (k == Ks[1]) m else "", if (m == "GR") "--" else k, cells), collapse = " & "), "\\\\"))
  }
  if (m != "SCS+") lines <- c(lines, "\\midrule")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(lines, "paper/tables/tab_sensK.tex")

# Realised censoring proportions (check of calibration)
rc <- aggregate(cens ~ example + censoring + cp, data = main[main$method == "GR", ], FUN = mean)
print(rc, digits = 3)
cat("Tables written to paper/tables/\n")
