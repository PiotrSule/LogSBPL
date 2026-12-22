# ==============================================================================
# Replication Script for Table 14: Elementary Price Ratios (I = X2 / X1)
# and Implied Elementary Price Indices (Carli, Dutot, Jevons)
# ==============================================================================

library(LogSBPL)

# 1. Fitted Log-SBPL MLE parameters (m, sigma, a, b, c) from Tables 6-12
theta_milk_7611   <- c(2.5899, 1.1849, 1.9903, 5.0046, -0.5664) # Table 6
theta_milk_6610   <- c(2.5899, 1.4373, 1.9421, 3.5216, -0.5472) # Table 7

theta_coffee_4281 <- c(45.2799, 1.0111, 1.2248, 5.3229, -0.2359) # Table 8
theta_coffee_4580 <- c(45.2799, 0.9866, 1.3271, 3.4333, -0.3956) # Table 9

theta_coffee_2381 <- c(57.7963, 0.8544, 0.9340, 4.9468,  0.2900) # Table 11
theta_coffee_2681 <- c(47.3333, 0.8365, 1.1277, 4.5879,  0.3052) # Table 12

# Helper function to compute E[ln(X)] for X ~ Log-SBPL(m, sigma, a, b, c)
expected_log_sbpl <- function(par) {
  m <- par[1]; sigma <- par[2]; a <- par[3]; b <- par[4]; c <- par[5]
  log(m) + sigma * (gamma((c + 2) / b) / gamma((c + 1) / b)) *
    ((a^(c + 2) - a^(-(c + 2))) / (a^(c + 1) + a^(-(c + 1))))
}

# Helper function to compute all Table 14 metrics for a pair (theta1 -> theta2)
compute_pair_metrics <- function(par1, par2, label_tex) {
  # Summary characteristics of I = X2 / X1 from LogSBPL package
  ratio_stats <- sratio_logSBPL(
    m1 = par1[1], sigma1 = par1[2], a1 = par1[3], b1 = par1[4], c1 = par1[5],
    m2 = par2[1], sigma2 = par2[2], a2 = par2[3], b2 = par2[4], c2 = par2[5]
  )
  
  # Marginal means for Dutot index: E[X2] / E[X1]
  s1 <- slogSBPL(m = par1[1], sigma = par1[2], a = par1[3], b = par1[4], c = par1[5])
  s2 <- slogSBPL(m = par2[1], sigma = par2[2], a = par2[3], b = par2[4], c = par2[5])
  
  i_carli  <- ratio_stats$mean
  var_i    <- ratio_stats$variance
  skew_i   <- ratio_stats$skewness
  kurt_i   <- ratio_stats$kurtosis
  i_dutot  <- s2$mean / s1$mean
  i_jevons <- exp(expected_log_sbpl(par2) - expected_log_sbpl(par1))
  
  data.frame(
    Pair     = label_tex,
    I_Carli  = round(i_carli,  4),
    Var_I    = round(var_i,    4),
    Skew_I   = round(skew_i,   4),
    Kurt_I   = round(kurt_i,   4),
    I_Dutot  = round(i_dutot,  4),
    I_Jevons = round(i_jevons, 4),
    stringsAsFactors = FALSE
  )
}

# 2. Compute results for all three empirical comparison pairs
res_table14 <- rbind(
  compute_pair_metrics(
    theta_milk_7611, theta_milk_6610,
    "\\texttt{milk\\_7611\\_2019\\_08} $\\to$ \\texttt{milk\\_6610\\_2019\\_10}"
  ),
  compute_pair_metrics(
    theta_coffee_4281, theta_coffee_4580,
    "\\texttt{coffee\\_4281\\_2019\\_05} $\\to$ \\texttt{coffee\\_4580\\_2019\\_06}"
  ),
  compute_pair_metrics(
    theta_coffee_2381, theta_coffee_2681,
    "\\texttt{coffee\\_2381\\_2019\\_03} $\\to$ \\texttt{coffee\\_2681\\_2019\\_03}"
  )
)

print(res_table14)

# 3. Export formatted LaTeX table to Table_14.tex
tex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Theoretical summary characteristics of the elementary price ratio $I = X_2 / X_1$ and implied elementary price indices (Carli, Dutot, Jevons) computed from the fitted $\\text{Log-SBPL}$ models in Tables~6--12.}",
  "\\label{tab:elementary_indices}",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{3.5pt}",
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lcccccc}",
  "\\toprule",
  "\\textbf{Comparison Pair ($X_1 \\to X_2$)} & $I_{\\text{Carli}}$ ($\\mathbb{E}[I]$) & $\\text{Var}(I)$ & $\\gamma_{1,I}$ & $\\beta_{2,I}$ & $I_{\\text{Dutot}}$ & $I_{\\text{Jevons}}$ \\\\",
  "\\midrule"
)

for (i in seq_len(nrow(res_table14))) {
  row_str <- sprintf(
    "%s & %.4f & %.4f & %.4f & %.4f & %.4f & %.4f \\\\",
    res_table14$Pair[i],
    res_table14$I_Carli[i],
    res_table14$Var_I[i],
    res_table14$Skew_I[i],
    res_table14$Kurt_I[i],
    res_table14$I_Dutot[i],
    res_table14$I_Jevons[i]
  )
  tex_lines <- c(tex_lines, row_str)
}

tex_lines <- c(
  tex_lines,
  "\\bottomrule",
  "\\end{tabular*}",
  "\\end{table}"
)

# Automatyczne ustalenie ścieżki docelowej inst/output/Table_14.tex
out_dir <- if (dir.exists("inst/output")) {
  "inst/output"
} else if (dir.exists("../output")) {
  "../output"
} else {
  dir.create("inst/output", recursive = TRUE, showWarnings = FALSE)
  "inst/output"
}

out_file <- file.path(out_dir, "Table_14.tex")
writeLines(tex_lines, out_file)
cat("\nSaved", out_file, "successfully.\n")

