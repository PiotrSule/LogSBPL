library(ggplot2)
library(patchwork)
library(LogSBPL)

out_dir <- "C:/logSBPL/inst/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. FIGURE 1: Representative Density Gallery of Log-SBPL(m, sigma, a, b, c)

make_panel_sbpl <- function(x_grid, curves_list, title_txt, xlim_v, ylim_v) {
  df_all <- do.call(rbind, lapply(names(curves_list), function(lbl) {
    p <- curves_list[[lbl]]
    y <- dlogSBPL(x_grid, m = p[1], sigma = p[2], a = p[3], b = p[4], c = p[5])
    data.frame(x = x_grid[is.finite(y)], y = y[is.finite(y)], Param = lbl)
  }))
  df_all$Param <- factor(df_all$Param, levels = names(curves_list))
  
  ggplot(df_all, aes(x = x, y = y, color = Param, linetype = Param)) +
    geom_line(linewidth = 0.95) +
    coord_cartesian(xlim = xlim_v, ylim = ylim_v) +
    scale_color_manual(name = NULL, values = c("#D55E00", "#0072B2", "#009E73", "#CC79A7")) +
    scale_linetype_manual(name = NULL, values = c("solid", "dashed", "dotdash", "dotted")) +
    theme_bw(base_size = 9.5) +
    labs(title = title_txt, x = "x", y = "Density f(x)") +
    theme(legend.position = "bottom", legend.text = element_text(size = 7.6)) +
    guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
}

g_a <- seq(0.1, 8.0, length.out = 600)
p_a <- make_panel_sbpl(g_a, list(
  "(2, 0.35, 0.7, 1.0, 0.0) left-skewed"  = c(2, 0.35, 0.7, 1.0, 0.0),
  "(2, 0.35, 1.0, 1.0, 0.0) log-Laplace"  = c(2, 0.35, 1.0, 1.0, 0.0),
  "(2, 0.35, 1.4, 1.0, 0.0) right-skewed" = c(2, 0.35, 1.4, 1.0, 0.0),
  "(2, 0.35, 1.0, 2.0, 0.0) log-normal"   = c(2, 0.35, 1.0, 2.0, 0.0)
), "(a) Unimodal Regimes: (m, sigma, a, b, c) with m = 2, sigma = 0.35", c(0, 8), c(0, 0.85))

g_b <- sort(c(seq(0.5, 0.999, length.out = 300), seq(1.001, 1.6, length.out = 300)))
p_b <- make_panel_sbpl(g_b, list(
  "(1, 0.22, 1.0, 1.0, -0.35) symmetric"  = c(1, 0.22, 1.0, 1.0, -0.35),
  "(1, 0.22, 0.8, 1.0, -0.25) left-skew"  = c(1, 0.22, 0.8, 1.0, -0.25),
  "(1, 0.22, 1.25, 1.0, -0.25) right-skew"= c(1, 0.22, 1.25, 1.0, -0.25),
  "(1, 0.22, 1.0, 1.6, -0.20) light tails"= c(1, 0.22, 1.0, 1.6, -0.20)
), "(b) Sharp-Peak Regimes: (m, sigma, a, b, c) with m = 1, sigma = 0.22", c(0.5, 1.6), c(0, 6))

g_c <- seq(2, 24, length.out = 600)
p_c <- make_panel_sbpl(g_c, list(
  "(10, 0.35, 1.3, 2.0, 1.2) wide upper"  = c(10, 0.35, 1.3, 2.0, 1.2),
  "(10, 0.35, 1.5, 2.0, 1.5) dom. upper"  = c(10, 0.35, 1.5, 2.0, 1.5),
  "(10, 0.35, 1.2, 1.5, 1.0) heavy tail"  = c(10, 0.35, 1.2, 1.5, 1.0),
  "(10, 0.35, 1.4, 2.5, 1.8) deep valley" = c(10, 0.35, 1.4, 2.5, 1.8)
), "(c) Bimodal (a > 1): (m, sigma, a, b, c) with m = 10, sigma = 0.35", c(2, 24), c(0, 0.15))

p_d <- make_panel_sbpl(g_c, list(
  "(10, 0.35, 0.8, 2.0, 1.2) dom. lower"  = c(10, 0.35, 0.8, 2.0, 1.2),
  "(10, 0.35, 0.7, 2.0, 1.5) sharp lower" = c(10, 0.35, 0.7, 2.0, 1.5),
  "(10, 0.35, 0.85, 1.5, 1.0) wide lower" = c(10, 0.35, 0.85, 1.5, 1.0),
  "(10, 0.35, 0.75, 2.5, 1.8) deep valley"= c(10, 0.35, 0.75, 2.5, 1.8)
), "(d) Bimodal (a < 1): (m, sigma, a, b, c) with m = 10, sigma = 0.35", c(2, 24), c(0, 0.3))

fig1 <- (p_a | p_b) / (p_c | p_d)
ggsave(file.path(out_dir, "Figure_1.pdf"), plot = fig1, width = 12.0, height = 9.0, dpi = 300)
print(fig1)

# 2. TABLES 1-4: Quantiles, Single-Series Convergence, Moments & Ratios

set.seed(42)
N_sim <- 500000
cfgs <- list(
  list(lbl = "Case I: $(10, 0.12, 1.0, 1.0, 0.0)$", sub = "\\textit{(Symmetric log-Laplace)}", p = c(10, 0.12, 1.0, 1.0, 0.0)),
  list(lbl = "Case II: $(10, 0.12, 1.2, 1.0, 1.0)$", sub = "\\textit{(Asymmetric bimodal, $b=1$)}", p = c(10, 0.12, 1.2, 1.0, 1.0)),
  list(lbl = "Case III: $(10, 0.35, 1.25, 2.0, 1.2)$", sub = "\\textit{(Asymmetric bimodal, $b=2$)}", p = c(10, 0.35, 1.25, 2.0, 1.2))
)

# Table 1: Quantiles
u_lev <- c(0.05, 0.25, 0.50, 0.75, 0.95)
t1 <- c("\\begin{table}[htbp]", "\\centering",
        "\\caption{Comparison of exact theoretical quantiles (Theorem~\\ref{thm:log_sbpl_quantile}) and Monte Carlo simulated quantiles ($N = 500{,}000$) for selected $\\mathrm{Log\\text{-}SBPL}(m, \\sigma, a, b, c)$ configurations.}",
        "\\label{tab:sim_quantiles}", "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{llrrrrr}", "\\toprule",
        "\\textbf{Parameter Configuration} & \\textbf{Method} & $Q(0.05)$ & $Q(0.25)$ & $Q(0.50)$ & $Q(0.75)$ & $Q(0.95)$ \\\\")
for (c_i in cfgs) {
  p <- c_i$p
  qt <- qlogSBPL(u_lev, p[1], p[2], p[3], p[4], p[5])
  qs <- quantile(rlogSBPL(N_sim, p[1], p[2], p[3], p[4], p[5]), probs = u_lev)
  t1 <- c(t1, "\\midrule",
          sprintf("%s & Theoretical & %s \\\\", c_i$lbl, paste(sprintf("$%.4f$", qt), collapse = " & ")),
          sprintf("%s & Simulated ($N = 500{,}000$) & %s \\\\", c_i$sub, paste(sprintf("$%.4f$", qs), collapse = " & ")))
}
t1 <- c(t1, "\\bottomrule", "\\end{tabular}%", "}", "\\end{table}")
writeLines(t1, file.path(out_dir, "Table_1.tex"))

# Table 2: Single-series convergence
series_moment_sbpl <- function(r, m, sigma, a, b, c, K = 60) {
  k <- 0:K
  c1 <- c + 1
  denom <- (a^c1 + a^(-c1)) * gamma(c1 / b)
  terms <- ((r * sigma)^k / factorial(k)) * gamma((c + k + 1) / b) *
    (a^(c + k + 1) + ((-1)^k) * a^(-(c + k + 1)))
  (m^r / denom) * sum(terms)
}

x_b <- rlogSBPL(N_sim, 10, 0.35, 1.25, 2.0, 1.2)
t2 <- c("\\begin{table}[htbp]", "\\centering",
        "\\caption{Numerical convergence of the single-series moment representation in Eq.~(\\ref{eq:log_sbpl_moments}) ($K = 60$) compared with adaptive quadrature and Monte Carlo sample moments ($N = 500{,}000$) for $\\mathrm{Log\\text{-}SBPL}(10, 0.35, 1.25, 2.0, 1.2)$.}",
        "\\label{tab:sim_series_check}", "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{crrrr}", "\\toprule",
        "\\textbf{Order ($r$)} & \\textbf{Truncated Series (Eq.~\\ref{eq:log_sbpl_moments})} & \\textbf{Numerical Quadrature} & \\textbf{Absolute Difference} & \\textbf{Simulated ($N = 500{,}000$)} \\\\",
        "\\midrule")
for (r in 1:4) {
  ms <- series_moment_sbpl(r, 10, 0.35, 1.25, 2.0, 1.2, K = 60)
  mq <- elogSBPL(r, 10, 0.35, 1.25, 2.0, 1.2)
  mc <- mean(x_b^r)
  t2 <- c(t2, sprintf("$%d$ & $%.6f$ & $%.6f$ & $%.2e$ & $%.6f$ \\\\", r, ms, mq, abs(ms - mq), mc))
}
t2 <- c(t2, "\\bottomrule", "\\end{tabular}%", "}", "\\end{table}")
writeLines(t2, file.path(out_dir, "Table_2.tex"))

# Table 3: Summary characteristics
t3 <- c("\\begin{table}[htbp]", "\\centering",
        "\\caption{Comparison of exact theoretical and Monte Carlo simulated ($N = 500{,}000$) summary characteristics for selected $\\mathrm{Log\\text{-}SBPL}(m, \\sigma, a, b, c)$ configurations.}",
        "\\label{tab:sim_moments}", "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{llrrrr}", "\\toprule",
        "\\textbf{Parameter Configuration} & \\textbf{Method} & \\textbf{Mean ($\\mu$)} & \\textbf{Variance} & \\textbf{Skewness ($\\gamma_1$)} & \\textbf{Kurtosis ($\\beta_2$)} \\\\")
for (c_i in cfgs) {
  p <- c_i$p
  th <- slogSBPL(p[1], p[2], p[3], p[4], p[5])
  xs <- rlogSBPL(N_sim, p[1], p[2], p[3], p[4], p[5])
  m1 <- mean(xs); v2 <- var(xs)
  g1 <- mean(((xs - m1) / sqrt(v2))^3); b2 <- mean(((xs - m1) / sqrt(v2))^4)
  t3 <- c(t3, "\\midrule",
          sprintf("%s & Theoretical & $%.4f$ & $%.4f$ & $%.4f$ & $%.4f$ \\\\", c_i$lbl, th$mean, th$variance, th$skewness, th$kurtosis),
          sprintf("%s & Simulated ($N = 500{,}000$) & $%.4f$ & $%.4f$ & $%.4f$ & $%.4f$ \\\\", c_i$sub, m1, v2, g1, b2))
}
t3 <- c(t3, "\\bottomrule", "\\end{tabular}%", "}", "\\end{table}")
writeLines(t3, file.path(out_dir, "Table_3.tex"))

# Table 4: Ratios I = X2 / X1
ratios_cfg <- list(
  list(
    lbl = "\\textbf{Ratio I: Equal-scale log-Laplace}",
    sub = "\\footnotesize{$\\boldsymbol{\\theta}_1 = (10, 0.10, 1, 1, 0), \\; \\boldsymbol{\\theta}_2 = (12, 0.10, 1, 1, 0)$}",
    p1 = c(10, 0.10, 1.0, 1.0, 0.0), p2 = c(12, 0.10, 1.0, 1.0, 0.0)
  ),
  list(
    lbl = "\\textbf{Ratio II: Asymmetric bimodal ($b=1$)}",
    sub = "\\footnotesize{$\\boldsymbol{\\theta}_1 = (10, 0.10, 1.2, 1, 1), \\; \\boldsymbol{\\theta}_2 = (12, 0.12, 0.85, 1, 0.8)$}",
    p1 = c(10, 0.10, 1.2, 1.0, 1.0), p2 = c(12, 0.12, 0.85, 1.0, 0.8)
  ),
  list(
    lbl = "\\textbf{Ratio III: Asymmetric bimodal ($b=2$)}",
    sub = "\\footnotesize{$\\boldsymbol{\\theta}_1 = (10, 0.25, 1.2, 2, 1.2), \\; \\boldsymbol{\\theta}_2 = (11, 0.28, 0.9, 2.2, 1)$}",
    p1 = c(10, 0.25, 1.2, 2.0, 1.2), p2 = c(11, 0.28, 0.9, 2.2, 1.0)
  )
)

t4 <- c("\\begin{table}[htbp]", "\\centering",
        "\\caption{Comparison of exact theoretical and Monte Carlo simulated ($N = 500{,}000$) summary characteristics for the ratio $I = X_2 / X_1$ of independent $\\mathrm{Log\\text{-}SBPL}(\\boldsymbol{\\theta}_j)$ variables ($j = 1, 2$).}",
        "\\label{tab:sim_ratio}", "\\resizebox{\\textwidth}{!}{%",
        "\\begin{tabular}{llrrrr}", "\\toprule",
        "\\textbf{Configuration} & \\textbf{Method} & \\textbf{Mean ($\\mu_I$)} & \\textbf{Variance} & \\textbf{Skewness ($\\gamma_{1,I}$)} & \\textbf{Kurtosis ($\\beta_{2,I}$)} \\\\")
for (rc in ratios_cfg) {
  p1 <- rc$p1; p2 <- rc$p2
  th <- sratio_logSBPL(p1[1], p1[2], p1[3], p1[4], p1[5], p2[1], p2[2], p2[3], p2[4], p2[5])
  ir <- rlogSBPL(N_sim, p2[1], p2[2], p2[3], p2[4], p2[5]) / rlogSBPL(N_sim, p1[1], p1[2], p1[3], p1[4], p1[5])
  m1 <- mean(ir); v2 <- var(ir)
  g1 <- mean(((ir - m1) / sqrt(v2))^3); b2 <- mean(((ir - m1) / sqrt(v2))^4)
  t4 <- c(t4, "\\midrule",
          sprintf("%s & Theoretical & $%.4f$ & $%.4f$ & $%.4f$ & $%.4f$ \\\\", rc$lbl, th$mean, th$variance, th$skewness, th$kurtosis),
          sprintf("%s & Simulated ($N = 500{,}000$) & $%.4f$ & $%.4f$ & $%.4f$ & $%.4f$ \\\\", rc$sub, m1, v2, g1, b2))
}
t4 <- c(t4, "\\bottomrule", "\\end{tabular}%", "}", "\\end{table}")
writeLines(t4, file.path(out_dir, "Table_4.tex"))
message("Done! Updated Table_4.tex in ", out_dir)
