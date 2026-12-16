library(ggplot2)
library(patchwork)
library(PriceIndices)
library(LogEBPL)
library(LogSBPL)

out_dir <- "C:/logSBPL/inst/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. DATA PREPARATION (4 Continuous Scanner Datasets for Log-SBPL)
get_scanner_series <- function(ds_name, ret_id, ym_str) {
  data(list = ds_name, package = "PriceIndices", envir = environment())
  df <- get(ds_name, envir = environment())
  df$ym <- format(as.Date(df$time), "%Y-%m")
  sub <- subset(df, as.character(retID) == ret_id & ym == ym_str)
  id_col <- intersect(c("prodID", "code", "id"), names(sub))[1]
  agg <- aggregate(prices ~ get(id_col), data = sub, FUN = mean)
  sort(agg$prices)
}

data_u1 <- get_scanner_series("milk",   "7611", "2019-08") # n = 40
data_u2 <- get_scanner_series("milk",   "6610", "2019-10") # n = 40
data_u3 <- get_scanner_series("coffee", "4281", "2019-05") # n = 60
data_u4 <- get_scanner_series("coffee", "4580", "2019-06") # n = 64

# 2. BENCHMARK DISTRIBUTIONS
dgb2 <- function(x, a, b, p, q) {
  z <- (x / b)^a
  exp(log(abs(a)) + (a * p - 1) * log(x) - (a * p) * log(b) - lbeta(p, q) - (p + q) * log1p(z))
}
pgb2 <- function(x, a, b, p, q) {
  z <- (x / b)^a
  pbeta(z / (1 + z), shape1 = p, shape2 = q)
}
qgb2 <- function(u, a, b, p, q) {
  w <- qbeta(u, shape1 = p, shape2 = q)
  b * ((w / (1 - w))^(1 / a))
}

dpareto4 <- function(x, mu, sigma, gamma, alpha) {
  res <- numeric(length(x)); ok <- x > mu
  if (any(ok)) {
    s <- (x[ok] - mu) / sigma; z <- s^(1 / gamma)
    res[ok] <- exp(log(alpha) - log(gamma) - log(sigma) + (1 / gamma - 1) * log(s) - (alpha + 1) * log1p(z))
  }
  res
}
ppareto4 <- function(x, mu, sigma, gamma, alpha) ifelse(x <= mu, 0, 1 - (1 + ((x - mu) / sigma)^(1 / gamma))^(-alpha))
qpareto4 <- function(u, mu, sigma, gamma, alpha) mu + sigma * (((1 - u)^(-1 / alpha) - 1)^gamma)

dllogis <- function(x, alpha, beta) {
  z <- (x / beta)^alpha
  exp(log(alpha) - log(beta) + (alpha - 1) * (log(x) - log(beta)) - 2 * log1p(z))
}
pllogis <- function(x, alpha, beta) 1 / (1 + (beta / x)^alpha)
qllogis <- function(u, alpha, beta) beta * ((u / (1 - u))^(1 / alpha))

calc_gof_vec <- function(x, cdf_fn, plist) {
  u <- sort(do.call(cdf_fn, c(list(x), plist)))
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  n <- length(u); i <- seq_len(n)
  c(KS  = max(pmax(i / n - u, u - (i - 1) / n)),
    AD  = -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u)))),
    CVM = 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2))
}

fit_unimodal_6 <- function(x, B_boot = 2000, seed = 42) {
  set.seed(seed)
  n <- length(x); med <- median(x)
  rows <- list()
  
  eval_sim <- function(name, k, par, ll, cdf_fn, q_fn) {
    plist <- as.list(par)
    gof <- calc_gof_vec(x, cdf_fn, plist)
    if (B_boot > 0) {
      bmat <- replicate(B_boot, {
        xb <- do.call(q_fn, c(list(runif(n)), plist))
        calc_gof_vec(xb, cdf_fn, plist)
      })
      p_ks  <- mean(bmat["KS", ]  >= gof["KS"])
      p_ad  <- mean(bmat["AD", ]  >= gof["AD"])
      p_cvm <- mean(bmat["CVM", ] >= gof["CVM"])
    } else {
      p_ks <- NA_real_; p_ad <- NA_real_; p_cvm <- NA_real_
    }
    aic_v  <- 2 * k - 2 * ll
    aicc_v <- aic_v + (2 * k * (k + 1)) / (n - k - 1)
    data.frame(
      Model = name, k = k,
      Estimates = paste(sprintf("%.4f", par), collapse = ", "),
      AICc = aicc_v, BIC = k * log(n) - 2 * ll, HQIC = 2 * k * log(log(n)) - 2 * ll,
      KS = gof["KS"], p_KS = p_ks,
      AD = gof["AD"], p_AD = p_ad,
      CVM = gof["CVM"], p_CVM = p_cvm,
      par_raw = I(list(par))
    )
  }
  
  # 1. Log-SBPL (k = 5)
  f_sb <- mle_logSBPL(x, B_boot = B_boot, seed = seed)
  rows[[1]] <- data.frame(
    Model = "Log-SBPL", k = 5,
    Estimates = paste(sprintf("%.4f", f_sb$par), collapse = ", "),
    AICc = f_sb$AICc, BIC = f_sb$BIC, HQIC = f_sb$HQIC,
    KS = f_sb$GOF["KS"], p_KS = f_sb$p_values["p_KS"],
    AD = f_sb$GOF["AD"], p_AD = f_sb$p_values["p_AD"],
    CVM = f_sb$GOF["CVM"], p_CVM = f_sb$p_values["p_CVM"],
    par_raw = I(list(f_sb$par))
  )
  
  # 2. Log-EBPL (k = 4)
  f_eb <- mle_logEBPL(x, B_boot = B_boot, seed = seed)
  aicc_eb <- f_eb$AIC + (2 * 4 * 5) / (n - 4 - 1)
  rows[[2]] <- data.frame(
    Model = "Log-EBPL", k = 4,
    Estimates = paste(sprintf("%.4f", f_eb$par), collapse = ", "),
    AICc = aicc_eb, BIC = f_eb$BIC, HQIC = f_eb$HQIC,
    KS = f_eb$GOF["KS"], p_KS = f_eb$p_values["p_KS"],
    AD = f_eb$GOF["AD"], p_AD = f_eb$p_values["p_AD"],
    CVM = f_eb$GOF["CVM"], p_CVM = f_eb$p_values["p_CVM"],
    par_raw = I(list(f_eb$par))
  )
  
  # 3. GB2 (k = 4)
  nll_gb2 <- function(p) {
    if (any(p <= c(0.1, 1e-4, 0.05, 0.05)) || any(p > c(40, max(x) * 5, 50, 50))) return(1e12)
    val <- -sum(log(dgb2(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_gb2 <- optim(c(5, med, 1, 1), nll_gb2, method = "Nelder-Mead", control = list(maxit = 5000))
  o_gb2 <- optim(o_gb2$par, nll_gb2, method = "L-BFGS-B", lower = c(0.1, 1e-4, 0.05, 0.05), upper = c(40, max(x) * 5, 50, 50))
  rows[[3]] <- eval_sim("GB2", 4, o_gb2$par, -o_gb2$value, pgb2, qgb2)
  
  # 4. Pareto IV (k = 4)
  nll_p4 <- function(p) {
    if (p[1] >= min(x) || any(p[2:4] <= 1e-4) || any(p > c(min(x) - 1e-6, max(x) * 5, 10, 50))) return(1e12)
    val <- -sum(log(dpareto4(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_p4 <- optim(c(min(x) * 0.5, med, 0.5, 1.5), nll_p4, method = "Nelder-Mead", control = list(maxit = 5000))
  o_p4 <- optim(o_p4$par, nll_p4, method = "L-BFGS-B", lower = c(-100, 1e-4, 0.02, 0.05), upper = c(min(x) - 1e-6, max(x) * 5, 10, 50))
  rows[[4]] <- eval_sim("ParetoIV", 4, o_p4$par, -o_p4$value, ppareto4, qpareto4)
  
  # 5. Lognormal (k = 2)
  ml <- mean(log(x)); sl <- sd(log(x)) * sqrt((n - 1) / n)
  rows[[5]] <- eval_sim("Lognormal", 2, c(ml, sl), sum(dlnorm(x, ml, sl, log = TRUE)), plnorm, qlnorm)
  
  # 6. LogLogistic (k = 2)
  nll_ll <- function(p) {
    if (any(p <= 1e-4)) return(1e12)
    val <- -sum(log(dllogis(x, p[1], p[2])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_ll <- optim(c(5, med), nll_ll, method = "Nelder-Mead")
  rows[[6]] <- eval_sim("LogLogistic", 2, o_ll$par, -o_ll$value, pllogis, qllogis)
  
  res <- do.call(rbind, rows)
  res[order(res$AICc), ]
}

fmt_bold <- function(vec, digits = 3, mode = "min") {
  best_v <- if (mode == "min") min(vec, na.rm = TRUE) else max(vec, na.rm = TRUE)
  sapply(vec, function(v) {
    s <- sprintf(paste0("%.", digits, "f"), v)
    s_tex <- ifelse(v < 0, paste0("$-$", sub("-", "", s)), s)
    if (abs(v - best_v) < 1e-9) paste0(r"(\textbf{)", s_tex, "}") else s_tex
  })
}

datasets_uni4 <- list(
  list(x = data_u1, code = "milk_7611_2019_08",   title = "(a) Milk prices: Chain 7611, Aug 2019 (n = 40)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset milk\_7611\_2019\_08 ($n = 40$).)", lbl = "tab:milk_7611", bins = 11),
  list(x = data_u2, code = "milk_6610_2019_10",   title = "(b) Milk prices: Chain 6610, Oct 2019 (n = 40)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset milk\_6610\_2019\_10 ($n = 40$).)", lbl = "tab:milk_6610", bins = 11),
  list(x = data_u3, code = "coffee_4281_2019_05", title = "(c) Coffee prices: Chain 4281, May 2019 (n = 60)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset coffee\_4281\_2019\_05 ($n = 60$).)", lbl = "tab:coffee_4281", bins = 13),
  list(x = data_u4, code = "coffee_4580_2019_06", title = "(d) Coffee prices: Chain 4580, Jun 2019 (n = 64)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset coffee\_4580\_2019\_06 ($n = 64$).)", lbl = "tab:coffee_4580", bins = 14)
)

model_levels <- c("Log-SBPL", "Log-EBPL", "GB2", "ParetoIV", "Lognormal", "LogLogistic")
pal_6 <- c("Log-SBPL" = "#D55E00", "Log-EBPL" = "#009E73", "GB2" = "#0072B2",
           "ParetoIV" = "#56B4E9", "Lognormal" = "#E69F00", "LogLogistic" = "#CC79A7")
lty_6 <- c("Log-SBPL" = "solid", "Log-EBPL" = "dashed", "GB2" = "dotdash",
           "ParetoIV" = "longdash", "Lognormal" = "dotted", "LogLogistic" = "twodash")

tex_uni4 <- c()
plots_uni4 <- list()

for (idx in seq_along(datasets_uni4)) {
  ds <- getElement(datasets_uni4, idx)
  message(sprintf("\n[%d/4] Estimating all 6 models for dataset %s (n = %d)...", idx, ds$code, length(ds$x)))
  df_res <- fit_unimodal_6(ds$x, B_boot = 2000, seed = 42)
  print(df_res[, c("Model", "k", "Estimates", "AICc", "BIC", "HQIC", "KS", "p_KS", "AD", "p_AD")], row.names = FALSE)
  
  wiersze <- sapply(1:nrow(df_res), function(i) {
    paste0(df_res$Model[i], " & ", df_res$k[i], r"( & \footnotesize{)", df_res$Estimates[i], "} & ",
           fmt_bold(df_res$AICc, 3, "min")[i], " & ", fmt_bold(df_res$BIC, 3, "min")[i], " & ",
           fmt_bold(df_res$HQIC, 3, "min")[i], " & ", fmt_bold(df_res$KS, 4, "min")[i], " & ",
           fmt_bold(df_res$p_KS, 4, "max")[i], " & ", fmt_bold(df_res$AD, 4, "min")[i], " & ",
           fmt_bold(df_res$p_AD, 4, "max")[i], " & ", fmt_bold(df_res$CVM, 4, "min")[i], " & ",
           fmt_bold(df_res$p_CVM, 4, "max")[i], " \\\\")
  })
  tex_uni4 <- c(
    tex_uni4,
    r"(\begin{table}[htbp])", r"(\centering)",
    paste0(r"(\caption{)", ds$cap, "}"), paste0(r"(\label{)", ds$lbl, "}"),
    r"(\resizebox{\textwidth}{!}{%)",
    r"(\begin{tabular}{lclrrrrrrrrr})", r"(\toprule)",
    r"(\textbf{Model} & $k$ & \textbf{MLE Estimates} & \textbf{AICc} & \textbf{BIC} & \textbf{HQIC} & \textbf{K-S} & $p_{\text{K-S}}$ & \textbf{AD} & $p_{\text{AD}}$ & \textbf{CVM} & $p_{\text{CVM}}$ \\)",
    r"(\midrule)", wiersze, r"(\bottomrule)", r"(\end{tabular}%)", "}", r"(\end{table})", ""
  )
  
  p_sb  <- getElement(df_res$par_raw, which(df_res$Model == "Log-SBPL"))
  p_eb  <- getElement(df_res$par_raw, which(df_res$Model == "Log-EBPL"))
  p_gb2 <- getElement(df_res$par_raw, which(df_res$Model == "GB2"))
  p_p4  <- getElement(df_res$par_raw, which(df_res$Model == "ParetoIV"))
  p_ln  <- getElement(df_res$par_raw, which(df_res$Model == "Lognormal"))
  p_ll  <- getElement(df_res$par_raw, which(df_res$Model == "LogLogistic"))
  xmin_plot <- max(1e-3, min(ds$x) * 0.90)
  xmax_plot <- max(ds$x) * 1.05
  grid <- sort(c(seq(xmin_plot, xmax_plot, length.out = 700), p_sb[1], p_eb[1]))
  df_curves <- rbind(
    data.frame(x = grid, y = dlogSBPL(grid, p_sb[1], p_sb[2], p_sb[3], p_sb[4], p_sb[5]), Model = "Log-SBPL"),
    data.frame(x = grid, y = dlogEBPL(grid, p_eb[1], p_eb[2], p_eb[3], p_eb[4]), Model = "Log-EBPL"),
    data.frame(x = grid, y = dgb2(grid, p_gb2[1], p_gb2[2], p_gb2[3], p_gb2[4]), Model = "GB2"),
    data.frame(x = grid, y = dpareto4(grid, p_p4[1], p_p4[2], p_p4[3], p_p4[4]), Model = "ParetoIV"),
    data.frame(x = grid, y = dlnorm(grid, p_ln[1], p_ln[2]), Model = "Lognormal"),
    data.frame(x = grid, y = dllogis(grid, p_ll[1], p_ll[2]), Model = "LogLogistic")
  )
  df_curves <- df_curves[is.finite(df_curves$y), ]
  df_curves$Model <- factor(df_curves$Model, levels = model_levels)
  p_tmp <- ggplot(data.frame(x = ds$x), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)), bins = ds$bins, fill = "grey88", color = "grey55") +
    geom_line(data = df_curves, aes(x = x, y = y, color = Model, linetype = Model), linewidth = 1.0)
  hist_max <- max(ggplot_build(p_tmp)$data[[1]]$density, na.rm = TRUE)
  plots_uni4[[idx]] <- p_tmp +
    coord_cartesian(xlim = c(xmin_plot, xmax_plot), ylim = c(0, hist_max * 1.38)) +
    scale_color_manual(name = NULL, values = pal_6) +
    scale_linetype_manual(name = NULL, values = lty_6) +
    theme_bw(base_size = 10) +
    labs(title = ds$title, x = "Unit Price", y = "Density") +
    theme(legend.position = "bottom", legend.key.width = unit(1.3, "cm")) +
    guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))
}
writeLines(tex_uni4, file.path(out_dir, "Table_6_9.tex"))
p1 <- getElement(plots_uni4, 1); p2 <- getElement(plots_uni4, 2)
p3 <- getElement(plots_uni4, 3); p4 <- getElement(plots_uni4, 4)
fig_uni4 <- (p1 | p2) / (p3 | p4) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Figure_2.pdf"), plot = fig_uni4, width = 12.0, height = 8.8, dpi = 300)
print(fig_uni4)
message("Done! Generated Table_6_9.tex and Figure_2.pdf in ", out_dir)