library(ggplot2)
library(patchwork)
library(PriceIndices)
library(Ecdat)
library(LogEBPL)
library(LogSBPL)

out_dir <- "C:/logSBPL/inst/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. DATA PREPARATION (4 Bimodal Economic & Financial Datasets)
get_scanner_series <- function(ds_name, ret_id, ym_str) {
  data(list = ds_name, package = "PriceIndices", envir = environment())
  df <- get(ds_name, envir = environment())
  df$ym <- format(as.Date(df$time), "%Y-%m")
  sub <- subset(df, as.character(retID) == ret_id & ym == ym_str)
  id_col <- intersect(c("prodID", "code", "id"), names(sub))[1]
  agg <- aggregate(prices ~ get(id_col), data = sub, FUN = mean)
  sort(agg$prices)
}

data_bim1 <- get_scanner_series("coffee", "9182", "2018-08") # n = 51 (6/6 wins)
data_bim2 <- get_scanner_series("coffee", "2381", "2019-03") # n = 53 (6/6 wins)
data_bim3 <- get_scanner_series("coffee", "2681", "2019-03") # n = 54 (6/6 wins)
data_bim4 <- get_scanner_series("coffee", "9082", "2019-03") # n = 51 (5/6 wins)


# 2. BENCHMARK MIXTURES & SINGLE-COMPONENT DISTRIBUTIONS (9 MODELS TOTAL)
dmixlnorm <- function(x, w, m1, s1, m2, s2) w * dlnorm(x, m1, s1) + (1 - w) * dlnorm(x, m2, s2)
pmixlnorm <- function(x, w, m1, s1, m2, s2) w * plnorm(x, m1, s1) + (1 - w) * plnorm(x, m2, s2)
rmixlnorm <- function(n, w, m1, s1, m2, s2) ifelse(rbinom(n, 1, w) == 1, rlnorm(n, m1, s1), rlnorm(n, m2, s2))

dmixweib <- function(x, w, k1, l1, k2, l2) w * dweibull(x, k1, l1) + (1 - w) * dweibull(x, k2, l2)
pmixweib <- function(x, w, k1, l1, k2, l2) w * pweibull(x, k1, l1) + (1 - w) * pweibull(x, k2, l2)
rmixweib <- function(n, w, k1, l1, k2, l2) ifelse(rbinom(n, 1, w) == 1, rweibull(n, k1, l1), rweibull(n, k2, l2))

dmixgamma <- function(x, w, a1, r1, a2, r2) w * dgamma(x, a1, r1) + (1 - w) * dgamma(x, a2, r2)
pmixgamma <- function(x, w, a1, r1, a2, r2) w * pgamma(x, a1, r1) + (1 - w) * pgamma(x, a2, r2)
rmixgamma <- function(n, w, a1, r1, a2, r2) ifelse(rbinom(n, 1, w) == 1, rgamma(n, a1, r1), rgamma(n, a2, r2))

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

# Odd Weibull (Cooray, k = 3)
doddweib <- function(x, a, b, c) {
  z <- (x / b)^a; ezm1 <- expm1(z)
  if (any(ezm1 <= 0)) return(rep(1e-300, length(x)))
  exp(log(a) + log(c) - log(b) + (a - 1) * log(x / b) + z + (c - 1) * log(ezm1) - 2 * log1p(ezm1^c))
}
poddweib <- function(x, a, b, c) {
  ezm1 <- expm1((x / b)^a)
  1 - (1 + ezm1^c)^(-1)
}
qoddweib <- function(u, a, b, c) b * (log1p(((u / (1 - u))^(1 / c))))^(1 / a)
roddweib <- function(n, a, b, c) qoddweib(runif(n), a, b, c)

# Beta Weibull (k = 4)
dbweib <- function(x, a, b, p, q) {
  Fw <- pmin(pmax(pweibull(x, shape = a, scale = b), 1e-15), 1 - 1e-15)
  exp(dbeta(Fw, shape1 = p, shape2 = q, log = TRUE) + dweibull(x, shape = a, scale = b, log = TRUE))
}
pbweib <- function(x, a, b, p, q) {
  Fw <- pweibull(x, shape = a, scale = b)
  pbeta(Fw, shape1 = p, shape2 = q)
}
qbweib <- function(u, a, b, p, q) {
  w <- qbeta(u, shape1 = p, shape2 = q)
  qweibull(w, shape = a, scale = b)
}
rbweib <- function(n, a, b, p, q) qbweib(runif(n), a, b, p, q)

calc_gof_vec <- function(x, cdf_fn, plist) {
  u <- sort(do.call(cdf_fn, c(list(x), plist)))
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  n <- length(u); i <- seq_len(n)
  c(KS  = max(pmax(i / n - u, u - (i - 1) / n)),
    AD  = -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u)))),
    CVM = 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2))
}

fit_bimodal_9 <- function(x, B_boot = 2000, seed = 42) {
  set.seed(seed)
  n <- length(x); med <- median(x)
  q25 <- as.numeric(quantile(x, 0.25)); q75 <- as.numeric(quantile(x, 0.75))
  rows <- list()
  
  eval_sim <- function(name, k, par, ll, cdf_fn, r_fn) {
    plist <- as.list(par)
    gof <- calc_gof_vec(x, cdf_fn, plist)
    if (B_boot > 0) {
      bmat <- replicate(B_boot, {
        xb <- do.call(r_fn, c(list(n), plist))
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
  
  # 3. MixLognormal (k = 5)
  nll_mln <- function(p) {
    if (p[1] <= 0.05 || p[1] >= 0.95 || p[3] <= 0.03 || p[5] <= 0.03 || p[2] >= p[4]) return(1e12)
    val <- -sum(log(dmixlnorm(x, p[1], p[2], p[3], p[4], p[5])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_mln <- optim(c(0.55, log(q25), 0.25, log(q75), 0.30), nll_mln, method = "Nelder-Mead", control = list(maxit = 6000))
  o_mln <- tryCatch(optim(o_mln$par, nll_mln, method = "L-BFGS-B", lower = c(0.05, -5, 0.03, -4, 0.03), upper = c(0.95, 8, 3, 10, 3)), error = function(e) o_mln)
  rows[[3]] <- eval_sim("MixLognormal", 5, o_mln$par, -o_mln$value, pmixlnorm, rmixlnorm)
  
  # 4. MixWeibull (k = 5)
  nll_mw <- function(p) {
    if (p[1] <= 0.05 || p[1] >= 0.95 || any(p[2:5] <= 0.05) || p[3] >= p[5]) return(1e12)
    val <- -sum(log(dmixweib(x, p[1], p[2], p[3], p[4], p[5])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_mw <- optim(c(0.55, 4, q25, 3, q75), nll_mw, method = "Nelder-Mead", control = list(maxit = 6000))
  o_mw <- tryCatch(optim(o_mw$par, nll_mw, method = "L-BFGS-B", lower = c(0.05, 0.1, 1e-4, 0.1, 1e-4), upper = c(0.95, 30, max(x)*2, 30, max(x)*3)), error = function(e) o_mw)
  rows[[4]] <- eval_sim("MixWeibull", 5, o_mw$par, -o_mw$value, pmixweib, rmixweib)
  
  # 5. MixGamma (k = 5)
  nll_mg <- function(p) {
    if (p[1] <= 0.05 || p[1] >= 0.95 || any(p[2:5] <= 0.05) || (p[2]/p[3]) >= (p[4]/p[5])) return(1e12)
    val <- -sum(log(dmixgamma(x, p[1], p[2], p[3], p[4], p[5])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_mg <- optim(c(0.55, 12, 12/q25, 10, 10/q75), nll_mg, method = "Nelder-Mead", control = list(maxit = 6000))
  o_mg <- tryCatch(optim(o_mg$par, nll_mg, method = "L-BFGS-B", lower = c(0.05, 0.1, 1e-4, 0.1, 1e-4), upper = c(0.95, 150, 150, 150, 150)), error = function(e) o_mg)
  rows[[5]] <- eval_sim("MixGamma", 5, o_mg$par, -o_mg$value, pmixgamma, rmixgamma)
  
  # 6. GB2 (k = 4)
  nll_gb2 <- function(p) {
    if (any(p <= c(0.1, 1e-4, 0.05, 0.05)) || any(p > c(25, max(x) * 5, 50, 50))) return(1e12)
    val <- -sum(log(dgb2(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_gb2 <- optim(c(2, med, 1, 1), nll_gb2, method = "Nelder-Mead", control = list(maxit = 5000))
  o_gb2 <- tryCatch(optim(o_gb2$par, nll_gb2, method = "L-BFGS-B", lower = c(0.1, 1e-4, 0.05, 0.05), upper = c(25, max(x) * 5, 50, 50)), error = function(e) o_gb2)
  rows[[6]] <- eval_sim("GB2", 4, o_gb2$par, -o_gb2$value, pgb2, function(nn, a, b, p, q) qgb2(runif(nn), a, b, p, q))
  
  # 7. Pareto IV (k = 4)
  nll_p4 <- function(p) {
    if (p[1] >= min(x) || any(p[2:4] <= 1e-4) || any(p > c(min(x) - 1e-6, max(x) * 5, 10, 50))) return(1e12)
    val <- -sum(log(dpareto4(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_p4 <- optim(c(min(x) * 0.5, med, 0.5, 1.5), nll_p4, method = "Nelder-Mead", control = list(maxit = 5000))
  o_p4 <- tryCatch(optim(o_p4$par, nll_p4, method = "L-BFGS-B", lower = c(-100, 1e-4, 0.02, 0.05), upper = c(min(x) - 1e-6, max(x) * 5, 10, 50)), error = function(e) o_p4)
  rows[[7]] <- eval_sim("ParetoIV", 4, o_p4$par, -o_p4$value, ppareto4, function(nn, mu, s, g, al) qpareto4(runif(nn), mu, s, g, al))
  
  # 8. OddWeibull (k = 3)
  nll_ow <- function(p) {
    if (any(p <= c(0.05, 1e-4, 0.05)) || any(p > c(20, max(x) * 5, 20))) return(1e12)
    val <- -sum(log(doddweib(x, p[1], p[2], p[3])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_ow <- optim(c(2, med, 0.5), nll_ow, method = "Nelder-Mead", control = list(maxit = 5000))
  o_ow <- tryCatch(optim(o_ow$par, nll_ow, method = "L-BFGS-B", lower = c(0.05, 1e-4, 0.05), upper = c(20, max(x) * 5, 20)), error = function(e) o_ow)
  rows[[8]] <- eval_sim("OddWeibull", 3, o_ow$par, -o_ow$value, poddweib, roddweib)
  
 # 9. BetaWeibull (k = 4)
  
  nll_bw <- function(p) {
    if (any(p <= c(0.05, 1e-4, 0.05, 0.05)) || any(p > c(20, max(x) * 5, 50, 50))) return(1e12)
    val <- -sum(log(dbweib(x, p[1], p[2], p[3], p[4])))
    ifelse(is.finite(val), val, 1e12)
  }
  o_bw <- optim(c(2, med, 1, 1), nll_bw, method = "Nelder-Mead", control = list(maxit = 5000))
  o_bw <- tryCatch(optim(o_bw$par, nll_bw, method = "L-BFGS-B", lower = c(0.05, 1e-4, 0.05, 0.05), upper = c(20, max(x) * 5, 50, 50)), error = function(e) o_bw)
  rows[[9]] <- eval_sim("BetaWeibull", 4, o_bw$par, -o_bw$value, pbweib, rbweib)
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
datasets_bim4 <- list(
  list(x = data_bim1, code = "coffee_9182_2018_08", title = "(a) Coffee prices: Chain 9182, Aug 2018 (n = 51)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset coffee\_9182\_2018\_08 ($n = 51$).)", lbl = "tab:coffee_9182_2018", bins = 13),
  list(x = data_bim2, code = "coffee_2381_2019_03", title = "(b) Coffee prices: Chain 2381, Mar 2019 (n = 53)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset coffee\_2381\_2019\_03 ($n = 53$).)", lbl = "tab:coffee_2381_2019", bins = 13),
  list(x = data_bim3, code = "coffee_2681_2019_03", title = "(c) Coffee prices: Chain 2681, Mar 2019 (n = 54)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset coffee\_2681\_2019\_03 ($n = 54$).)", lbl = "tab:coffee_2681_2019", bins = 13),
  list(x = data_bim4, code = "coffee_9082_2019_03", title = "(d) Coffee prices: Chain 9082, Mar 2019 (n = 51)",
       cap = r"(Goodness-of-fit statistics and information criteria for dataset coffee\_9082\_2019\_03 ($n = 51$).)", lbl = "tab:coffee_9082_2019", bins = 13)
)

model_levels <- c("Log-SBPL", "Log-EBPL", "MixLognormal", "MixWeibull", "MixGamma", "GB2", "ParetoIV", "OddWeibull", "BetaWeibull")
pal_9 <- c("Log-SBPL" = "#D55E00", "Log-EBPL" = "#000000", "MixLognormal" = "#009E73", "MixWeibull" = "#E69F00",
           "MixGamma" = "#CC79A7", "GB2" = "#0072B2", "ParetoIV" = "#56B4E9",
           "OddWeibull" = "#332288", "BetaWeibull" = "#117733")
lty_9 <- c("Log-SBPL" = "solid", "Log-EBPL" = "dashed", "MixLognormal" = "dotdash", "MixWeibull" = "longdash",
           "MixGamma" = "dotted", "GB2" = "twodash", "ParetoIV" = "12345678",
           "OddWeibull" = "F1", "BetaWeibull" = "42")
tex_bim4 <- c()
plots_bim4 <- list()
for (idx in seq_along(datasets_bim4)) {
  ds <- getElement(datasets_bim4, idx)
  message(sprintf("\n[%d/4] Estimating all 9 models for bimodal dataset %s (n = %d)...", idx, ds$code, length(ds$x)))
  df_res <- fit_bimodal_9(ds$x, B_boot = 2000, seed = 42)
  print(df_res[, c("Model", "k", "Estimates", "AICc", "BIC", "HQIC", "KS", "p_KS", "AD", "p_AD")], row.names = FALSE)
  wiersze <- sapply(1:nrow(df_res), function(i) {
    paste0(df_res$Model[i], " & ", df_res$k[i], r"( & \footnotesize{)", df_res$Estimates[i], "} & ",
           fmt_bold(df_res$AICc, 3, "min")[i], " & ", fmt_bold(df_res$BIC, 3, "min")[i], " & ",
           fmt_bold(df_res$HQIC, 3, "min")[i], " & ", fmt_bold(df_res$KS, 4, "min")[i], " & ",
           fmt_bold(df_res$p_KS, 4, "max")[i], " & ", fmt_bold(df_res$AD, 4, "min")[i], " & ",
           fmt_bold(df_res$p_AD, 4, "max")[i], " & ", fmt_bold(df_res$CVM, 4, "min")[i], " & ",
           fmt_bold(df_res$p_CVM, 4, "max")[i], r"( \\)")
  })
  tex_bim4 <- c(
    tex_bim4,
    r"(\begin{table}[htbp])", r"(\centering)",
    paste0(r"(\caption{)", ds$cap, "}"), paste0(r"(\label{)", ds$lbl, "}"),
    r"(\resizebox{\textwidth}{!}{%)",
    r"(\begin{tabular}{lclrrrrrrrrr})", r"(\toprule)",
    r"(\textbf{Model} & $k$ & \textbf{MLE Estimates} & \textbf{AICc} & \textbf{BIC} & \textbf{HQIC} & \textbf{K-S} & $p_{\text{K-S}}$ & \textbf{AD} & $p_{\text{AD}}$ & \textbf{CVM} & $p_{\text{CVM}}$ \\)",
    r"(\midrule)", wiersze, r"(\bottomrule)", r"(\end{tabular}%)", "}", r"(\end{table})", ""
  )
  
  p_sb  <- getElement(df_res$par_raw, which(df_res$Model == "Log-SBPL"))
  p_eb  <- getElement(df_res$par_raw, which(df_res$Model == "Log-EBPL"))
  p_mln <- getElement(df_res$par_raw, which(df_res$Model == "MixLognormal"))
  p_mw  <- getElement(df_res$par_raw, which(df_res$Model == "MixWeibull"))
  p_mg  <- getElement(df_res$par_raw, which(df_res$Model == "MixGamma"))
  p_gb2 <- getElement(df_res$par_raw, which(df_res$Model == "GB2"))
  p_p4  <- getElement(df_res$par_raw, which(df_res$Model == "ParetoIV"))
  p_ow  <- getElement(df_res$par_raw, which(df_res$Model == "OddWeibull"))
  p_bw  <- getElement(df_res$par_raw, which(df_res$Model == "BetaWeibull"))
  xmin_plot <- max(1e-3, min(ds$x) * 0.88)
  xmax_plot <- max(ds$x) * 1.05
  grid <- sort(c(seq(xmin_plot, xmax_plot, length.out = 700), p_sb[1], p_eb[1]))
  df_curves <- rbind(
    data.frame(x = grid, y = dlogSBPL(grid, p_sb[1], p_sb[2], p_sb[3], p_sb[4], p_sb[5]), Model = "Log-SBPL"),
    data.frame(x = grid, y = dlogEBPL(grid, p_eb[1], p_eb[2], p_eb[3], p_eb[4]), Model = "Log-EBPL"),
    data.frame(x = grid, y = dmixlnorm(grid, p_mln[1], p_mln[2], p_mln[3], p_mln[4], p_mln[5]), Model = "MixLognormal"),
    data.frame(x = grid, y = dmixweib(grid, p_mw[1], p_mw[2], p_mw[3], p_mw[4], p_mw[5]), Model = "MixWeibull"),
    data.frame(x = grid, y = dmixgamma(grid, p_mg[1], p_mg[2], p_mg[3], p_mg[4], p_mg[5]), Model = "MixGamma"),
    data.frame(x = grid, y = dgb2(grid, p_gb2[1], p_gb2[2], p_gb2[3], p_gb2[4]), Model = "GB2"),
    data.frame(x = grid, y = dpareto4(grid, p_p4[1], p_p4[2], p_p4[3], p_p4[4]), Model = "ParetoIV"),
    data.frame(x = grid, y = doddweib(grid, p_ow[1], p_ow[2], p_ow[3]), Model = "OddWeibull"),
    data.frame(x = grid, y = dbweib(grid, p_bw[1], p_bw[2], p_bw[3], p_bw[4]), Model = "BetaWeibull")
  )
  df_curves <- df_curves[is.finite(df_curves$y), ]
  df_curves$Model <- factor(df_curves$Model, levels = model_levels)
  p_tmp <- ggplot(data.frame(x = ds$x), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)), bins = ds$bins, fill = "grey88", color = "grey55") +
    geom_line(data = df_curves, aes(x = x, y = y, color = Model, linetype = Model), linewidth = 1.0)
  hist_max <- max(ggplot_build(p_tmp)$data[[1]]$density, na.rm = TRUE)
  plots_bim4[[idx]] <- p_tmp +
    coord_cartesian(xlim = c(xmin_plot, xmax_plot), ylim = c(0, hist_max * 1.38)) +
    scale_color_manual(name = NULL, values = pal_9) +
    scale_linetype_manual(name = NULL, values = lty_9) +
    theme_bw(base_size = 10) +
    labs(title = ds$title, x = "Value", y = "Density") +
    theme(legend.position = "bottom", legend.key.width = unit(1.3, "cm")) +
    guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
}
writeLines(tex_bim4, file.path(out_dir, "Table_10_13.tex"))
p1 <- getElement(plots_bim4, 1); p2 <- getElement(plots_bim4, 2)
p3 <- getElement(plots_bim4, 3); p4 <- getElement(plots_bim4, 4)
fig_bim4 <- (p1 | p2) / (p3 | p4) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Figure_3.pdf"), plot = fig_bim4, width = 12.0, height = 8.8, dpi = 300)
print(fig_bim4)
message("Done! Generated Table_10_13.tex and Figure_3.pdf in ", out_dir)