# LogSBPL

An R package implementing the five-parameter **Log-Skew Bimodal Power Laplace (\(\mathrm{Log\text{-}SBPL}\))** distribution on \((0, \infty)\):
- Exact PDF (`dlogSBPL`), CDF (`plogSBPL`), quantile function (`qlogSBPL`), and random variate generation (`rlogSBPL`).
- Interior mode and anti-mode solver (`mlogSBPL`), ordinary moments (`elogSBPL`), summary characteristics (`slogSBPL`), and ratio distributions (`dratio_logSBPL`, `pratio_logSBPL`, `sratio_logSBPL`).
- Profile multi-start maximum likelihood estimation with parametric bootstrap goodness-of-fit testing (`mle_logSBPL`, `calc_gof_SBPL`).
- Full replication scripts (`inst/scripts/`) and pre-generated figures and LaTeX tables (`inst/output/`).

## Package Structure

```text
LogSBPL/
├── DESCRIPTION, NAMESPACE, LICENSE, LICENSE.md, README.md
├── R/
│   └── logSBPL_core.R
├── man/
│   └── dlogSBPL.Rd, plogSBPL.Rd, qlogSBPL.Rd, rlogSBPL.Rd,
│       mlogSBPL.Rd, elogSBPL.Rd, slogSBPL.Rd, dratio_logSBPL.Rd,
│       pratio_logSBPL.Rd, sratio_logSBPL.Rd, calc_gof_SBPL.Rd, mle_logSBPL.Rd
└── inst/
    ├── scripts/
    │   └── 01_section2_SBPL.R, Table_5.R,
    │       Tables_6_9_Figure_2.R, Tables_10_13_Figure_3.R, Table_14.R
    └── output/
        └── Figure_1.pdf, Figure_2.pdf, Figure_3.pdf,
            Table_1.tex, Table_2.tex, Table_3.tex, Table_4.tex,
            Table_5.tex, Table_6_9.tex, Table_10_13.tex, Table_14.tex
```

## Installation

```r
# install.packages("devtools")
devtools::install_github("PiotrSule/LogSBPL")
```

## Quick Example

```r
library(LogSBPL)

set.seed(42)
x <- rlogSBPL(200, m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
fit <- mle_logSBPL(x, B_boot = 500)
print(fit\$par)
```
