# KDRD — estimating discovery replicability from a single study

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25518310.svg)](https://doi.org/10.5281/zenodo.25518310)

How much overlap should we expect between the discoveries of two independent studies? **Kernel Density-based Replicability of Discovery (KDRD)** estimates that overlap from the signed Z statistics of one reference study. A shared discovery must reach the two-sided significance threshold in both studies with the same sign.

This R example accompanies [Jiao et al. (2026)](https://doi.org/10.64898/2026.11.03.763861). It uses simulated summary statistics only. It contains no UK Biobank data and does not reproduce the full cohort analyses.

## Quick start

Open R in the repository root. Install [limma](https://bioconductor.org/packages/limma/) once if needed.

```r
if (!requireNamespace("limma", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  BiocManager::install("limma", update = FALSE, ask = FALSE)
}
```

Run the example.

```r
source("R/KDRD_SZ.R")
```

The reference sample size is 100 participants. The input contains **1,000 tests**. The Bonferroni threshold is 0.05 / 1,000 = 0.00005 per test, the absolute Z cutoff is 4.055627, and the estimated null proportion is 0.607081.

| Design | Study 1 | Study 2 | Estimated KDRD |
|:--|--:|--:|--:|
| Both at the reference size | 100 | 100 | 0.290064 |
| Enlarge study 2 only | 100 | 200 | 0.312682 |
| Enlarge both studies | 200 | 200 | 0.545675 |

![KDRD rises from 0.290 to 0.546 when both studies double in size. With study 1 fixed at 100, the curve peaks near 150 and then falls.](figures/sample_sizes.png)

In this example, making only study 2 larger eventually lowers KDRD. Study 2 gains discoveries faster than the two studies gain shared discoveries. This can happen because the denominator counts discoveries in **both** studies.

## Use your own statistics

Supply the full set of signed Z statistics for one family of tests, including nonsignificant results. For example, use one row per protein for a single phenotype. For Wald statistics, compute `z = beta / se` with positive standard errors. Resolve missing or nonfinite values before fitting.

```r
source("R/kdrd.R")
z <- read.csv("data/z_scores.csv")$z  # replace with your signed Z statistics
n_ref <- 100                          # replace with the reference sample size
p0 <- estimate_pi0(z)                 # reuse for all designs
alpha <- 0.05 / length(z)             # two-sided per-test threshold

kdrd(z, n_ref, alpha = alpha, pi0 = p0)
kdrd(z, n_ref, n1 = n_ref, n2 = 2 * n_ref, alpha = alpha, pi0 = p0)
kdrd(z, n_ref, n1 = 2 * n_ref, n2 = 2 * n_ref, alpha = alpha, pi0 = p0)
```

`kdrd()` returns one number from 0 to 1. By default, `n1 = n_ref`, `n2 = n1`, and `alpha = 0.05 / length(z)`. Omitting `pi0` calls `limma::convest()` on the two-sided P values. Supplying a null proportion in [0, 1] requires only base R.

## What the estimate measures

Let $M$ denote the expected number of same-sign discoveries shared by the two studies, and let $D_1$ and $D_2$ denote their expected discovery counts. The probabilistic Dice coefficient is

$$
\mathrm{KDRD} = \frac{2M}{D_1+D_2}.
$$

The calculation mixes a theoretical standard normal null with Gaussian kernels centered on the observed Z statistics. Each kernel has unit variance. For study $j$, its center is multiplied by $\sqrt{n_j/n_{\mathrm{ref}}}$. This projection assumes comparable study designs, stable effects, standard errors proportional to $1/\sqrt{n}$ and independent sampling errors conditional on the effect. The result describes the discovery sets as a whole. It does not give a replication probability for an individual association.

## Reproduce the example

[The CSV](data/z_scores.csv) contains 600 draws from N(0, 1), 200 from N(−2, 1) and 200 from N(2, 1), with seed 123456. The example estimates the null proportion without using the component labels. The following commands regenerate the CSV and plot and run the checks from the repository root.

```sh
Rscript --vanilla R/simulate.R
Rscript --vanilla R/KDRD_SZ.R
Rscript --vanilla R/plot_example.R
Rscript --vanilla tests/test_kdrd.R
```

The reference output was checked with R 4.5.0 and limma 3.62.2 and 4.0.1. [The implementation](R/kdrd.R) also provides `ROD.all.pi0(c, z, pi0)` and `ROD.all.rs.pi0(c, z, r, s, pi0)` for users working directly with the Z cutoff and square-root sample size ratios.

## Citation

**Method**

Zeyu Jiao, Yixin Zhang, Jujiao Kang, Liang Ma, Yawen Yang, Wei Zhao, Jianfeng Feng and Yinglei Lai (2026). [KDRD: assessing discovery replicability based on summary association statistics from a single study](https://doi.org/10.64898/2026.11.03.763861). *bioRxiv*, version 1.

**Software**

Jiao Z, Zhang Y, Kang J, Ma L, Yang Y, Zhao W, Feng J, Lai Y. *KDRD: R examples for estimating discovery replicability from a single study* (Version 1.0.0) [Computer software]. Zenodo. [10.5281/zenodo.25518310](https://doi.org/10.5281/zenodo.25518310). See [CITATION.cff](CITATION.cff).

## License

[MIT](LICENSE).
