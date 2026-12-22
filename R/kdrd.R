# Kernel Density-based Replicability of Discovery (KDRD)
# Jiao et al. (2026), https://doi.org/10.64898/2026.11.03.763861
# All functions use the full family of signed Z statistics from one study.

.check_z <- function(z) {
  if (!is.numeric(z) || !is.null(dim(z)) || !length(z) || any(!is.finite(z))) {
    stop("z must be a nonempty numeric vector of finite Z statistics.")
  }
}

.scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

# Estimate the theoretical null weight once per family of tests.
estimate_pi0 <- function(z) {
  .check_z(z)
  if (!requireNamespace("limma", quietly = TRUE)) {
    stop("Install limma with BiocManager::install('limma') or supply pi0.")
  }
  p <- 2 * stats::pnorm(-abs(z))
  limma::convest(p, niter = 100, plot = FALSE, report = FALSE, file = "",
                 tol = 1e-6)
}

# r and s are square roots of target-to-reference sample size ratios.
# c is the positive Z cutoff, shared by the two independent studies.
ROD.all.rs.pi0 <- function(c, z, r, s, pi0) {
  .check_z(z)
  if (!.scalar(c) || c <= 0) stop("c must be a positive finite cutoff.")
  if (!.scalar(r) || r <= 0 || !.scalar(s) || s <= 0) {
    stop("r and s must be positive finite scale factors.")
  }
  if (!.scalar(pi0) || pi0 < 0 || pi0 > 1) stop("pi0 must be in [0, 1].")

  # P(Z < -c) and P(Z > c) for each empirical kernel and study.
  # Evaluate both tails directly to avoid subtracting a CDF close to 1.
  neg1 <- stats::pnorm(-c - r * z)
  pos1 <- stats::pnorm(r * z - c)
  neg2 <- stats::pnorm(-c - s * z)
  pos2 <- stats::pnorm(s * z - c)
  p0 <- stats::pnorm(-c)  # one tail under the theoretical null
  if (pi0 == 1) return(p0)

  # Average across kernel locations. Scale the products by a common factor
  # so very small but representable tail probabilities need not be squared.
  scale <- max(neg1, pos1, neg2, pos2, p0)
  if (scale == 0) stop("All tail probabilities underflowed. Check the cutoff.")
  overlap <- (1 - pi0) * mean((neg1 / scale) * neg2 + (pos1 / scale) * pos2) +
    pi0 * 2 * (p0 / scale) * p0
  total <- (1 - pi0) * mean((neg1 + pos1 + neg2 + pos2) / scale) +
    pi0 * 4 * (p0 / scale)
  2 * overlap / total
}

# Both studies have the same sample size as the reference study.
ROD.all.pi0 <- function(c, z, pi0) {
  ROD.all.rs.pi0(c, z, r = 1, s = 1, pi0 = pi0)
}

# alpha is a two-sided per-test threshold. By default, both studies use
# the reference sample size and a Bonferroni family-wise level of 0.05.
kdrd <- function(z, n_ref, n1 = n_ref, n2 = n1,
                 alpha = 0.05 / length(z), pi0 = NULL) {
  .check_z(z)
  for (n in list(n_ref, n1, n2)) {
    if (!.scalar(n) || n < 1 || n != floor(n)) {
      stop("n_ref, n1 and n2 must each be a positive integer.")
    }
  }
  if (!.scalar(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a two-sided probability strictly between 0 and 1.")
  }
  if (is.null(pi0)) pi0 <- estimate_pi0(z)
  cutoff <- stats::qnorm(log(alpha) - log(2), lower.tail = FALSE, log.p = TRUE)
  ROD.all.rs.pi0(cutoff, z, sqrt(n1 / n_ref), sqrt(n2 / n_ref), pi0)
}
