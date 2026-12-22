# Run from the repository root. These tests require only R and limma.
source("R/kdrd.R")
z <- read.csv("data/z_scores.csv")$z
stopifnot(length(z) == 1000L)
a <- 0.05 / length(z)
cut <- qnorm(a / 2, lower.tail = FALSE)
p <- estimate_pi0(z)
equal <- function(x, y, tol = 1e-12) {
  stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
}

# Reference values from the original loop implementation, seed 123456.
equal(p, 0.6070809216257649, 1e-7)
equal(kdrd(z, 100), 0.2900637643273736, 1e-7)
equal(kdrd(z, 100, 100, 200, pi0 = p), 0.3126818831239213, 1e-7)
equal(kdrd(z, 100, 200, 200, pi0 = p), 0.5456748144854761, 1e-7)

# Algebraic identities for equal sizes, exchange of studies and sign reversal.
equal(ROD.all.pi0(cut, z, p), ROD.all.rs.pi0(cut, z, 1, 1, p))
equal(ROD.all.pi0(cut, z, p), kdrd(z, 100, pi0 = p))
equal(kdrd(z, 100, 100, 200, pi0 = p), kdrd(z, 100, 200, 100, pi0 = p))
equal(kdrd(-z, 100, 200, pi0 = p), kdrd(z, 100, 200, pi0 = p))
equal(kdrd(z, 100, 125, 180, pi0 = 1), a / 2)
equal(kdrd(rep(0, 5), 100, 125, 180, alpha = 0.05, pi0 = 0), 0.025)
equal(kdrd(c(-50, 50), 100, pi0 = 0), 1)
stopifnot(abs(kdrd(0, 100, alpha = 1e-200, pi0 = 0) / 5e-201 - 1) < 1e-10)

# Evaluate a small mixture independently, including its theoretical null.
u <- c(-3, -0.5, 1, 2.7)
mu <- c(0, u)
w <- c(0.4, rep(0.6 / length(u), length(u)))
low <- function(r) pnorm(-2, mean = r * mu)
high <- function(r) pnorm(2, mean = r * mu, lower.tail = FALSE)
M <- sum(w * (low(1) * low(1.5) + high(1) * high(1.5)))
D <- sum(w * (low(1) + high(1) + low(1.5) + high(1.5)))
equal(ROD.all.rs.pi0(2, u, 1, 1.5, 0.4), 2 * M / D)

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(
  fails(kdrd(numeric(), 100, pi0 = p)),
  fails(kdrd(c(0, NA_real_), 100, pi0 = p)),
  fails(kdrd(c(0, Inf), 100, pi0 = p)),
  fails(kdrd(z, 0, pi0 = p)),
  fails(kdrd(z, 100, n2 = -1, pi0 = p)),
  fails(kdrd(z, 100, alpha = 0, pi0 = p)),
  fails(kdrd(z, 100, pi0 = 1.1))
)
message("All KDRD tests passed.")
