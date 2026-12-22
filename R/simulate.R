# Optional: regenerate the synthetic input file from the repository root.
# The rows represent tests, not participants. No study data are required.
simulate_z <- function() {
  set.seed(123456, kind = "Mersenne-Twister", normal.kind = "Inversion")
  c(rnorm(600, mean = 0, sd = 1),
    rnorm(200, mean = -2, sd = 1),
    rnorm(200, mean = 2, sd = 1))
}

z <- simulate_z()
writeLines(c("test_id,z", sprintf("T%04d,%.17g", seq_along(z), z)),
           "data/z_scores.csv")
