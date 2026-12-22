# Run from the repository root with source("R/KDRD_SZ.R").
source("R/kdrd.R", local = TRUE)
Zscores <- read.csv("data/z_scores.csv")$z

SZ <- 100L
Target_SZ <- 200L
P_th <- 0.05 / length(Zscores)
pi0 <- estimate_pi0(Zscores)

# The same Z scores, null proportion and cutoff are used for all designs.
KDRD <- kdrd(Zscores, SZ, n1 = SZ, n2 = SZ, alpha = P_th, pi0 = pi0)
KDRD_mixed <- kdrd(Zscores, SZ, n1 = SZ, n2 = Target_SZ, alpha = P_th, pi0 = pi0)
KDRD_SZ <- kdrd(Zscores, SZ, n1 = Target_SZ, n2 = Target_SZ, alpha = P_th, pi0 = pi0)

results <- data.frame(
  n1 = c(SZ, SZ, Target_SZ),
  n2 = c(SZ, Target_SZ, Target_SZ),
  KDRD = c(KDRD, KDRD_mixed, KDRD_SZ)
)
cat(sprintf("Tests = %d    Two-sided alpha = %.5g    Estimated pi0 = %.6f\n",
            length(Zscores), P_th, pi0))
print(results, row.names = FALSE, digits = 6)
