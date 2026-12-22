# Run from the repository root with Rscript R/plot_example.R.
source("R/kdrd.R")

z <- read.csv("data/z_scores.csv")$z
pi0 <- estimate_pi0(z)
n <- 100:300
both <- vapply(n, function(m) kdrd(z, n_ref = 100, n1 = m, n2 = m, pi0 = pi0),
               numeric(1))
fixed <- vapply(n, function(m) kdrd(z, n_ref = 100, n1 = 100, n2 = m, pi0 = pi0),
                numeric(1))

# Direct labels distinguish the designs even when the plot is printed in grey.
ink <- "#18324B"
teal <- "#00796F"
orange <- "#B44712"
ticks <- "#445B70"

dir.create("figures", showWarnings = FALSE)
png("figures/sample_sizes.png", width = 1600, height = 820, res = 192,
    pointsize = 11, bg = "white")
par(mai = c(0.69, 0.76, 0.41, 1.87), family = "sans", las = 1,
    xaxs = "i", yaxs = "i", xpd = NA)
plot.new()
plot.window(xlim = range(n), ylim = c(0.20, 0.70))
y <- (2:7) / 10
segments(100, y, 300, y, col = "#E1E8EE", lwd = 1)
segments(200, 0.20, 200, 0.70, col = "#A5B5C0", lty = "dashed")
axis(1, at = seq(100, 300, 50), tck = 0, mgp = c(0, 0.48, 0),
     col = "#ABBBC9", col.axis = ticks)
axis(2, at = y, labels = sprintf("%.1f", y), lwd = 0,
     mgp = c(0, 0.62, 0), col.axis = ticks)
mtext("KDRD", side = 3, line = 0.56, adj = 0, col = ink, font = 2)
mtext("Sample size of study 2", side = 1, line = 2.0, col = ink, font = 2)

lines(n, both, col = teal, lwd = 3.0)
lines(n, fixed, col = orange, lwd = 3.0, lty = "42")
highlights <- match(c(100, 200, 300), n)
for (i in highlights) {
    points(n[i], both[i], pch = 21, bg = if (i == 1) ink else teal,
           col = "white", cex = 1.5, lwd = 1.5)
    if (i != 1) {
        points(n[i], fixed[i], pch = 21, bg = orange, col = "white",
               cex = 1.5, lwd = 1.5)
    }
}
# Keep the grid and vertical guide clear of the estimates.
label <- function(x, value, offset, color) {
    y <- value + offset
    rect(x - 8, y - 0.016, x + 8, y + 0.016, col = "white", border = NA)
    text(x, y, sprintf("%.3f", value), col = color, font = 2)
}
label(100, both[1], -0.041, ink)
mid <- match(200, n)
label(200, both[mid], 0.047, teal)
label(200, fixed[mid], -0.044, orange)

last <- length(n)
text(307, both[last] + 0.018, "Both studies grow", adj = 0, col = teal, font = 2)
text(307, both[last] - 0.020, expression(n[1] == n[2]), adj = 0, col = ink)
text(307, fixed[last] + 0.018, "Study 1 fixed", adj = 0, col = orange, font = 2)
text(307, fixed[last] - 0.020, expression(n[1] == 100), adj = 0, col = ink)
invisible(dev.off())
