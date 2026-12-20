# run_all.R
# Runs the full pipeline once for each hazard-ratio set, then overlays the
# acceptability curves. Run from the project root:  source("R/run_all.R")

for (HR_SET in c("declare", "pooled")) {
  cat("\n\n############ Hazard-ratio set:", "declare", "############\n")
  source("R/analysis.R")
  source("R/sensitivity.R")
  source("R/psa.R")
}

# Overlay the two acceptability curves
f_a <- "results/psa_draws_declare.csv"; f_b <- "results/psa_draws_pooled.csv"
if (file.exists(f_a) && file.exists(f_b)) {
  a <- read.csv(f_a); b <- read.csv(f_b)
  wtp  <- seq(0, 60000, 1000)
  ceac <- function(d) sapply(wtp, function(w) mean(d$d_qaly * w - d$d_cost > 0))
  png("results/ceac_comparison.png", width = 900, height = 700, res = 120)
  plot(wtp, ceac(a), type = "l", lwd = 2, lty = 2, col = "darkgreen", ylim = c(0, 1),
       xlab = "Willingness to pay per QALY (GBP)", ylab = "Probability add-on is cost-effective",
       main = "Cost-effectiveness acceptability curves")
  lines(wtp, ceac(b), lwd = 2)
  abline(v = c(25000, 35000), lty = 3, col = c("blue", "red"))
  legend("bottomright", c("Dapagliflozin (DECLARE-TIMI 58)", "Pooled SGLT2 class (McGuire 2020)"),
         lty = c(2, 1), col = c("darkgreen", "black"), lwd = 2, bty = "n")
  dev.off()
  cat("\nOverlay saved to results/ceac_comparison.png\n")
}
