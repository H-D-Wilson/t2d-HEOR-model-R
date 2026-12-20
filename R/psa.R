# psa.R
# Probabilistic sensitivity analysis: every uncertain input drawn from its distribution at once.
# Gamma for costs, beta for utilities/decrements, lognormal for hazard ratios,
# triangular for the (assumed) dialysis/transplant share. Drug price and
# transition probabilities are held fixed (stated limitations).
# Set HR_SET before sourcing (default "declare").

source("R/Markov_matrix.R"); source("R/inputs.R"); source("R/model.R")
dir.create("results", showWarnings = FALSE)
cat("\n=== psa.R | hazard-ratio set:", HR_SET, "===\n")

set.seed(42)          # same seed for every set, so only the hazard ratios differ between runs
N <- 1000

## ---- Samplers (mean and 95% interval) ----
sd_ci <- function(lo, hi) (hi - lo) / 3.92
rgamma_ms <- function(n, m, s) rgamma(n, shape = (m / s)^2, rate = m / s^2)
rbeta_ms <- function(n, m, s) {
  k <- m * (1 - m) / s^2 - 1
  if (k <= 0) stop("beta sampler: standard deviation too large for mean ", round(m, 4))
  rbeta(n, m * k, (1 - m) * k)
}
rlnorm_hr <- function(n, hr, lo, hi) rlnorm(n, log(hr), (log(hi) - log(lo)) / 3.92)
rtri <- function(n, a, m, b) {
  u <- runif(n); Fm <- (m - a) / (b - a)
  ifelse(u < Fm, a + sqrt(u * (b - a) * (m - a)), b - sqrt((1 - u) * (b - a) * (b - m)))
}

## ---- Draws (hazard ratios first so random numbers stay aligned across sets) ----
D <- data.frame(
  hr_mvc    = rlnorm_hr(N, hr_mvc, hr_bounds$mvc[1], hr_bounds$mvc[2]),
  hr_dkd    = rlnorm_hr(N, hr_dkd, hr_bounds$dkd[1], hr_bounds$dkd[2]),
  B         = rbeta_ms(N, base_params$B,       sd_ci(bnd$B[1],         bnd$B[2])),
  dec_mvc   = rbeta_ms(N, base_params$dec_mvc, sd_ci(bnd$dec_mvc[1],   bnd$dec_mvc[2])),
  entry_mvc = rgamma_ms(N, base_params$entry_mvc, sd_ci(bnd$entry_mvc[1], bnd$entry_mvc[2])),
  maint_mvc = rgamma_ms(N, base_params$maint_mvc, sd_ci(bnd$maint_mvc[1], bnd$maint_mvc[2])),
  cost_base = rgamma_ms(N, base_params$cost_base, sd_ci(bnd$cost_base[1], bnd$cost_base[2])),
  k         = rtri(N, bnd$k[1], base_params$k, bnd$k[2])
)
dkd_dec  <- sapply(1:4, function(j) rbeta_ms(N, dk$decrement[j],   sd_ci(dk$dec_low[j],  dk$dec_high[j])))
dkd_cost <- sapply(1:4, function(j) rgamma_ms(N, dk$annual_cost[j], sd_ci(dk$cost_low[j], dk$cost_high[j])))

## ---- Run the model once per draw ----
one_draw <- function(i) {
  p <- base_params
  p$hr_mvc <- D$hr_mvc[i];       p$hr_dkd <- D$hr_dkd[i]
  p$B <- D$B[i];                 p$dec_mvc <- D$dec_mvc[i]
  p$entry_mvc <- D$entry_mvc[i]; p$maint_mvc <- D$maint_mvc[i]
  p$cost_base <- D$cost_base[i]; p$k <- D$k[i]
  p$dkd_dec <- dkd_dec[i, ];     p$dkd_cost <- dkd_cost[i, ]
  evaluate(p)
}
psa <- as.data.frame(t(vapply(seq_len(N), one_draw, numeric(2))))
names(psa) <- c("d_cost", "d_qaly")

## ---- Results ----
nmb <- function(w) psa$d_qaly * w - psa$d_cost
summ <- c(mean_d_cost       = mean(psa$d_cost),
          mean_d_qaly       = mean(psa$d_qaly),
          ICER_of_means     = mean(psa$d_cost) / mean(psa$d_qaly),
          prob_CE_35k       = mean(nmb(PRIMARY) > 0),
          prob_CE_25k       = mean(nmb(SECONDARY) > 0),
          prob_cost_saving  = mean(psa$d_cost < 0),
          prob_QALY_loss    = mean(psa$d_qaly < 0))
cat("\nPSA summary (per patient, N =", N, "draws):\n"); print(round(summ, 4))
cat("\n95% interval of the draws:\n")
print(round(rbind(d_cost = quantile(psa$d_cost, c(.025, .5, .975)),
                  d_qaly = quantile(psa$d_qaly, c(.025, .5, .975))), 4))
cat("\nConvergence check (probability cost-effective at 35k, first vs second half):",
    round(mean(nmb(PRIMARY)[1:(N / 2)] > 0), 3), "vs", round(mean(nmb(PRIMARY)[(N / 2 + 1):N] > 0), 3), "\n")

write.csv(psa, file.path("results", paste0("psa_draws_", HR_SET, ".csv")), row.names = FALSE)
write.csv(round(as.data.frame(t(summ)), 5), file.path("results", paste0("psa_summary_", HR_SET, ".csv")), row.names = FALSE)

## ---- Cost-effectiveness plane ----
png(file.path("results", paste0("ce_plane_", HR_SET, ".png")), width = 900, height = 700, res = 120)
plot(psa$d_qaly, psa$d_cost, pch = 16, col = adjustcolor("grey30", 0.35),
     xlab = "Incremental QALYs per patient", ylab = "Incremental cost per patient (GBP)",
     main = paste0("Cost-effectiveness plane (", HR_SET, " hazard ratios)"))
abline(h = 0, v = 0)
abline(0, PRIMARY, col = "red", lty = 2); abline(0, SECONDARY, col = "blue", lty = 2)
points(mean(psa$d_qaly), mean(psa$d_cost), pch = 18, cex = 2, col = "orange")
legend("topleft", c("35,000/QALY", "25,000/QALY", "mean"), lty = c(2, 2, NA), pch = c(NA, NA, 18),
       col = c("red", "blue", "orange"), bty = "n")
dev.off()

## ---- Acceptability curve ----
wtp  <- seq(0, 60000, 1000)
ceac <- sapply(wtp, function(w) mean(nmb(w) > 0))
png(file.path("results", paste0("ceac_", HR_SET, ".png")), width = 900, height = 700, res = 120)
plot(wtp, ceac, type = "l", lwd = 2, ylim = c(0, 1),
     xlab = "Willingness to pay per QALY (GBP)", ylab = "Probability add-on is cost-effective",
     main = paste0("Cost-effectiveness acceptability curve (", HR_SET, ")"))
abline(v = c(SECONDARY, PRIMARY), lty = 2, col = c("blue", "red"))
dev.off()
cat("PSA figures saved in results/ (ce_plane_", HR_SET, ".png, ceac_", HR_SET, ".png)\n", sep = "")
