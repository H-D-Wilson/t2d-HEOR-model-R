# sensitivity.R
# One-way sensitivity analysis on net monetary benefit (NMB) and a tornado chart (base R).
# Set HR_SET before sourcing (default "declare").

source("R/Markov_matrix.R"); source("R/inputs.R"); source("R/model.R")
dir.create("results", showWarnings = FALSE)
cat("\n=== sensitivity.R | hazard-ratio set:", HR_SET, "===\n")

nmb_at <- function(p, wtp) { d <- evaluate(p); unname(d["d_qaly"] * wtp - d["d_cost"]) }
base_nmb <- c(NMB_25k = nmb_at(base_params, SECONDARY), NMB_35k = nmb_at(base_params, PRIMARY))
cat("Base-case NMB per patient (GBP):\n"); print(round(base_nmb, 1))

# Each entry: the input varied, with its low and high setting
ranges <- list(
  "Hazard ratio, MVC"    = list(lo = modify(base_params, hr_mvc = hr_bounds$mvc[1]),
                                hi = modify(base_params, hr_mvc = hr_bounds$mvc[2])),
  "Hazard ratio, DKD"    = list(lo = modify(base_params, hr_dkd = hr_bounds$dkd[1]),
                                hi = modify(base_params, hr_dkd = hr_bounds$dkd[2])),
  "Baseline utility"     = list(lo = modify(base_params, B = bnd$B[1]),
                                hi = modify(base_params, B = bnd$B[2])),
  "MVC decrement"        = list(lo = modify(base_params, dec_mvc = bnd$dec_mvc[1]),
                                hi = modify(base_params, dec_mvc = bnd$dec_mvc[2])),
  "DKD decrements"       = list(lo = modify(base_params, dkd_dec = dk$dec_low),
                                hi = modify(base_params, dkd_dec = dk$dec_high)),
  "DKD annual costs"     = list(lo = modify(base_params, dkd_cost = dk$cost_low),
                                hi = modify(base_params, dkd_cost = dk$cost_high)),
  "MVC entry cost"       = list(lo = modify(base_params, entry_mvc = bnd$entry_mvc[1]),
                                hi = modify(base_params, entry_mvc = bnd$entry_mvc[2])),
  "MVC annual cost"      = list(lo = modify(base_params, maint_mvc = bnd$maint_mvc[1]),
                                hi = modify(base_params, maint_mvc = bnd$maint_mvc[2])),
  "Baseline care cost"   = list(lo = modify(base_params, cost_base = bnd$cost_base[1]),
                                hi = modify(base_params, cost_base = bnd$cost_base[2])),
  "Discount rate (0% / 6%)" = list(lo = modify(base_params, disc = 0),
                                   hi = modify(base_params, disc = 0.06)),
  "Dialysis/transplant share" = list(lo = modify(base_params, k = bnd$k[1]),
                                     hi = modify(base_params, k = bnd$k[2]))
)

oneway <- do.call(rbind, lapply(names(ranges), function(n) {
  r <- ranges[[n]]
  data.frame(parameter = n,
             nmb35_low = nmb_at(r$lo, PRIMARY),   nmb35_high = nmb_at(r$hi, PRIMARY),
             nmb25_low = nmb_at(r$lo, SECONDARY), nmb25_high = nmb_at(r$hi, SECONDARY))
}))
oneway$swing35 <- abs(oneway$nmb35_high - oneway$nmb35_low)
oneway <- oneway[order(-oneway$swing35), ]
rownames(oneway) <- NULL
cat("\nOne-way sensitivity (NMB per patient, GBP; 'low'/'high' = low/high value of the input):\n")
round_num <- function(d, digits) { num <- vapply(d, is.numeric, logical(1)); d[num] <- round(d[num], digits); d }
print(round_num(oneway, 1), row.names = FALSE)
cat("\nInputs where NMB falls below zero at 35k:",
    paste(oneway$parameter[pmin(oneway$nmb35_low, oneway$nmb35_high) < 0], collapse = "; "), "\n")
cat("Inputs where NMB falls below zero at 25k:",
    paste(oneway$parameter[pmin(oneway$nmb25_low, oneway$nmb25_high) < 0], collapse = "; "), "\n")
write.csv(round_num(oneway, 2), file.path("results", paste0("oneway_", HR_SET, ".csv")), row.names = FALSE)

# Tornado chart at the primary threshold; inputs that cancel between arms (swing < 1) are left out
o <- oneway[oneway$swing35 >= 1, ]
o <- o[order(o$swing35), ]
png(file.path("results", paste0("tornado_", HR_SET, ".png")), width = 1000, height = 650, res = 120)
par(mar = c(5, 14, 3, 1))
plot(NA, xlim = range(c(o$nmb35_low, o$nmb35_high, 0)), ylim = c(0.5, nrow(o) + 0.5),
     yaxt = "n", ylab = "",
     xlab = paste0("Net monetary benefit per patient (GBP, at ", format(PRIMARY, big.mark = ","), "/QALY)"),
     main = paste0("One-way sensitivity analysis (", HR_SET, " hazard ratios)"))
segments(o$nmb35_low, seq_len(nrow(o)), o$nmb35_high, seq_len(nrow(o)), lwd = 8, col = "grey55")
axis(2, at = seq_len(nrow(o)), labels = o$parameter, las = 1, cex.axis = 0.8)
abline(v = base_nmb["NMB_35k"], lty = 2); abline(v = 0, col = "red")
dev.off()
cat("Tornado chart saved to results/tornado_", HR_SET, ".png\n", sep = "")
