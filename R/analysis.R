# analysis.R
# Sanity checks, base-case results, dialysis-share scenarios, year-9 occupancy
# and drug-price scenarios. Set HR_SET before sourcing (default "declare").

source("R/Markov_matrix.R"); source("R/inputs.R"); source("R/model.R")
dir.create("results", showWarnings = FALSE)
cat("\n=== analysis.R | hazard-ratio set:", HR_SET, "| HR MVC", hr_mvc, "| HR DKD", hr_dkd, "===\n")

## ---- 1. Sanity checks (all must pass) ----
zero <- list(cost_base = 0, entry_MVC = 0, entry_DKD = 0,
             maint_MVC = 0, maint_DKD = 0, utilities = rep(0, 5))

p1 <- zero; p1$utilities <- c(1, 1, 1, 1, 0)                 # QALYs must equal life years
r1 <- run_model(P, p1, disc_rate = 0)
stopifnot("check 1: QALYs != life years" = abs(r1$qalys - r1$life_years_undisc) < 1e-9)

p2 <- zero; p2$cost_base <- 1                                # GBP 1 per life-year
r2 <- run_model(P, p2, disc_rate = 0)
stopifnot("check 2: baseline cost != life years" = abs(r2$cost - r2$life_years_undisc) < 1e-9)

p3 <- zero; p3$entry_MVC <- 1                                # GBP 1 per MVC entry vs hand count
r3 <- run_model(P, p3, disc_rate = 0)
by_hand <- sum(r3$trace[1:n_cycles, 1] * P[1, 2] + r3$trace[1:n_cycles, 3] * P[3, 4])
stopifnot("check 3: entry-cost logic != hand count" = abs(r3$cost - by_hand) < 1e-9)

a0 <- build_arms(base_params)                                # arms identical when nothing differs
same <- all.equal(run_model(apply_hr(P, 1, 1), a0$std)$cost, run_model(P, a0$std)$cost)
stopifnot("check 4: arms differ when hazard ratios are 1" = isTRUE(same))
cat("Sanity checks 1-4 passed (life-years", round(r1$life_years_undisc, 6), "| MVC entries per patient", round(by_hand, 5), ")\n")

## ---- 2. Inputs actually used (read once for anything odd) ----
cat("\nInputs used (inflated to target year):\n")
print(round(c(cost_base = base_params$cost_base, entry_MVC = base_params$entry_mvc,
              maint_MVC = base_params$maint_mvc,
              maint_DKD_base = sum(c(rep((1 - k_base) / 3, 3), k_base) * base_params$dkd_cost) * f2019,
              drug_per_year = base_params$drug, baseline_utility = base_params$B,
              MVC_decrement = base_params$dec_mvc), 3))
print(round(build_arms(base_params)$std$utilities, 3))

## ---- 3. Results by dialysis/transplant share ----
res <- sapply(scn$krt_share, function(k) evaluate(modify(base_params, k = k)))
colnames(res) <- scn$scenario
tab <- rbind(res,
             ICER    = res["d_cost", ] / res["d_qaly", ],
             NMB_25k = res["d_qaly", ] * SECONDARY - res["d_cost", ],
             NMB_35k = res["d_qaly", ] * PRIMARY   - res["d_cost", ])
cat("\nResults per patient, by share of DKD state on dialysis/transplant (rows: cost, QALYs, ICER, NMB):\n")
print(round(tab, 4))
write.csv(round(tab, 4), file.path("results", paste0("scenarios_", HR_SET, ".csv")))

## ---- 4. Year-9 occupancy (%), base case ----
a <- build_arms(base_params)
occ <- rbind(standard     = run_model(P, a$std)$trace[n_cycles + 1, ],
             intervention = run_model(apply_hr(P, hr_mvc, hr_dkd), a$int)$trace[n_cycles + 1, ]) * 100
cat("\nState occupancy at year 9 (%):\n"); print(round(occ, 2))

## ---- 5. Drug-price scenarios (annual price, uninflated) ----
prices <- c(tariff_2.32_per_pack = 30.24, trust_13.92_per_pack = 181.46, brand_36.59_per_pack = 476.98)
pr <- sapply(prices, function(x) evaluate(modify(base_params, drug = x * drug_factor)))
pr <- rbind(pr, ICER = pr["d_cost", ] / pr["d_qaly", ])
cat("\nDrug-price scenarios (base case):\n"); print(round(pr, 3))

# Break-even annual price: cost is linear in price, so solve NMB = 0 exactly
c0    <- evaluate(modify(base_params, drug = 0))["d_cost"]
slope <- (evaluate(modify(base_params, drug = 100 * drug_factor))["d_cost"] - c0) / 100
dq    <- evaluate(base_params)["d_qaly"]
be    <- function(w) unname((dq * w - c0) / slope)
cat("\nBreak-even annual drug price (GBP):  at 25k/QALY ", round(be(SECONDARY), 2),
    " (", round(be(SECONDARY) * 28 / 365, 2), " per 28-pack) |  at 35k/QALY ", round(be(PRIMARY), 2),
    " (", round(be(PRIMARY) * 28 / 365, 2), " per 28-pack)\n", sep = "")
write.csv(round(pr, 3), file.path("results", paste0("price_scenarios_", HR_SET, ".csv")))
