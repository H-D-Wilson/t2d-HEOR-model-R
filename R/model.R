# model.R
# Model functions only. Needs P (from Markov_matrix.R) in the workspace.
#
#   run_model()  one arm: cohort trace, discounted costs and QALYs
#   apply_hr()   transition matrix for the intervention arm
#   build_arms() turns a parameter list into the two arms' inputs
#   evaluate()   parameter list -> incremental cost and QALYs (intervention minus standard)
#   modify()     copy of a parameter list with some entries overridden

run_model <- function(P, par, n_cycles = 9, disc_rate = 0.035, start = c(1, 0, 0, 0, 0)) {

  trace <- matrix(0, n_cycles + 1, 5)
  colnames(trace) <- c("Uncomplicated", "MVC", "DKD", "MVC_DKD", "Death")
  trace[1, ] <- start
  for (t in 1:n_cycles) trace[t + 1, ] <- trace[t, ] %*% P

  # One-off entry costs sit on transitions (rows = from, columns = to)
  E <- matrix(0, 5, 5)
  E[1, 2] <- par$entry_MVC;  E[3, 4] <- par$entry_MVC    # entering MVC
  E[1, 3] <- par$entry_DKD;  E[2, 4] <- par$entry_DKD    # entering DKD

  # Annual increments for people already in each state (combined state = both, additive)
  maint <- c(0, par$maint_MVC, par$maint_DKD, par$maint_MVC + par$maint_DKD, 0)

  df        <- 1 / (1 + disc_rate)^(1:n_cycles)                         # end-of-cycle discounting
  trace_hcc <- (trace[1:n_cycles, ] + trace[2:(n_cycles + 1), ]) / 2    # half-cycle correction

  entry_cost <- sapply(1:n_cycles, function(t) sum((trace[t, ] * P) * E))
  maint_cost <- as.vector(trace[1:n_cycles, ] %*% maint)
  base_cost  <- rowSums(trace_hcc[, 1:4]) * par$cost_base               # baseline care, per life-year

  list(
    cost  = sum((entry_cost + maint_cost + base_cost) * df),
    qalys = sum((trace_hcc %*% par$utilities) * df),
    life_years_undisc = sum(trace_hcc[, 1:4]),
    trace = trace
  )
}

# Hazard ratios act on rates, so convert probability -> rate -> scale -> probability
apply_hr <- function(P, hr_mvc, hr_dkd) {
  stopifnot("hazard ratios must be single positive numbers" =
              is.numeric(hr_mvc) && length(hr_mvc) == 1 && !is.na(hr_mvc) && hr_mvc > 0 &&
              is.numeric(hr_dkd) && length(hr_dkd) == 1 && !is.na(hr_dkd) && hr_dkd > 0)
  shift_prob <- function(p, hr) 1 - (1 - p)^hr
  P2 <- P
  P2[1, 2] <- shift_prob(P[1, 2], hr_mvc);  P2[3, 4] <- shift_prob(P[3, 4], hr_mvc)   # entering MVC
  P2[1, 3] <- shift_prob(P[1, 3], hr_dkd);  P2[2, 4] <- shift_prob(P[2, 4], hr_dkd)   # entering DKD
  for (i in 1:4) { P2[i, i] <- 0; P2[i, i] <- 1 - sum(P2[i, ]) }                       # restore "stay"
  stopifnot(all(abs(rowSums(P2) - 1) < 1e-9), all(P2 >= 0))
  P2
}

# DKD state = weighted mix of its four components; the three milder stages share (1 - k) equally
build_arms <- function(p) {
  w   <- c(rep((1 - p$k) / 3, 3), p$k)
  dec <- sum(w * p$dkd_dec)
  std <- list(cost_base = p$cost_base,
              entry_MVC = p$entry_mvc, entry_DKD = 0,   # DKD is entered by an eGFR criterion, not an event
              maint_MVC = p$maint_mvc,
              maint_DKD = sum(w * p$dkd_cost) * p$f2019,
              utilities = c(p$B, p$B - p$dec_mvc, p$B - dec, p$B - p$dec_mvc - dec, 0))
  int <- std
  int$cost_base <- std$cost_base + p$drug               # drug paid for every year alive
  list(std = std, int = int)
}

evaluate <- function(p) {
  a <- build_arms(p)
  s <- run_model(P, a$std, disc_rate = p$disc)
  i <- run_model(apply_hr(P, p$hr_mvc, p$hr_dkd), a$int, disc_rate = p$disc)
  c(d_cost = i$cost - s$cost, d_qaly = i$qalys - s$qalys)
}

modify <- function(p, ...) {
  x <- list(...)
  stopifnot("modify(): all overrides must be named" = !is.null(names(x)) && all(names(x) != ""))
  stopifnot("modify(): unknown parameter name" = all(names(x) %in% names(p)))
  p[names(x)] <- x
  p
}
