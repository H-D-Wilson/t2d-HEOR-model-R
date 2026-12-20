# inputs.R
# Reads every input file, checks it, inflates costs to the target year and
# assembles the base-case parameter list used by the model.
#
# Choose the hazard-ratio set BEFORE sourcing, e.g.  HR_SET <- "pooled"
# If HR_SET is not defined, "declare" (DECLARE-TIMI 58) is used.

suppressPackageStartupMessages(library(readr))

if (!exists("HR_SET")) HR_SET <- "declare"      # "declare" or "pooled"
PRIMARY   <- 35000                              # primary NICE threshold (GBP/QALY)
SECONDARY <- 25000                              # secondary threshold

## ---- Helpers (deliberately NOT called pick/get/scale: those clash with dplyr/base) ----
rd <- function(file, ...) read_csv(file.path("data", file), show_col_types = FALSE, ...)

param <- function(d, name, col = "base") {
  v <- d[[col]][trimws(d$parameter) == name]
  if (length(v) != 1)
    stop("param(): '", name, "' found ", length(v), " time(s) in the table (expected 1)")
  if (!is.numeric(v) || is.na(v))
    stop("param(): '", name, "' [", col, "] is not a number. Placeholder text left in the CSV?")
  v
}
year_of <- function(d, name) trimws(d$price_year[trimws(d$parameter) == name])

## ---- Read files ----
yr  <- cols(price_year = col_character())
ci  <- rd("cost_inputs.csv",       col_types = yr)
ui  <- rd("utility_inputs.csv")
si  <- rd("strategy_inputs.csv",   col_types = yr)
inf <- rd("inflation_factors.csv", col_types = yr)
mv  <- rd("mvc_components.csv")
dk  <- rd("dkd_components.csv")
scn <- rd("dkd_scenarios.csv")
hz_all <- rd("hazard_ratios.csv")

factor_for <- function(year) {
  f <- suppressWarnings(as.numeric(inf$factor_to_target[trimws(inf$price_year) == trimws(year)]))
  if (length(f) != 1 || is.na(f))
    stop("No usable inflation factor for price year '", year, "' in inflation_factors.csv")
  f
}
f2012 <- factor_for("2012")
f2019 <- factor_for("2019/20")

## ---- Hazard ratios (set chosen by HR_SET) ----
hz_all$set       <- trimws(hz_all$set)
hz_all$parameter <- trimws(hz_all$parameter)
hz <- hz_all[hz_all$set == HR_SET, ]
if (nrow(hz) != 2)
  stop("hazard_ratios.csv: expected 2 rows for set '", HR_SET, "' but found ", nrow(hz),
       ". Sets in file: ", paste(unique(hz_all$set), collapse = ", "))
hr_mvc <- param(hz, "hr_MVC")
hr_dkd <- param(hz, "hr_DKD")
hr_bounds <- list(mvc = c(param(hz, "hr_MVC", "low"), param(hz, "hr_MVC", "high")),
                  dkd = c(param(hz, "hr_DKD", "low"), param(hz, "hr_DKD", "high")))
stopifnot("hazard ratios must be inside their intervals" =
            hr_bounds$mvc[1] < hr_mvc && hr_mvc < hr_bounds$mvc[2] &&
            hr_bounds$dkd[1] < hr_dkd && hr_dkd < hr_bounds$dkd[2])

## ---- MVC state: weighted over its components (IHD, stroke) ----
need <- c("weight", "cost_entry", "cost_annual", "decrement", "dec_low", "dec_high")
stopifnot("mvc_components.csv is missing a required column" = all(need %in% names(mv)))
stopifnot("MVC weights must sum to 1" = abs(sum(mv$weight) - 1) < 1e-3)

entry_MVC <- sum(mv$weight * mv$cost_entry)  * f2012
maint_MVC <- sum(mv$weight * mv$cost_annual) * f2012
dec_MVC   <- sum(mv$weight * mv$decrement)

# Bounds: use the cost-interval columns if present, otherwise a labelled +/-25% placeholder
pooled_bounds <- function(col, factor, base_value) {
  lo <- paste0(col, "_low"); hi <- paste0(col, "_high")
  if (all(c(lo, hi) %in% names(mv)) && !anyNA(mv[[lo]]) && !anyNA(mv[[hi]])) {
    c(sum(mv$weight * mv[[lo]]), sum(mv$weight * mv[[hi]])) * factor
  } else {
    message("inputs.R: no usable '", col, "' bounds in mvc_components.csv; using +/-25% placeholder")
    base_value * c(0.75, 1.25)
  }
}
bnd_entry <- pooled_bounds("cost_entry",  f2012, entry_MVC)
bnd_maint <- pooled_bounds("cost_annual", f2012, maint_MVC)
bnd_decm  <- c(sum(mv$weight * mv$dec_low), sum(mv$weight * mv$dec_high))

## ---- DKD state: four components (three milder eGFR stages + dialysis/transplant) ----
need_dk <- c("component", "annual_cost", "cost_low", "cost_high", "decrement", "dec_low", "dec_high")
stopifnot("dkd_components.csv is missing a required column" = all(need_dk %in% names(dk)))
stopifnot("dkd_components.csv rows must be stage3, stage3b, stage4_5, krt (in that order)" =
            identical(trimws(dk$component), c("stage3", "stage3b", "stage4_5", "krt")))
stopifnot("DKD costs/decrements must be numeric" =
            all(vapply(dk[need_dk[-1]], is.numeric, logical(1))))
stopifnot("every DKD base value must sit inside its own interval" =
            all(dk$cost_low < dk$annual_cost & dk$annual_cost < dk$cost_high) &&
            all(dk$dec_low  < dk$decrement   & dk$decrement   < dk$dec_high))
if (isTRUE(all.equal(dk$annual_cost[4], 20954)))
  warning("krt annual cost is 20,954 (the event-year ESRD figure). The ongoing annual figure should be 20,090.")

## ---- Scenario file: share of DKD state on dialysis/transplant ----
stopifnot("dkd_scenarios.csv needs columns scenario and krt_share" =
            all(c("scenario", "krt_share") %in% names(scn)))
k_base <- scn$krt_share[trimws(scn$scenario) == "base"]
stopifnot("dkd_scenarios.csv needs exactly one row named 'base'" = length(k_base) == 1)

## ---- Other costs, utilities, drug ----
cost_base <- param(ci, "cost_baseline_annual") * factor_for(year_of(ci, "cost_baseline_annual"))
bnd_cbase <- c(param(ci, "cost_baseline_annual", "low"),
               param(ci, "cost_baseline_annual", "high")) *
             factor_for(year_of(ci, "cost_baseline_annual"))

B     <- param(ui, "baseline")
bnd_B <- c(param(ui, "baseline", "low"), param(ui, "baseline", "high"))

drug_price  <- param(si, "cost_drug_annual")                 # uninflated annual price
drug_factor <- factor_for(year_of(si, "cost_drug_annual"))
drug_cost   <- drug_price * drug_factor

## ---- Base-case parameter list (everything the model needs, in one place) ----
base_params <- list(
  k         = k_base,          # share of DKD state on dialysis/transplant (assumed)
  B         = B,               # baseline utility
  disc      = 0.035,           # discount rate, costs and QALYs
  hr_mvc    = hr_mvc,
  hr_dkd    = hr_dkd,
  dec_mvc   = dec_MVC,
  dkd_dec   = dk$decrement,    # 4 values, one per DKD component
  dkd_cost  = dk$annual_cost,  # 4 values (2019/20 prices; inflated by f2019 in the model)
  entry_mvc = entry_MVC,
  maint_mvc = maint_MVC,
  cost_base = cost_base,
  drug      = drug_cost,
  f2019     = f2019
)

# Ranges used by the sensitivity and probabilistic analyses
bnd <- list(B = bnd_B, dec_mvc = bnd_decm, entry_mvc = bnd_entry, maint_mvc = bnd_maint,
            cost_base = bnd_cbase,
            k = c(min(scn$krt_share), max(scn$krt_share)))

message("inputs.R: loaded. Hazard-ratio set = '", HR_SET, "' (MVC ", hr_mvc, ", DKD ", hr_dkd, ")")
