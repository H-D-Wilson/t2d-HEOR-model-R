# Markov_matrix.R
# Builds the 5x5 annual transition matrix P and the 9-year cohort trace,
# then checks the result against the validated Python model.
# Creates: states, P, n_cycles, trace

suppressPackageStartupMessages(library(readr))

states <- c("Uncomplicated", "MVC", "DKD", "MVC_DKD", "Death")

tp <- read_csv("data/transition_probabilities.csv", show_col_types = FALSE)
prob_col <- setdiff(names(tp), c("from_state", "to_state"))[1]
stopifnot(
  "transition file needs columns from_state, to_state and one probability column" =
    all(c("from_state", "to_state") %in% names(tp)) && !is.na(prob_col),
  "probability column is not numeric" = is.numeric(tp[[prob_col]])
)

# Rows = from state, columns = to state
P <- matrix(0, 5, 5, dimnames = list(from = states, to = states))
for (i in seq_len(nrow(tp))) {
  P[tp$from_state[i], tp$to_state[i]] <- tp[[prob_col]][i]
}
stopifnot(
  "every row of P must sum to 1" = all(abs(rowSums(P) - 1) < 1e-6),
  "death must be absorbing"      = P["Death", "Death"] == 1
)

# Cohort starts entirely in uncomplicated T2D
n_cycles <- 9
trace <- matrix(0, n_cycles + 1, 5,
                dimnames = list(cycle = 0:n_cycles, state = states))
trace[1, ] <- c(1, 0, 0, 0, 0)
for (t in 1:n_cycles) trace[t + 1, ] <- trace[t, ] %*% P

# Validation: exact matrix solution at 9 years from the Python repo README (%)
expected_py <- c(84.17, 8.23, 1.11, 0.88, 5.61)
got_py <- round(trace[n_cycles + 1, ] * 100, 2)
if (any(abs(got_py - expected_py) > 0.011)) {
  stop("R trace no longer matches the Python validation.\n  R:      ",
       paste(got_py, collapse = " "), "\n  Python: ", paste(expected_py, collapse = " "))
}
message("Markov_matrix.R: year-9 state shares match the Python model (",
        paste(got_py, collapse = ", "), ")")
