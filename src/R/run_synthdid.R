#!/usr/bin/env Rscript
# synthdid wrapper — synthetic difference-in-differences (Arkhangelsky et al. 2021)
#
# CLI interface:
#   Rscript run_synthdid.R --input panel.csv --output result.json \
#     --locations "City 3" --treatment_start 91 --treatment_end 105 \
#     --alpha 0.05 [--replications 200] [--lib <R library>] [--seed N]
#
# Input CSV: long panel with columns geo, date (integer day), Y.
# Interval: placebo standard error (vcov(method = "placebo")), the method the
# package recommends with a single treated unit; CI = ATT +/- z * SE.
# Significance: CI excludes 0 (same rule as the other tools).

args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) > 0 && idx < length(args)) return(args[idx + 1])
  default
}

input_file <- parse_arg("--input")
output_file <- parse_arg("--output")
locations <- trimws(strsplit(parse_arg("--locations"), ",")[[1]])
treatment_start <- as.integer(parse_arg("--treatment_start", "91"))
treatment_end <- as.integer(parse_arg("--treatment_end", "105"))
alpha <- as.numeric(parse_arg("--alpha", "0.05"))
replications <- as.integer(parse_arg("--replications", "200"))
lib_dir <- parse_arg("--lib")
seed <- parse_arg("--seed")

if (!is.null(lib_dir)) .libPaths(c(lib_dir, .libPaths()))
suppressPackageStartupMessages({
  library(synthdid)
  library(jsonlite)
})
if (!is.null(seed)) set.seed(as.integer(seed))

start_time <- proc.time()
result_json <- tryCatch({
  panel <- read.csv(input_file, stringsAsFactors = FALSE)
  panel <- panel[panel$date <= treatment_end, ]
  Y <- tapply(panel$Y, list(panel$geo, panel$date), sum)
  Y <- Y[, order(as.integer(colnames(Y))), drop = FALSE]
  controls <- setdiff(rownames(Y), locations)
  Y <- Y[c(controls, locations), , drop = FALSE]   # treated rows last
  N0 <- length(controls)
  T0 <- sum(as.integer(colnames(Y)) < treatment_start)

  est <- synthdid_estimate(Y, N0 = N0, T0 = T0)
  att <- as.numeric(est)
  se <- sqrt(as.numeric(vcov(est, method = "placebo", replications = replications)))
  z <- qnorm(1 - alpha / 2)
  lo <- att - z * se
  hi <- att + z * se

  post <- (T0 + 1):ncol(Y)
  avg_treated <- mean(Y[(N0 + 1):nrow(Y), post])
  avg_cf <- avg_treated - att

  list(
    status = "success",
    att_level = att, att_pct = att / avg_cf,
    ci_lower = lo / avg_cf, ci_upper = hi / avg_cf,
    ci_lower_level = lo, ci_upper_level = hi,
    significant = (lo > 0) || (hi < 0),
    diagnostics = list(se = se, replications = replications,
                       n_controls = N0, n_pre = T0,
                       avg_counterfactual = avg_cf),
    runtime_seconds = as.numeric((proc.time() - start_time)["elapsed"])
  )
}, error = function(e) {
  list(status = "error", error_message = conditionMessage(e),
       att_level = NA, att_pct = NA, ci_lower = NA, ci_upper = NA,
       significant = FALSE, diagnostics = list(),
       runtime_seconds = as.numeric((proc.time() - start_time)["elapsed"]))
})

write(toJSON(result_json, auto_unbox = TRUE, pretty = TRUE, na = "null", digits = NA),
      output_file)
cat("synthdid result written to", output_file, "\n")
