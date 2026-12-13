#!/usr/bin/env Rscript
# GeoLift wrapper — Augmented SC with Ridge + conformal inference
#
# CLI interface:
#   Rscript run_geolift.R --input panel.csv --output result.json \
#     --locations "chicago,portland" --treatment_start 91 --treatment_end 105 \
#     --alpha 0.05 [--method conformal|boot|jackknife+] [--lib <R library dir>]
#     [--seed N] [--conformal_type block|iid] [--ns 1000]
#
# Uses the stock GeoLift release (no patched build needed for any method).
# --method defaults to "conformal" (block), the original study setting.
# --method jackknife+ uses augsynth's jackknife+ interval, through GeoLift.
# --method boot is an ARIMA residual bootstrap. Stock GeoLift has no such
#   option, so this script fits GeoLift as usual (same model, same point
#   estimate and p-value, ConfidenceIntervals = FALSE) and builds the interval
#   itself from the fitted augsynth object: forecast::auto.arima on the
#   pre-period residuals (treated minus synthetic control), --ns simulated
#   test-period paths with bootstrapped innovations, and the alpha/2 and
#   1 - alpha/2 quantiles of the resulting average ATT. This is the same
#   computation as the BootstrapARIMAInterval we prototyped in a patched
#   GeoLift, done outside the library.
# --conformal_type defaults to "block" (study setting). It drives the
#   conformal CI and, for every method, GeoLift's p-value.
# --seed sets the RNG seed (matters for boot and for iid permutations;
#   conformal block is deterministic).
#
# Communicates with Python via CSV input -> JSON output

# ── Parse arguments ──────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)

parse_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) > 0 && idx < length(args)) {
    return(args[idx + 1])
  }
  return(default)
}

input_file <- parse_arg("--input")
output_file <- parse_arg("--output")
locations_str <- parse_arg("--locations")
treatment_start <- as.integer(parse_arg("--treatment_start", "91"))
treatment_end <- as.integer(parse_arg("--treatment_end", "105"))
alpha <- as.numeric(parse_arg("--alpha", "0.05"))
ci_method <- parse_arg("--method", "conformal")
conformal_type <- parse_arg("--conformal_type", "block")
lib_dir <- parse_arg("--lib")
seed <- parse_arg("--seed")
ns <- as.integer(parse_arg("--ns", "1000"))

suppressPackageStartupMessages({
  if (!is.null(lib_dir)) {
    library(GeoLift, lib.loc = lib_dir)
  } else {
    library(GeoLift)
  }
  library(jsonlite)
})

if (!ci_method %in% c("conformal", "jackknife+", "boot")) {
  cat("Error: --method must be conformal, jackknife+ or boot\n")
  quit(status = 1)
}
if (ci_method == "boot" && !requireNamespace("forecast", quietly = TRUE)) {
  cat("Error: --method boot needs the 'forecast' package\n")
  quit(status = 1)
}
if (!is.null(seed)) set.seed(as.integer(seed))

# ARIMA residual bootstrap interval for the average (per period, per treated
# location) ATT of a fitted augsynth object. Same scale as GeoLift's
# Lower.Conf.Int / Upper.Conf.Int.
boot_arima_interval <- function(augsynth_fit, alpha, ns = 1000) {
  t0 <- ncol(augsynth_fit$data$X)
  post_length <- ncol(augsynth_fit$data$y)
  att <- predict(augsynth_fit, att = TRUE)
  pre_resid <- stats::ts(att[1:t0])
  post_att <- att[(t0 + 1):(t0 + post_length)]
  arima_fit <- forecast::auto.arima(pre_resid)
  boot_att <- vapply(seq_len(ns), function(b) {
    sim_path <- stats::simulate(arima_fit, nsim = post_length,
                                future = TRUE, bootstrap = TRUE)
    mean(post_att - as.numeric(sim_path))
  }, numeric(1))
  list(
    ci = unname(stats::quantile(boot_att, probs = c(alpha / 2, 1 - alpha / 2))),
    arima_order = paste(forecast::arimaorder(arima_fit), collapse = ",")
  )
}

if (is.null(input_file) || is.null(output_file) || is.null(locations_str)) {
  cat("Usage: Rscript run_geolift.R --input <csv> --output <json> --locations <comma-separated>\n")
  cat("  [--treatment_start 91] [--treatment_end 105] [--alpha 0.05]\n")
  quit(status = 1)
}

locations <- trimws(strsplit(locations_str, ",")[[1]])

# ── Read data ────────────────────────────────────────────────
panel <- read.csv(input_file, stringsAsFactors = FALSE)

if (!all(c("location", "date", "Y") %in% colnames(panel))) {
  cat("Error: input CSV must have columns: location, date, Y\n")
  quit(status = 1)
}

# ── Run GeoLift ──────────────────────────────────────────────
start_time <- proc.time()

result_json <- tryCatch({
  # GeoDataRead converts the panel into GeoLift's internal format
  geo_data <- GeoDataRead(
    data = panel,
    date_id = "date",
    location_id = "location",
    Y_id = "Y",
    X = c(),
    format = "yyyy-mm-dd"
  )

  # Run GeoLift with CIs enabled (for boot, GeoLift's own CI is skipped and
  # the interval is built below). Capture GeoLift's message when conformal
  # finds no usable interval and silently switches to jackknife+.
  ci_fallback <- FALSE
  gl_result <- withCallingHandlers(GeoLift(
    Y_id = "Y",
    data = geo_data,
    locations = locations,
    treatment_start_time = treatment_start,
    treatment_end_time = treatment_end,
    alpha = alpha,
    model = "Ridge",
    ConfidenceIntervals = (ci_method != "boot"),
    method = if (ci_method == "boot") "conformal" else ci_method,
    conformal_type = conformal_type,
    stat_test = "Total"
  ), message = function(m) {
    if (grepl("Conformal method of Confidence Interval calculation unsuccessful",
              conditionMessage(m), fixed = TRUE)) {
      ci_fallback <<- TRUE
    }
  })

  # Boot: re-seed so the bootstrap draws depend only on the seed, not on how
  # many random numbers GeoLift's own fit and p-value used.
  boot_order <- NULL
  if (ci_method == "boot") {
    if (!is.null(seed)) set.seed(as.integer(seed))
    boot <- boot_arima_interval(gl_result$results, alpha = alpha, ns = ns)
    boot_order <- boot$arima_order
  }

  elapsed <- (proc.time() - start_time)["elapsed"]

  # Extract from inference table (1-row dataframe)
  inf <- gl_result$inference
  att_avg <- inf$ATT          # average ATT (level)
  pct_lift <- inf$Perc.Lift   # already in % (e.g., 7.1 means 7.1%)
  p_value <- inf$pvalue

  # Confidence intervals from inference (level)
  ci_lower_level <- inf$Lower.Conf.Int
  ci_upper_level <- inf$Upper.Conf.Int

  if (ci_method == "boot") {
    ci_lower_level <- boot$ci[1]
    ci_upper_level <- boot$ci[2]
  }

  # If CIs are still NA, try from summary
  if (is.na(ci_lower_level) || is.na(ci_upper_level)) {
    avg_att_summary <- gl_result$summary$average_att
    ci_lower_level <- avg_att_summary$lower_bound
    ci_upper_level <- avg_att_summary$upper_bound
  }

  # gl_result$lower_bound / $upper_bound are on TOTAL aggregate scale (not per-period).
  # Using them here without dividing by n_post would produce incorrect CIs.
  # If both primary (inference) and secondary (summary) extraction failed,
  # leave CIs as NA rather than silently using the wrong scale.

  # Compute ATT%: att / counterfactual
  # Counterfactual = y_hat (fitted synthetic control for treated unit)
  # y_hat covers all 105 periods; post-treatment is from treatment_start onward
  y_hat_post <- gl_result$y_hat[treatment_start:treatment_end]
  avg_cf <- mean(y_hat_post)

  # ATT% = att_avg / avg_cf
  att_pct <- att_avg / avg_cf

  # CI% from level CIs
  if (!is.na(ci_lower_level) && !is.na(ci_upper_level) && avg_cf != 0) {
    ci_lower_pct <- ci_lower_level / avg_cf
    ci_upper_pct <- ci_upper_level / avg_cf
  } else {
    ci_lower_pct <- NA
    ci_upper_pct <- NA
  }

  # CI-based significance (two-sided): consistent with CausalPy, Google MM, CausalImpact
  # p_value is still recorded in output for supplementary analysis
  significant <- (!is.na(ci_lower_level) && ci_lower_level > 0) ||
                 (!is.na(ci_upper_level) && ci_upper_level < 0)

  # Diagnostics
  diagnostics <- list(
    method = ifelse(is.null(gl_result$results$progfunc), "none", gl_result$results$progfunc),
    l2_imbalance = gl_result$summary$l2_imbalance,
    scaled_l2_imbalance = gl_result$summary$scaled_l2_imbalance,
    pct_lift = pct_lift,
    avg_counterfactual = avg_cf,
    ci_method = ci_method,
    conformal_type = conformal_type,
    ci_fallback_jackknife = ci_fallback,
    boot_ns = if (ci_method == "boot") ns else NULL,
    boot_arima_order = boot_order,
    geolift_lib = find.package("GeoLift")
  )

  list(
    status = "success",
    att_level = att_avg,
    att_pct = att_pct,
    ci_lower = ci_lower_pct,
    ci_upper = ci_upper_pct,
    ci_lower_level = ci_lower_level,
    ci_upper_level = ci_upper_level,
    p_value = p_value,
    significant = significant,
    diagnostics = diagnostics,
    runtime_seconds = as.numeric(elapsed)
  )

}, error = function(e) {
  elapsed <- (proc.time() - start_time)["elapsed"]
  list(
    status = "error",
    error_message = conditionMessage(e),
    att_level = NA,
    att_pct = NA,
    ci_lower = NA,
    ci_upper = NA,
    significant = FALSE,
    diagnostics = list(),
    runtime_seconds = as.numeric(elapsed)
  )
})

# ── Write output ─────────────────────────────────────────────
write(toJSON(result_json, auto_unbox = TRUE, pretty = TRUE, na = "null"),
      output_file)

cat("GeoLift result written to", output_file, "\n")
