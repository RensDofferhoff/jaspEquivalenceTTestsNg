# Shared options, data extraction, validation, bounds/prior helpers, and table
# utilities for `jaspEquivalenceTTestsNg` (Classical + Bayesian Equivalence T-Tests).

`%||%` <- function(a, b) if (is.null(a)) b else a

# Guard any third-party statistical call against opening a stray `Rplots.pdf`.
.with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

# Format finite/infinite equivalence bounds cleanly for footnotes.
.eq_format_bound <- function(v) {
  v <- as.numeric(v)[1L]
  if (is.infinite(v)) {
    if (v < 0) "-\u221E" else "\u221E"
  } else {
    format(v, trim = TRUE)
  }
}

.eq_format_smd <- function(v) {
  v <- as.numeric(v)[1L]
  if (is.infinite(v)) {
    if (v < 0) "-Inf" else "Inf"
  } else {
    format(v, digits = 3L, trim = TRUE)
  }
}

.eq_normalize_alternative <- function(alt) {
  s <- as.character(alt %||% "twoSided")[1L]
  if (s %in% c("twoSided", "two-sided", "equal")) return("twoSided")
  if (identical(s, "greater")) return("greater")
  if (identical(s, "less")) return("less")
  jaspNg::jasp_validation_error(
    sprintf("Unsupported alternative hypothesis: '%s'.", s),
    option = "alternative"
  )
}

.eq_bounds_ci_overtitle <- function(alpha) {
  pct <- 100 * (1 - 2 * as.numeric(alpha))
  if (abs(pct - round(pct)) < 1e-9) {
    sprintf("%d%% Confidence Interval", as.integer(round(pct)))
  } else {
    sprintf("%g%% Confidence Interval", pct)
  }
}

# ---- Option Schemas (1:1 QML coverage) --------------------------------------

.eq_classical_common_fields <- function() {
  list(
    equivalence_region    = jaspNg::opt_enum(c("region", "lower", "upper"), default = "region"),
    lowerbound            = jaspNg::opt_number(default = -0.05),
    upperbound            = jaspNg::opt_number(default = 0.05),
    lower_max             = jaspNg::opt_number(default = 0.05, alias = "lower_max"),
    upper_min             = jaspNg::opt_number(default = -0.05, alias = "upper_min"),
    boundstype            = jaspNg::opt_enum(c("cohensD", "raw"), default = "raw"),
    alpha                 = jaspNg::opt_number(default = 0.05, min = 1e-6, max = 0.499999),
    descriptives          = jaspNg::opt_bool(default = FALSE),
    equivalenceboundsplot = jaspNg::opt_bool(default = FALSE),
    missing_values        = jaspNg::opt_enum(
      c("excludeAnalysisByAnalysis", "excludeListwise"),
      default = "excludeAnalysisByAnalysis"
    ),
    plot_width            = jaspNg::opt_int(default = 350L, min = 100L, max = 2000L),
    plot_height           = jaspNg::opt_int(default = 300L, min = 100L, max = 2000L)
  )
}

EquivalenceIndependentOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      variables         = jaspNg::opt_vars(default = character(0)),
      grouping_variable = jaspNg::opt_var(default = NULL),
      tests             = jaspNg::opt_enum(c("students", "welchs"), default = "students")
    ),
    .eq_classical_common_fields()
  )
)

EquivalencePairedOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      pairs = jaspNg::opt_pairs(default = list())
    ),
    .eq_classical_common_fields()
  )
)

EquivalenceOneSampleOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      variables = jaspNg::opt_vars(default = character(0)),
      mu        = jaspNg::opt_number(default = 0.0)
    ),
    .eq_classical_common_fields()
  )
)

.eq_bayesian_common_fields <- function() {
  list(
    alternative                          = jaspNg::opt_enum(c("twoSided", "greater", "less", "two-sided"), default = "twoSided"),
    bayes_factor_type                    = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
    boundstype                           = jaspNg::opt_enum(c("cohensD", "raw"), default = "cohensD"),
    equivalence_region                   = jaspNg::opt_enum(c("region", "lower", "upper"), default = "region"),
    lowerbound                           = jaspNg::opt_number(default = -0.05),
    upperbound                           = jaspNg::opt_number(default = 0.05),
    lower_max                            = jaspNg::opt_number(default = 0.05, alias = "lower_max"),
    upper_min                            = jaspNg::opt_number(default = -0.05, alias = "upper_min"),
    upperbound_greater                   = jaspNg::opt_number(default = 0.05, min = 0.0, alias = "upperbound_greater"),
    lowerbound_less                      = jaspNg::opt_number(default = -0.05, max = 0.0, alias = "lowerbound_less"),
    descriptives                         = jaspNg::opt_bool(default = FALSE),
    mass_prior_posterior                 = jaspNg::opt_bool(default = FALSE),
    priorandposterior                    = jaspNg::opt_bool(default = FALSE),
    priorandposterior_additional_info    = jaspNg::opt_bool(default = TRUE, alias = "priorandposteriorAdditionalInfo"),
    plot_sequential_analysis             = jaspNg::opt_bool(default = FALSE),
    plot_sequential_analysis_robustness  = jaspNg::opt_bool(default = FALSE),
    missing_values                       = jaspNg::opt_enum(
      c("excludeAnalysisByAnalysis", "excludeListwise"),
      default = "excludeAnalysisByAnalysis"
    ),
    effect_size_standardized             = jaspNg::opt_enum(c("default", "informative", "raw"), default = "default"),
    default_standardized_effect_size     = jaspNg::opt_enum(c("cauchy"), default = "cauchy"),
    prior_width                          = jaspNg::opt_number(default = 0.707, min = 1e-6),
    informative_standardized_effect_size = jaspNg::opt_enum(c("cauchy", "normal", "t"), default = "cauchy"),
    informative_cauchy_location          = jaspNg::opt_number(default = 0.0),
    informative_cauchy_scale             = jaspNg::opt_number(default = 0.707, min = 1e-6),
    informative_normal_mean              = jaspNg::opt_number(default = 0.0),
    informative_normal_std               = jaspNg::opt_number(default = 0.707, min = 1e-6),
    informative_t_location               = jaspNg::opt_number(default = 0.0),
    informative_t_scale                  = jaspNg::opt_number(default = 0.707, min = 1e-6),
    informative_t_df                     = jaspNg::opt_number(default = 1.0, min = 1e-6, alias = "informativeTDf"),
    raw_effect_size                      = jaspNg::opt_enum(c("cauchy", "normal", "t"), default = "cauchy"),
    raw_cauchy_location                  = jaspNg::opt_number(default = 0.0),
    raw_cauchy_scale                     = jaspNg::opt_number(default = 0.707, min = 1e-6),
    raw_normal_mean                      = jaspNg::opt_number(default = 0.0),
    raw_normal_std                       = jaspNg::opt_number(default = 0.707, min = 1e-6),
    raw_t_location                       = jaspNg::opt_number(default = 0.0),
    raw_t_scale                          = jaspNg::opt_number(default = 0.707, min = 1e-6),
    raw_t_df                             = jaspNg::opt_number(default = 1.0, min = 1e-6, alias = "rawTDf"),
    plot_width                           = jaspNg::opt_int(default = 350L, min = 100L, max = 2000L),
    plot_height                          = jaspNg::opt_int(default = 300L, min = 100L, max = 2000L)
  )
}

EquivalenceBayesianIndependentOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      variables         = jaspNg::opt_vars(default = character(0)),
      grouping_variable = jaspNg::opt_var(default = NULL)
    ),
    .eq_bayesian_common_fields()
  )
)

EquivalenceBayesianPairedOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      pairs = jaspNg::opt_pairs(default = list())
    ),
    .eq_bayesian_common_fields()
  )
)

EquivalenceBayesianOneSampleOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      variables = jaspNg::opt_vars(default = character(0)),
      mu        = jaspNg::opt_number(default = 0.0)
    ),
    .eq_bayesian_common_fields()
  )
)

# ---- Bounds & Prior Dispatch ------------------------------------------------

.eq_resolve_classical_bounds <- function(opts) {
  reg <- opts$equivalence_region
  if (identical(reg, "lower")) {
    lo <- -Inf
    hi <- as.numeric(opts$lower_max)
  } else if (identical(reg, "upper")) {
    lo <- as.numeric(opts$upper_min)
    hi <- Inf
  } else {
    lo <- as.numeric(opts$lowerbound)
    hi <- as.numeric(opts$upperbound)
  }
  if (is.na(lo) || is.na(hi) || lo >= hi) {
    jaspNg::jasp_validation_error(
      sprintf("Equivalence bounds must satisfy lower < upper (got [%s, %s]).", lo, hi),
      option = "lowerbound"
    )
  }
  list(low = lo, high = hi)
}

.eq_resolve_bayesian_bounds <- function(opts, alt) {
  if (identical(alt, "greater")) {
    lo <- 0.0
    hi <- as.numeric(opts$upperbound_greater)
  } else if (identical(alt, "less")) {
    lo <- as.numeric(opts$lowerbound_less)
    hi <- 0.0
  } else if (identical(opts$equivalence_region, "lower")) {
    lo <- -Inf
    hi <- as.numeric(opts$lower_max)
  } else if (identical(opts$equivalence_region, "upper")) {
    lo <- as.numeric(opts$upper_min)
    hi <- Inf
  } else {
    lo <- as.numeric(opts$lowerbound)
    hi <- as.numeric(opts$upperbound)
  }
  if (is.na(lo) || is.na(hi) || lo >= hi) {
    jaspNg::jasp_validation_error(
      sprintf("Equivalence bounds must satisfy lower < upper (got [%s, %s]).", lo, hi),
      option = "lowerbound"
    )
  }
  list(low = lo, high = hi)
}

.eq_resolve_prior_and_bounds_smd <- function(opts, low_orig, high_orig, sd_val) {
  if (identical(opts$boundstype, "raw")) {
    if (!is.finite(sd_val) || sd_val <= 0) {
      stop("Cannot convert raw bounds to Cohen's d scale because SD is 0 or non-finite.", call. = FALSE)
    }
    lo_smd <- if (is.finite(low_orig)) low_orig / sd_val else low_orig
    hi_smd <- if (is.finite(high_orig)) high_orig / sd_val else high_orig
    rdist <- opts$raw_effect_size
    if (identical(rdist, "cauchy")) {
      loc <- as.numeric(opts$raw_cauchy_location) / sd_val
      sc  <- as.numeric(opts$raw_cauchy_scale) / sd_val
      prior <- list(
        family   = "t",
        is_default = FALSE,
        location = loc,
        scale    = sc,
        df       = 1.0,
        label    = sprintf("Cauchy(%s, %s)", .eq_format_smd(loc), .eq_format_smd(sc))
      )
    } else if (identical(rdist, "normal")) {
      loc <- as.numeric(opts$raw_normal_mean) / sd_val
      sc  <- as.numeric(opts$raw_normal_std) / sd_val
      prior <- list(
        family   = "norm",
        is_default = FALSE,
        location = loc,
        scale    = sc,
        df       = NA_real_,
        label    = sprintf("Normal(%s, %s)", .eq_format_smd(loc), .eq_format_smd(sc))
      )
    } else {
      loc <- as.numeric(opts$raw_t_location) / sd_val
      sc  <- as.numeric(opts$raw_t_scale) / sd_val
      dfv <- as.numeric(opts$raw_t_df)
      prior <- list(
        family   = "t",
        is_default = FALSE,
        location = loc,
        scale    = sc,
        df       = dfv,
        label    = sprintf("t(%s, %s, df=%s)", .eq_format_smd(loc), .eq_format_smd(sc), format(dfv, trim = TRUE))
      )
    }
    return(list(low_smd = lo_smd, high_smd = hi_smd, prior = prior))
  }

  # Standardized Cohen's d scale
  lo_smd <- low_orig
  hi_smd <- high_orig
  if (identical(opts$effect_size_standardized, "default")) {
    sc <- as.numeric(opts$prior_width)
    prior <- list(
      family     = "t",
      is_default = TRUE,
      location   = 0.0,
      scale      = sc,
      df         = 1.0,
      label      = sprintf("Cauchy(0, %s)", .eq_format_smd(sc))
    )
  } else {
    idist <- opts$informative_standardized_effect_size
    if (identical(idist, "cauchy")) {
      loc <- as.numeric(opts$informative_cauchy_location)
      sc  <- as.numeric(opts$informative_cauchy_scale)
      prior <- list(
        family     = "t",
        is_default = FALSE,
        location   = loc,
        scale      = sc,
        df         = 1.0,
        label      = sprintf("Cauchy(%s, %s)", .eq_format_smd(loc), .eq_format_smd(sc))
      )
    } else if (identical(idist, "normal")) {
      loc <- as.numeric(opts$informative_normal_mean)
      sc  <- as.numeric(opts$informative_normal_std)
      prior <- list(
        family     = "norm",
        is_default = FALSE,
        location   = loc,
        scale      = sc,
        df         = NA_real_,
        label      = sprintf("Normal(%s, %s)", .eq_format_smd(loc), .eq_format_smd(sc))
      )
    } else {
      loc <- as.numeric(opts$informative_t_location)
      sc  <- as.numeric(opts$informative_t_scale)
      dfv <- as.numeric(opts$informative_t_df)
      prior <- list(
        family     = "t",
        is_default = FALSE,
        location   = loc,
        scale      = sc,
        df         = dfv,
        label      = sprintf("t(%s, %s, df=%s)", .eq_format_smd(loc), .eq_format_smd(sc), format(dfv, trim = TRUE))
      )
    }
  }
  list(low_smd = lo_smd, high_smd = hi_smd, prior = prior)
}

# ---- Data Extraction & Per-Variable Validation ------------------------------

.eq_check_two_level_group <- function(data, group_col) {
  disp_grp <- data$display_name(group_col)
  df_g <- data$select(group_col)$to_data_frame()
  gv <- df_g[[group_col]]
  lvls <- jaspNg::jasp_factor_levels(gv, observed_only = TRUE)
  if (length(lvls) != 2L) {
    jaspNg::jasp_validation_error(
      sprintf("Grouping variable '%s' must have exactly 2 levels (found %d).", disp_grp, length(lvls)),
      option = "groupingVariable"
    )
  }
  list(levels = lvls, display = disp_grp)
}

.eq_listwise_mask <- function(df, cols) {
  keep <- rep(TRUE, nrow(df))
  for (col in cols) {
    v <- df[[col]]
    keep <- keep & !is.na(v)
  }
  keep
}

.eq_has_infinite <- function(x) {
  any(is.infinite(x))
}

.eq_extract_independent <- function(df, var, disp_var, group_col, disp_grp, lvls,
                                    listwise_cols = NULL, col_display_map = NULL) {
  g_raw <- df[[group_col]]
  keep_g <- !is.na(g_raw)
  chk_cols <- if (!is.null(listwise_cols)) listwise_cols else var
  for (cc in chk_cols) {
    nv <- jaspNg::jasp_to_numeric(df[[cc]][keep_g])
    if (.eq_has_infinite(nv)) {
      lbl <- if (!is.null(col_display_map) && !is.null(col_display_map[[cc]])) col_display_map[[cc]] else cc
      return(list(ok = FALSE, error = sprintf("Infinity found in '%s'.", lbl)))
    }
  }

  keep <- keep_g
  if (!is.null(listwise_cols)) {
    keep <- keep & .eq_listwise_mask(df, listwise_cols)
  } else {
    keep <- keep & !is.na(df[[var]])
  }

  y_all <- jaspNg::jasp_to_numeric(df[[var]][keep])
  g_all <- as.character(jaspNg::jasp_to_factor(g_raw[keep], levels = lvls))
  fin <- is.finite(y_all) & !is.na(g_all)
  y_all <- y_all[fin]
  g_all <- g_all[fin]

  x1 <- y_all[g_all == lvls[1L]]
  x2 <- y_all[g_all == lvls[2L]]
  n1 <- length(x1)
  n2 <- length(x2)
  if (n1 < 2L || n2 < 2L) {
    return(list(
      ok = FALSE,
      error = sprintf("Number of observations is < 2 in '%s' after grouping on '%s'.", disp_var, disp_grp)
    ))
  }
  ms1 <- jaspStatsNg::js_safe_mean_and_std(x1)
  ms2 <- jaspStatsNg::js_safe_mean_and_std(x2)
  if (!is.finite(ms1$sd) || !is.finite(ms2$sd) || (ms1$sd == 0 && ms2$sd == 0)) {
    return(list(
      ok = FALSE,
      error = sprintf("The variance in '%s' is equal to 0 after grouping on '%s'.", disp_var, disp_grp)
    ))
  }

  list(
    ok     = TRUE,
    x1     = x1,
    x2     = x2,
    y_all  = y_all,
    g_all  = g_all,
    level1 = lvls[1L],
    level2 = lvls[2L],
    n1     = n1,
    n2     = n2,
    mean1  = ms1$mean,
    mean2  = ms2$mean,
    sd1    = ms1$sd,
    sd2    = ms2$sd,
    se1    = ms1$sd / sqrt(n1),
    se2    = ms2$sd / sqrt(n2)
  )
}

.eq_extract_one_sample <- function(df, var, disp_var, listwise_cols = NULL, col_display_map = NULL) {
  chk_cols <- if (!is.null(listwise_cols)) listwise_cols else var
  for (cc in chk_cols) {
    nv <- jaspNg::jasp_to_numeric(df[[cc]])
    if (.eq_has_infinite(nv)) {
      lbl <- if (!is.null(col_display_map) && !is.null(col_display_map[[cc]])) col_display_map[[cc]] else cc
      return(list(ok = FALSE, error = sprintf("Infinity found in '%s'.", lbl)))
    }
  }
  keep <- if (!is.null(listwise_cols)) .eq_listwise_mask(df, listwise_cols) else !is.na(df[[var]])
  x <- jaspNg::jasp_to_numeric(df[[var]][keep])
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2L) {
    return(list(ok = FALSE, error = sprintf("Number of observations is < 2 in '%s'.", disp_var)))
  }
  ms <- jaspStatsNg::js_safe_mean_and_std(x)
  if (!is.finite(ms$sd) || ms$sd == 0) {
    return(list(ok = FALSE, error = sprintf("The variance in '%s' is equal to 0.", disp_var)))
  }
  list(ok = TRUE, x = x, n = n, mean = ms$mean, sd = ms$sd, se = ms$sd / sqrt(n))
}

.eq_extract_paired <- function(df, v1, v2, d1, d2, listwise_cols = NULL, col_display_map = NULL) {
  if (!nzchar(v1) || !nzchar(v2)) {
    return(list(ok = FALSE, error = "Please provide another variable."))
  }
  if (identical(v1, v2)) {
    return(list(ok = FALSE, error = sprintf("Variables %s and %s are the same!", d1, d2)))
  }
  chk_cols <- if (!is.null(listwise_cols)) listwise_cols else unique(c(v1, v2))
  for (cc in chk_cols) {
    nv <- jaspNg::jasp_to_numeric(df[[cc]])
    if (.eq_has_infinite(nv)) {
      lbl <- if (!is.null(col_display_map) && !is.null(col_display_map[[cc]])) col_display_map[[cc]] else cc
      return(list(ok = FALSE, error = sprintf("Infinity found in '%s'.", lbl)))
    }
  }
  keep <- if (!is.null(listwise_cols)) .eq_listwise_mask(df, listwise_cols) else (!is.na(df[[v1]]) & !is.na(df[[v2]]))
  x1 <- jaspNg::jasp_to_numeric(df[[v1]][keep])
  x2 <- jaspNg::jasp_to_numeric(df[[v2]][keep])
  fin <- is.finite(x1) & is.finite(x2)
  x1 <- x1[fin]
  x2 <- x2[fin]
  n <- length(x1)
  if (n < 2L) {
    return(list(ok = FALSE, error = sprintf("Number of observations is < 2 in '%s - %s'.", d1, d2)))
  }
  ms_1 <- jaspStatsNg::js_safe_mean_and_std(x1)
  ms_2 <- jaspStatsNg::js_safe_mean_and_std(x2)
  if (!is.finite(ms_1$sd) || ms_1$sd == 0) {
    return(list(ok = FALSE, error = sprintf("The variance in '%s' is equal to 0.", d1)))
  }
  if (!is.finite(ms_2$sd) || ms_2$sd == 0) {
    return(list(ok = FALSE, error = sprintf("The variance in '%s' is equal to 0.", d2)))
  }
  diff_v <- x1 - x2
  ms_d <- jaspStatsNg::js_safe_mean_and_std(diff_v)
  if (!is.finite(ms_d$sd) || ms_d$sd == 0) {
    return(list(ok = FALSE, error = sprintf("The variance of the difference between '%s' and '%s' is equal to 0.", d1, d2)))
  }
  list(
    ok      = TRUE,
    x1      = x1,
    x2      = x2,
    diff    = diff_v,
    n       = n,
    mean_d  = ms_d$mean,
    sd_diff = ms_d$sd,
    se_diff = ms_d$sd / sqrt(n)
  )
}

# Marginal posterior summary of group mean under Jeffreys prior p(mu, sigma) ~ 1/sigma.
.eq_posterior_summary_group_mean <- function(x, ci_level = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0L) {
    return(list(n = 0L, mean = NaN, sd = NaN, se = NaN, ci_lo = NA_real_, ci_hi = NA_real_))
  }
  ms <- jaspStatsNg::js_safe_mean_and_std(x)
  if (n < 2L) {
    return(list(n = n, mean = ms$mean, sd = NaN, se = NaN, ci_lo = NA_real_, ci_hi = NA_real_))
  }
  se <- ms$sd / sqrt(n)
  ci <- if (is.finite(se) && se > 0) {
    jaspStatsNg::js_t_ci(ms$mean, se, df = n - 1L, ci_level = ci_level)
  } else {
    c(NA_real_, NA_real_)
  }
  list(n = n, mean = ms$mean, sd = ms$sd, se = se, ci_lo = ci[1L], ci_hi = ci[2L])
}

# Filter valid pairs from `opt_pairs` result
.eq_valid_pairs <- function(pairs) {
  if (is.null(pairs) || length(pairs) == 0L) return(list())
  out <- list()
  for (p in pairs) {
    v1 <- if (length(p) >= 1L && !is.null(p[[1L]])) as.character(p[[1L]])[1L] else ""
    v2 <- if (length(p) >= 2L && !is.null(p[[2L]])) as.character(p[[2L]])[1L] else ""
    if (nzchar(v1) && nzchar(v2)) {
      out[[length(out) + 1L]] <- c(v1, v2)
    }
  }
  out
}

# Shared footnote string for classical equivalence region
.eq_classical_region_footnote <- function(low, high, boundstype, mu = NULL) {
  scale_txt <- if (identical(boundstype, "raw")) "raw" else "Cohen's d"
  if (!is.null(mu) && identical(boundstype, "raw")) {
    sprintf(
      "Equivalence region spans [%s, %s] on the %s scale (test value = %s).",
      .eq_format_bound(low), .eq_format_bound(high), scale_txt, format(mu, trim = TRUE)
    )
  } else {
    sprintf(
      "Equivalence region spans [%s, %s] on the %s scale.",
      .eq_format_bound(low), .eq_format_bound(high), scale_txt
    )
  }
}
