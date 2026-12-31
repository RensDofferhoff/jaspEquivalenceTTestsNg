# Shared options, data extraction, validation, bounds/prior helpers, and table
# utilities for `jaspEquivalenceTTestsNg` (Classical + Bayesian Equivalence T-Tests).

`%||%` <- function(a, b) if (is.null(a)) b else a

# Format finite/infinite equivalence bounds cleanly for footnotes and prior labels.
.eq_format_bound <- function(v) {
  v <- as.numeric(v)[1L]
  if (is.infinite(v)) if (v < 0) "-\u221E" else "\u221E" else format(v, trim = TRUE)
}

.eq_format_smd <- function(v) {
  v <- as.numeric(v)[1L]
  if (is.infinite(v)) if (v < 0) "-Inf" else "Inf" else format(v, digits = 3L, trim = TRUE)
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
  c(list(pairs = jaspNg::opt_pairs(default = list())), .eq_classical_common_fields())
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
  c(list(pairs = jaspNg::opt_pairs(default = list())), .eq_bayesian_common_fields())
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

.eq_resolve_bounds <- function(opts, alt = NULL) {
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

.eq_make_prior <- function(dist, loc, sc, df = 1.0, is_default = FALSE) {
  if (identical(dist, "normal")) {
    list(
      family = "norm", is_default = is_default, location = loc, scale = sc, df = NA_real_,
      label = sprintf("Normal(%s, %s)", .eq_format_smd(loc), .eq_format_smd(sc))
    )
  } else if (identical(dist, "cauchy")) {
    list(
      family = "t", is_default = is_default, location = loc, scale = sc, df = 1.0,
      label = sprintf("Cauchy(%s, %s)", .eq_format_smd(loc), .eq_format_smd(sc))
    )
  } else {
    list(
      family = "t", is_default = is_default, location = loc, scale = sc, df = df,
      label = sprintf("t(%s, %s, df=%s)", .eq_format_smd(loc), .eq_format_smd(sc), format(df, trim = TRUE))
    )
  }
}

.eq_resolve_prior_and_bounds_smd <- function(opts, low_orig, high_orig, sd_val) {
  is_raw <- identical(opts$boundstype, "raw")
  if (is_raw && (!is.finite(sd_val) || sd_val <= 0)) {
    stop("Cannot convert raw bounds to Cohen's d scale because SD is 0 or non-finite.", call. = FALSE)
  }
  scale_div <- if (is_raw) sd_val else 1.0
  lo_smd <- if (is_raw && is.finite(low_orig))  low_orig  / sd_val else low_orig
  hi_smd <- if (is_raw && is.finite(high_orig)) high_orig / sd_val else high_orig

  if (!is_raw && identical(opts$effect_size_standardized, "default")) {
    prior <- .eq_make_prior("cauchy", 0.0, as.numeric(opts$prior_width), is_default = TRUE)
  } else {
    pfx  <- if (is_raw) "raw" else "informative"
    dist <- if (is_raw) opts$raw_effect_size else opts$informative_standardized_effect_size
    if (identical(dist, "cauchy")) {
      loc <- as.numeric(opts[[paste0(pfx, "_cauchy_location")]]) / scale_div
      sc  <- as.numeric(opts[[paste0(pfx, "_cauchy_scale")]]) / scale_div
      dfv <- 1.0
    } else if (identical(dist, "normal")) {
      loc <- as.numeric(opts[[paste0(pfx, "_normal_mean")]]) / scale_div
      sc  <- as.numeric(opts[[paste0(pfx, "_normal_std")]]) / scale_div
      dfv <- NA_real_
    } else {
      loc <- as.numeric(opts[[paste0(pfx, "_t_location")]]) / scale_div
      sc  <- as.numeric(opts[[paste0(pfx, "_t_scale")]]) / scale_div
      dfv <- as.numeric(opts[[paste0(pfx, "_t_df")]])
    }
    prior <- .eq_make_prior(dist, loc, sc, df = dfv, is_default = FALSE)
  }
  list(low_smd = lo_smd, high_smd = hi_smd, prior = prior)
}

# ---- Data Extraction & Per-Variable Validation ------------------------------

.eq_check_two_level_group <- function(data, group_col) {
  disp_grp <- data$display_name(group_col)
  gv <- data$select(group_col)$to_data_frame()[[group_col]]
  lvls <- jaspNg::jasp_factor_levels(gv, observed_only = TRUE)
  if (length(lvls) != 2L) {
    jaspNg::jasp_validation_error(
      sprintf("Grouping variable '%s' must have exactly 2 levels (found %d).", disp_grp, length(lvls)),
      option = "groupingVariable"
    )
  }
  list(levels = lvls, display = disp_grp)
}

.eq_prepare_context <- function(data, cols, missing_values, extra_cols = NULL, min_listwise_vars = 2L) {
  u_cols <- unique(cols)
  display_map <- stats::setNames(
    vapply(u_cols, function(v) data$display_name(v), character(1L)),
    u_cols
  )
  use_listwise  <- identical(missing_values, "excludeListwise") && length(u_cols) >= as.integer(min_listwise_vars)
  listwise_cols <- if (use_listwise) u_cols else NULL
  full_df       <- if (use_listwise) data$select(unique(c(u_cols, extra_cols)))$to_data_frame() else NULL
  list(display_map = display_map, listwise_cols = listwise_cols, full_df = full_df)
}

.eq_listwise_mask <- function(df, cols) {
  keep <- rep(TRUE, nrow(df))
  for (col in cols) keep <- keep & !is.na(df[[col]])
  keep
}

.eq_check_finite_cols <- function(df, cols, col_display_map = NULL, mask = NULL) {
  for (cc in cols) {
    raw_v <- if (is.null(mask)) df[[cc]] else df[[cc]][mask]
    lbl <- if (!is.null(col_display_map) && !is.null(col_display_map[[cc]])) col_display_map[[cc]] else cc
    chk <- jaspNg::jasp_coerce_numeric(raw_v, label = lbl, allow_na = TRUE, allow_inf = FALSE, error_mode = "list")
    if (!isTRUE(chk$ok)) return(list(ok = FALSE, error = chk$error))
  }
  list(ok = TRUE)
}

.eq_extract_independent <- function(df, var, disp_var, group_col, disp_grp, lvls,
                                    listwise_cols = NULL, col_display_map = NULL) {
  g_raw <- df[[group_col]]
  keep_g <- !is.na(g_raw)
  chk <- .eq_check_finite_cols(df, listwise_cols %||% var, col_display_map, mask = keep_g)
  if (!isTRUE(chk$ok)) return(chk)

  keep <- keep_g & (if (!is.null(listwise_cols)) .eq_listwise_mask(df, listwise_cols) else !is.na(df[[var]]))
  y_all <- jaspNg::jasp_to_numeric(df[[var]][keep])
  g_all <- as.character(jaspNg::jasp_to_factor(g_raw[keep], levels = lvls))
  fin <- is.finite(y_all) & !is.na(g_all)
  y_all <- y_all[fin]
  g_all <- g_all[fin]

  x1 <- y_all[g_all == lvls[1L]]
  x2 <- y_all[g_all == lvls[2L]]
  n1 <- length(x1); n2 <- length(x2)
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
    ok = TRUE, x1 = x1, x2 = x2, y_all = y_all, g_all = g_all,
    level1 = lvls[1L], level2 = lvls[2L], n1 = n1, n2 = n2,
    mean1 = ms1$mean, mean2 = ms2$mean, sd1 = ms1$sd, sd2 = ms2$sd,
    se1 = ms1$sd / sqrt(n1), se2 = ms2$sd / sqrt(n2)
  )
}

.eq_extract_one_sample <- function(df, var, disp_var, listwise_cols = NULL, col_display_map = NULL) {
  chk <- .eq_check_finite_cols(df, listwise_cols %||% var, col_display_map)
  if (!isTRUE(chk$ok)) return(chk)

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
  chk <- .eq_check_finite_cols(df, listwise_cols %||% unique(c(v1, v2)), col_display_map)
  if (!isTRUE(chk$ok)) return(chk)

  keep <- if (!is.null(listwise_cols)) .eq_listwise_mask(df, listwise_cols) else (!is.na(df[[v1]]) & !is.na(df[[v2]]))
  x1 <- jaspNg::jasp_to_numeric(df[[v1]][keep])
  x2 <- jaspNg::jasp_to_numeric(df[[v2]][keep])
  fin <- is.finite(x1) & is.finite(x2)
  x1 <- x1[fin]; x2 <- x2[fin]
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
    ok = TRUE, x1 = x1, x2 = x2, diff = diff_v, n = n,
    mean_d = ms_d$mean, sd_diff = ms_d$sd, se_diff = ms_d$sd / sqrt(n)
  )
}

.eq_extract_item <- function(mode, data, item, opts, ctx, grp_info = NULL) {
  if (identical(mode, "paired")) {
    v1 <- item[1L]; v2 <- item[2L]
    d1 <- ctx$display_map[[v1]]; d2 <- ctx$display_map[[v2]]
    p_df <- if (!is.null(ctx$full_df)) ctx$full_df else data$select(unique(c(v1, v2)))$to_data_frame()
    ext <- .eq_extract_paired(p_df, v1, v2, d1, d2, ctx$listwise_cols, ctx$display_map)
    return(list(
      label     = sprintf("%s - %s", d1, d2),
      key_first = .eq_item_key(TRUE, d1 = d1, d2 = d2),
      key_cont  = .eq_item_key(TRUE, blank = TRUE),
      ext       = ext
    ))
  }
  var <- item
  label <- ctx$display_map[[var]]
  key <- .eq_item_key(FALSE, disp_var = label)
  if (identical(mode, "independent")) {
    v_df <- if (!is.null(ctx$full_df)) ctx$full_df else data$select(unique(c(var, opts$grouping_variable)))$to_data_frame()
    ext <- .eq_extract_independent(
      v_df, var, label, opts$grouping_variable, grp_info$display, grp_info$levels,
      ctx$listwise_cols, ctx$display_map
    )
  } else {
    v_df <- if (!is.null(ctx$full_df)) ctx$full_df else data$select(var)$to_data_frame()
    ext <- .eq_extract_one_sample(v_df, var, label, ctx$listwise_cols, ctx$display_map)
  }
  list(label = label, key_first = key, key_cont = key, ext = ext)
}

.eq_desc_error_entry <- function(mode, label, msg, row_idx, idx, bayesian = FALSE) {
  ci_extra <- if (isTRUE(bayesian)) list(lowerCI = NULL, upperCI = NULL) else list()
  if (identical(mode, "independent")) {
    row <- c(list(variable = label, level = NaN, N = NULL, mean = NULL, sd = NULL, se = NULL), ci_extra)
    col <- "level"
  } else {
    row <- c(list(variable = label, N = NaN, mean = NULL, sd = NULL, se = NULL), ci_extra)
    col <- "N"
  }
  list(
    row = row,
    fn  = jaspNg::jasp_footnote(jaspNg::jasp_safe_slug_id("fn_err_d", label, idx = idx), msg, row = row_idx, col = col)
  )
}

# Overflow-safe pooled SD and Student t-statistic for independent samples.
.eq_pooled_t_and_sd <- function(n1, n2, mean1, mean2, sd1, sd2) {
  s_max <- max(abs(sd1), abs(sd2))
  if (!is.finite(s_max) || s_max <= 0) {
    stop("Pooled standard error is 0.", call. = FALSE)
  }
  u1 <- sd1 / s_max
  u2 <- sd2 / s_max
  sp <- s_max * sqrt(max(((n1 - 1) * u1^2 + (n2 - 1) * u2^2) / (n1 + n2 - 2), 0.0))
  se_diff <- sp * sqrt(1 / n1 + 1 / n2)
  if (!is.finite(se_diff) || se_diff <= 0) {
    stop("Pooled standard error is 0.", call. = FALSE)
  }
  list(t_stat = (mean1 - mean2) / se_diff, pooled_sd = sp)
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

.eq_valid_pairs <- function(pairs) {
  if (is.null(pairs) || length(pairs) == 0L) return(list())
  out <- list()
  for (p in pairs) {
    v1 <- if (length(p) >= 1L && !is.null(p[[1L]])) as.character(p[[1L]])[1L] else ""
    v2 <- if (length(p) >= 2L && !is.null(p[[2L]])) as.character(p[[2L]])[1L] else ""
    if (nzchar(v1) && nzchar(v2)) out[[length(out) + 1L]] <- c(v1, v2)
  }
  out
}

# ---- Shared Table Column & Row Helpers --------------------------------------

.eq_key_columns <- function(paired, combine_above = FALSE) {
  if (isTRUE(paired)) {
    list(
      jaspNg::jasp_column("variable1", " ", type = "string", combine_above = combine_above),
      jaspNg::jasp_column("separator", " ", type = "string", combine_above = combine_above),
      jaspNg::jasp_column("variable2", " ", type = "string", combine_above = combine_above)
    )
  } else {
    list(jaspNg::jasp_column("variable", " ", type = "string", combine_above = combine_above))
  }
}

.eq_item_key <- function(paired, disp_var = NULL, d1 = NULL, d2 = NULL, blank = FALSE) {
  if (isTRUE(paired)) {
    if (isTRUE(blank)) {
      list(variable1 = "", separator = "", variable2 = "")
    } else {
      list(variable1 = d1, separator = "-", variable2 = d2)
    }
  } else {
    list(variable = disp_var)
  }
}

.eq_descriptives_cols <- function(mode, bayesian = FALSE) {
  cols <- if (identical(mode, "independent")) {
    list(
      jaspNg::jasp_column("variable", " ",     type = "string", combine_above = TRUE),
      jaspNg::jasp_column("level",    "Group", type = "string")
    )
  } else if (identical(mode, "paired")) {
    list(jaspNg::jasp_column(if (isTRUE(bayesian)) "variable" else "level", " ", type = "string"))
  } else {
    list(jaspNg::jasp_column("variable", " ", type = "string", combine_above = isTRUE(bayesian)))
  }
  cols <- c(cols, list(
    jaspNg::jasp_column("N",    "N",    type = "int"),
    jaspNg::jasp_column("mean", "Mean", type = "number"),
    jaspNg::jasp_column("sd",   "SD",   type = "number"),
    jaspNg::jasp_column("se",   "SE",   type = "number")
  ))
  if (isTRUE(bayesian)) {
    cols <- c(cols, list(
      jaspNg::jasp_column("lowerCI", "Lower", type = "number", overtitle = "95% Credible Interval"),
      jaspNg::jasp_column("upperCI", "Upper", type = "number", overtitle = "95% Credible Interval")
    ))
  }
  cols
}

.eq_paired_descriptives_rows <- function(data, all_vars, ctx, bayesian = FALSE) {
  key_col <- if (isTRUE(bayesian)) "variable" else "level"
  lapply(all_vars, function(v) {
    v_df <- if (!is.null(ctx$full_df)) ctx$full_df else data$select(v)$to_data_frame()
    keep <- if (!is.null(ctx$listwise_cols)) .eq_listwise_mask(v_df, ctx$listwise_cols) else !is.na(v_df[[v]])
    vals <- jaspNg::jasp_to_numeric(v_df[[v]][keep])
    if (isTRUE(bayesian)) {
      s <- .eq_posterior_summary_group_mean(vals, ci_level = 0.95)
      row <- list(
        N       = jaspNg::jasp_cell_int(s$n),
        mean    = jaspNg::jasp_cell_num(s$mean),
        sd      = jaspNg::jasp_cell_num(s$sd),
        se      = jaspNg::jasp_cell_num(s$se),
        lowerCI = jaspNg::jasp_cell_num(s$ci_lo),
        upperCI = jaspNg::jasp_cell_num(s$ci_hi)
      )
    } else {
      ms <- jaspStatsNg::js_safe_mean_and_std(vals[is.finite(vals)])
      se <- if (ms$n >= 2L && is.finite(ms$sd)) ms$sd / sqrt(ms$n) else NaN
      row <- list(
        N    = jaspNg::jasp_cell_int(ms$n),
        mean = jaspNg::jasp_cell_num(ms$mean),
        sd   = jaspNg::jasp_cell_num(ms$sd),
        se   = jaspNg::jasp_cell_num(se)
      )
    }
    c(stats::setNames(list(ctx$display_map[[v]]), key_col), row)
  })
}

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
