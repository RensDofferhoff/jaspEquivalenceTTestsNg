# Classical TOST Equivalence T-Tests (`Independent`, `Paired`, `OneSample`)
# Powered by `TOSTER::t_TOST(..., bias_correction = TRUE, smd_ci = "goulet")`
# with per-variable / per-pair content-addressed step caching (`jasp_step(cache = "auto")`).

# ---- Cached Per-Variable / Per-Pair TOSTER Steps ----------------------------

.tost_extract_scalars <- function(res) {
  list(
    t_test       = as.numeric(res$TOST$t[1L]),
    df_test      = as.numeric(res$TOST$df[1L]),
    p_test       = as.numeric(res$TOST$p.value[1L]),
    # TOSTER row 2 = TOST Lower (tests lower bound), row 3 = TOST Upper (tests upper bound)
    t_lower      = as.numeric(res$TOST$t[2L]),
    df_lower     = as.numeric(res$TOST$df[2L]),
    p_lower      = as.numeric(res$TOST$p.value[2L]),
    t_upper      = as.numeric(res$TOST$t[3L]),
    df_upper     = as.numeric(res$TOST$df[3L]),
    p_upper      = as.numeric(res$TOST$p.value[3L]),
    low_raw      = as.numeric(res$eqb$low_eq[1L]),
    high_raw     = as.numeric(res$eqb$high_eq[1L]),
    low_cohen    = as.numeric(res$eqb$low_eq[2L]),
    high_cohen   = as.numeric(res$eqb$high_eq[2L]),
    est_raw      = as.numeric(res$effsize$estimate[1L]),
    ci_low_raw   = as.numeric(res$effsize$lower.ci[1L]),
    ci_high_raw  = as.numeric(res$effsize$upper.ci[1L]),
    est_cohen    = as.numeric(res$effsize$estimate[2L]),
    ci_low_cohen = as.numeric(res$effsize$lower.ci[2L]),
    ci_high_cohen = as.numeric(res$effsize$upper.ci[2L]),
    smd_label    = as.character(res$smd$smd_label %||% "Cohen's d")[1L]
  )
}

.tost_ind_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(g1, g2, var_equal, low_eq, high_eq, eqbound_type, alpha) {
    res <- .with_null_device(suppressMessages(
      TOSTER::t_TOST(
        x               = g1,
        y               = g2,
        paired          = FALSE,
        var.equal       = isTRUE(var_equal),
        low_eqbound     = low_eq,
        high_eqbound    = high_eq,
        eqbound_type    = eqbound_type,
        alpha           = alpha,
        bias_correction = TRUE,
        smd_ci          = "goulet"
      )
    ))
    .tost_extract_scalars(res)
  }

.tost_paired_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, y, low_eq, high_eq, eqbound_type, alpha) {
    res <- .with_null_device(suppressMessages(
      TOSTER::t_TOST(
        x               = x,
        y               = y,
        paired          = TRUE,
        low_eqbound     = low_eq,
        high_eqbound    = high_eq,
        eqbound_type    = eqbound_type,
        alpha           = alpha,
        bias_correction = TRUE,
        smd_ci          = "goulet"
      )
    ))
    .tost_extract_scalars(res)
  }

.tost_one_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, mu, low_eq, high_eq, eqbound_type, alpha) {
    res <- .with_null_device(suppressMessages(
      TOSTER::t_TOST(
        x               = x,
        mu              = mu,
        low_eqbound     = low_eq,
        high_eqbound    = high_eq,
        eqbound_type    = eqbound_type,
        alpha           = alpha,
        bias_correction = TRUE,
        smd_ci          = "goulet"
      )
    ))
    .tost_extract_scalars(res)
  }

# ---- Shared Classical Table Columns -----------------------------------------

.eq_tost_main_cols <- function(paired = FALSE) {
  if (isTRUE(paired)) {
    list(
      jaspNg::jasp_column("variable1", " ",         type = "string"),
      jaspNg::jasp_column("separator", " ",         type = "string"),
      jaspNg::jasp_column("variable2", " ",         type = "string"),
      jaspNg::jasp_column("statistic", "Statistic", type = "string"),
      jaspNg::jasp_column("t",         "t",         type = "number"),
      jaspNg::jasp_column("df",        "df",        type = "number"),
      jaspNg::jasp_column("p",         "p",         type = "pvalue")
    )
  } else {
    list(
      jaspNg::jasp_column("variable",  " ",         type = "string", combine_above = TRUE),
      jaspNg::jasp_column("statistic", "Statistic", type = "string"),
      jaspNg::jasp_column("t",         "t",         type = "number"),
      jaspNg::jasp_column("df",        "df",        type = "number"),
      jaspNg::jasp_column("p",         "p",         type = "pvalue")
    )
  }
}

.eq_tost_bounds_cols <- function(alpha, paired = FALSE) {
  ot <- .eq_bounds_ci_overtitle(alpha)
  if (isTRUE(paired)) {
    list(
      jaspNg::jasp_column("variable1", " ",         type = "string", combine_above = TRUE),
      jaspNg::jasp_column("separator", " ",         type = "string", combine_above = TRUE),
      jaspNg::jasp_column("variable2", " ",         type = "string", combine_above = TRUE),
      jaspNg::jasp_column("statistic", "Statistic", type = "string"),
      jaspNg::jasp_column("low",       "Low",       type = "number"),
      jaspNg::jasp_column("high",      "High",      type = "number"),
      jaspNg::jasp_column("lower",     "Lower",     type = "number", overtitle = ot),
      jaspNg::jasp_column("upper",     "Upper",     type = "number", overtitle = ot)
    )
  } else {
    list(
      jaspNg::jasp_column("variable",  " ",           type = "string", combine_above = TRUE),
      jaspNg::jasp_column("statistic", "Bounds type", type = "string"),
      jaspNg::jasp_column("low",       "Low",         type = "number"),
      jaspNg::jasp_column("high",      "High",        type = "number"),
      jaspNg::jasp_column("lower",     "Lower",       type = "number", overtitle = ot),
      jaspNg::jasp_column("upper",     "Upper",       type = "number", overtitle = ot)
    )
  }
}

# ---- 1. Equivalence Independent Samples T-Test ------------------------------

#' Classical Equivalence Independent Samples T-Test (Student & Welch TOST).
#' @export
EquivalenceIndependentSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalenceIndependentSamplesTTest",
  options = EquivalenceIndependentOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  main_cols   <- .eq_tost_main_cols(paired = FALSE)
  bounds_cols <- .eq_tost_bounds_cols(opts$alpha, paired = FALSE)

  vars <- opts$variables
  grp  <- opts$grouping_variable
  if (length(vars) == 0L || is.null(grp) || !nzchar(grp)) {
    report$table("equivalence_ind_main", "Equivalence Independent Samples T-Test", main_cols, rows = list())
    report$table("equivalence_ind_bounds", "Equivalence Bounds", bounds_cols, rows = list())
    report$callout(
      "setup_hint",
      "Select at least one dependent variable and a grouping variable with 2 levels to run the analysis.",
      level = "info",
      title = "Waiting for variables"
    )
    return(report)
  }

  bnds <- .eq_resolve_classical_bounds(opts)
  grp_info <- .eq_check_two_level_group(data, grp)
  lvls <- grp_info$levels
  disp_grp <- grp_info$display
  col_display_map <- stats::setNames(
    vapply(vars, function(v) data$display_name(v), character(1L)),
    vars
  )

  use_listwise <- identical(opts$missing_values, "excludeListwise") && length(vars) > 1L
  listwise_cols <- if (use_listwise) unique(vars) else NULL
  full_df <- if (use_listwise) data$select(unique(c(vars, grp)))$to_data_frame() else NULL

  var_equal <- identical(opts$tests, "students")
  eqb_type  <- if (identical(opts$boundstype, "raw")) "raw" else "SMD"

  main_rows   <- list()
  main_fns    <- list()
  bounds_rows <- list()
  bounds_fns  <- list()
  desc_rows   <- list()
  desc_fns    <- list()
  plot_items  <- list()

  for (idx in seq_along(vars)) {
    var <- vars[[idx]]
    disp_var <- col_display_map[[var]]
    v_df <- if (!is.null(full_df)) full_df else data$select(unique(c(var, grp)))$to_data_frame()
    ext <- .eq_extract_independent(
      v_df, var, disp_var, grp, disp_grp, lvls,
      listwise_cols = listwise_cols, col_display_map = col_display_map
    )

    if (!isTRUE(ext$ok)) {
      msg <- ext$error
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable = disp_var, statistic = NaN, t = NA_real_, df = NA_real_, p = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      r_b <- length(bounds_rows)
      bounds_rows[[r_b + 1L]] <- list(variable = disp_var, statistic = NaN, low = NA_real_, high = NA_real_, lower = NA_real_, upper = NA_real_)
      bounds_fns[[length(bounds_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_b", disp_var, idx = idx), msg, row = r_b, col = "statistic"
      )
      if (isTRUE(opts$descriptives)) {
        r_d <- length(desc_rows)
        desc_rows[[r_d + 1L]] <- list(variable = disp_var, level = NaN, N = NA_integer_, mean = NA_real_, sd = NA_real_, se = NA_real_)
        desc_fns[[length(desc_fns) + 1L]] <- jaspNg::jasp_footnote(
          jaspNg::jasp_safe_slug_id("fn_err_d", disp_var, idx = idx), msg, row = r_d, col = "level"
        )
      }
      next
    }

    res <- tryCatch(
      .tost_ind_step(ext$x1, ext$x2, var_equal, bnds$low, bnds$high, eqb_type, opts$alpha),
      error = function(e) list(.err = conditionMessage(e))
    )
    if (!is.null(res$.err)) {
      msg <- res$.err
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable = disp_var, statistic = NaN, t = NA_real_, df = NA_real_, p = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      r_b <- length(bounds_rows)
      bounds_rows[[r_b + 1L]] <- list(variable = disp_var, statistic = NaN, low = NA_real_, high = NA_real_, lower = NA_real_, upper = NA_real_)
      bounds_fns[[length(bounds_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_b", disp_var, idx = idx), msg, row = r_b, col = "statistic"
      )
      next
    }

    main_rows <- c(main_rows, list(
      list(variable = disp_var, statistic = "T-Test",      t = res$t_test,  df = res$df_test,  p = res$p_test),
      list(variable = disp_var, statistic = "Upper bound", t = res$t_upper, df = res$df_upper, p = res$p_upper),
      list(variable = disp_var, statistic = "Lower bound", t = res$t_lower, df = res$df_lower, p = res$p_lower)
    ))
    bounds_rows <- c(bounds_rows, list(
      list(variable = disp_var, statistic = "Cohen's d", low = res$low_cohen, high = res$high_cohen, lower = res$ci_low_cohen, upper = res$ci_high_cohen),
      list(variable = disp_var, statistic = "Raw",       low = res$low_raw,   high = res$high_raw,   lower = res$ci_low_raw,   upper = res$ci_high_raw)
    ))
    if (isTRUE(opts$descriptives)) {
      desc_rows <- c(desc_rows, list(
        list(variable = disp_var, level = ext$level1, N = as.integer(ext$n1), mean = ext$mean1, sd = ext$sd1, se = ext$se1),
        list(variable = disp_var, level = ext$level2, N = as.integer(ext$n2), mean = ext$mean2, sd = ext$sd2, se = ext$se2)
      ))
    }
    plot_items[[length(plot_items) + 1L]] <- list(idx = idx, disp_var = disp_var, res = res)
  }

  test_lbl <- if (isTRUE(var_equal)) "Student" else "Welch"
  main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
    "fn_test_type", sprintf("%s t-test. Group contrast: %s - %s.", test_lbl, lvls[1L], lvls[2L])
  )
  main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
    "fn_region", .eq_classical_region_footnote(bnds$low, bnds$high, opts$boundstype)
  )

  report$table("equivalence_ind_main", "Equivalence Independent Samples T-Test", main_cols, rows = main_rows, footnotes = main_fns)
  report$table("equivalence_ind_bounds", "Equivalence Bounds", bounds_cols, rows = bounds_rows, footnotes = bounds_fns)

  if (isTRUE(opts$descriptives)) {
    report$table(
      "equivalence_ind_descriptives",
      "Descriptives",
      columns = list(
        jaspNg::jasp_column("variable", " ",     type = "string", combine_above = TRUE),
        jaspNg::jasp_column("level",    "Group", type = "string"),
        jaspNg::jasp_column("N",        "N",     type = "int"),
        jaspNg::jasp_column("mean",     "Mean",  type = "number"),
        jaspNg::jasp_column("sd",       "SD",    type = "number"),
        jaspNg::jasp_column("se",       "SE",    type = "number")
      ),
      rows = desc_rows,
      footnotes = desc_fns
    )
  }

  if (isTRUE(opts$equivalenceboundsplot)) {
    ci_level <- 1.0 - 2.0 * opts$alpha
    for (it in plot_items) {
      res <- it$res
      if (identical(opts$boundstype, "raw")) {
        est <- res$est_raw; lo_b <- res$low_raw; hi_b <- res$high_raw
        ci_lo <- res$ci_low_raw; ci_hi <- res$ci_high_raw
        y_lbl <- sprintf("%s (Raw difference)", it$disp_var)
      } else {
        est <- res$est_cohen; lo_b <- res$low_cohen; hi_b <- res$high_cohen
        ci_lo <- res$ci_low_cohen; ci_hi <- res$ci_high_cohen
        y_lbl <- sprintf("%s (Cohen's d)", it$disp_var)
      }
      if (!is.finite(ci_lo) || !is.finite(ci_hi)) next
      spec <- .plot_equivalence_bounds(
        estimate = est, ci_lower = ci_lo, ci_upper = ci_hi,
        low_bound = lo_b, high_bound = hi_b,
        ci_level = ci_level, y_label = y_lbl, reference_value = 0.0,
        width = opts$plot_width, height = opts$plot_height
      )
      report$plot(
        jaspNg::jasp_safe_slug_id("plots/bounds", it$disp_var, idx = it$idx),
        sprintf("Equivalence Bounds Plot \u2014 %s", it$disp_var),
        spec,
        width = opts$plot_width, height = opts$plot_height
      )
    }
  }

  report
}

# ---- 2. Equivalence Paired Samples T-Test -----------------------------------

#' Classical Equivalence Paired Samples T-Test (TOST).
#' @export
EquivalencePairedSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalencePairedSamplesTTest",
  options = EquivalencePairedOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  main_cols   <- .eq_tost_main_cols(paired = TRUE)
  bounds_cols <- .eq_tost_bounds_cols(opts$alpha, paired = TRUE)

  valid_pairs <- .eq_valid_pairs(opts$pairs)
  if (length(valid_pairs) == 0L) {
    report$table("equivalence_paired_main", "Equivalence Paired Samples T-Test", main_cols, rows = list())
    report$table("equivalence_paired_bounds", "Equivalence Bounds", bounds_cols, rows = list())
    report$callout(
      "setup_hint",
      "Select at least one variable pair to run the analysis.",
      level = "info",
      title = "Waiting for variable pairs"
    )
    return(report)
  }

  bnds <- .eq_resolve_classical_bounds(opts)
  all_vars <- unique(unlist(valid_pairs, use.names = FALSE))
  col_display_map <- stats::setNames(
    vapply(all_vars, function(v) data$display_name(v), character(1L)),
    all_vars
  )
  use_listwise <- identical(opts$missing_values, "excludeListwise") && length(all_vars) > 2L
  listwise_cols <- if (use_listwise) all_vars else NULL
  full_df <- if (use_listwise) data$select(all_vars)$to_data_frame() else NULL

  eqb_type <- if (identical(opts$boundstype, "raw")) "raw" else "SMD"

  main_rows   <- list()
  main_fns    <- list()
  bounds_rows <- list()
  bounds_fns  <- list()
  plot_items  <- list()

  for (idx in seq_along(valid_pairs)) {
    p <- valid_pairs[[idx]]
    v1 <- p[1L]; v2 <- p[2L]
    d1 <- col_display_map[[v1]]; d2 <- col_display_map[[v2]]
    pair_lbl <- sprintf("%s - %s", d1, d2)

    p_df <- if (!is.null(full_df)) full_df else data$select(unique(c(v1, v2)))$to_data_frame()
    ext <- .eq_extract_paired(
      p_df, v1, v2, d1, d2,
      listwise_cols = listwise_cols, col_display_map = col_display_map
    )

    if (!isTRUE(ext$ok)) {
      msg <- ext$error
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable1 = d1, separator = "-", variable2 = d2, statistic = NaN, t = NA_real_, df = NA_real_, p = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", pair_lbl, idx = idx), msg, row = r_m, col = "statistic"
      )
      r_b <- length(bounds_rows)
      bounds_rows[[r_b + 1L]] <- list(variable1 = d1, separator = "-", variable2 = d2, statistic = NaN, low = NA_real_, high = NA_real_, lower = NA_real_, upper = NA_real_)
      bounds_fns[[length(bounds_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_b", pair_lbl, idx = idx), msg, row = r_b, col = "statistic"
      )
      next
    }

    res <- tryCatch(
      .tost_paired_step(ext$x1, ext$x2, bnds$low, bnds$high, eqb_type, opts$alpha),
      error = function(e) list(.err = conditionMessage(e))
    )
    if (!is.null(res$.err)) {
      msg <- res$.err
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable1 = d1, separator = "-", variable2 = d2, statistic = NaN, t = NA_real_, df = NA_real_, p = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", pair_lbl, idx = idx), msg, row = r_m, col = "statistic"
      )
      r_b <- length(bounds_rows)
      bounds_rows[[r_b + 1L]] <- list(variable1 = d1, separator = "-", variable2 = d2, statistic = NaN, low = NA_real_, high = NA_real_, lower = NA_real_, upper = NA_real_)
      bounds_fns[[length(bounds_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_b", pair_lbl, idx = idx), msg, row = r_b, col = "statistic"
      )
      next
    }

    main_rows <- c(main_rows, list(
      list(variable1 = d1, separator = "-", variable2 = d2, statistic = "T-Test",      t = res$t_test,  df = res$df_test,  p = res$p_test),
      list(variable1 = "", separator = "",  variable2 = "", statistic = "Upper bound", t = res$t_upper, df = res$df_upper, p = res$p_upper),
      list(variable1 = "", separator = "",  variable2 = "", statistic = "Lower bound", t = res$t_lower, df = res$df_lower, p = res$p_lower)
    ))
    bounds_rows <- c(bounds_rows, list(
      list(variable1 = d1, separator = "-", variable2 = d2, statistic = "Cohen's d", low = res$low_cohen, high = res$high_cohen, lower = res$ci_low_cohen, upper = res$ci_high_cohen),
      list(variable1 = d1, separator = "-", variable2 = d2, statistic = "Raw",       low = res$low_raw,   high = res$high_raw,   lower = res$ci_low_raw,   upper = res$ci_high_raw)
    ))
    plot_items[[length(plot_items) + 1L]] <- list(idx = idx, pair_lbl = pair_lbl, res = res)
  }

  main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
    "fn_region", .eq_classical_region_footnote(bnds$low, bnds$high, opts$boundstype)
  )

  report$table("equivalence_paired_main", "Equivalence Paired Samples T-Test", main_cols, rows = main_rows, footnotes = main_fns)
  report$table("equivalence_paired_bounds", "Equivalence Bounds", bounds_cols, rows = bounds_rows, footnotes = bounds_fns)

  if (isTRUE(opts$descriptives)) {
    desc_rows <- list()
    for (v in all_vars) {
      v_df <- if (!is.null(full_df)) full_df else data$select(v)$to_data_frame()
      keep <- if (!is.null(listwise_cols)) .eq_listwise_mask(v_df, listwise_cols) else !is.na(v_df[[v]])
      vals <- jaspNg::jasp_to_numeric(v_df[[v]][keep])
      vals <- vals[is.finite(vals)]
      ms <- jaspStatsNg::js_safe_mean_and_std(vals)
      se <- if (ms$n >= 2L && is.finite(ms$sd)) ms$sd / sqrt(ms$n) else NaN
      desc_rows[[length(desc_rows) + 1L]] <- list(
        level = col_display_map[[v]],
        N     = as.integer(ms$n),
        mean  = ms$mean,
        sd    = ms$sd,
        se    = se
      )
    }
    report$table(
      "equivalence_paired_descriptives",
      "Descriptives",
      columns = list(
        jaspNg::jasp_column("level", " ",    type = "string"),
        jaspNg::jasp_column("N",     "N",    type = "int"),
        jaspNg::jasp_column("mean",  "Mean", type = "number"),
        jaspNg::jasp_column("sd",    "SD",   type = "number"),
        jaspNg::jasp_column("se",    "SE",   type = "number")
      ),
      rows = desc_rows
    )
  }

  if (isTRUE(opts$equivalenceboundsplot)) {
    ci_level <- 1.0 - 2.0 * opts$alpha
    for (it in plot_items) {
      res <- it$res
      if (identical(opts$boundstype, "raw")) {
        est <- res$est_raw; lo_b <- res$low_raw; hi_b <- res$high_raw
        ci_lo <- res$ci_low_raw; ci_hi <- res$ci_high_raw
        y_lbl <- sprintf("%s (Raw difference)", it$pair_lbl)
      } else {
        est <- res$est_cohen; lo_b <- res$low_cohen; hi_b <- res$high_cohen
        ci_lo <- res$ci_low_cohen; ci_hi <- res$ci_high_cohen
        y_lbl <- sprintf("%s (Cohen's d)", it$pair_lbl)
      }
      if (!is.finite(ci_lo) || !is.finite(ci_hi)) next
      spec <- .plot_equivalence_bounds(
        estimate = est, ci_lower = ci_lo, ci_upper = ci_hi,
        low_bound = lo_b, high_bound = hi_b,
        ci_level = ci_level, y_label = y_lbl, reference_value = 0.0,
        width = opts$plot_width, height = opts$plot_height
      )
      report$plot(
        jaspNg::jasp_safe_slug_id("plots/bounds", it$pair_lbl, idx = it$idx),
        sprintf("Equivalence Bounds Plot \u2014 %s", it$pair_lbl),
        spec,
        width = opts$plot_width, height = opts$plot_height
      )
    }
  }

  report
}

# ---- 3. Equivalence One Sample T-Test ---------------------------------------

#' Classical Equivalence One Sample T-Test (TOST).
#' @export
EquivalenceOneSampleTTest <- jaspNg::jasp_analysis(
  "EquivalenceOneSampleTTest",
  options = EquivalenceOneSampleOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  main_cols   <- .eq_tost_main_cols(paired = FALSE)
  bounds_cols <- .eq_tost_bounds_cols(opts$alpha, paired = FALSE)

  vars <- opts$variables
  if (length(vars) == 0L) {
    report$table("equivalence_one_main", "Equivalence One Sample T-Test", main_cols, rows = list())
    report$table("equivalence_one_bounds", "Equivalence Bounds", bounds_cols, rows = list())
    report$callout(
      "setup_hint",
      "Select at least one variable to run the analysis.",
      level = "info",
      title = "Waiting for variables"
    )
    return(report)
  }

  bnds <- .eq_resolve_classical_bounds(opts)
  col_display_map <- stats::setNames(
    vapply(vars, function(v) data$display_name(v), character(1L)),
    vars
  )
  use_listwise <- identical(opts$missing_values, "excludeListwise") && length(vars) > 1L
  listwise_cols <- if (use_listwise) unique(vars) else NULL
  full_df <- if (use_listwise) data$select(unique(vars))$to_data_frame() else NULL

  eqb_type <- if (identical(opts$boundstype, "raw")) "raw" else "SMD"

  main_rows   <- list()
  main_fns    <- list()
  bounds_rows <- list()
  bounds_fns  <- list()
  desc_rows   <- list()
  desc_fns    <- list()
  plot_items  <- list()

  for (idx in seq_along(vars)) {
    var <- vars[[idx]]
    disp_var <- col_display_map[[var]]
    v_df <- if (!is.null(full_df)) full_df else data$select(var)$to_data_frame()
    ext <- .eq_extract_one_sample(
      v_df, var, disp_var,
      listwise_cols = listwise_cols, col_display_map = col_display_map
    )

    if (!isTRUE(ext$ok)) {
      msg <- ext$error
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable = disp_var, statistic = NaN, t = NA_real_, df = NA_real_, p = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      r_b <- length(bounds_rows)
      bounds_rows[[r_b + 1L]] <- list(variable = disp_var, statistic = NaN, low = NA_real_, high = NA_real_, lower = NA_real_, upper = NA_real_)
      bounds_fns[[length(bounds_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_b", disp_var, idx = idx), msg, row = r_b, col = "statistic"
      )
      if (isTRUE(opts$descriptives)) {
        r_d <- length(desc_rows)
        desc_rows[[r_d + 1L]] <- list(variable = disp_var, N = NaN, mean = NA_real_, sd = NA_real_, se = NA_real_)
        desc_fns[[length(desc_fns) + 1L]] <- jaspNg::jasp_footnote(
          jaspNg::jasp_safe_slug_id("fn_err_d", disp_var, idx = idx), msg, row = r_d, col = "N"
        )
      }
      next
    }

    res <- tryCatch(
      .tost_one_step(ext$x, opts$mu, bnds$low, bnds$high, eqb_type, opts$alpha),
      error = function(e) list(.err = conditionMessage(e))
    )
    if (!is.null(res$.err)) {
      msg <- res$.err
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable = disp_var, statistic = NaN, t = NA_real_, df = NA_real_, p = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      r_b <- length(bounds_rows)
      bounds_rows[[r_b + 1L]] <- list(variable = disp_var, statistic = NaN, low = NA_real_, high = NA_real_, lower = NA_real_, upper = NA_real_)
      bounds_fns[[length(bounds_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_b", disp_var, idx = idx), msg, row = r_b, col = "statistic"
      )
      next
    }

    main_rows <- c(main_rows, list(
      list(variable = disp_var, statistic = "T-Test",      t = res$t_test,  df = res$df_test,  p = res$p_test),
      list(variable = disp_var, statistic = "Upper bound", t = res$t_upper, df = res$df_upper, p = res$p_upper),
      list(variable = disp_var, statistic = "Lower bound", t = res$t_lower, df = res$df_lower, p = res$p_lower)
    ))
    bounds_rows <- c(bounds_rows, list(
      list(variable = disp_var, statistic = "Cohen's d", low = res$low_cohen, high = res$high_cohen, lower = res$ci_low_cohen, upper = res$ci_high_cohen),
      list(variable = disp_var, statistic = "Raw",       low = res$low_raw,   high = res$high_raw,   lower = res$ci_low_raw,   upper = res$ci_high_raw)
    ))
    if (isTRUE(opts$descriptives)) {
      desc_rows[[length(desc_rows) + 1L]] <- list(
        variable = disp_var, N = as.integer(ext$n), mean = ext$mean, sd = ext$sd, se = ext$se
      )
    }
    plot_items[[length(plot_items) + 1L]] <- list(idx = idx, disp_var = disp_var, res = res)
  }

  main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
    "fn_mu", sprintf("For the Student t-test, the alternative hypothesis specifies that the mean is different from %s.", format(opts$mu, trim = TRUE))
  )
  main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
    "fn_region", .eq_classical_region_footnote(bnds$low, bnds$high, opts$boundstype, mu = opts$mu)
  )

  report$table("equivalence_one_main", "Equivalence One Sample T-Test", main_cols, rows = main_rows, footnotes = main_fns)
  report$table("equivalence_one_bounds", "Equivalence Bounds", bounds_cols, rows = bounds_rows, footnotes = bounds_fns)

  if (isTRUE(opts$descriptives)) {
    report$table(
      "equivalence_one_descriptives",
      "Descriptives",
      columns = list(
        jaspNg::jasp_column("variable", " ",    type = "string"),
        jaspNg::jasp_column("N",        "N",    type = "int"),
        jaspNg::jasp_column("mean",     "Mean", type = "number"),
        jaspNg::jasp_column("sd",       "SD",   type = "number"),
        jaspNg::jasp_column("se",       "SE",   type = "number")
      ),
      rows = desc_rows,
      footnotes = desc_fns
    )
  }

  if (isTRUE(opts$equivalenceboundsplot)) {
    ci_level <- 1.0 - 2.0 * opts$alpha
    for (it in plot_items) {
      res <- it$res
      if (identical(opts$boundstype, "raw")) {
        est <- res$est_raw; lo_b <- res$low_raw; hi_b <- res$high_raw
        ci_lo <- res$ci_low_raw; ci_hi <- res$ci_high_raw
        y_lbl <- sprintf("%s (Raw mean)", it$disp_var)
        ref_v <- opts$mu
      } else {
        est <- res$est_cohen; lo_b <- res$low_cohen; hi_b <- res$high_cohen
        ci_lo <- res$ci_low_cohen; ci_hi <- res$ci_high_cohen
        y_lbl <- sprintf("%s (Cohen's d)", it$disp_var)
        ref_v <- 0.0
      }
      if (!is.finite(ci_lo) || !is.finite(ci_hi)) next
      spec <- .plot_equivalence_bounds(
        estimate = est, ci_lower = ci_lo, ci_upper = ci_hi,
        low_bound = lo_b, high_bound = hi_b,
        ci_level = ci_level, y_label = y_lbl, reference_value = ref_v,
        width = opts$plot_width, height = opts$plot_height
      )
      report$plot(
        jaspNg::jasp_safe_slug_id("plots/bounds", it$disp_var, idx = it$idx),
        sprintf("Equivalence Bounds Plot \u2014 %s", it$disp_var),
        spec,
        width = opts$plot_width, height = opts$plot_height
      )
    }
  }

  report
}
