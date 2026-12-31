# Classical TOST Equivalence T-Tests (`Independent`, `Paired`, `OneSample`)
# Powered by `TOSTER::t_TOST(..., bias_correction = TRUE, smd_ci = "goulet")`
# with per-variable / per-pair content-addressed step caching (`jasp_step(cache = "auto")`).

# ---- Cached Per-Variable / Per-Pair TOSTER Steps ----------------------------

.tost_extract_scalars <- function(res) {
  list(
    t_test        = as.numeric(res$TOST$t[1L]),
    df_test       = as.numeric(res$TOST$df[1L]),
    p_test        = as.numeric(res$TOST$p.value[1L]),
    # TOSTER row 2 = TOST Lower (tests lower bound), row 3 = TOST Upper (tests upper bound)
    t_lower       = as.numeric(res$TOST$t[2L]),
    df_lower      = as.numeric(res$TOST$df[2L]),
    p_lower       = as.numeric(res$TOST$p.value[2L]),
    t_upper       = as.numeric(res$TOST$t[3L]),
    df_upper      = as.numeric(res$TOST$df[3L]),
    p_upper       = as.numeric(res$TOST$p.value[3L]),
    low_raw       = as.numeric(res$eqb$low_eq[1L]),
    high_raw      = as.numeric(res$eqb$high_eq[1L]),
    low_cohen     = as.numeric(res$eqb$low_eq[2L]),
    high_cohen    = as.numeric(res$eqb$high_eq[2L]),
    est_raw       = as.numeric(res$effsize$estimate[1L]),
    ci_low_raw    = as.numeric(res$effsize$lower.ci[1L]),
    ci_high_raw   = as.numeric(res$effsize$upper.ci[1L]),
    est_cohen     = as.numeric(res$effsize$estimate[2L]),
    ci_low_cohen  = as.numeric(res$effsize$lower.ci[2L]),
    ci_high_cohen = as.numeric(res$effsize$upper.ci[2L]),
    smd_label     = as.character(res$smd$smd_label %||% "Cohen's d")[1L]
  )
}

.tost_run <- function(...) {
  .tost_extract_scalars(
    jaspNg::jasp_with_sandbox_guards(
      TOSTER::t_TOST(..., bias_correction = TRUE, smd_ci = "goulet"),
      quiet = TRUE
    )
  )
}

.tost_ind_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(g1, g2, var_equal, low_eq, high_eq, eqbound_type, alpha) {
    .tost_run(
      x = g1, y = g2, paired = FALSE, var.equal = isTRUE(var_equal),
      low_eqbound = low_eq, high_eqbound = high_eq, eqbound_type = eqbound_type, alpha = alpha
    )
  }

.tost_paired_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, y, low_eq, high_eq, eqbound_type, alpha) {
    .tost_run(
      x = x, y = y, paired = TRUE,
      low_eqbound = low_eq, high_eqbound = high_eq, eqbound_type = eqbound_type, alpha = alpha
    )
  }

.tost_one_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, mu, low_eq, high_eq, eqbound_type, alpha) {
    .tost_run(
      x = x, mu = mu,
      low_eqbound = low_eq, high_eqbound = high_eq, eqbound_type = eqbound_type, alpha = alpha
    )
  }

# ---- Shared Classical Table & Plot Builders ---------------------------------

.eq_tost_main_cols <- function(paired = FALSE) {
  c(
    .eq_key_columns(paired = paired, combine_above = !isTRUE(paired)),
    list(
      jaspNg::jasp_column("statistic", "Statistic", type = "string"),
      jaspNg::jasp_column("t",         "t",         type = "number"),
      jaspNg::jasp_column("df",        "df",        type = "number"),
      jaspNg::jasp_column("p",         "p",         type = "pvalue")
    )
  )
}

.eq_tost_bounds_cols <- function(alpha, paired = FALSE) {
  ot <- .eq_bounds_ci_overtitle(alpha)
  c(
    .eq_key_columns(paired = paired, combine_above = TRUE),
    list(
      jaspNg::jasp_column("statistic", if (isTRUE(paired)) "Statistic" else "Bounds type", type = "string"),
      jaspNg::jasp_column("low",       "Low",   type = "number"),
      jaspNg::jasp_column("high",      "High",  type = "number"),
      jaspNg::jasp_column("lower",     "Lower", type = "number", overtitle = ot),
      jaspNg::jasp_column("upper",     "Upper", type = "number", overtitle = ot)
    )
  )
}

.eq_emit_bounds_plots <- function(report, plot_items, opts, raw_suffix = "Raw difference", ref_raw = 0.0) {
  ci_level <- 1.0 - 2.0 * opts$alpha
  is_raw <- identical(opts$boundstype, "raw")
  for (it in plot_items) {
    res <- it$res
    if (is_raw) {
      est <- res$est_raw; lo_b <- res$low_raw; hi_b <- res$high_raw
      ci_lo <- res$ci_low_raw; ci_hi <- res$ci_high_raw
      y_lbl <- sprintf("%s (%s)", it$label, raw_suffix)
      ref_v <- ref_raw
    } else {
      est <- res$est_cohen; lo_b <- res$low_cohen; hi_b <- res$high_cohen
      ci_lo <- res$ci_low_cohen; ci_hi <- res$ci_high_cohen
      y_lbl <- sprintf("%s (Cohen's d)", it$label)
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
      jaspNg::jasp_safe_slug_id("plots/bounds", it$label, idx = it$idx),
      sprintf("Equivalence Bounds Plot \u2014 %s", it$label),
      spec,
      width = opts$plot_width, height = opts$plot_height
    )
  }
}

.eq_run_classical_tost <- function(mode = c("independent", "paired", "one_sample"), data, opts) {
  mode <- match.arg(mode)
  paired <- identical(mode, "paired")
  cfg <- switch(
    mode,
    independent = list(
      pfx = "equivalence_ind", main_title = "Equivalence Independent Samples T-Test",
      hint_title = "Waiting for variables",
      hint_msg = "Select at least one dependent variable and a grouping variable with 2 levels to run the analysis."
    ),
    paired = list(
      pfx = "equivalence_paired", main_title = "Equivalence Paired Samples T-Test",
      hint_title = "Waiting for variable pairs",
      hint_msg = "Select at least one variable pair to run the analysis."
    ),
    one_sample = list(
      pfx = "equivalence_one", main_title = "Equivalence One Sample T-Test",
      hint_title = "Waiting for variables",
      hint_msg = "Select at least one variable to run the analysis."
    )
  )

  report <- jaspNg::jasp_report()
  main_cols   <- .eq_tost_main_cols(paired = paired)
  bounds_cols <- .eq_tost_bounds_cols(opts$alpha, paired = paired)

  items <- if (paired) .eq_valid_pairs(opts$pairs) else as.list(opts$variables)
  missing_grp <- identical(mode, "independent") && (is.null(opts$grouping_variable) || !nzchar(opts$grouping_variable))
  if (length(items) == 0L || missing_grp) {
    report$table(paste0(cfg$pfx, "_main"), cfg$main_title, main_cols, rows = list())
    report$table(paste0(cfg$pfx, "_bounds"), "Equivalence Bounds", bounds_cols, rows = list())
    report$callout("setup_hint", cfg$hint_msg, level = "info", title = cfg$hint_title)
    return(report)
  }

  bnds <- .eq_resolve_bounds(opts)
  eqb_type <- if (identical(opts$boundstype, "raw")) "raw" else "SMD"
  grp_info <- if (identical(mode, "independent")) .eq_check_two_level_group(data, opts$grouping_variable) else NULL
  all_vars <- if (paired) unique(unlist(items, use.names = FALSE)) else opts$variables
  ctx <- .eq_prepare_context(
    data, all_vars, opts$missing_values,
    extra_cols = if (identical(mode, "independent")) opts$grouping_variable else NULL,
    min_listwise_vars = if (paired) 3L else 2L
  )

  main_rows <- list(); main_fns <- list()
  bounds_rows <- list(); bounds_fns <- list()
  desc_rows <- list(); desc_fns <- list()
  plot_items <- list()

  append_error <- function(idx, key, label, msg, add_desc = FALSE) {
    r_m <- length(main_rows)
    main_rows[[r_m + 1L]] <<- c(key, list(statistic = NaN, t = NULL, df = NULL, p = NULL))
    main_fns[[length(main_fns) + 1L]] <<- jaspNg::jasp_footnote(
      jaspNg::jasp_safe_slug_id("fn_err_m", label, idx = idx), msg, row = r_m, col = "statistic"
    )
    r_b <- length(bounds_rows)
    bounds_rows[[r_b + 1L]] <<- c(key, list(statistic = NaN, low = NULL, high = NULL, lower = NULL, upper = NULL))
    bounds_fns[[length(bounds_fns) + 1L]] <<- jaspNg::jasp_footnote(
      jaspNg::jasp_safe_slug_id("fn_err_b", label, idx = idx), msg, row = r_b, col = "statistic"
    )
    if (isTRUE(add_desc) && isTRUE(opts$descriptives) && !paired) {
      r_d <- length(desc_rows)
      de <- .eq_desc_error_entry(mode, label, msg, r_d, idx, bayesian = FALSE)
      desc_rows[[r_d + 1L]] <<- de$row
      desc_fns[[length(desc_fns) + 1L]] <<- de$fn
    }
  }

  for (idx in seq_along(items)) {
    ex <- .eq_extract_item(mode, data, items[[idx]], opts, ctx, grp_info)
    label <- ex$label; key_first <- ex$key_first; key_cont <- ex$key_cont; ext <- ex$ext

    if (!isTRUE(ext$ok)) {
      append_error(idx, key_first, label, ext$error, add_desc = TRUE)
      next
    }

    res <- tryCatch(
      switch(
        mode,
        independent = .tost_ind_step(ext$x1, ext$x2, identical(opts$tests, "students"), bnds$low, bnds$high, eqb_type, opts$alpha),
        paired      = .tost_paired_step(ext$x1, ext$x2, bnds$low, bnds$high, eqb_type, opts$alpha),
        one_sample  = .tost_one_step(ext$x, opts$mu, bnds$low, bnds$high, eqb_type, opts$alpha)
      ),
      error = function(e) list(.err = conditionMessage(e))
    )
    if (!is.null(res$.err)) {
      append_error(idx, key_first, label, res$.err, add_desc = FALSE)
      next
    }

    main_rows <- c(main_rows, list(
      c(key_first, list(statistic = "T-Test",      t = jaspNg::jasp_cell_num(res$t_test),  df = jaspNg::jasp_cell_num(res$df_test),  p = jaspNg::jasp_cell_num(res$p_test))),
      c(key_cont,  list(statistic = "Upper bound", t = jaspNg::jasp_cell_num(res$t_upper), df = jaspNg::jasp_cell_num(res$df_upper), p = jaspNg::jasp_cell_num(res$p_upper))),
      c(key_cont,  list(statistic = "Lower bound", t = jaspNg::jasp_cell_num(res$t_lower), df = jaspNg::jasp_cell_num(res$df_lower), p = jaspNg::jasp_cell_num(res$p_lower)))
    ))
    bounds_rows <- c(bounds_rows, list(
      c(key_first, list(statistic = "Cohen's d", low = jaspNg::jasp_cell_num(res$low_cohen), high = jaspNg::jasp_cell_num(res$high_cohen), lower = jaspNg::jasp_cell_num(res$ci_low_cohen), upper = jaspNg::jasp_cell_num(res$ci_high_cohen))),
      c(key_first, list(statistic = "Raw",       low = jaspNg::jasp_cell_num(res$low_raw),   high = jaspNg::jasp_cell_num(res$high_raw),   lower = jaspNg::jasp_cell_num(res$ci_low_raw),   upper = jaspNg::jasp_cell_num(res$ci_high_raw)))
    ))

    if (isTRUE(opts$descriptives) && !paired) {
      if (identical(mode, "independent")) {
        desc_rows <- c(desc_rows, list(
          list(variable = label, level = ext$level1, N = jaspNg::jasp_cell_int(ext$n1), mean = jaspNg::jasp_cell_num(ext$mean1), sd = jaspNg::jasp_cell_num(ext$sd1), se = jaspNg::jasp_cell_num(ext$se1)),
          list(variable = label, level = ext$level2, N = jaspNg::jasp_cell_int(ext$n2), mean = jaspNg::jasp_cell_num(ext$mean2), sd = jaspNg::jasp_cell_num(ext$sd2), se = jaspNg::jasp_cell_num(ext$se2))
        ))
      } else {
        desc_rows[[length(desc_rows) + 1L]] <- list(
          variable = label, N = jaspNg::jasp_cell_int(ext$n), mean = jaspNg::jasp_cell_num(ext$mean), sd = jaspNg::jasp_cell_num(ext$sd), se = jaspNg::jasp_cell_num(ext$se)
        )
      }
    }
    plot_items[[length(plot_items) + 1L]] <- list(idx = idx, label = label, res = res)
  }

  if (identical(mode, "independent")) {
    test_lbl <- if (identical(opts$tests, "students")) "Student" else "Welch"
    main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
      "fn_test_type", sprintf("%s t-test. Group contrast: %s - %s.", test_lbl, grp_info$levels[1L], grp_info$levels[2L])
    )
  } else if (identical(mode, "one_sample")) {
    main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
      "fn_mu", sprintf("For the Student t-test, the alternative hypothesis specifies that the mean is different from %s.", format(opts$mu, trim = TRUE))
    )
  }
  main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
    "fn_region",
    .eq_classical_region_footnote(bnds$low, bnds$high, opts$boundstype, mu = if (identical(mode, "one_sample")) opts$mu else NULL)
  )

  report$table(paste0(cfg$pfx, "_main"), cfg$main_title, main_cols, rows = main_rows, footnotes = main_fns)
  report$table(paste0(cfg$pfx, "_bounds"), "Equivalence Bounds", bounds_cols, rows = bounds_rows, footnotes = bounds_fns)

  if (isTRUE(opts$descriptives)) {
    if (paired) desc_rows <- .eq_paired_descriptives_rows(data, all_vars, ctx, bayesian = FALSE)
    report$table(
      paste0(cfg$pfx, "_descriptives"), "Descriptives",
      columns = .eq_descriptives_cols(mode, bayesian = FALSE),
      rows = desc_rows,
      footnotes = if (paired) NULL else desc_fns
    )
  }

  if (isTRUE(opts$equivalenceboundsplot)) {
    .eq_emit_bounds_plots(
      report, plot_items, opts,
      raw_suffix = if (identical(mode, "one_sample")) "Raw mean" else "Raw difference",
      ref_raw    = if (identical(mode, "one_sample")) opts$mu else 0.0
    )
  }

  report
}

# ---- Exported Classical Equivalence Analyses --------------------------------

#' Classical Equivalence Independent Samples T-Test (Student & Welch TOST).
#' @export
EquivalenceIndependentSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalenceIndependentSamplesTTest",
  options = EquivalenceIndependentOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .eq_run_classical_tost("independent", data, opts)
}

#' Classical Equivalence Paired Samples T-Test (TOST).
#' @export
EquivalencePairedSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalencePairedSamplesTTest",
  options = EquivalencePairedOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .eq_run_classical_tost("paired", data, opts)
}

#' Classical Equivalence One Sample T-Test (TOST).
#' @export
EquivalenceOneSampleTTest <- jaspNg::jasp_analysis(
  "EquivalenceOneSampleTTest",
  options = EquivalenceOneSampleOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .eq_run_classical_tost("one_sample", data, opts)
}
