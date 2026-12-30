# Bayesian Equivalence T-Tests (`Independent`, `Paired`, `OneSample`)
# Powered by `metaBMA::prior`, exact adaptive quadrature, and `BayesFactor::ttestBF`
# with per-variable / per-pair CAS caching and Vega-Lite v6 `jaspGraphsNg` plots.

# ---- Shared Bayesian Table & Plot Helpers -----------------------------------

.eq_bayes_main_cols <- function(bf_type, alternative, paired = FALSE) {
  bf_lbl <- jaspBayesNg::jb_bf_header(bf_type, alternative)
  if (isTRUE(paired)) {
    list(
      jaspNg::jasp_column("variable1", " ",                type = "string"),
      jaspNg::jasp_column("separator", " ",                type = "string"),
      jaspNg::jasp_column("variable2", " ",                type = "string"),
      jaspNg::jasp_column("type",      "Type",             type = "string"),
      jaspNg::jasp_column("statistic", "Model Comparison", type = "string"),
      jaspNg::jasp_column("bf",        bf_lbl,             type = "number"),
      jaspNg::jasp_column("error",     "error %",          type = "number")
    )
  } else {
    list(
      jaspNg::jasp_column("variable",  " ",                type = "string", combine_above = TRUE),
      jaspNg::jasp_column("type",      "Type",             type = "string"),
      jaspNg::jasp_column("statistic", "Model Comparison", type = "string"),
      jaspNg::jasp_column("bf",        bf_lbl,             type = "number"),
      jaspNg::jasp_column("error",     "error %",          type = "number")
    )
  }
}

.eq_bayes_main_rows <- function(res, bf_type, disp_var = NULL, d1 = NULL, d2 = NULL) {
  in_first <- bf_type %in% c("BF10", "LogBF10")
  t1 <- if (in_first) "Overlapping (inside vs. all)"     else "Overlapping (all vs. inside)"
  t2 <- if (in_first) "Overlapping (outside vs. all)"    else "Overlapping (all vs. outside)"
  t3 <- if (in_first) "Non-overlapping (inside vs. outside)" else "Non-overlapping (outside vs. inside)"

  bf1 <- jaspBayesNg::jb_recode_bf(res$bf_in_all,  bf_type, log_bf10 = res$log_bf_in_all)
  bf2 <- jaspBayesNg::jb_recode_bf(res$bf_out_all, bf_type, log_bf10 = res$log_bf_out_all)
  bf3 <- jaspBayesNg::jb_recode_bf(res$bf_in_out,  bf_type, log_bf10 = res$log_bf_in_out)

  if (!is.null(d1) && !is.null(d2)) {
    list(
      list(variable1 = d1, separator = "-", variable2 = d2, type = t1, statistic = "\u03b4 \u2208 I vs. H\u2081",        bf = bf1, error = res$error_in_all),
      list(variable1 = "", separator = "",  variable2 = "", type = t2, statistic = "\u03b4 \u2209 I vs. H\u2081",        bf = bf2, error = res$error_out_all),
      list(variable1 = "", separator = "",  variable2 = "", type = t3, statistic = "\u03b4 \u2208 I vs. \u03b4 \u2209 I", bf = bf3, error = res$error_in_out)
    )
  } else {
    list(
      list(variable = disp_var, type = t1, statistic = "\u03b4 \u2208 I vs. H\u2081",        bf = bf1, error = res$error_in_all),
      list(variable = disp_var, type = t2, statistic = "\u03b4 \u2209 I vs. H\u2081",        bf = bf2, error = res$error_out_all),
      list(variable = disp_var, type = t3, statistic = "\u03b4 \u2208 I vs. \u03b4 \u2209 I", bf = bf3, error = res$error_in_out)
    )
  }
}

.eq_bayes_table_scale_footnotes <- function(boundstype, low_orig, high_orig) {
  fns <- list()
  if (identical(boundstype, "cohensD")) {
    fns[[length(fns) + 1L]] <- jaspNg::jasp_footnote(
      "fn_interval",
      sprintf("I ranges from %s to %s on the Cohen's d scale.", .eq_format_bound(low_orig), .eq_format_bound(high_orig))
    )
  }
  fns
}

.eq_bayes_row_scale_footnotes <- function(boundstype, low_orig, high_orig, lo_smd, hi_smd,
                                          prior_label, row_idx, disp_label, idx) {
  if (!identical(boundstype, "raw")) return(list())
  list(
    jaspNg::jasp_footnote(
      jaspNg::jasp_safe_slug_id("fn_raw_int", disp_label, idx = idx),
      sprintf(
        "I ranges from %s to %s on the raw scale (corresponding to [%s, %s] on the Cohen's d scale).",
        .eq_format_bound(low_orig), .eq_format_bound(high_orig),
        .eq_format_smd(lo_smd), .eq_format_smd(hi_smd)
      ),
      row = row_idx, col = "statistic"
    ),
    jaspNg::jasp_footnote(
      jaspNg::jasp_safe_slug_id("fn_raw_prior", disp_label, idx = idx),
      sprintf("The prior distribution on the raw scale corresponds to %s on the Cohen's d scale.", prior_label),
      row = row_idx, col = "statistic"
    )
  )
}

.eq_pooled_t_and_sd <- function(n1, n2, mean1, mean2, sd1, sd2) {
  s_max <- max(abs(sd1), abs(sd2))
  if (!is.finite(s_max) || s_max <= 0) {
    stop("Pooled standard error is 0.", call. = FALSE)
  }
  u1 <- sd1 / s_max
  u2 <- sd2 / s_max
  sp2_u <- ((n1 - 1) * u1^2 + (n2 - 1) * u2^2) / (n1 + n2 - 2)
  sp <- s_max * sqrt(max(sp2_u, 0.0))
  se_diff <- sp * sqrt(1 / n1 + 1 / n2)
  if (!is.finite(se_diff) || se_diff <= 0) {
    stop("Pooled standard error is 0.", call. = FALSE)
  }
  list(t_stat = (mean1 - mean2) / se_diff, pooled_sd = sp)
}

.eq_emit_prior_posterior_plot <- function(report, plot_id, title, res, prior, sd_ref,
                                          lo_smd, hi_smd, low_orig, high_orig,
                                          boundstype, alternative, bf_type,
                                          show_additional_info, width, height) {
  if (!is.finite(res$bf_in_out) || res$bf_in_out <= 0) {
    report$callout(
      jaspNg::jasp_safe_slug_id("callout_pp", title),
      sprintf("%s: Prior and posterior plot is unavailable when the Bayes factor is 0 or Inf.", title),
      level = "info",
      title = title
    )
    return(invisible(NULL))
  }

  curve <- .eq_bayes_curve_step(
    t_val        = res$t_stat,
    n1           = res$n1,
    n2           = res$n2 %||% 0L,
    independent  = !is.null(res$n2),
    alternative  = alternative,
    prior_family = prior$family,
    prior_loc    = prior$location,
    prior_scale  = prior$scale,
    prior_df     = prior$df,
    ci_level     = 0.95
  )

  if (identical(boundstype, "raw")) {
    x_vals <- curve$x * sd_ref
    pr_y   <- curve$prior_density / sd_ref
    po_y   <- curve$posterior_density / sd_ref
    med    <- curve$median * sd_ref
    ci_lo  <- curve$ci_lower * sd_ref
    ci_hi  <- curve$ci_upper * sd_ref
    lo_b   <- low_orig
    hi_b   <- high_orig
    p_lbl  <- "Mean Difference (Raw)"
  } else {
    x_vals <- curve$x
    pr_y   <- curve$prior_density
    po_y   <- curve$posterior_density
    med    <- curve$median
    ci_lo  <- curve$ci_lower
    ci_hi  <- curve$ci_upper
    lo_b   <- lo_smd
    hi_b   <- hi_smd
    p_lbl  <- "Effect size \u03b4"
  }

  pw <- max(as.integer(width), 420L)
  ph <- as.integer(height)
  spec <- .plot_equivalence_prior_posterior(
    x                    = x_vals,
    prior_density        = pr_y,
    posterior_density    = po_y,
    lower_bound          = lo_b,
    upper_bound          = hi_b,
    bf_in_out            = res$bf_in_out,
    log_bf_in_out        = res$log_bf_in_out,
    median               = med,
    ci_lower             = ci_lo,
    ci_upper             = ci_hi,
    ci_level             = 0.95,
    prior_prob_in        = res$prior_prob_in,
    post_prob_in         = res$post_prob_in,
    parameter_label      = p_lbl,
    bf_type              = bf_type,
    show_additional_info = isTRUE(show_additional_info),
    width                = pw,
    height               = ph
  )
  report$plot(
    plot_id, title, spec,
    width = pw, height = ph + if (isTRUE(show_additional_info)) 80L else 0L
  )
}

.eq_emit_sequential_plot <- function(report, plot_id, title, opts, alternative,
                                     res, lo_smd, hi_smd,
                                     independent = FALSE,
                                     y_all = NULL, g_all = NULL, lvls = NULL,
                                     diff_vec = NULL) {
  if (identical(opts$effect_size_standardized, "informative")) {
    report$callout(
      jaspNg::jasp_safe_slug_id("callout_seq", title),
      "Sequential analysis is currently not supported for informed priors.",
      level = "info",
      title = title
    )
    return(invisible(NULL))
  }
  if (identical(opts$effect_size_standardized, "raw") || identical(opts$boundstype, "raw")) {
    report$callout(
      jaspNg::jasp_safe_slug_id("callout_seq", title),
      "Sequential analysis is currently not supported for raw scale priors.",
      level = "info",
      title = title
    )
    return(invisible(NULL))
  }
  if (!is.finite(res$bf_in_out) || res$bf_in_out <= 0) {
    report$callout(
      jaspNg::jasp_safe_slug_id("callout_seq", title),
      sprintf("%s: Sequential analysis plot is unavailable when the Bayes factor is 0 or Inf.", title),
      level = "info",
      title = title
    )
    return(invisible(NULL))
  }

  run_seq <- function(r_val, r_lbl = NULL) {
    if (isTRUE(independent)) {
      .eq_bayes_seq_ind_step(y_all, g_all, lvls, lo_smd, hi_smd, alternative, r_val, r_lbl)
    } else {
      .eq_bayes_seq_one_step(diff_vec, lo_smd, hi_smd, alternative, r_val, r_lbl)
    }
  }

  seq_user <- run_seq(opts$prior_width, NULL)
  if (length(seq_user$n) < 2L) return(invisible(NULL))

  rob_curves <- NULL
  if (isTRUE(opts$plot_sequential_analysis_robustness)) {
    rob_curves <- stats::setNames(
      list(
        run_seq(1.0,     "wide"),
        run_seq(sqrt(2), "ultrawide")
      ),
      c("Wide (r = 1)", "Ultrawide (r = \u221a2)")
    )
  }

  pw <- max(as.integer(opts$plot_width), 420L)
  ph <- as.integer(opts$plot_height)
  spec <- .plot_equivalence_sequential(
    n                   = seq_user$n,
    bf_in_out           = seq_user$bf10,
    log_bf_in_out       = seq_user$log_bf10,
    bf_type             = opts$bayes_factor_type,
    robustness_curves   = rob_curves,
    show_evidence_bands = TRUE,
    show_pizza          = TRUE,
    width               = pw,
    height              = ph
  )
  report$plot(plot_id, title, spec, width = pw, height = ph + 80L)
}

# ---- 4. Equivalence Bayesian Independent Samples T-Test ---------------------

#' Bayesian Equivalence Independent Samples T-Test.
#' @export
EquivalenceBayesianIndependentSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalenceBayesianIndependentSamplesTTest",
  options = EquivalenceBayesianIndependentOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  alt <- .eq_normalize_alternative(opts$alternative)
  main_cols <- .eq_bayes_main_cols(opts$bayes_factor_type, alt, paired = FALSE)

  vars <- opts$variables
  grp  <- opts$grouping_variable
  if (length(vars) == 0L || is.null(grp) || !nzchar(grp)) {
    report$table("equivalence_bayes_ind_main", "Equivalence Bayesian Independent Samples T-Test", main_cols, rows = list())
    report$callout(
      "setup_hint",
      "Select at least one dependent variable and a grouping variable with 2 levels to run the analysis.",
      level = "info",
      title = "Waiting for variables"
    )
    return(report)
  }

  bnds <- .eq_resolve_bayesian_bounds(opts, alt)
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

  main_rows <- list()
  main_fns  <- .eq_bayes_table_scale_footnotes(opts$boundstype, bnds$low, bnds$high)
  desc_rows <- list()
  desc_fns  <- list()
  mass_rows <- list()
  mass_fns  <- list()
  computed  <- list()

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
      main_rows[[r_m + 1L]] <- list(variable = disp_var, type = NULL, statistic = NaN, bf = NA_real_, error = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      if (isTRUE(opts$descriptives)) {
        r_d <- length(desc_rows)
        desc_rows[[r_d + 1L]] <- list(variable = disp_var, level = NaN, N = NA_integer_, mean = NA_real_, sd = NA_real_, se = NA_real_, lowerCI = NA_real_, upperCI = NA_real_)
        desc_fns[[length(desc_fns) + 1L]] <- jaspNg::jasp_footnote(
          jaspNg::jasp_safe_slug_id("fn_err_d", disp_var, idx = idx), msg, row = r_d, col = "level"
        )
      }
      if (isTRUE(opts$mass_prior_posterior)) {
        r_ma <- length(mass_rows)
        mass_rows[[r_ma + 1L]] <- list(variable = disp_var, section = NULL, priorMass = NaN, posteriorMass = NaN)
        mass_fns[[length(mass_fns) + 1L]] <- jaspNg::jasp_footnote(
          jaspNg::jasp_safe_slug_id("fn_err_ma", disp_var, idx = idx), msg, row = r_ma, col = "priorMass"
        )
      }
      next
    }

    fit <- tryCatch({
      pt <- .eq_pooled_t_and_sd(ext$n1, ext$n2, ext$mean1, ext$mean2, ext$sd1, ext$sd2)
      pb <- .eq_resolve_prior_and_bounds_smd(opts, bnds$low, bnds$high, pt$pooled_sd)
      bf <- .eq_bayes_bf_step(
        t_val        = pt$t_stat,
        n1           = ext$n1,
        n2           = ext$n2,
        independent  = TRUE,
        lo_smd       = pb$low_smd,
        hi_smd       = pb$high_smd,
        alternative  = alt,
        prior_family = pb$prior$family,
        prior_loc    = pb$prior$location,
        prior_scale  = pb$prior$scale,
        prior_df     = pb$prior$df
      )
      list(ok = TRUE, bf = bf, pb = pb, sd_ref = pt$pooled_sd)
    }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))

    if (!isTRUE(fit$ok)) {
      msg <- fit$error
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable = disp_var, type = NULL, statistic = NaN, bf = NA_real_, error = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      next
    }

    row_start <- length(main_rows)
    main_rows <- c(main_rows, .eq_bayes_main_rows(fit$bf, opts$bayes_factor_type, disp_var = disp_var))
    main_fns <- c(main_fns, .eq_bayes_row_scale_footnotes(
      opts$boundstype, bnds$low, bnds$high, fit$pb$low_smd, fit$pb$high_smd,
      fit$pb$prior$label, row_start, disp_var, idx
    ))

    if (isTRUE(opts$descriptives)) {
      s1 <- .eq_posterior_summary_group_mean(ext$x1, ci_level = 0.95)
      s2 <- .eq_posterior_summary_group_mean(ext$x2, ci_level = 0.95)
      desc_rows <- c(desc_rows, list(
        list(variable = disp_var, level = ext$level1, N = as.integer(s1$n), mean = s1$mean, sd = s1$sd, se = s1$se, lowerCI = s1$ci_lo, upperCI = s1$ci_hi),
        list(variable = disp_var, level = ext$level2, N = as.integer(s2$n), mean = s2$mean, sd = s2$sd, se = s2$se, lowerCI = s2$ci_lo, upperCI = s2$ci_hi)
      ))
    }

    if (isTRUE(opts$mass_prior_posterior)) {
      mass_rows <- c(mass_rows, list(
        list(variable = disp_var, section = "\u03b4 \u2208 I", priorMass = fit$bf$prior_prob_in,  posteriorMass = fit$bf$post_prob_in),
        list(variable = disp_var, section = "\u03b4 \u2209 I", priorMass = fit$bf$prior_prob_out, posteriorMass = fit$bf$post_prob_out)
      ))
    }

    computed[[length(computed) + 1L]] <- list(
      idx = idx, disp_var = disp_var, ext = ext, bf = fit$bf, pb = fit$pb, sd_ref = fit$sd_ref
    )
  }

  report$table("equivalence_bayes_ind_main", "Equivalence Bayesian Independent Samples T-Test", main_cols, rows = main_rows, footnotes = main_fns)

  if (isTRUE(opts$descriptives)) {
    report$table(
      "equivalence_bayes_ind_descriptives",
      "Descriptives",
      columns = list(
        jaspNg::jasp_column("variable", " ",     type = "string", combine_above = TRUE),
        jaspNg::jasp_column("level",    "Group", type = "string"),
        jaspNg::jasp_column("N",        "N",     type = "int"),
        jaspNg::jasp_column("mean",     "Mean",  type = "number"),
        jaspNg::jasp_column("sd",       "SD",    type = "number"),
        jaspNg::jasp_column("se",       "SE",    type = "number"),
        jaspNg::jasp_column("lowerCI",  "Lower", type = "number", overtitle = "95% Credible Interval"),
        jaspNg::jasp_column("upperCI",  "Upper", type = "number", overtitle = "95% Credible Interval")
      ),
      rows = desc_rows,
      footnotes = desc_fns
    )
  }

  if (isTRUE(opts$mass_prior_posterior)) {
    report$table(
      "equivalence_bayes_ind_mass",
      "Prior and Posterior Mass Table",
      columns = list(
        jaspNg::jasp_column("variable",      " ",              type = "string", combine_above = TRUE),
        jaspNg::jasp_column("section",       "Section",        type = "string"),
        jaspNg::jasp_column("priorMass",     "Prior Mass",     type = "number"),
        jaspNg::jasp_column("posteriorMass", "Posterior Mass", type = "number")
      ),
      rows = mass_rows,
      footnotes = mass_fns
    )
  }

  if (isTRUE(opts$priorandposterior)) {
    for (it in computed) {
      .eq_emit_prior_posterior_plot(
        report               = report,
        plot_id              = jaspNg::jasp_safe_slug_id("plots/prior_post", it$disp_var, idx = it$idx),
        title                = sprintf("Equivalence Prior and Posterior \u2014 %s", it$disp_var),
        res                  = it$bf,
        prior                = it$pb$prior,
        sd_ref               = it$sd_ref,
        lo_smd               = it$pb$low_smd,
        hi_smd               = it$pb$high_smd,
        low_orig             = bnds$low,
        high_orig            = bnds$high,
        boundstype           = opts$boundstype,
        alternative          = alt,
        bf_type              = opts$bayes_factor_type,
        show_additional_info = opts$priorandposterior_additional_info,
        width                = opts$plot_width,
        height               = opts$plot_height
      )
    }
  }

  if (isTRUE(opts$plot_sequential_analysis)) {
    for (it in computed) {
      .eq_emit_sequential_plot(
        report      = report,
        plot_id     = jaspNg::jasp_safe_slug_id("plots/sequential", it$disp_var, idx = it$idx),
        title       = sprintf("Equivalence Sequential Analysis \u2014 %s", it$disp_var),
        opts        = opts,
        alternative = alt,
        res         = it$bf,
        lo_smd      = it$pb$low_smd,
        hi_smd      = it$pb$high_smd,
        independent = TRUE,
        y_all       = it$ext$y_all,
        g_all       = it$ext$g_all,
        lvls        = lvls
      )
    }
  }

  report
}

# ---- 5. Equivalence Bayesian Paired Samples T-Test --------------------------

#' Bayesian Equivalence Paired Samples T-Test.
#' @export
EquivalenceBayesianPairedSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalenceBayesianPairedSamplesTTest",
  options = EquivalenceBayesianPairedOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  alt <- .eq_normalize_alternative(opts$alternative)
  main_cols <- .eq_bayes_main_cols(opts$bayes_factor_type, alt, paired = TRUE)

  valid_pairs <- .eq_valid_pairs(opts$pairs)
  if (length(valid_pairs) == 0L) {
    report$table("equivalence_bayes_paired_main", "Equivalence Bayesian Paired Samples T-Test", main_cols, rows = list())
    report$callout(
      "setup_hint",
      "Select at least one variable pair to run the analysis.",
      level = "info",
      title = "Waiting for variable pairs"
    )
    return(report)
  }

  bnds <- .eq_resolve_bayesian_bounds(opts, alt)
  all_vars <- unique(unlist(valid_pairs, use.names = FALSE))
  col_display_map <- stats::setNames(
    vapply(all_vars, function(v) data$display_name(v), character(1L)),
    all_vars
  )
  use_listwise <- identical(opts$missing_values, "excludeListwise") && length(all_vars) > 2L
  listwise_cols <- if (use_listwise) all_vars else NULL
  full_df <- if (use_listwise) data$select(all_vars)$to_data_frame() else NULL

  main_rows <- list()
  main_fns  <- .eq_bayes_table_scale_footnotes(opts$boundstype, bnds$low, bnds$high)
  mass_rows <- list()
  mass_fns  <- list()
  computed  <- list()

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
      main_rows[[r_m + 1L]] <- list(variable1 = d1, separator = "-", variable2 = d2, type = NULL, statistic = NaN, bf = NA_real_, error = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", pair_lbl, idx = idx), msg, row = r_m, col = "statistic"
      )
      if (isTRUE(opts$mass_prior_posterior)) {
        r_ma <- length(mass_rows)
        mass_rows[[r_ma + 1L]] <- list(variable1 = d1, separator = "-", variable2 = d2, section = NULL, priorMass = NaN, posteriorMass = NaN)
        mass_fns[[length(mass_fns) + 1L]] <- jaspNg::jasp_footnote(
          jaspNg::jasp_safe_slug_id("fn_err_ma", pair_lbl, idx = idx), msg, row = r_ma, col = "priorMass"
        )
      }
      next
    }

    fit <- tryCatch({
      t_val <- ext$mean_d / ext$se_diff
      pb <- .eq_resolve_prior_and_bounds_smd(opts, bnds$low, bnds$high, ext$sd_diff)
      bf <- .eq_bayes_bf_step(
        t_val        = t_val,
        n1           = ext$n,
        n2           = 0L,
        independent  = FALSE,
        lo_smd       = pb$low_smd,
        hi_smd       = pb$high_smd,
        alternative  = alt,
        prior_family = pb$prior$family,
        prior_loc    = pb$prior$location,
        prior_scale  = pb$prior$scale,
        prior_df     = pb$prior$df
      )
      list(ok = TRUE, bf = bf, pb = pb, sd_ref = ext$sd_diff)
    }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))

    if (!isTRUE(fit$ok)) {
      msg <- fit$error
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable1 = d1, separator = "-", variable2 = d2, type = NULL, statistic = NaN, bf = NA_real_, error = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", pair_lbl, idx = idx), msg, row = r_m, col = "statistic"
      )
      next
    }

    row_start <- length(main_rows)
    main_rows <- c(main_rows, .eq_bayes_main_rows(fit$bf, opts$bayes_factor_type, d1 = d1, d2 = d2))
    main_fns <- c(main_fns, .eq_bayes_row_scale_footnotes(
      opts$boundstype, bnds$low, bnds$high, fit$pb$low_smd, fit$pb$high_smd,
      fit$pb$prior$label, row_start, pair_lbl, idx
    ))

    if (isTRUE(opts$mass_prior_posterior)) {
      mass_rows <- c(mass_rows, list(
        list(variable1 = d1, separator = "-", variable2 = d2, section = "\u03b4 \u2208 I", priorMass = fit$bf$prior_prob_in,  posteriorMass = fit$bf$post_prob_in),
        list(variable1 = "", separator = "",  variable2 = "", section = "\u03b4 \u2209 I", priorMass = fit$bf$prior_prob_out, posteriorMass = fit$bf$post_prob_out)
      ))
    }

    computed[[length(computed) + 1L]] <- list(
      idx = idx, pair_lbl = pair_lbl, ext = ext, bf = fit$bf, pb = fit$pb, sd_ref = fit$sd_ref
    )
  }

  report$table("equivalence_bayes_paired_main", "Equivalence Bayesian Paired Samples T-Test", main_cols, rows = main_rows, footnotes = main_fns)

  if (isTRUE(opts$descriptives)) {
    desc_rows <- list()
    for (v in all_vars) {
      v_df <- if (!is.null(full_df)) full_df else data$select(v)$to_data_frame()
      keep <- if (!is.null(listwise_cols)) .eq_listwise_mask(v_df, listwise_cols) else !is.na(v_df[[v]])
      vals <- jaspNg::jasp_to_numeric(v_df[[v]][keep])
      s <- .eq_posterior_summary_group_mean(vals, ci_level = 0.95)
      desc_rows[[length(desc_rows) + 1L]] <- list(
        variable = col_display_map[[v]],
        N        = as.integer(s$n),
        mean     = s$mean,
        sd       = s$sd,
        se       = s$se,
        lowerCI  = s$ci_lo,
        upperCI  = s$ci_hi
      )
    }
    report$table(
      "equivalence_bayes_paired_descriptives",
      "Descriptives",
      columns = list(
        jaspNg::jasp_column("variable", " ",     type = "string"),
        jaspNg::jasp_column("N",        "N",     type = "int"),
        jaspNg::jasp_column("mean",     "Mean",  type = "number"),
        jaspNg::jasp_column("sd",       "SD",    type = "number"),
        jaspNg::jasp_column("se",       "SE",    type = "number"),
        jaspNg::jasp_column("lowerCI",  "Lower", type = "number", overtitle = "95% Credible Interval"),
        jaspNg::jasp_column("upperCI",  "Upper", type = "number", overtitle = "95% Credible Interval")
      ),
      rows = desc_rows
    )
  }

  if (isTRUE(opts$mass_prior_posterior)) {
    report$table(
      "equivalence_bayes_paired_mass",
      "Equivalence Mass Table",
      columns = list(
        jaspNg::jasp_column("variable1",     " ",              type = "string"),
        jaspNg::jasp_column("separator",     " ",              type = "string"),
        jaspNg::jasp_column("variable2",     " ",              type = "string"),
        jaspNg::jasp_column("section",       "Section",        type = "string"),
        jaspNg::jasp_column("priorMass",     "Prior Mass",     type = "number"),
        jaspNg::jasp_column("posteriorMass", "Posterior Mass", type = "number")
      ),
      rows = mass_rows,
      footnotes = mass_fns
    )
  }

  if (isTRUE(opts$priorandposterior)) {
    for (it in computed) {
      .eq_emit_prior_posterior_plot(
        report               = report,
        plot_id              = jaspNg::jasp_safe_slug_id("plots/prior_post", it$pair_lbl, idx = it$idx),
        title                = sprintf("Equivalence Prior and Posterior \u2014 %s", it$pair_lbl),
        res                  = it$bf,
        prior                = it$pb$prior,
        sd_ref               = it$sd_ref,
        lo_smd               = it$pb$low_smd,
        hi_smd               = it$pb$high_smd,
        low_orig             = bnds$low,
        high_orig            = bnds$high,
        boundstype           = opts$boundstype,
        alternative          = alt,
        bf_type              = opts$bayes_factor_type,
        show_additional_info = opts$priorandposterior_additional_info,
        width                = opts$plot_width,
        height               = opts$plot_height
      )
    }
  }

  if (isTRUE(opts$plot_sequential_analysis)) {
    for (it in computed) {
      .eq_emit_sequential_plot(
        report      = report,
        plot_id     = jaspNg::jasp_safe_slug_id("plots/sequential", it$pair_lbl, idx = it$idx),
        title       = sprintf("Equivalence Sequential Analysis \u2014 %s", it$pair_lbl),
        opts        = opts,
        alternative = alt,
        res         = it$bf,
        lo_smd      = it$pb$low_smd,
        hi_smd      = it$pb$high_smd,
        independent = FALSE,
        diff_vec    = it$ext$diff
      )
    }
  }

  report
}

# ---- 6. Equivalence Bayesian One Sample T-Test ------------------------------

#' Bayesian Equivalence One Sample T-Test.
#' @export
EquivalenceBayesianOneSampleTTest <- jaspNg::jasp_analysis(
  "EquivalenceBayesianOneSampleTTest",
  options = EquivalenceBayesianOneSampleOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  alt <- .eq_normalize_alternative(opts$alternative)
  main_cols <- .eq_bayes_main_cols(opts$bayes_factor_type, alt, paired = FALSE)

  vars <- opts$variables
  if (length(vars) == 0L) {
    report$table("equivalence_bayes_one_main", "Equivalence Bayesian One Sample T-Test", main_cols, rows = list())
    report$callout(
      "setup_hint",
      "Select at least one variable to run the analysis.",
      level = "info",
      title = "Waiting for variables"
    )
    return(report)
  }

  bnds <- .eq_resolve_bayesian_bounds(opts, alt)
  col_display_map <- stats::setNames(
    vapply(vars, function(v) data$display_name(v), character(1L)),
    vars
  )
  use_listwise <- identical(opts$missing_values, "excludeListwise") && length(vars) > 1L
  listwise_cols <- if (use_listwise) unique(vars) else NULL
  full_df <- if (use_listwise) data$select(unique(vars))$to_data_frame() else NULL

  main_rows <- list()
  main_fns  <- .eq_bayes_table_scale_footnotes(opts$boundstype, bnds$low, bnds$high)
  desc_rows <- list()
  desc_fns  <- list()
  mass_rows <- list()
  mass_fns  <- list()
  computed  <- list()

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
      main_rows[[r_m + 1L]] <- list(variable = disp_var, type = NULL, statistic = NaN, bf = NA_real_, error = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      if (isTRUE(opts$descriptives)) {
        r_d <- length(desc_rows)
        desc_rows[[r_d + 1L]] <- list(variable = disp_var, N = NaN, mean = NA_real_, sd = NA_real_, se = NA_real_, lowerCI = NA_real_, upperCI = NA_real_)
        desc_fns[[length(desc_fns) + 1L]] <- jaspNg::jasp_footnote(
          jaspNg::jasp_safe_slug_id("fn_err_d", disp_var, idx = idx), msg, row = r_d, col = "N"
        )
      }
      if (isTRUE(opts$mass_prior_posterior)) {
        r_ma <- length(mass_rows)
        mass_rows[[r_ma + 1L]] <- list(variable = disp_var, section = NULL, priorMass = NaN, posteriorMass = NaN)
        mass_fns[[length(mass_fns) + 1L]] <- jaspNg::jasp_footnote(
          jaspNg::jasp_safe_slug_id("fn_err_ma", disp_var, idx = idx), msg, row = r_ma, col = "priorMass"
        )
      }
      next
    }

    fit <- tryCatch({
      x_centered <- ext$x - opts$mu
      t_val <- (ext$mean - opts$mu) / ext$se
      pb <- .eq_resolve_prior_and_bounds_smd(opts, bnds$low, bnds$high, ext$sd)
      bf <- .eq_bayes_bf_step(
        t_val        = t_val,
        n1           = ext$n,
        n2           = 0L,
        independent  = FALSE,
        lo_smd       = pb$low_smd,
        hi_smd       = pb$high_smd,
        alternative  = alt,
        prior_family = pb$prior$family,
        prior_loc    = pb$prior$location,
        prior_scale  = pb$prior$scale,
        prior_df     = pb$prior$df
      )
      list(ok = TRUE, bf = bf, pb = pb, sd_ref = ext$sd, x_centered = x_centered)
    }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))

    if (!isTRUE(fit$ok)) {
      msg <- fit$error
      r_m <- length(main_rows)
      main_rows[[r_m + 1L]] <- list(variable = disp_var, type = NULL, statistic = NaN, bf = NA_real_, error = NA_real_)
      main_fns[[length(main_fns) + 1L]] <- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_m", disp_var, idx = idx), msg, row = r_m, col = "statistic"
      )
      next
    }

    row_start <- length(main_rows)
    main_rows <- c(main_rows, .eq_bayes_main_rows(fit$bf, opts$bayes_factor_type, disp_var = disp_var))
    main_fns <- c(main_fns, .eq_bayes_row_scale_footnotes(
      opts$boundstype, bnds$low, bnds$high, fit$pb$low_smd, fit$pb$high_smd,
      fit$pb$prior$label, row_start, disp_var, idx
    ))

    if (isTRUE(opts$descriptives)) {
      s <- .eq_posterior_summary_group_mean(ext$x, ci_level = 0.95)
      desc_rows[[length(desc_rows) + 1L]] <- list(
        variable = disp_var,
        N        = as.integer(s$n),
        mean     = s$mean,
        sd       = s$sd,
        se       = s$se,
        lowerCI  = s$ci_lo,
        upperCI  = s$ci_hi
      )
    }

    if (isTRUE(opts$mass_prior_posterior)) {
      mass_rows <- c(mass_rows, list(
        list(variable = disp_var, section = "\u03b4 \u2208 I", priorMass = fit$bf$prior_prob_in,  posteriorMass = fit$bf$post_prob_in),
        list(variable = disp_var, section = "\u03b4 \u2209 I", priorMass = fit$bf$prior_prob_out, posteriorMass = fit$bf$post_prob_out)
      ))
    }

    computed[[length(computed) + 1L]] <- list(
      idx = idx, disp_var = disp_var, x_centered = fit$x_centered, bf = fit$bf, pb = fit$pb, sd_ref = fit$sd_ref
    )
  }

  report$table("equivalence_bayes_one_main", "Equivalence Bayesian One Sample T-Test", main_cols, rows = main_rows, footnotes = main_fns)

  if (isTRUE(opts$descriptives)) {
    report$table(
      "equivalence_bayes_one_descriptives",
      "Descriptives",
      columns = list(
        jaspNg::jasp_column("variable", " ",     type = "string", combine_above = TRUE),
        jaspNg::jasp_column("N",        "N",     type = "int"),
        jaspNg::jasp_column("mean",     "Mean",  type = "number"),
        jaspNg::jasp_column("sd",       "SD",    type = "number"),
        jaspNg::jasp_column("se",       "SE",    type = "number"),
        jaspNg::jasp_column("lowerCI",  "Lower", type = "number", overtitle = "95% Credible Interval"),
        jaspNg::jasp_column("upperCI",  "Upper", type = "number", overtitle = "95% Credible Interval")
      ),
      rows = desc_rows,
      footnotes = desc_fns
    )
  }

  if (isTRUE(opts$mass_prior_posterior)) {
    report$table(
      "equivalence_bayes_one_mass",
      "Prior and Posterior Mass Table",
      columns = list(
        jaspNg::jasp_column("variable",      " ",              type = "string", combine_above = TRUE),
        jaspNg::jasp_column("section",       "Section",        type = "string"),
        jaspNg::jasp_column("priorMass",     "Prior Mass",     type = "number"),
        jaspNg::jasp_column("posteriorMass", "Posterior Mass", type = "number")
      ),
      rows = mass_rows,
      footnotes = mass_fns
    )
  }

  if (isTRUE(opts$priorandposterior)) {
    for (it in computed) {
      .eq_emit_prior_posterior_plot(
        report               = report,
        plot_id              = jaspNg::jasp_safe_slug_id("plots/prior_post", it$disp_var, idx = it$idx),
        title                = sprintf("Equivalence Prior and Posterior \u2014 %s", it$disp_var),
        res                  = it$bf,
        prior                = it$pb$prior,
        sd_ref               = it$sd_ref,
        lo_smd               = it$pb$low_smd,
        hi_smd               = it$pb$high_smd,
        low_orig             = bnds$low,
        high_orig            = bnds$high,
        boundstype           = opts$boundstype,
        alternative          = alt,
        bf_type              = opts$bayes_factor_type,
        show_additional_info = opts$priorandposterior_additional_info,
        width                = opts$plot_width,
        height               = opts$plot_height
      )
    }
  }

  if (isTRUE(opts$plot_sequential_analysis)) {
    for (it in computed) {
      .eq_emit_sequential_plot(
        report      = report,
        plot_id     = jaspNg::jasp_safe_slug_id("plots/sequential", it$disp_var, idx = it$idx),
        title       = sprintf("Equivalence Sequential Analysis \u2014 %s", it$disp_var),
        opts        = opts,
        alternative = alt,
        res         = it$bf,
        lo_smd      = it$pb$low_smd,
        hi_smd      = it$pb$high_smd,
        independent = FALSE,
        diff_vec    = it$x_centered
      )
    }
  }

  report
}
