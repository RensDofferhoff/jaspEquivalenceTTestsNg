# Bayesian Equivalence T-Tests (`Independent`, `Paired`, `OneSample`)
# Powered by `metaBMA::prior`, exact adaptive quadrature, and `BayesFactor::ttestBF`
# with per-variable / per-pair CAS caching and Vega-Lite v6 `jaspGraphsNg` plots.

# ---- Shared Bayesian Table & Plot Helpers -----------------------------------

.eq_bayes_main_cols <- function(bf_type, alternative, paired = FALSE) {
  c(
    .eq_key_columns(paired = paired, combine_above = !isTRUE(paired)),
    list(
      jaspNg::jasp_column("type",      "Type",             type = "string"),
      jaspNg::jasp_column("statistic", "Model Comparison", type = "string"),
      jaspNg::jasp_column("bf",        jaspBayesNg::jb_bf_header(bf_type, alternative), type = "number"),
      jaspNg::jasp_column("error",     "error %",          type = "number")
    )
  )
}

.eq_bayes_mass_cols <- function(paired = FALSE) {
  c(
    .eq_key_columns(paired = paired, combine_above = !isTRUE(paired)),
    list(
      jaspNg::jasp_column("section",       "Section",        type = "string"),
      jaspNg::jasp_column("priorMass",     "Prior Mass",     type = "number"),
      jaspNg::jasp_column("posteriorMass", "Posterior Mass", type = "number")
    )
  )
}

.eq_bayes_main_rows <- function(res, bf_type, key_first, key_cont) {
  in_first <- bf_type %in% c("BF10", "LogBF10")
  t1 <- if (in_first) "Overlapping (inside vs. all)"       else "Overlapping (all vs. inside)"
  t2 <- if (in_first) "Overlapping (outside vs. all)"      else "Overlapping (all vs. outside)"
  t3 <- if (in_first) "Non-overlapping (inside vs. outside)" else "Non-overlapping (outside vs. inside)"

  bfs <- jaspBayesNg::jb_recode_bf(
    c(res$bf_in_all, res$bf_out_all, res$bf_in_out),
    bf_type,
    log_bf10 = c(res$log_bf_in_all, res$log_bf_out_all, res$log_bf_in_out)
  )

  list(
    c(key_first, list(type = t1, statistic = "\u03b4 \u2208 I vs. H\u2081",        bf = jaspNg::jasp_cell_num(bfs[1L]), error = jaspNg::jasp_cell_num(res$error_in_all))),
    c(key_cont,  list(type = t2, statistic = "\u03b4 \u2209 I vs. H\u2081",        bf = jaspNg::jasp_cell_num(bfs[2L]), error = jaspNg::jasp_cell_num(res$error_out_all))),
    c(key_cont,  list(type = t3, statistic = "\u03b4 \u2208 I vs. \u03b4 \u2209 I", bf = jaspNg::jasp_cell_num(bfs[3L]), error = jaspNg::jasp_cell_num(res$error_in_out)))
  )
}

.eq_bayes_table_scale_footnotes <- function(boundstype, low_orig, high_orig) {
  if (!identical(boundstype, "cohensD")) return(list())
  list(jaspNg::jasp_footnote(
    "fn_interval",
    sprintf("I ranges from %s to %s on the Cohen's d scale.", .eq_format_bound(low_orig), .eq_format_bound(high_orig))
  ))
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

.eq_emit_prior_posterior_plot <- function(report, plot_id, title, res, prior, sd_ref,
                                          lo_smd, hi_smd, low_orig, high_orig,
                                          boundstype, alternative, bf_type,
                                          show_additional_info, width, height) {
  if (!is.finite(res$bf_in_out) || res$bf_in_out <= 0) {
    report$callout(
      jaspNg::jasp_safe_slug_id("callout_pp", title),
      sprintf("%s: Prior and posterior plot is unavailable when the Bayes factor is 0 or Inf.", title),
      level = "info", title = title
    )
    return(invisible(NULL))
  }

  curve <- .eq_bayes_curve_step(
    t_val = res$t_stat, n1 = res$n1, n2 = res$n2 %||% 0L, independent = !is.null(res$n2),
    alternative = alternative, prior_family = prior$family, prior_loc = prior$location,
    prior_scale = prior$scale, prior_df = prior$df, ci_level = 0.95
  )

  is_raw <- identical(boundstype, "raw")
  sc <- if (is_raw) sd_ref else 1.0
  pw <- max(as.integer(width), 420L)
  ph <- as.integer(height)
  spec <- .plot_equivalence_prior_posterior(
    x                    = curve$x * sc,
    prior_density        = curve$prior_density / sc,
    posterior_density    = curve$posterior_density / sc,
    lower_bound          = if (is_raw) low_orig else lo_smd,
    upper_bound          = if (is_raw) high_orig else hi_smd,
    bf_in_out            = res$bf_in_out,
    log_bf_in_out        = res$log_bf_in_out,
    median               = curve$median * sc,
    ci_lower             = curve$ci_lower * sc,
    ci_upper             = curve$ci_upper * sc,
    ci_level             = 0.95,
    prior_prob_in        = res$prior_prob_in,
    post_prob_in         = res$post_prob_in,
    parameter_label      = if (is_raw) "Mean Difference (Raw)" else "Effect size \u03b4",
    bf_type              = bf_type,
    show_additional_info = isTRUE(show_additional_info),
    width                = pw,
    height               = ph
  )
  report$plot(plot_id, title, spec, width = pw, height = ph + if (isTRUE(show_additional_info)) 80L else 0L)
}

.eq_emit_sequential_plot <- function(report, plot_id, title, opts, alternative,
                                     res, lo_smd, hi_smd,
                                     independent = FALSE,
                                     y_all = NULL, g_all = NULL, lvls = NULL,
                                     diff_vec = NULL) {
  unavail_msg <- if (identical(opts$effect_size_standardized, "informative")) {
    "Sequential analysis is currently not supported for informed priors."
  } else if (identical(opts$effect_size_standardized, "raw") || identical(opts$boundstype, "raw")) {
    "Sequential analysis is currently not supported for raw scale priors."
  } else if (!is.finite(res$bf_in_out) || res$bf_in_out <= 0) {
    sprintf("%s: Sequential analysis plot is unavailable when the Bayes factor is 0 or Inf.", title)
  } else {
    NULL
  }
  if (!is.null(unavail_msg)) {
    report$callout(jaspNg::jasp_safe_slug_id("callout_seq", title), unavail_msg, level = "info", title = title)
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

  rob_curves <- if (isTRUE(opts$plot_sequential_analysis_robustness)) {
    stats::setNames(
      list(run_seq(1.0, "wide"), run_seq(sqrt(2), "ultrawide")),
      c("Wide (r = 1)", "Ultrawide (r = \u221a2)")
    )
  } else {
    NULL
  }

  pw <- max(as.integer(opts$plot_width), 420L)
  ph <- as.integer(opts$plot_height)
  spec <- .plot_equivalence_sequential(
    n = seq_user$n, bf_in_out = seq_user$bf10, log_bf_in_out = seq_user$log_bf10,
    bf_type = opts$bayes_factor_type, robustness_curves = rob_curves,
    show_evidence_bands = TRUE, show_pizza = TRUE, width = pw, height = ph
  )
  report$plot(plot_id, title, spec, width = pw, height = ph + 80L)
}

# ---- Shared Bayesian Analysis Driver ----------------------------------------

.eq_run_bayesian_tost <- function(mode = c("independent", "paired", "one_sample"), data, opts) {
  mode <- match.arg(mode)
  paired <- identical(mode, "paired")
  cfg <- switch(
    mode,
    independent = list(
      pfx = "equivalence_bayes_ind", main_title = "Equivalence Bayesian Independent Samples T-Test",
      mass_title = "Prior and Posterior Mass Table", hint_title = "Waiting for variables",
      hint_msg = "Select at least one dependent variable and a grouping variable with 2 levels to run the analysis."
    ),
    paired = list(
      pfx = "equivalence_bayes_paired", main_title = "Equivalence Bayesian Paired Samples T-Test",
      mass_title = "Equivalence Mass Table", hint_title = "Waiting for variable pairs",
      hint_msg = "Select at least one variable pair to run the analysis."
    ),
    one_sample = list(
      pfx = "equivalence_bayes_one", main_title = "Equivalence Bayesian One Sample T-Test",
      mass_title = "Prior and Posterior Mass Table", hint_title = "Waiting for variables",
      hint_msg = "Select at least one variable to run the analysis."
    )
  )

  report <- jaspNg::jasp_report()
  alt <- jaspBayesNg::jb_normalize_hypothesis(opts$alternative)
  main_cols <- .eq_bayes_main_cols(opts$bayes_factor_type, alt, paired = paired)

  items <- if (paired) .eq_valid_pairs(opts$pairs) else as.list(opts$variables)
  missing_grp <- identical(mode, "independent") && (is.null(opts$grouping_variable) || !nzchar(opts$grouping_variable))
  if (length(items) == 0L || missing_grp) {
    report$table(paste0(cfg$pfx, "_main"), cfg$main_title, main_cols, rows = list())
    report$callout("setup_hint", cfg$hint_msg, level = "info", title = cfg$hint_title)
    return(report)
  }

  bnds <- .eq_resolve_bounds(opts, alt = alt)
  grp_info <- if (identical(mode, "independent")) .eq_check_two_level_group(data, opts$grouping_variable) else NULL
  all_vars <- if (paired) unique(unlist(items, use.names = FALSE)) else opts$variables
  ctx <- .eq_prepare_context(
    data, all_vars, opts$missing_values,
    extra_cols = if (identical(mode, "independent")) opts$grouping_variable else NULL,
    min_listwise_vars = if (paired) 3L else 2L
  )

  main_rows <- list()
  main_fns  <- .eq_bayes_table_scale_footnotes(opts$boundstype, bnds$low, bnds$high)
  desc_rows <- list(); desc_fns <- list()
  mass_rows <- list(); mass_fns <- list()
  computed  <- list()

  append_error <- function(idx, key, label, msg, add_extra = FALSE) {
    r_m <- length(main_rows)
    main_rows[[r_m + 1L]] <<- c(key, list(type = NULL, statistic = NaN, bf = NULL, error = NULL))
    main_fns[[length(main_fns) + 1L]] <<- jaspNg::jasp_footnote(
      jaspNg::jasp_safe_slug_id("fn_err_m", label, idx = idx), msg, row = r_m, col = "statistic"
    )
    if (!isTRUE(add_extra)) return(invisible(NULL))
    if (isTRUE(opts$descriptives) && !paired) {
      r_d <- length(desc_rows)
      de <- .eq_desc_error_entry(mode, label, msg, r_d, idx, bayesian = TRUE)
      desc_rows[[r_d + 1L]] <<- de$row
      desc_fns[[length(desc_fns) + 1L]] <<- de$fn
    }
    if (isTRUE(opts$mass_prior_posterior)) {
      r_ma <- length(mass_rows)
      mass_rows[[r_ma + 1L]] <<- c(key, list(section = NULL, priorMass = NaN, posteriorMass = NaN))
      mass_fns[[length(mass_fns) + 1L]] <<- jaspNg::jasp_footnote(
        jaspNg::jasp_safe_slug_id("fn_err_ma", label, idx = idx), msg, row = r_ma, col = "priorMass"
      )
    }
  }

  for (idx in seq_along(items)) {
    ex <- .eq_extract_item(mode, data, items[[idx]], opts, ctx, grp_info)
    label <- ex$label; key_first <- ex$key_first; key_cont <- ex$key_cont; ext <- ex$ext

    if (!isTRUE(ext$ok)) {
      append_error(idx, key_first, label, ext$error, add_extra = TRUE)
      next
    }

    fit <- tryCatch({
      if (identical(mode, "independent")) {
        pt <- .eq_pooled_t_and_sd(ext$n1, ext$n2, ext$mean1, ext$mean2, ext$sd1, ext$sd2)
        t_val <- pt$t_stat; sd_ref <- pt$pooled_sd; n1 <- ext$n1; n2 <- ext$n2; diff_vec <- NULL
      } else if (paired) {
        t_val <- ext$mean_d / ext$se_diff; sd_ref <- ext$sd_diff; n1 <- ext$n; n2 <- 0L; diff_vec <- ext$diff
      } else {
        t_val <- (ext$mean - opts$mu) / ext$se; sd_ref <- ext$sd; n1 <- ext$n; n2 <- 0L; diff_vec <- ext$x - opts$mu
      }
      pb <- .eq_resolve_prior_and_bounds_smd(opts, bnds$low, bnds$high, sd_ref)
      bf <- .eq_bayes_bf_step(
        t_val = t_val, n1 = n1, n2 = n2, independent = identical(mode, "independent"),
        lo_smd = pb$low_smd, hi_smd = pb$high_smd, alternative = alt,
        prior_family = pb$prior$family, prior_loc = pb$prior$location,
        prior_scale = pb$prior$scale, prior_df = pb$prior$df
      )
      list(ok = TRUE, bf = bf, pb = pb, sd_ref = sd_ref, diff_vec = diff_vec)
    }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))

    if (!isTRUE(fit$ok)) {
      append_error(idx, key_first, label, fit$error, add_extra = FALSE)
      next
    }

    row_start <- length(main_rows)
    main_rows <- c(main_rows, .eq_bayes_main_rows(fit$bf, opts$bayes_factor_type, key_first, key_cont))
    main_fns <- c(main_fns, .eq_bayes_row_scale_footnotes(
      opts$boundstype, bnds$low, bnds$high, fit$pb$low_smd, fit$pb$high_smd,
      fit$pb$prior$label, row_start, label, idx
    ))

    if (isTRUE(opts$descriptives) && !paired) {
      make_desc <- function(x_vec, extra = list()) {
        s <- .eq_posterior_summary_group_mean(x_vec, ci_level = 0.95)
        c(
          list(variable = label), extra,
          list(
            N = jaspNg::jasp_cell_int(s$n), mean = jaspNg::jasp_cell_num(s$mean),
            sd = jaspNg::jasp_cell_num(s$sd), se = jaspNg::jasp_cell_num(s$se),
            lowerCI = jaspNg::jasp_cell_num(s$ci_lo), upperCI = jaspNg::jasp_cell_num(s$ci_hi)
          )
        )
      }
      if (identical(mode, "independent")) {
        desc_rows <- c(desc_rows, list(
          make_desc(ext$x1, list(level = ext$level1)),
          make_desc(ext$x2, list(level = ext$level2))
        ))
      } else {
        desc_rows[[length(desc_rows) + 1L]] <- make_desc(ext$x)
      }
    }

    if (isTRUE(opts$mass_prior_posterior)) {
      mass_rows <- c(mass_rows, list(
        c(key_first, list(section = "\u03b4 \u2208 I", priorMass = jaspNg::jasp_cell_num(fit$bf$prior_prob_in),  posteriorMass = jaspNg::jasp_cell_num(fit$bf$post_prob_in))),
        c(key_cont,  list(section = "\u03b4 \u2209 I", priorMass = jaspNg::jasp_cell_num(fit$bf$prior_prob_out), posteriorMass = jaspNg::jasp_cell_num(fit$bf$post_prob_out)))
      ))
    }

    computed[[length(computed) + 1L]] <- list(
      idx = idx, label = label, ext = ext, bf = fit$bf, pb = fit$pb,
      sd_ref = fit$sd_ref, diff_vec = fit$diff_vec
    )
  }

  report$table(paste0(cfg$pfx, "_main"), cfg$main_title, main_cols, rows = main_rows, footnotes = main_fns)

  if (isTRUE(opts$descriptives)) {
    if (paired) desc_rows <- .eq_paired_descriptives_rows(data, all_vars, ctx, bayesian = TRUE)
    report$table(
      paste0(cfg$pfx, "_descriptives"), "Descriptives",
      columns = .eq_descriptives_cols(mode, bayesian = TRUE),
      rows = desc_rows,
      footnotes = if (paired) NULL else desc_fns
    )
  }

  if (isTRUE(opts$mass_prior_posterior)) {
    report$table(
      paste0(cfg$pfx, "_mass"), cfg$mass_title,
      columns = .eq_bayes_mass_cols(paired = paired),
      rows = mass_rows,
      footnotes = mass_fns
    )
  }

  if (isTRUE(opts$priorandposterior)) {
    for (it in computed) {
      .eq_emit_prior_posterior_plot(
        report = report,
        plot_id = jaspNg::jasp_safe_slug_id("plots/prior_post", it$label, idx = it$idx),
        title = sprintf("Equivalence Prior and Posterior \u2014 %s", it$label),
        res = it$bf, prior = it$pb$prior, sd_ref = it$sd_ref,
        lo_smd = it$pb$low_smd, hi_smd = it$pb$high_smd,
        low_orig = bnds$low, high_orig = bnds$high,
        boundstype = opts$boundstype, alternative = alt, bf_type = opts$bayes_factor_type,
        show_additional_info = opts$priorandposterior_additional_info,
        width = opts$plot_width, height = opts$plot_height
      )
    }
  }

  if (isTRUE(opts$plot_sequential_analysis)) {
    for (it in computed) {
      .eq_emit_sequential_plot(
        report = report,
        plot_id = jaspNg::jasp_safe_slug_id("plots/sequential", it$label, idx = it$idx),
        title = sprintf("Equivalence Sequential Analysis \u2014 %s", it$label),
        opts = opts, alternative = alt, res = it$bf,
        lo_smd = it$pb$low_smd, hi_smd = it$pb$high_smd,
        independent = identical(mode, "independent"),
        y_all = if (identical(mode, "independent")) it$ext$y_all else NULL,
        g_all = if (identical(mode, "independent")) it$ext$g_all else NULL,
        lvls  = if (identical(mode, "independent")) grp_info$levels else NULL,
        diff_vec = it$diff_vec
      )
    }
  }

  report
}

# ---- Exported Bayesian Equivalence Analyses ---------------------------------

#' Bayesian Equivalence Independent Samples T-Test.
#' @export
EquivalenceBayesianIndependentSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalenceBayesianIndependentSamplesTTest",
  options = EquivalenceBayesianIndependentOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .eq_run_bayesian_tost("independent", data, opts)
}

#' Bayesian Equivalence Paired Samples T-Test.
#' @export
EquivalenceBayesianPairedSamplesTTest <- jaspNg::jasp_analysis(
  "EquivalenceBayesianPairedSamplesTTest",
  options = EquivalenceBayesianPairedOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .eq_run_bayesian_tost("paired", data, opts)
}

#' Bayesian Equivalence One Sample T-Test.
#' @export
EquivalenceBayesianOneSampleTTest <- jaspNg::jasp_analysis(
  "EquivalenceBayesianOneSampleTTest",
  options = EquivalenceBayesianOneSampleOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .eq_run_bayesian_tost("one_sample", data, opts)
}
