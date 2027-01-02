# Theme-free Vega-Lite v6 plots for `jaspEquivalenceTTestsNg` built via `jaspGraphsNg`.
# Aligned 1:1 with NEO JASP plotting rules:
#   - Zero hardcoded fonts/backgrounds/ink colors (theme-free for APA / Dark themes)
#   - No zoom selection params
#   - `clip = TRUE` on curves, ribbons, rectangles, rules, ticks, points
#   - `vl_text()` for nominal text channels
#   - Consistent shared legends on multi-series plots
#   - Lazy `data.frame` attachment via `vl_chart(df)`

.eq_bf_symbol <- function(bf_type) {
  if (identical(bf_type, "BF01")) return("BF\u2209\u2208")
  if (identical(bf_type, "LogBF10")) return("log(BF\u2208\u2209)")
  "BF\u2208\u2209"
}

.eq_sub_hyp_labels <- function(x) {
  gsub("H\u2081", "H\u2208", gsub("H\u2080", "H\u2209", x, fixed = TRUE), fixed = TRUE)
}

.eq_evidence_label <- function(bf_in_out) {
  if (!is.finite(bf_in_out)) {
    if (is.nan(bf_in_out) || is.na(bf_in_out)) return("Indeterminate")
    return(if (bf_in_out > 0) "Extreme for H\u2208" else "Indeterminate")
  }
  if (bf_in_out < 0) return("Indeterminate")
  .eq_sub_hyp_labels(jaspGraphsNg::jg_jeffreys_evidence_label(bf_in_out, hypothesis = "two-sided"))
}

.eq_bound_rules_df <- function(low, high, low_label, high_label) {
  vals <- numeric(0)
  lbls <- character(0)
  if (is.finite(low))  { vals <- c(vals, low);  lbls <- c(lbls, low_label) }
  if (is.finite(high)) { vals <- c(vals, high); lbls <- c(lbls, high_label) }
  if (length(vals) == 0L) return(NULL)
  data.frame(val = vals, bound = lbls, stringsAsFactors = FALSE)
}

.eq_bf_pizza <- function(bf_in_out, log_bf_in_out = NULL, size = 76L) {
  probs <- jaspGraphsNg::jg_bf_posterior_probs(bf_in_out, log_bf10 = log_bf_in_out)
  df <- data.frame(
    hypothesis = c("data | H\u2208", "data | H\u2209"),
    prob       = as.numeric(probs),
    order      = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  radius <- max(16L, as.integer(floor(size * 0.44)))
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_arc(outerRadius = radius, strokeWidth = 1.0) |>
    jaspGraphsNg::vl_encode(
      theta = jaspGraphsNg::vl_q("prob", stack = TRUE),
      order = jaspGraphsNg::vl_q("order"),
      color = jaspGraphsNg::vl_n(
        "hypothesis",
        title  = NULL,
        sort   = c("data | H\u2208", "data | H\u2209"),
        legend = jaspGraphsNg::vl_legend(orient = "right", labelFontSize = 10, symbolSize = 60)
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("hypothesis:N", title = "Evidence"),
        jaspGraphsNg::vl_tooltip("prob:Q", format = ".1%", title = "P(H | data)")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(size), height = as.integer(size))
}

.eq_summary_header <- function(lines, bf_in_out, log_bf_in_out = NULL, show_pizza = TRUE, width = 480L) {
  text_df <- data.frame(
    line = as.character(lines),
    row  = seq.int(0L, length.out = length(lines)),
    stringsAsFactors = FALSE
  )
  text_width <- if (isTRUE(show_pizza)) max(180L, as.integer(width) - 190L) else as.integer(width)
  summary_chart <- jaspGraphsNg::vl_chart(text_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 11) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_value(6),
      y    = jaspGraphsNg::vl_o("row", axis = NULL),
      text = jaspGraphsNg::vl_text("line")
    ) |>
    jaspGraphsNg::vl_properties(width = text_width, height = max(64L, length(lines) * 18L))

  if (!isTRUE(show_pizza)) return(summary_chart)
  pizza <- .eq_bf_pizza(bf_in_out, log_bf_in_out = log_bf_in_out, size = 76L)
  jaspGraphsNg::vl_hconcat(summary_chart, pizza, spacing = 12L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent")
}

# ---- 1. Classical Equivalence Bounds Plot -----------------------------------

.plot_equivalence_bounds <- function(estimate, ci_lower, ci_upper,
                                     low_bound, high_bound,
                                     ci_level, y_label,
                                     reference_value = 0.0,
                                     width = 380L, height = 300L) {
  y_label <- jaspNg::jasp_decode(as.character(y_label)[1L])
  anchors <- c(estimate, ci_lower, ci_upper, low_bound, high_bound, reference_value)
  fin <- anchors[is.finite(anchors)]
  if (length(fin) == 0L) fin <- c(-1.0, 1.0)

  lo_a <- min(fin)
  hi_a <- max(fin)
  pad  <- 0.15 * max(hi_a - lo_a, 0.2)
  breaks <- jaspGraphsNg::jg_pretty_breaks(lo_a - pad, hi_a + pad)
  y_min <- min(breaks[1L], lo_a - pad)
  y_max <- max(breaks[length(breaks)], hi_a + pad)

  band_lo <- max(y_min, min(y_max, if (is.finite(low_bound)) low_bound else y_min))
  band_hi <- max(y_min, min(y_max, if (is.finite(high_bound)) high_bound else y_max))

  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min, y_max), zero = FALSE)
  x_enc <- jaspGraphsNg::vl_n(
    "slot",
    title = NULL,
    axis  = jaspGraphsNg::vl_axis(ticks = FALSE, labels = FALSE, domain = FALSE)
  )
  ci_pct <- as.integer(round(ci_level * 100))

  layers <- list(
    jaspGraphsNg::vl_chart(data.frame(y1 = band_lo, y2 = band_hi, region = "Equivalence region", stringsAsFactors = FALSE)) |>
      jaspGraphsNg::vl_mark_rect(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y  = jaspGraphsNg::vl_q("y1", title = y_label, scale = y_scale),
        y2 = jaspGraphsNg::vl_field("y2"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("region:N", title = "Region"),
          jaspGraphsNg::vl_tooltip("y1:Q", format = ".4f", title = "Lower bound"),
          jaspGraphsNg::vl_tooltip("y2:Q", format = ".4f", title = "Upper bound")
        )
      )
  )

  b_df <- .eq_bound_rules_df(low_bound, high_bound, "Lower equivalence bound", "Upper equivalence bound")
  if (!is.null(b_df)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(b_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.55, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = jaspGraphsNg::vl_q("val", title = y_label, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("bound:N", title = "Bound"),
          jaspGraphsNg::vl_tooltip("val:Q", format = ".4f", title = y_label)
        )
      )
  }

  if (!is.null(reference_value) && is.finite(reference_value)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(
      data.frame(y = as.numeric(reference_value)[1L], label = "Reference", stringsAsFactors = FALSE)
    ) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(2, 2), opacity = 0.45, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale))
  }

  est_df <- data.frame(
    slot = "Estimate", est = as.numeric(estimate), lo = as.numeric(ci_lower), hi = as.numeric(ci_upper),
    stringsAsFactors = FALSE
  )
  est_tt <- list(
    jaspGraphsNg::vl_tooltip("est:Q", format = ".4f", title = "Estimate"),
    jaspGraphsNg::vl_tooltip("lo:Q", format = ".4f", title = sprintf("%d%% CI Lower", ci_pct)),
    jaspGraphsNg::vl_tooltip("hi:Q", format = ".4f", title = sprintf("%d%% CI Upper", ci_pct))
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(est_df) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc, y = jaspGraphsNg::vl_q("lo", title = y_label, scale = y_scale),
      y2 = jaspGraphsNg::vl_field("hi"), tooltip = est_tt
    )

  cap_df <- data.frame(
    slot  = c("Estimate", "Estimate"),
    y     = c(as.numeric(ci_lower), as.numeric(ci_upper)),
    label = c(sprintf("%d%% CI Lower", ci_pct), sprintf("%d%% CI Upper", ci_pct)),
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cap_df) |>
    jaspGraphsNg::vl_mark_tick(thickness = 2.0, size = 18, orient = "horizontal", clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc, y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Bound"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_label)
      )
    )

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(est_df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 90, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc, y = jaspGraphsNg::vl_q("est", title = y_label, scale = y_scale),
      tooltip = est_tt
    )

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ---- 2. Bayesian Equivalence Prior & Posterior Plot -------------------------

.plot_equivalence_prior_posterior <- function(x, prior_density, posterior_density,
                                              lower_bound, upper_bound,
                                              bf_in_out, log_bf_in_out = NULL,
                                              median = NULL, ci_lower = NULL, ci_upper = NULL,
                                              ci_level = 0.95,
                                              prior_prob_in = NULL, post_prob_in = NULL,
                                              parameter_label = "Effect size \u03b4",
                                              bf_type = "BF10",
                                              show_additional_info = TRUE,
                                              width = 480L, height = 300L) {
  parameter_label <- jaspNg::jasp_decode(as.character(parameter_label)[1L])
  ord <- order(as.numeric(x))
  x_arr  <- as.numeric(x)[ord]
  pr_arr <- as.numeric(prior_density)[ord]
  po_arr <- as.numeric(posterior_density)[ord]

  max_y <- max(c(pr_arr, po_arr, 1e-9), na.rm = TRUE)
  has_cri <- isTRUE(show_additional_info) && !is.null(ci_lower) && !is.null(ci_upper) &&
    is.finite(ci_lower) && is.finite(ci_upper)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, max_y * if (has_cri) 1.22 else 1.10))

  x_lo <- if (is.finite(lower_bound)) max(x_arr[1L], lower_bound) else x_arr[1L]
  x_hi <- if (is.finite(upper_bound)) min(x_arr[length(x_arr)], upper_bound) else x_arr[length(x_arr)]

  layers <- list()
  if (is.finite(x_lo) && is.finite(x_hi) && x_hi > x_lo) {
    xx <- seq(x_lo, x_hi, length.out = 200L)
    shade_layer <- function(y_src, op) {
      jaspGraphsNg::vl_chart(data.frame(x = xx, density = stats::approx(x_arr, y_src, xout = xx, rule = 2)$y)) |>
        jaspGraphsNg::vl_mark_area(opacity = op, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = parameter_label),
          y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale)
        )
    }
    layers[[length(layers) + 1L]] <- shade_layer(pr_arr, 0.16)
    layers[[length(layers) + 1L]] <- shade_layer(po_arr, 0.30)
  }

  b_df <- .eq_bound_rules_df(lower_bound, upper_bound, "Lower bound", "Upper bound")
  if (!is.null(b_df)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(b_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.6, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("val", title = parameter_label),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("bound:N", title = "Boundary"),
          jaspGraphsNg::vl_tooltip("val:Q", format = ".4f", title = parameter_label)
        )
      )
  }

  n_pts <- length(x_arr)
  curves_df <- data.frame(
    x = c(x_arr, x_arr), density = c(pr_arr, po_arr),
    curve = c(rep("Prior", n_pts), rep("Posterior", n_pts)),
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(curves_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = parameter_label),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
      strokeDash = jaspGraphsNg::vl_n(
        "curve", title = NULL, sort = c("Posterior", "Prior"),
        scale = jaspGraphsNg::vl_scale(
          domain = c("Posterior", "Prior"),
          range  = I(list(I(list(1, 0)), I(list(6, 4))))
        )
      ),
      color = jaspGraphsNg::vl_n(
        "curve", title = NULL, sort = c("Posterior", "Prior"),
        legend = jaspGraphsNg::vl_legend(title = NULL)
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("curve:N", title = "Distribution"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = parameter_label),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    )

  if (has_cri) {
    bar_y <- max_y * 1.12
    ci_pct <- as.integer(round(ci_level * 100))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(
      data.frame(lo = as.numeric(ci_lower), hi = as.numeric(ci_upper), y = bar_y)
    ) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("lo", title = parameter_label),
        x2 = jaspGraphsNg::vl_field("hi"),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale)
      )

    ticks_df <- data.frame(
      x = c(as.numeric(ci_lower), as.numeric(ci_upper)), y = c(bar_y, bar_y),
      label = c(sprintf("%d%% CI Lower", ci_pct), sprintf("%d%% CI Upper", ci_pct)),
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ticks_df) |>
      jaspGraphsNg::vl_mark_tick(thickness = 2.0, size = 10, orient = "vertical", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = parameter_label),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Bound"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
        )
      )

    if (!is.null(median) && is.finite(median)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(
        data.frame(x = as.numeric(median), y = bar_y, label = "Posterior Median", stringsAsFactors = FALSE)
      ) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = parameter_label),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("label:N", title = "Statistic"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Median")
          )
        )
    }
  }

  main_chart <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))

  if (!isTRUE(show_additional_info)) return(main_chart)

  lines_text <- sprintf(
    "%s = %s  (%s)",
    .eq_bf_symbol(bf_type),
    jaspGraphsNg::jg_format_bf_text(bf_in_out, bf_type = bf_type, log_bf10 = log_bf_in_out),
    .eq_evidence_label(bf_in_out)
  )
  if (identical(bf_type, "BF10")) {
    lines_text <- c(
      lines_text,
      sprintf("BF\u2209\u2208 = %s", jaspGraphsNg::jg_format_bf_text(bf_in_out, bf_type = "BF01", log_bf10 = log_bf_in_out))
    )
  }
  if (!is.null(median) && is.finite(median) && has_cri) {
    lines_text <- c(
      lines_text,
      sprintf("median = %.3f, %d%% CI: [%.3f, %.3f]", as.numeric(median),
              as.integer(round(ci_level * 100)), as.numeric(ci_lower), as.numeric(ci_upper))
    )
  }
  if (!is.null(prior_prob_in) && !is.null(post_prob_in) &&
      is.finite(prior_prob_in) && is.finite(post_prob_in)) {
    lines_text <- c(
      lines_text,
      sprintf("P(\u03b4 \u2208 I) = %.3f \u2192 %.3f", as.numeric(prior_prob_in), as.numeric(post_prob_in))
    )
  }

  header <- .eq_summary_header(lines_text, bf_in_out = bf_in_out, log_bf_in_out = log_bf_in_out, show_pizza = TRUE, width = width)
  jaspGraphsNg::vl_vconcat(header, main_chart, spacing = 6L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent", shape = "independent", strokeDash = "independent")
}

# ---- 3. Bayesian Equivalence Sequential Analysis Plot -----------------------

.eq_nice_int_log_ticks <- function(y_lo, y_hi) {
  lo <- min(as.numeric(y_lo), 0.0)
  hi <- max(as.numeric(y_hi), 0.0)
  span <- max(hi - lo, 2.0)
  raw_step <- max(span / 5.0, 1.0)
  mag <- 10.0^floor(log10(raw_step))
  step <- 10.0 * mag
  for (mult in c(1.0, 2.0, 5.0, 10.0)) {
    cand <- mult * mag
    if (cand >= raw_step - 1e-12) {
      step <- cand
      break
    }
  }
  pad <- 0.04 * span
  k_lo <- if (lo < 0.0) as.integer(floor((lo - pad) / step)) else 0L
  k_hi <- if (hi > 0.0) as.integer(ceiling((hi + pad) / step)) else 0L
  if (k_lo == 0L && k_hi == 0L) {
    k_lo <- -1L
    k_hi <- 1L
  }
  vals <- as.numeric(seq.int(k_lo, k_hi) * step)
  list(dom_lo = vals[1L], dom_hi = vals[length(vals)], values = vals)
}

.eq_format_pow10_bf_label <- function(exp_p) {
  if (exp_p == 0L) return("1")
  if (exp_p >= 1L && exp_p <= 4L) return(sprintf("%.0f", 10.0^exp_p))
  if (exp_p <= -1L && exp_p >= -3L) return(sprintf("1/%.0f", 10.0^(-exp_p)))
  if (exp_p > 0L) sprintf("1e+%d", exp_p) else sprintf("1e%d", exp_p)
}

.eq_seq_y_scale_axis <- function(y_min_data, y_max_data, plot_bf_type) {
  if (identical(plot_bf_type, "LogBF10")) {
    tk <- .eq_nice_int_log_ticks(y_min_data, y_max_data)
    return(list(
      dom_lo = tk$dom_lo,
      dom_hi = tk$dom_hi,
      scale  = jaspGraphsNg::vl_scale(type = "linear", domain = c(tk$dom_lo, tk$dom_hi), zero = FALSE, nice = FALSE),
      axis   = jaspGraphsNg::vl_axis(values = tk$values)
    ))
  }

  lo_d <- min(as.numeric(y_min_data), 1.0)
  hi_d <- max(as.numeric(y_max_data), 1.0)

  if (lo_d >= 1 / 100 && hi_d <= 100) {
    lm_vals <- c(1 / 100, 1 / 30, 1 / 10, 1 / 3, 1, 3, 10, 30, 100)
    lm_lbls <- c("1/100", "1/30", "1/10", "1/3", "1", "3", "10", "30", "100")
    lo_target <- if (lo_d < 1.0) lo_d * 0.92 else 1 / 3
    hi_target <- if (hi_d > 1.0) hi_d * 1.08 else 3.0
    le_idx <- which(lm_vals <= lo_target + 1e-12)
    dom_lo <- if (length(le_idx) > 0L) lm_vals[max(le_idx)] else lm_vals[1L]
    ge_idx <- which(lm_vals >= hi_target - 1e-12)
    dom_hi <- if (length(ge_idx) > 0L) lm_vals[min(ge_idx)] else lm_vals[length(lm_vals)]
    keep <- lm_vals >= dom_lo - 1e-12 & lm_vals <= dom_hi + 1e-12
    tv <- lm_vals[keep]
    tl <- lm_lbls[keep]
    parts <- sprintf("abs(log(datum.value) - %.6f) < 0.02 ? '%s'", log(tv), tl)
    expr <- paste0(paste(parts, collapse = " : "), " : format(datum.value, '.2g')")
    return(list(
      dom_lo = dom_lo,
      dom_hi = dom_hi,
      scale  = jaspGraphsNg::vl_scale(type = "log", domain = c(dom_lo, dom_hi), nice = FALSE),
      axis   = jaspGraphsNg::vl_axis(values = as.numeric(tv), labelExpr = expr)
    ))
  }

  p_lo <- min(-1L, as.integer(floor(log10(max(lo_d, 1e-300)))))
  p_hi <- max( 1L, as.integer(ceiling(log10(min(hi_d, 1e300)))))
  span_p <- max(p_hi - p_lo, 2L)
  e_step <- 1L
  for (cand in c(1L, 2L, 3L, 5L, 10L, 20L, 50L)) {
    if (span_p / cand <= 7) {
      e_step <- cand
      break
    }
  }
  p_lo <- as.integer(floor(p_lo / e_step) * e_step)
  p_hi <- as.integer(ceiling(p_hi / e_step) * e_step)
  exps <- sort(unique(c(seq.int(p_lo, p_hi, by = e_step), 0L)))
  tv <- 10.0^exps
  tl <- vapply(exps, .eq_format_pow10_bf_label, character(1L))
  parts <- sprintf("abs(log(datum.value) / LN10 - %d) < 0.05 ? '%s'", exps, tl)
  expr <- paste0(paste(parts, collapse = " : "), " : format(datum.value, '.1e')")
  list(
    dom_lo = tv[1L],
    dom_hi = tv[length(tv)],
    scale  = jaspGraphsNg::vl_scale(type = "log", domain = c(tv[1L], tv[length(tv)]), nice = FALSE),
    axis   = jaspGraphsNg::vl_axis(values = as.numeric(tv), labelExpr = expr)
  )
}

.eq_add_jeffreys_layers <- function(base_layers, y_min, y_max, bf_type, y_title,
                                    y_scale, y_axis, height = 320L) {
  is_log <- identical(bf_type, "LogBF10")
  cutoffs <- c(1 / 100, 1 / 30, 1 / 10, 1 / 3, 1, 3, 10, 30, 100)
  top_lbl <- if (identical(bf_type, "BF01")) "H\u2209" else "H\u2208"
  bot_lbl <- if (identical(bf_type, "BF01")) "H\u2208" else "H\u2209"
  to_y   <- function(v) if (is_log) log(v) else v
  to_lin <- function(v) if (is_log) v else log(pmax(v, 1e-300))

  lo_b <- min(y_min, y_max)
  hi_b <- max(y_min, y_max)
  lin_lo <- to_lin(lo_b)
  lin_hi <- to_lin(hi_b)
  lin_span <- max(lin_hi - lin_lo, 1e-9)

  c_y <- to_y(cutoffs)
  keep_c <- c_y >= lo_b & c_y <= hi_b
  rules_df <- data.frame(
    y       = c_y[keep_c],
    is_null = abs(cutoffs[keep_c] - 1.0) < 1e-12
  )

  band_lo <- c(1, 3, 10, 30, 100, 1 / 3, 1 / 10, 1 / 30, 1 / 100, 1e-300)
  band_hi <- c(3, 10, 30, 100, 1e300, 1, 1 / 3, 1 / 10, 1 / 30, 1 / 100)
  band_nm <- c(
    sprintf("Anecdotal (%s)", top_lbl),
    sprintf("Moderate (%s)", top_lbl),
    sprintf("Strong (%s)", top_lbl),
    sprintf("Very strong (%s)", top_lbl),
    sprintf("Extreme (%s)", top_lbl),
    sprintf("Anecdotal (%s)", bot_lbl),
    sprintf("Moderate (%s)", bot_lbl),
    sprintf("Strong (%s)", bot_lbl),
    sprintf("Very strong (%s)", bot_lbl),
    sprintf("Extreme (%s)", bot_lbl)
  )
  lbl_y <- numeric(0)
  lbl_t <- character(0)
  for (i in seq_along(band_nm)) {
    ylo <- max(to_y(band_lo[i]), lo_b)
    yhi <- min(to_y(band_hi[i]), hi_b)
    if (yhi <= ylo) next
    band_px <- ((to_lin(yhi) - to_lin(ylo)) / lin_span) * as.numeric(height)
    if (band_px < 13.0) next
    ymid <- if (is_log) 0.5 * (ylo + yhi) else sqrt(ylo * yhi)
    lbl_y <- c(lbl_y, ymid)
    lbl_t <- c(lbl_t, band_nm[i])
  }

  y_enc <- jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale, axis = y_axis)
  out <- base_layers
  if (nrow(rules_df) > 0L) {
    other_df <- rules_df[!rules_df$is_null, , drop = FALSE]
    null_df  <- rules_df[rules_df$is_null,  , drop = FALSE]
    if (nrow(other_df) > 0L) {
      out <- c(list(
        jaspGraphsNg::vl_chart(other_df) |>
          jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.35, strokeWidth = 1.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(y = y_enc)
      ), out)
    }
    if (nrow(null_df) > 0L) {
      out <- c(list(
        jaspGraphsNg::vl_chart(null_df) |>
          jaspGraphsNg::vl_mark_rule(opacity = 0.6, strokeWidth = 1.2, clip = TRUE) |>
          jaspGraphsNg::vl_encode(y = y_enc)
      ), out)
    }
  }

  if (length(lbl_y) > 0L) {
    lbl_df <- data.frame(y = lbl_y, evidence = lbl_t, stringsAsFactors = FALSE)
    # Anchor evidence labels outside the right edge of the plot frame so they never collide with the trajectory.
    out[[length(out) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
      jaspGraphsNg::vl_mark_text(align = "left", dx = 8, baseline = "middle", fontSize = 10, opacity = 0.78) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_value("width"),
        y    = y_enc,
        text = jaspGraphsNg::vl_text("evidence")
      )
  }
  out
}

.plot_equivalence_sequential <- function(n, bf_in_out, log_bf_in_out = NULL,
                                         bf_type = "BF10",
                                         robustness_curves = NULL,
                                         show_evidence_bands = TRUE,
                                         show_pizza = TRUE,
                                         width = 480L, height = 320L) {
  n_arr   <- as.integer(n)
  bf_arr  <- as.numeric(bf_in_out)
  log_arr <- if (!is.null(log_bf_in_out)) as.numeric(log_bf_in_out) else NULL

  plot_bf_type <- bf_type
  y_vals <- jaspBayesNg::jb_recode_bf(bf_arr, plot_bf_type, log_bf10 = log_arr)
  if (!identical(plot_bf_type, "LogBF10") && any(!is.finite(y_vals) | y_vals <= 0) && !is.null(log_arr)) {
    plot_bf_type <- "LogBF10"
    y_vals <- log_arr
  }

  y_title <- .eq_bf_symbol(plot_bf_type)

  all_y <- y_vals
  all_n <- n_arr
  has_rob <- !is.null(robustness_curves) && is.list(robustness_curves) && length(robustness_curves) > 0L

  parts <- list(data.frame(n = n_arr, y = y_vals, prior = "User prior", stringsAsFactors = FALSE))
  prior_order <- "User prior"
  if (has_rob) {
    for (nm in names(robustness_curves)) {
      rc <- robustness_curves[[nm]]
      if (is.null(rc) || length(rc$n) < 1L) next
      rc_n <- as.integer(rc$n)
      rc_y <- jaspBayesNg::jb_recode_bf(
        as.numeric(rc$bf10), plot_bf_type,
        log_bf10 = if (!is.null(rc$log_bf10)) as.numeric(rc$log_bf10) else NULL
      )
      parts[[length(parts) + 1L]] <- data.frame(n = rc_n, y = rc_y, prior = nm, stringsAsFactors = FALSE)
      prior_order <- c(prior_order, nm)
      all_y <- c(all_y, rc_y)
      all_n <- c(all_n, rc_n)
    }
  }

  fin_y <- all_y[is.finite(all_y) & (identical(plot_bf_type, "LogBF10") | all_y > 0)]
  null_y <- if (identical(plot_bf_type, "LogBF10")) 0.0 else 1.0
  ysa <- .eq_seq_y_scale_axis(
    if (length(fin_y) > 0L) min(fin_y) else null_y,
    if (length(fin_y) > 0L) max(fin_y) else null_y,
    plot_bf_type
  )
  x_max <- as.integer(max(all_n))
  x_min <- if (x_max >= 5L) 0L else as.integer(min(all_n))
  x_max_dom <- as.numeric(x_max) + max(0.5, 0.015 * as.numeric(x_max))
  x_enc <- jaspGraphsNg::vl_q("n", title = "n", scale = jaspGraphsNg::vl_scale(domain = c(as.numeric(x_min), x_max_dom), nice = FALSE))
  y_enc <- jaspGraphsNg::vl_q("y", title = y_title, scale = ysa$scale, axis = ysa$axis)

  if (has_rob) {
    seq_df <- do.call(rbind, parts)
    seq_df <- seq_df[is.finite(seq_df$y), , drop = FALSE]
    line_layer <- jaspGraphsNg::vl_chart(seq_df) |>
      jaspGraphsNg::vl_mark_line(point = length(n_arr) <= 80L, strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = y_enc,
        color = jaspGraphsNg::vl_n(
          "prior", title = "Prior", sort = as.list(prior_order),
          legend = jaspGraphsNg::vl_legend(title = "Prior")
        ),
        strokeDash = jaspGraphsNg::vl_n("prior", title = "Prior", sort = as.list(prior_order)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("prior:N", title = "Prior"),
          jaspGraphsNg::vl_tooltip("n:Q", title = "n"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_title)
        )
      )
  } else {
    seq_df <- data.frame(n = n_arr, y = y_vals)
    seq_df <- seq_df[is.finite(seq_df$y), , drop = FALSE]
    line_layer <- jaspGraphsNg::vl_chart(seq_df) |>
      jaspGraphsNg::vl_mark_line(point = length(n_arr) <= 80L, strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("n:Q", title = "n"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_title)
        )
      )
  }

  layers <- list(line_layer)
  if (isTRUE(show_evidence_bands) && length(fin_y) > 0L) {
    layers <- .eq_add_jeffreys_layers(
      layers,
      y_min   = ysa$dom_lo,
      y_max   = ysa$dom_hi,
      bf_type = plot_bf_type,
      y_title = y_title,
      y_scale = ysa$scale,
      y_axis  = ysa$axis,
      height  = as.integer(height)
    )
  }

  main_chart <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (has_rob) {
    main_chart <- main_chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared", strokeDash = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared", strokeDash = "shared")
  }
  if (!isTRUE(show_pizza)) return(main_chart)

  last_i <- length(bf_arr)
  final_bf <- bf_arr[last_i]
  final_lbf <- if (!is.null(log_arr)) log_arr[last_i] else NULL
  header_lines <- sprintf(
    "Final (n = %d): %s = %s",
    n_arr[last_i], .eq_bf_symbol(bf_type),
    jaspGraphsNg::jg_format_bf_text(final_bf, bf_type = bf_type, log_bf10 = final_lbf)
  )
  if (identical(bf_type, "BF10")) {
    header_lines <- c(
      header_lines,
      sprintf("BF\u2209\u2208 = %s", jaspGraphsNg::jg_format_bf_text(final_bf, bf_type = "BF01", log_bf10 = final_lbf))
    )
  } else if (identical(bf_type, "BF01")) {
    header_lines <- c(
      header_lines,
      sprintf("BF\u2208\u2209 = %s", jaspGraphsNg::jg_format_bf_text(final_bf, bf_type = "BF10", log_bf10 = final_lbf))
    )
  }
  header_lines <- c(header_lines, .eq_evidence_label(final_bf))

  header <- .eq_summary_header(
    header_lines,
    bf_in_out     = if (is.finite(final_bf) && final_bf >= 0) final_bf else 1.0,
    log_bf_in_out = final_lbf,
    show_pizza    = TRUE,
    width         = width
  )
  if (has_rob) {
    jaspGraphsNg::vl_vconcat(header, main_chart, spacing = 6L) |>
      jaspGraphsNg::vl_resolve_scale(color = "independent", strokeDash = "independent")
  } else {
    jaspGraphsNg::vl_vconcat(header, main_chart, spacing = 6L) |>
      jaspGraphsNg::vl_resolve_scale(color = "independent")
  }
}
