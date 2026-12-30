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

.eq_evidence_label <- function(bf_in_out) {
  if (!is.finite(bf_in_out)) {
    if (is.nan(bf_in_out) || is.na(bf_in_out)) return("Indeterminate")
    return(if (bf_in_out > 0) "Extreme for H\u2208" else "Indeterminate")
  }
  if (bf_in_out < 0) return("Indeterminate")
  if (bf_in_out == 1) return("No evidence")
  if (bf_in_out == 0) return("Extreme for H\u2209")
  if (bf_in_out > 1) {
    mag <- bf_in_out
    target <- "H\u2208"
  } else {
    mag <- 1 / bf_in_out
    target <- "H\u2209"
  }
  strength <- if (mag < 3) {
    "Anecdotal"
  } else if (mag < 10) {
    "Moderate"
  } else if (mag < 30) {
    "Strong"
  } else if (mag < 100) {
    "Very strong"
  } else {
    "Extreme"
  }
  sprintf("%s for %s", strength, target)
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
  anchors <- c(estimate, ci_lower, ci_upper)
  if (is.finite(low_bound)) anchors <- c(anchors, low_bound)
  if (is.finite(high_bound)) anchors <- c(anchors, high_bound)
  if (!is.null(reference_value) && is.finite(reference_value)) anchors <- c(anchors, reference_value)
  fin <- anchors[is.finite(anchors)]
  if (length(fin) == 0L) fin <- c(-1.0, 1.0)

  lo_a <- min(fin)
  hi_a <- max(fin)
  span <- max(hi_a - lo_a, 0.2)
  pad  <- 0.15 * span
  breaks <- jaspGraphsNg::jg_pretty_breaks(lo_a - pad, hi_a + pad)
  y_min <- min(breaks[1L], lo_a - pad)
  y_max <- max(breaks[length(breaks)], hi_a + pad)

  band_lo <- if (is.finite(low_bound)) low_bound else y_min
  band_hi <- if (is.finite(high_bound)) high_bound else y_max
  band_lo <- max(y_min, min(y_max, band_lo))
  band_hi <- max(y_min, min(y_max, band_hi))

  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min, y_max), zero = FALSE)
  x_enc <- jaspGraphsNg::vl_n(
    "slot",
    title = NULL,
    axis  = jaspGraphsNg::vl_axis(ticks = FALSE, labels = FALSE, domain = FALSE)
  )
  ci_pct <- as.integer(round(ci_level * 100))

  band_df <- data.frame(
    y1     = band_lo,
    y2     = band_hi,
    region = "Equivalence region",
    stringsAsFactors = FALSE
  )
  layers <- list(
    jaspGraphsNg::vl_chart(band_df) |>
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

  b_y <- numeric(0)
  b_lbl <- character(0)
  if (is.finite(low_bound)) {
    b_y <- c(b_y, low_bound)
    b_lbl <- c(b_lbl, "Lower equivalence bound")
  }
  if (is.finite(high_bound)) {
    b_y <- c(b_y, high_bound)
    b_lbl <- c(b_lbl, "Upper equivalence bound")
  }
  if (length(b_y) > 0L) {
    b_df <- data.frame(y = b_y, bound = b_lbl, stringsAsFactors = FALSE)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(b_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.55, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("bound:N", title = "Bound"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_label)
        )
      )
  }

  if (!is.null(reference_value) && is.finite(reference_value)) {
    ref_df <- data.frame(y = as.numeric(reference_value)[1L], label = "Reference", stringsAsFactors = FALSE)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(2, 2), opacity = 0.45, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale)
      )
  }

  est_df <- data.frame(
    slot = "Estimate",
    est  = as.numeric(estimate),
    lo   = as.numeric(ci_lower),
    hi   = as.numeric(ci_upper),
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(est_df) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = jaspGraphsNg::vl_q("lo", title = y_label, scale = y_scale),
      y2 = jaspGraphsNg::vl_field("hi"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("est:Q", format = ".4f", title = "Estimate"),
        jaspGraphsNg::vl_tooltip("lo:Q", format = ".4f", title = sprintf("%d%% CI Lower", ci_pct)),
        jaspGraphsNg::vl_tooltip("hi:Q", format = ".4f", title = sprintf("%d%% CI Upper", ci_pct))
      )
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
      x = x_enc,
      y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Bound"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_label)
      )
    )

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(est_df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 90, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = jaspGraphsNg::vl_q("est", title = y_label, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("est:Q", format = ".4f", title = "Estimate"),
        jaspGraphsNg::vl_tooltip("lo:Q", format = ".4f", title = sprintf("%d%% CI Lower", ci_pct)),
        jaspGraphsNg::vl_tooltip("hi:Q", format = ".4f", title = sprintf("%d%% CI Upper", ci_pct))
      )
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
  x_arr  <- as.numeric(x)
  pr_arr <- as.numeric(prior_density)
  po_arr <- as.numeric(posterior_density)
  ord <- order(x_arr)
  x_arr  <- x_arr[ord]
  pr_arr <- pr_arr[ord]
  po_arr <- po_arr[ord]

  max_y <- max(c(pr_arr, po_arr, 1e-9), na.rm = TRUE)
  y_top <- max_y * if (isTRUE(show_additional_info) && !is.null(ci_lower) && !is.null(ci_upper)) 1.22 else 1.10
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))

  x_lo <- if (is.finite(lower_bound)) max(x_arr[1L], lower_bound) else x_arr[1L]
  x_hi <- if (is.finite(upper_bound)) min(x_arr[length(x_arr)], upper_bound) else x_arr[length(x_arr)]

  layers <- list()
  if (is.finite(x_lo) && is.finite(x_hi) && x_hi > x_lo) {
    xx <- seq(x_lo, x_hi, length.out = 200L)
    pr_in <- stats::approx(x_arr, pr_arr, xout = xx, rule = 2)$y
    po_in <- stats::approx(x_arr, po_arr, xout = xx, rule = 2)$y

    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = xx, density = pr_in)) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = parameter_label),
        y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale)
      )

    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = xx, density = po_in)) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.30, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = parameter_label),
        y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale)
      )
  }

  bx <- numeric(0)
  blbl <- character(0)
  if (is.finite(lower_bound)) {
    bx <- c(bx, lower_bound)
    blbl <- c(blbl, "Lower bound")
  }
  if (is.finite(upper_bound)) {
    bx <- c(bx, upper_bound)
    blbl <- c(blbl, "Upper bound")
  }
  if (length(bx) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = bx, bound = blbl, stringsAsFactors = FALSE)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.6, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = parameter_label),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("bound:N", title = "Boundary"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = parameter_label)
        )
      )
  }

  n_pts <- length(x_arr)
  curves_df <- data.frame(
    x       = c(x_arr, x_arr),
    density = c(pr_arr, po_arr),
    curve   = c(rep("Prior", n_pts), rep("Posterior", n_pts)),
    stringsAsFactors = FALSE
  )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(curves_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = parameter_label),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
      strokeDash = jaspGraphsNg::vl_n(
        "curve",
        title = NULL,
        sort  = c("Posterior", "Prior"),
        scale = jaspGraphsNg::vl_scale(
          domain = c("Posterior", "Prior"),
          range  = I(list(I(list(1, 0)), I(list(6, 4))))
        )
      ),
      color = jaspGraphsNg::vl_n(
        "curve",
        title  = NULL,
        sort   = c("Posterior", "Prior"),
        legend = jaspGraphsNg::vl_legend(title = NULL)
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("curve:N", title = "Distribution"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = parameter_label),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    )

  if (isTRUE(show_additional_info) && !is.null(ci_lower) && !is.null(ci_upper) &&
      is.finite(ci_lower) && is.finite(ci_upper)) {
    bar_y <- max_y * 1.12
    ci_pct <- as.integer(round(ci_level * 100))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(
      data.frame(lo = as.numeric(ci_lower), hi = as.numeric(ci_upper), y = bar_y)
    ) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lo", title = parameter_label),
        x2 = jaspGraphsNg::vl_field("hi"),
        y  = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale)
      )

    ticks_df <- data.frame(
      x     = c(as.numeric(ci_lower), as.numeric(ci_upper)),
      y     = c(bar_y, bar_y),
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
      med_df <- data.frame(x = as.numeric(median), y = bar_y, label = "Posterior Median", stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(med_df) |>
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

  sym <- .eq_bf_symbol(bf_type)
  lines_text <- sprintf(
    "%s = %s  (%s)",
    sym,
    jaspGraphsNg::jg_format_bf_text(bf_in_out, bf_type = bf_type, log_bf10 = log_bf_in_out),
    .eq_evidence_label(bf_in_out)
  )
  if (identical(bf_type, "BF10")) {
    lines_text <- c(
      lines_text,
      sprintf("BF\u2209\u2208 = %s", jaspGraphsNg::jg_format_bf_text(bf_in_out, bf_type = "BF01", log_bf10 = log_bf_in_out))
    )
  }
  if (!is.null(median) && !is.null(ci_lower) && !is.null(ci_upper) &&
      is.finite(median) && is.finite(ci_lower) && is.finite(ci_upper)) {
    ci_pct <- as.integer(round(ci_level * 100))
    lines_text <- c(
      lines_text,
      sprintf("median = %.3f, %d%% CI: [%.3f, %.3f]", as.numeric(median), ci_pct, as.numeric(ci_lower), as.numeric(ci_upper))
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

.eq_add_jeffreys_layers <- function(base_layers, x_max, y_min, y_max, bf_type, y_title) {
  cutoffs <- c(1 / 100, 1 / 30, 1 / 10, 1 / 3, 1, 3, 10, 30, 100)
  top_lbl <- if (identical(bf_type, "BF01")) "H\u2209" else "H\u2208"
  bot_lbl <- if (identical(bf_type, "BF01")) "H\u2208" else "H\u2209"
  to_y <- function(v) if (identical(bf_type, "LogBF10")) log(v) else v

  lo_b <- min(y_min, y_max)
  hi_b <- max(y_min, y_max)
  y_scale <- if (identical(bf_type, "LogBF10")) jaspGraphsNg::vl_scale(type = "linear") else jaspGraphsNg::vl_scale(type = "log")

  cut_y <- to_y(cutoffs)
  in_range <- cut_y >= lo_b & cut_y <= hi_b
  out <- base_layers
  if (any(in_range)) {
    is_null <- abs(cutoffs[in_range] - 1.0) < 1e-12
    other_y <- cut_y[in_range][!is_null]
    null_y  <- cut_y[in_range][is_null]
    if (length(other_y) > 0L) {
      out <- c(list(
        jaspGraphsNg::vl_chart(data.frame(y = other_y)) |>
          jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.35, strokeWidth = 1.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale))
      ), out)
    }
    if (length(null_y) > 0L) {
      out <- c(list(
        jaspGraphsNg::vl_chart(data.frame(y = null_y)) |>
          jaspGraphsNg::vl_mark_rule(opacity = 0.6, strokeWidth = 1.2, clip = TRUE) |>
          jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale))
      ), out)
    }
  }

  band_specs <- list(
    list(1, 3, sprintf("Anecdotal (%s)", top_lbl)),
    list(3, 10, sprintf("Moderate (%s)", top_lbl)),
    list(10, 30, sprintf("Strong (%s)", top_lbl)),
    list(30, 100, sprintf("Very strong (%s)", top_lbl)),
    list(100, 1e6, sprintf("Extreme (%s)", top_lbl)),
    list(1 / 3, 1, sprintf("Anecdotal (%s)", bot_lbl)),
    list(1 / 10, 1 / 3, sprintf("Moderate (%s)", bot_lbl)),
    list(1 / 30, 1 / 10, sprintf("Strong (%s)", bot_lbl)),
    list(1 / 100, 1 / 30, sprintf("Very strong (%s)", bot_lbl)),
    list(1e-6, 1 / 100, sprintf("Extreme (%s)", bot_lbl))
  )
  lbl_y <- numeric(0)
  lbl_txt <- character(0)
  for (bs in band_specs) {
    y_lo <- max(to_y(bs[[1L]]), lo_b)
    y_hi <- min(to_y(bs[[2L]]), hi_b)
    if (y_hi <= y_lo) next
    y_mid <- if (identical(bf_type, "LogBF10")) 0.5 * (y_lo + y_hi) else sqrt(y_lo * y_hi)
    lbl_y <- c(lbl_y, y_mid)
    lbl_txt <- c(lbl_txt, bs[[3L]])
  }
  if (length(lbl_y) > 0L) {
    lbl_df <- data.frame(
      x_edge   = rep(as.numeric(x_max), length(lbl_y)),
      y        = lbl_y,
      evidence = lbl_txt,
      stringsAsFactors = FALSE
    )
    out[[length(out) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
      jaspGraphsNg::vl_mark_text(align = "right", dx = -4, fontSize = 9.5, opacity = 0.65, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("x_edge", title = "n"),
        y    = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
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
  n_arr  <- as.integer(n)
  bf_arr <- as.numeric(bf_in_out)
  log_arr <- if (!is.null(log_bf_in_out)) as.numeric(log_bf_in_out) else NULL

  plot_bf_type <- bf_type
  y_vals <- vapply(seq_along(bf_arr), function(i) {
    jaspGraphsNg::jg_bf_display_value(
      bf_arr[i],
      bf_type   = plot_bf_type,
      log_bf10  = if (!is.null(log_arr)) log_arr[i] else NULL,
      allow_nan = TRUE
    )
  }, numeric(1L))
  if (!identical(plot_bf_type, "LogBF10") && any(!is.finite(y_vals) | y_vals <= 0) && !is.null(log_arr)) {
    plot_bf_type <- "LogBF10"
    y_vals <- log_arr
  }

  y_title <- .eq_bf_symbol(plot_bf_type)
  y_scale <- if (identical(plot_bf_type, "LogBF10")) jaspGraphsNg::vl_scale(type = "linear") else jaspGraphsNg::vl_scale(type = "log")

  all_y <- y_vals
  all_n <- n_arr
  has_rob <- !is.null(robustness_curves) && is.list(robustness_curves) && length(robustness_curves) > 0L

  if (has_rob) {
    parts <- list(data.frame(n = n_arr, y = y_vals, prior = "User prior", stringsAsFactors = FALSE))
    prior_order <- "User prior"
    for (nm in names(robustness_curves)) {
      rc <- robustness_curves[[nm]]
      if (is.null(rc) || length(rc$n) < 1L) next
      rc_n <- as.integer(rc$n)
      rc_bf <- as.numeric(rc$bf10)
      rc_lbf <- if (!is.null(rc$log_bf10)) as.numeric(rc$log_bf10) else NULL
      rc_y <- vapply(seq_along(rc_bf), function(i) {
        jaspGraphsNg::jg_bf_display_value(
          rc_bf[i],
          bf_type   = plot_bf_type,
          log_bf10  = if (!is.null(rc_lbf)) rc_lbf[i] else NULL,
          allow_nan = TRUE
        )
      }, numeric(1L))
      parts[[length(parts) + 1L]] <- data.frame(n = rc_n, y = rc_y, prior = nm, stringsAsFactors = FALSE)
      prior_order <- c(prior_order, nm)
      all_y <- c(all_y, rc_y)
      all_n <- c(all_n, rc_n)
    }
    seq_df <- do.call(rbind, parts)
    seq_df <- seq_df[is.finite(seq_df$y), , drop = FALSE]
    line_layer <- jaspGraphsNg::vl_chart(seq_df) |>
      jaspGraphsNg::vl_mark_line(point = length(n_arr) <= 80L, strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("n", title = "n"),
        y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
        color = jaspGraphsNg::vl_n(
          "prior",
          title  = "Prior",
          sort   = as.list(prior_order),
          legend = jaspGraphsNg::vl_legend(title = "Prior")
        ),
        strokeDash = jaspGraphsNg::vl_n(
          "prior",
          title = "Prior",
          sort  = as.list(prior_order)
        ),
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
        x = jaspGraphsNg::vl_q("n", title = "n"),
        y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("n:Q", title = "n"),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_title)
        )
      )
  }

  layers <- list(line_layer)
  fin_y <- all_y[is.finite(all_y)]
  if (isTRUE(show_evidence_bands) && length(fin_y) > 0L) {
    null_y <- if (identical(plot_bf_type, "LogBF10")) 0.0 else 1.0
    layers <- .eq_add_jeffreys_layers(
      layers,
      x_max   = max(all_n),
      y_min   = min(min(fin_y), null_y),
      y_max   = max(max(fin_y), null_y),
      bf_type = plot_bf_type,
      y_title = y_title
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
  hdr_sym <- .eq_bf_symbol(bf_type)
  header <- .eq_summary_header(
    c(
      sprintf("Final (n = %d): %s = %s", n_arr[last_i], hdr_sym,
              jaspGraphsNg::jg_format_bf_text(final_bf, bf_type = bf_type, log_bf10 = final_lbf)),
      .eq_evidence_label(final_bf)
    ),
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
