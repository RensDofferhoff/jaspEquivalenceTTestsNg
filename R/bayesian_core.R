# Pure R Bayesian Equivalence T-Test statistical core (`jaspEquivalenceTTestsNg`).
# Uses `metaBMA::prior` (truncated Cauchy / Student-t / Normal prior integrals),
# exact log-stabilized adaptive quadrature (`stats::integrate`) of the Gronau et al.
# (2020) noncentral-t posterior, and `BayesFactor::ttestBF` for sequential robustness.
# Strictly single-threaded (no parallel / cores > 1).

# ---- Prior Mass & Log-Density -----------------------------------------------

.eq_support_bounds <- function(alternative) {
  alt <- jaspBayesNg::jb_normalize_hypothesis(alternative)
  list(
    lo = if (identical(alt, "greater")) 0.0 else -Inf,
    hi = if (identical(alt, "less"))    0.0 else Inf
  )
}

.eq_untrunc_cdf <- function(x, family, loc, scale, df) {
  if (identical(family, "norm")) stats::pnorm(x, mean = loc, sd = scale) else stats::pt((x - loc) / scale, df = df)
}

.eq_untrunc_logpdf <- function(x, family, loc, scale, df) {
  if (identical(family, "norm")) {
    stats::dnorm(x, mean = loc, sd = scale, log = TRUE)
  } else {
    stats::dt((x - loc) / scale, df = df, log = TRUE) - log(scale)
  }
}

.eq_prior_mass <- function(lo, hi, family, loc, scale, df, alternative) {
  sup <- .eq_support_bounds(alternative)
  eff_lo <- max(lo, sup$lo)
  eff_hi <- min(hi, sup$hi)
  if (!is.finite(eff_lo) && !is.finite(eff_hi) && eff_lo < 0 && eff_hi > 0) {
    return(list(pr_in = 1.0, pr_out = 0.0, abs_error = 0.0))
  }
  if (eff_lo >= eff_hi) {
    return(list(pr_in = 0.0, pr_out = 1.0, abs_error = 0.0))
  }

  # Exact analytical CDF mass (for cross-check & microscopic / extreme intervals)
  f_sup_lo <- if (is.infinite(sup$lo)) 0.0 else .eq_untrunc_cdf(sup$lo, family, loc, scale, df)
  f_sup_hi <- if (is.infinite(sup$hi)) 1.0 else .eq_untrunc_cdf(sup$hi, family, loc, scale, df)
  norm_c <- max(f_sup_hi - f_sup_lo, 1e-300)

  f_lo <- if (is.infinite(eff_lo)) 0.0 else .eq_untrunc_cdf(eff_lo, family, loc, scale, df)
  f_hi <- if (is.infinite(eff_hi)) 1.0 else .eq_untrunc_cdf(eff_hi, family, loc, scale, df)
  exact_in  <- max(0.0, min(1.0, (f_hi - f_lo) / norm_c))
  exact_out <- max(0.0, min(1.0, ((f_lo - f_sup_lo) + (f_sup_hi - f_hi)) / norm_c))

  # Use Classic's `metaBMA::prior` + `stats::integrate` when integer df (or normal) and non-microscopic width
  use_metabma <- identical(family, "norm") || (is.finite(df) && abs(df - round(df)) < 1e-9)
  narrow <- is.finite(eff_lo) && is.finite(eff_hi) && (eff_hi - eff_lo) <= 1e-9
  if (use_metabma && !narrow) {
    pr_res <- tryCatch({
      pr_obj <- if (identical(family, "norm")) {
        metaBMA::prior("norm", c(mean = loc, sd = scale), lower = sup$lo, upper = sup$hi)
      } else {
        metaBMA::prior("t", c(location = loc, scale = scale, nu = round(df)), lower = sup$lo, upper = sup$hi)
      }
      int <- stats::integrate(pr_obj, lower = eff_lo, upper = eff_hi, rel.tol = 1e-10, subdivisions = 500L)
      if (is.finite(int$value) && int$value > 0 && int$value <= 1) {
        val_in  <- int$value
        val_out <- if (val_in > 0.999999) exact_out else max(0.0, 1.0 - val_in)
        list(pr_in = val_in, pr_out = val_out, abs_error = as.numeric(int$abs.error))
      } else {
        NULL
      }
    }, error = function(e) NULL)
    if (!is.null(pr_res)) return(pr_res)
  }

  list(pr_in = exact_in, pr_out = exact_out, abs_error = .Machine$double.eps)
}

.eq_prior_density_vec <- function(delta, family, loc, scale, df, alternative) {
  sup <- .eq_support_bounds(alternative)
  f_sup_lo <- if (is.infinite(sup$lo)) 0.0 else .eq_untrunc_cdf(sup$lo, family, loc, scale, df)
  f_sup_hi <- if (is.infinite(sup$hi)) 1.0 else .eq_untrunc_cdf(sup$hi, family, loc, scale, df)
  norm_c <- max(f_sup_hi - f_sup_lo, 1e-300)

  d <- exp(.eq_untrunc_logpdf(delta, family, loc, scale, df)) / norm_c
  d[delta < sup$lo | delta > sup$hi | !is.finite(d) | d < 0] <- 0.0
  d
}

# ---- Robust Adaptive Piecewise Integration ----------------------------------

.eq_integrate_segment <- function(f, a, b) {
  if (a >= b) return(list(value = 0.0, abs.error = 0.0))
  # Microscopic finite segment: 3-point Gauss-Legendre rule avoids quadrature failure
  if (is.finite(a) && is.finite(b) && (b - a) <= 1e-9) {
    mid <- 0.5 * (a + b)
    hw  <- 0.5 * (b - a)
    off <- hw * sqrt(3 / 5)
    vals <- f(c(mid - off, mid, mid + off))
    vals[!is.finite(vals)] <- 0.0
    val <- hw * (5 / 9 * vals[1L] + 8 / 9 * vals[2L] + 5 / 9 * vals[3L])
    return(list(value = max(0.0, val), abs.error = abs(val) * 1e-12))
  }

  rel_tol <- 1e-8
  subdivisions <- 200L
  last_res <- NULL
  for (iter in seq_len(6L)) {
    r <- try(
      stats::integrate(f, lower = a, upper = b, rel.tol = rel_tol, subdivisions = subdivisions),
      silent = TRUE
    )
    if (inherits(r, "try-error")) {
      msg <- conditionMessage(attr(r, "condition"))
      if (grepl("maximum number of subdivisions", msg, fixed = TRUE)) {
        subdivisions <- min(subdivisions * 2L, 2000L)
        next
      }
      rel_tol <- max(rel_tol * 10, 1e-4)
    } else {
      last_res <- list(value = max(0.0, r$value), abs.error = as.numeric(r$abs.error))
      if (r$value == 0 || r$value >= r$abs.error) break
      rel_tol <- max(rel_tol * 1e-2, 1e-12)
    }
  }
  last_res %||% list(value = NA_real_, abs.error = NA_real_)
}

.eq_integrate_piecewise <- function(f, a, b, anchors = numeric(0)) {
  if (a >= b) return(list(value = 0.0, abs.error = 0.0))
  pts <- sort(unique(anchors[is.finite(anchors) & anchors > a & anchors < b]))
  edges <- c(a, pts, b)
  tot_val <- 0.0
  tot_err <- 0.0
  for (i in seq_len(length(edges) - 1L)) {
    seg <- .eq_integrate_segment(f, edges[i], edges[i + 1L])
    if (!is.finite(seg$value)) return(list(value = NA_real_, abs.error = NA_real_))
    tot_val <- tot_val + seg$value
    tot_err <- tot_err + seg$abs.error
  }
  list(value = tot_val, abs.error = tot_err)
}

# ---- Core Bayesian Equivalence BF Computation -------------------------------

.eq_compute_bf <- function(t_val, n1, n2 = 0, independent = FALSE,
                           lo_smd, hi_smd, alternative = "two-sided",
                           prior_family = "t", prior_loc = 0.0,
                           prior_scale = 0.707, prior_df = 1.0,
                           prior_mass = NULL) {
  if (!is.finite(t_val)) {
    stop("Cannot compute Bayes factor for non-finite t statistic.", call. = FALSE)
  }
  neff <- if (isTRUE(independent)) (as.numeric(n1) * as.numeric(n2)) / (as.numeric(n1) + as.numeric(n2)) else as.numeric(n1)
  nu   <- if (isTRUE(independent)) as.numeric(n1) + as.numeric(n2) - 2 else as.numeric(n1) - 1
  if (!is.finite(neff) || neff <= 0 || !is.finite(nu) || nu <= 0) {
    stop("Invalid sample sizes / degrees of freedom for Bayesian equivalence test.", call. = FALSE)
  }

  sup <- .eq_support_bounds(alternative)
  eff_lo <- max(as.numeric(lo_smd), sup$lo)
  eff_hi <- min(as.numeric(hi_smd), sup$hi)
  if (eff_lo >= eff_hi) {
    stop("Effective equivalence interval inside hypothesis support is empty.", call. = FALSE)
  }

  # Step 1: Prior probability inside / outside equivalence interval
  pr <- prior_mass %||% .eq_prior_mass(lo_smd, hi_smd, prior_family, prior_loc, prior_scale, prior_df, alternative)
  pr_in  <- pr$pr_in
  pr_out <- pr$pr_out
  err_pr <- pr$abs_error

  # Step 2: Unnormalized log-posterior integrand shifted by approximate peak for stability
  sqrt_n <- sqrt(neff)
  d_hat  <- t_val / sqrt_n

  log_g <- function(delta) {
    out <- rep(-Inf, length(delta))
    ncp <- sqrt_n * delta
    ok <- is.finite(delta) & abs(ncp - t_val) < 120 + 20 * abs(t_val)
    if (any(ok)) {
      ll <- suppressWarnings(stats::dt(x = t_val, df = nu, ncp = ncp[ok], log = TRUE))
      lp <- .eq_untrunc_logpdf(delta[ok], prior_family, prior_loc, prior_scale, prior_df)
      v <- ll + lp
      v[!is.finite(v)] <- -Inf
      out[ok] <- v
    }
    out
  }

  cand <- c(d_hat, prior_loc, 0.0)
  if (is.finite(eff_lo)) cand <- c(cand, eff_lo)
  if (is.finite(eff_hi)) cand <- c(cand, eff_hi)
  if (is.finite(eff_lo) && is.finite(eff_hi)) cand <- c(cand, 0.5 * (eff_lo + eff_hi))
  cand <- unique(pmax(sup$lo, pmin(sup$hi, cand)))
  cand <- cand[is.finite(cand)]
  m_log <- max(log_g(cand))
  if (!is.finite(m_log)) {
    stop("Posterior integration failed because log-integrand is non-finite.", call. = FALSE)
  }

  g_shifted <- function(delta) {
    v <- exp(log_g(delta) - m_log)
    v[!is.finite(v) | v < 0] <- 0.0
    v
  }

  anchors   <- unique(c(d_hat, prior_loc))
  int_in    <- .eq_integrate_piecewise(g_shifted, eff_lo, eff_hi, anchors = anchors)
  int_left  <- if (eff_lo > sup$lo) .eq_integrate_piecewise(g_shifted, sup$lo, eff_lo, anchors = anchors) else list(value = 0.0, abs.error = 0.0)
  int_right <- if (eff_hi < sup$hi) .eq_integrate_piecewise(g_shifted, eff_hi, sup$hi, anchors = anchors) else list(value = 0.0, abs.error = 0.0)

  if (!is.finite(int_in$value) || !is.finite(int_left$value) || !is.finite(int_right$value)) {
    stop("Not able to calculate Bayes factor because numerical integration did not converge.", call. = FALSE)
  }

  val_in  <- int_in$value
  val_out <- int_left$value + int_right$value
  denom   <- val_in + val_out
  if (!is.finite(denom) || denom <= 0) {
    stop("Not able to calculate Bayes factor while the integration was too unstable.", call. = FALSE)
  }

  po_in  <- max(0.0, min(1.0, val_in / denom))
  po_out <- max(0.0, min(1.0, val_out / denom))
  err_po <- (int_in$abs.error + int_left$abs.error + int_right$abs.error) / denom

  # Step 3: Overlapping and non-overlapping Bayes factors
  bf_in_all  <- if (pr_in > 0) po_in / pr_in else Inf
  bf_out_all <- if (pr_out > 0) po_out / pr_out else Inf

  log_bf_in_all  <- if (po_in > 0 && pr_in > 0) log(po_in) - log(pr_in) else if (po_in == 0) -Inf else Inf
  log_bf_out_all <- if (po_out > 0 && pr_out > 0) log(po_out) - log(pr_out) else if (po_out == 0) -Inf else Inf
  log_bf_in_out  <- log_bf_in_all - log_bf_out_all
  bf_in_out      <- jaspBayesNg::jb_safe_exp(log_bf_in_out)

  if (is.na(bf_in_all) || is.na(bf_out_all) || bf_in_all < 0 || bf_out_all < 0) {
    stop("Not able to calculate Bayes factor while the integration was too unstable.", call. = FALSE)
  }

  err_in_all  <- (err_pr + err_po) / bf_in_all
  err_out_all <- (err_pr + err_po) / bf_out_all
  err_in_out  <- (2 * (err_pr + err_po)) / bf_in_out

  list(
    bf_in_all      = as.numeric(bf_in_all),
    bf_out_all     = as.numeric(bf_out_all),
    bf_in_out      = as.numeric(bf_in_out),
    log_bf_in_all  = as.numeric(log_bf_in_all),
    log_bf_out_all = as.numeric(log_bf_out_all),
    log_bf_in_out  = as.numeric(log_bf_in_out),
    prior_prob_in  = as.numeric(pr_in),
    prior_prob_out = as.numeric(pr_out),
    post_prob_in   = as.numeric(po_in),
    post_prob_out  = as.numeric(po_out),
    error_prior    = as.numeric(err_pr),
    error_post     = as.numeric(err_po),
    error_in_all   = if (is.finite(err_in_all)) as.numeric(err_in_all) else NA_real_,
    error_out_all  = if (is.finite(err_out_all)) as.numeric(err_out_all) else NA_real_,
    error_in_out   = if (is.finite(err_in_out)) as.numeric(err_in_out) else NA_real_,
    t_stat         = as.numeric(t_val),
    df             = as.numeric(nu),
    n_eff          = as.numeric(neff),
    n1             = as.integer(n1),
    n2             = if (isTRUE(independent)) as.integer(n2) else NULL
  )
}

# ---- Prior & Posterior Curve + Median & 95% CrI -----------------------------

.eq_compute_posterior_curve <- function(t_val, n1, n2 = 0, independent = FALSE,
                                        alternative = "two-sided",
                                        prior_family = "t", prior_loc = 0.0,
                                        prior_scale = 0.707, prior_df = 1.0,
                                        ci_level = 0.95) {
  alt  <- jaspBayesNg::jb_normalize_hypothesis(alternative)
  neff <- if (isTRUE(independent)) (as.numeric(n1) * as.numeric(n2)) / (as.numeric(n1) + as.numeric(n2)) else as.numeric(n1)
  nu   <- if (isTRUE(independent)) as.numeric(n1) + as.numeric(n2) - 2 else as.numeric(n1) - 1
  d_hat  <- t_val / sqrt(neff)
  se_hat <- max(0.35, (1 / sqrt(neff)) * sqrt(1 + 0.5 * d_hat^2))
  sup <- .eq_support_bounds(alt)

  int_lo <- if (is.finite(sup$lo)) sup$lo else min(-6.0, d_hat - 8 * se_hat, prior_loc - 5 * prior_scale)
  int_hi <- if (is.finite(sup$hi)) sup$hi else max( 6.0, d_hat + 8 * se_hat, prior_loc + 5 * prior_scale)

  near_lo <- max(int_lo, d_hat - 3 * se_hat)
  near_hi <- min(int_hi, d_hat + 3 * se_hat)
  int_grid <- sort(unique(c(
    if (int_lo <= 0 && int_hi >= 0) 0.0 else numeric(0),
    seq(int_lo, int_hi, length.out = 500L),
    if (near_hi > near_lo) seq(near_lo, near_hi, length.out = 200L) else numeric(0),
    if (identical(alt, "greater")) seq(0.0, min(int_hi, 0.5), length.out = 60L) else numeric(0),
    if (identical(alt, "less"))    seq(max(int_lo, -0.5), 0.0, length.out = 60L) else numeric(0)
  )))
  int_grid <- int_grid[int_grid >= int_lo & int_grid <= int_hi]

  prior_int <- .eq_prior_density_vec(int_grid, prior_family, prior_loc, prior_scale, prior_df, alt)
  log_lik_int <- suppressWarnings(stats::dt(x = t_val, df = nu, ncp = sqrt(neff) * int_grid, log = TRUE))
  log_unnorm_int <- ifelse(prior_int > 0 & is.finite(log_lik_int), log_lik_int + log(prior_int), -Inf)
  m_log <- max(log_unnorm_int)
  unnorm_int <- if (is.finite(m_log)) exp(log_unnorm_int - m_log) else rep(0.0, length(int_grid))

  trap <- 0.5 * (unnorm_int[-length(unnorm_int)] + unnorm_int[-1L]) * diff(int_grid)
  area <- sum(trap)
  cdf  <- c(0.0, cumsum(trap) / max(area, 1e-300))

  q_fn <- function(p) {
    idx <- which(cdf >= p)[1L]
    if (is.na(idx)) return(int_grid[length(int_grid)])
    if (idx <= 1L) return(int_grid[1L])
    c0 <- cdf[idx - 1L]; c1 <- cdf[idx]
    if (c1 <= c0) return(int_grid[idx])
    int_grid[idx - 1L] + (p - c0) / (c1 - c0) * (int_grid[idx] - int_grid[idx - 1L])
  }

  alpha_ci <- (1.0 - ci_level) / 2.0
  med   <- q_fn(0.5)
  ci_lo <- q_fn(alpha_ci)
  ci_hi <- q_fn(1.0 - alpha_ci)

  ci_span <- if (is.finite(ci_lo) && is.finite(ci_hi)) max(ci_hi - ci_lo, 0.1) else 0.5
  pr_lo <- min(-2.0, prior_loc - 2.0 * prior_scale)
  pr_hi <- max( 2.0, prior_loc + 2.0 * prior_scale)
  lo_x <- if (identical(alt, "greater")) 0.0 else if (is.finite(ci_lo)) min(pr_lo, ci_lo - 1.2 * ci_span) else pr_lo
  hi_x <- if (identical(alt, "less"))    0.0 else if (is.finite(ci_hi)) max(pr_hi, ci_hi + 1.2 * ci_span) else pr_hi

  ci_seg <- if (is.finite(ci_lo) && is.finite(ci_hi) && min(hi_x, ci_hi) > max(lo_x, ci_lo)) {
    seq(max(lo_x, ci_lo), min(hi_x, ci_hi), length.out = 60L)
  } else {
    numeric(0)
  }
  x_grid <- sort(unique(c(
    if (lo_x <= 0 && hi_x >= 0) 0.0 else numeric(0),
    seq(lo_x, hi_x, length.out = 260L),
    ci_seg
  )))

  prior_y <- .eq_prior_density_vec(x_grid, prior_family, prior_loc, prior_scale, prior_df, alt)
  log_lik <- suppressWarnings(stats::dt(x = t_val, df = nu, ncp = sqrt(neff) * x_grid, log = TRUE))
  log_unnorm <- ifelse(prior_y > 0 & is.finite(log_lik), log_lik + log(prior_y), -Inf)
  unnorm <- if (is.finite(m_log)) exp(log_unnorm - m_log) else rep(0.0, length(x_grid))
  post_y <- if (area > 0) unnorm / area else rep(0.0, length(x_grid))

  list(
    x                 = as.numeric(x_grid),
    prior_density     = as.numeric(prior_y),
    posterior_density = as.numeric(post_y),
    median            = as.numeric(med),
    ci_lower          = as.numeric(ci_lo),
    ci_upper          = as.numeric(ci_hi)
  )
}

# ---- Cached Bayesian Steps --------------------------------------------------

.eq_bayes_bf_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(t_val, n1, n2, independent, lo_smd, hi_smd, alternative,
           prior_family, prior_loc, prior_scale, prior_df) {
    jaspNg::jasp_with_sandbox_guards(
      .eq_compute_bf(
        t_val = t_val, n1 = n1, n2 = n2, independent = independent,
        lo_smd = lo_smd, hi_smd = hi_smd, alternative = alternative,
        prior_family = prior_family, prior_loc = prior_loc,
        prior_scale = prior_scale, prior_df = prior_df
      )
    )
  }

.eq_bayes_curve_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(t_val, n1, n2, independent, alternative,
           prior_family, prior_loc, prior_scale, prior_df, ci_level = 0.95) {
    .eq_compute_posterior_curve(
      t_val = t_val, n1 = n1, n2 = n2, independent = independent,
      alternative = alternative, prior_family = prior_family,
      prior_loc = prior_loc, prior_scale = prior_scale, prior_df = prior_df,
      ci_level = ci_level
    )
  }

# Helper for sequential BF evaluation at a single prefix (uses `BayesFactor::ttestBF` for two-sided robustness)
.eq_seq_eval_single <- function(x, y, independent, lo_smd, hi_smd, alternative, rscale,
                                rscale_label = NULL, prior_mass = NULL) {
  alt <- jaspBayesNg::jb_normalize_hypothesis(alternative)
  if (isTRUE(independent)) {
    n1 <- length(x); n2 <- length(y)
    if (n1 < 2L || n2 < 2L) return(c(1.0, 0.0))
    ms1 <- jaspStatsNg::js_safe_mean_and_std(x)
    ms2 <- jaspStatsNg::js_safe_mean_and_std(y)
    if (!is.finite(ms1$sd) || !is.finite(ms2$sd) || (ms1$sd == 0 && ms2$sd == 0)) return(c(1.0, 0.0))
    pt <- tryCatch(.eq_pooled_t_and_sd(n1, n2, ms1$mean, ms2$mean, ms1$sd, ms2$sd), error = function(e) NULL)
    if (is.null(pt)) return(c(1.0, 0.0))
    t_val <- pt$t_stat
  } else {
    n1 <- length(x); n2 <- 0L
    if (n1 < 2L) return(c(1.0, 0.0))
    ms <- jaspStatsNg::js_safe_mean_and_std(x)
    if (!is.finite(ms$sd) || ms$sd <= 0) return(c(1.0, 0.0))
    t_val <- ms$mean / (ms$sd / sqrt(n1))
  }
  if (!is.finite(t_val)) return(c(1.0, 0.0))

  # Match Classic: use `BayesFactor::ttestBF` for wide/ultrawide two-sided robustness curves
  if (!is.null(rscale_label) && identical(alt, "two-sided")) {
    bf_res <- tryCatch({
      bf_obj <- if (isTRUE(independent)) {
        BayesFactor::ttestBF(x = x, y = y, paired = FALSE, rscale = rscale_label, nullInterval = c(lo_smd, hi_smd))
      } else {
        BayesFactor::ttestBF(x = x, paired = FALSE, rscale = rscale_label, nullInterval = c(lo_smd, hi_smd))
      }
      ex <- BayesFactor::extractBF(bf_obj, logbf = TRUE, onlybf = FALSE)
      lbf <- as.numeric(ex[1L, "bf"] - ex[2L, "bf"])
      if (is.finite(lbf)) c(jaspBayesNg::jb_safe_exp(lbf), lbf) else NULL
    }, error = function(e) NULL)
    if (!is.null(bf_res)) return(bf_res)
  }

  res <- tryCatch(
    .eq_compute_bf(
      t_val = t_val, n1 = n1, n2 = n2, independent = independent,
      lo_smd = lo_smd, hi_smd = hi_smd, alternative = alt,
      prior_family = "t", prior_loc = 0.0, prior_scale = rscale, prior_df = 1.0,
      prior_mass = prior_mass
    ),
    error = function(e) NULL
  )
  if (is.null(res) || !is.finite(res$log_bf_in_out)) return(c(1.0, 0.0))
  c(res$bf_in_out, res$log_bf_in_out)
}

.eq_run_sequential_loop <- function(n_tot, lo_smd, hi_smd, alternative, rscale, eval_at_k) {
  if (n_tot < 2L) return(list(n = integer(0), bf10 = numeric(0), log_bf10 = numeric(0)))
  pts <- jaspBayesNg::jb_sequential_checkpoints(n_tot, min_n = 1L, max_points = 150L, dense_prefix = 100L)
  pm <- .eq_prior_mass(lo_smd, hi_smd, "t", 0.0, rscale, 1.0, alternative)
  out_bf  <- numeric(length(pts))
  out_lbf <- numeric(length(pts))
  for (i in seq_along(pts)) {
    if ((i %% 20L) == 0L) jaspNg::jasp_check_cancelled()
    val <- eval_at_k(pts[i], pm)
    out_bf[i]  <- val[1L]
    out_lbf[i] <- val[2L]
  }
  list(n = as.integer(pts), bf10 = out_bf, log_bf10 = out_lbf)
}

.eq_bayes_seq_ind_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y_all, g_all, lvls, lo_smd, hi_smd, alternative, rscale, rscale_label = NULL) {
    jaspNg::jasp_with_sandbox_guards({
      is_g1 <- g_all == lvls[1L]
      is_g2 <- g_all == lvls[2L]
      .eq_run_sequential_loop(length(y_all), lo_smd, hi_smd, alternative, rscale, function(k, pm) {
        idx <- seq_len(k)
        .eq_seq_eval_single(
          y_all[idx][is_g1[idx]], y_all[idx][is_g2[idx]],
          independent = TRUE, lo_smd = lo_smd, hi_smd = hi_smd,
          alternative = alternative, rscale = rscale, rscale_label = rscale_label,
          prior_mass = pm
        )
      })
    })
  }

.eq_bayes_seq_one_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(diff_vec, lo_smd, hi_smd, alternative, rscale, rscale_label = NULL) {
    jaspNg::jasp_with_sandbox_guards(
      .eq_run_sequential_loop(length(diff_vec), lo_smd, hi_smd, alternative, rscale, function(k, pm) {
        .eq_seq_eval_single(
          diff_vec[seq_len(k)], NULL,
          independent = FALSE, lo_smd = lo_smd, hi_smd = hi_smd,
          alternative = alternative, rscale = rscale, rscale_label = rscale_label,
          prior_mass = pm
        )
      })
    )
  }
