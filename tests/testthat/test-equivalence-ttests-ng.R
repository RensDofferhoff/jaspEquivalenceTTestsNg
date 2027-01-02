# 4-Layer Verification Suite for `jaspEquivalenceTTestsNg` (Layers 0-3):
#   Layer 0: `jaspNg::jasp_check(MODULE, check_qml_options = TRUE)` == character(0)
#            + zero forbidden dependencies/calls + zero stray references
#   Layer 1: Direct numerical parity against `TOSTER::t_TOST()` / `TOSTER::tsum_TOST()`,
#            `BayesFactor::ttestBF(..., nullInterval = ...)`, and Classic JASP golden
#            results across all 6 analyses (Classical + Bayesian Ind/Paired/One)
#   Layer 2: `jaspNg::jasp_local_disk_cas` warm-hit verification across all 6 analyses
#            when toggling display, BF01/LogBF10, and plot options
#   Layer 3: D11 `_end` encoded dataset (spaces/punctuation/Unicode + numeric 0/1 &
#            non-alphabetical factors) + QML `{types, value}` envelopes +
#            `expect_valid_document()` + `expect_no_leaked_tokens(check_ids = TRUE)` +
#            strict Node `vega-lite@6.5.0` + `vega.parse()` compile check on ALL
#            emitted plots (0 errors, 0 warnings, legends.length >= 1 on grouped plots)
#            + zero `Rplots.pdf` leaks.

# ---- Shared Test Helpers ----------------------------------------------------

.find_repo_root <- function() {
  cur <- normalizePath(testthat::test_path("."), winslash = "/", mustWork = FALSE)
  for (i in seq_len(8L)) {
    if (file.exists(file.path(cur, "Resources", "Data Sets", "debug.csv"))) return(cur)
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

.load_debug_csv <- function() {
  root <- .find_repo_root()
  testthat::skip_if(is.null(root), "Resources/Data Sets/debug.csv not found")
  df <- utils::read.csv(file.path(root, "Resources", "Data Sets", "debug.csv"), stringsAsFactors = FALSE)
  df$contBinom <- factor(df$contBinom)
  df
}

.row_where <- function(tbl, col, val) {
  for (r in tbl$rows) {
    if (identical(as.character(r[[col]]), as.character(val))) return(r)
  }
  NULL
}

.collect_doc_plots <- function(doc, analysis_name, expect_legend = FALSE) {
  out <- list()
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        out[[length(out) + 1L]] <<- list(
          analysis      = analysis_name,
          id            = n$id,
          title         = n$title,
          spec          = n$spec,
          expect_legend = isTRUE(expect_legend)
        )
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk(n$children)
      }
    }
  }
  if (is.list(doc) && is.list(doc$nodes)) walk(doc$nodes)
  out
}

.find_vl6_node_modules <- function() {
  cur <- normalizePath(testthat::test_path("."), winslash = "/", mustWork = FALSE)
  for (i in seq_len(8L)) {
    pnpm_dir <- file.path(cur, "web", "node_modules", ".pnpm")
    if (dir.exists(pnpm_dir)) {
      hits <- list.dirs(pnpm_dir, full.names = TRUE, recursive = FALSE)
      vl6 <- hits[grepl("^vega-lite@6\\.", basename(hits))]
      if (length(vl6) > 0L) {
        cand <- file.path(vl6[1L], "node_modules")
        if (dir.exists(file.path(cand, "vega-lite")) && dir.exists(file.path(cand, "vega"))) {
          return(cand)
        }
      }
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

.compile_vl6_specs <- function(plot_entries) {
  node_mods <- .find_vl6_node_modules()
  testthat::skip_if(is.null(node_mods), "web/node_modules vega-lite@6 not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node executable not found")

  tmp_in <- tempfile("eq_vl6_", fileext = ".jsonl")
  tmp_js <- tempfile("eq_vl6_", fileext = ".mjs")
  on.exit(unlink(c(tmp_in, tmp_js)), add = TRUE)
  lines <- vapply(plot_entries, function(it) jaspNg::jasp_to_json(it), character(1L))
  writeLines(lines, tmp_in, useBytes = TRUE)

  vl_entry <- file.path(node_mods, "vega-lite", "build", "index.js")
  vg_entry <- file.path(node_mods, "vega", "build", "vega.module.js")

  js_script <- paste(
    'import fs from "fs";',
    'import { pathToFileURL } from "url";',
    'const vl = await import(pathToFileURL(process.argv[2]).href);',
    'const vega = await import(pathToFileURL(process.argv[3]).href);',
    'const lines = fs.readFileSync(process.argv[4], "utf8").trim().split(/\\r?\\n/).filter(Boolean);',
    'let errs = 0, warns = 0, seen = new Set(), checked = 0, legendCount = 0, missingLegends = 0;',
    'const messages = [];',
    'for (const line of lines) {',
    '  const it = JSON.parse(line);',
    '  const sig = JSON.stringify(it.spec);',
    '  if (seen.has(sig)) continue;',
    '  seen.add(sig);',
    '  checked++;',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { warns++; messages.push("WARN " + it.analysis + " " + it.id + ": " + a.join(" ")); },',
    '    error: (...a) => { errs++; messages.push("ERR  " + it.analysis + " " + it.id + ": " + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '    const countLegends = (node) => {',
    '      if (!node || typeof node !== "object") return 0;',
    '      let c = Array.isArray(node.legends) ? node.legends.length : 0;',
    '      if (Array.isArray(node.marks)) {',
    '        for (const m of node.marks) c += countLegends(m);',
    '      }',
    '      return c;',
    '    };',
    '    const nLeg = countLegends(compiled.spec);',
    '    if (nLeg > 0) legendCount++;',
    '    if (it.expect_legend && nLeg < 1) {',
    '      missingLegends++;',
    '      messages.push("LEGEND " + it.analysis + " " + it.id + ": expected legends.length >= 1, got " + nLeg);',
    '    }',
    '  } catch (e) {',
    '    errs++;',
    '    messages.push("EXC  " + it.analysis + " " + it.id + ": " + e.message);',
    '  }',
    '}',
    'console.log(JSON.stringify({ vlVersion: vl.version, checked, total: lines.length, errs, warns, legendCount, missingLegends, messages }));',
    sep = "\n"
  )
  writeLines(js_script, tmp_js, useBytes = TRUE)

  out <- system2(
    node_bin,
    args   = c(shQuote(tmp_js), shQuote(vl_entry), shQuote(vg_entry), shQuote(tmp_in)),
    stdout = TRUE,
    stderr = TRUE
  )
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    stop("Node VL6 check failed: ", paste(out, collapse = "\n"), call. = FALSE)
  }
  jsonlite::fromJSON(paste(out, collapse = "\n"), simplifyVector = FALSE)
}

# ---- Layer 0: Static QML + Manifest + Forbidden Deps Gate -------------------

testthat::test_that("Layer 0: jasp_check() returns character(0) and zero forbidden deps/calls exist", {
  warns <- jaspNg::jasp_check(jaspEquivalenceTTestsNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))
  testthat::expect_length(jaspEquivalenceTTestsNg::MODULE$analyses, 6L)

  pkg_root <- normalizePath(testthat::test_path("..", ".."), winslash = "/", mustWork = TRUE)
  desc_txt <- paste(readLines(file.path(pkg_root, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  r_files  <- list.files(file.path(pkg_root, "R"), pattern = "\\.R$", full.names = TRUE)
  r_src    <- paste(unlist(lapply(r_files, readLines, warn = FALSE)), collapse = "\n")

  forbidden <- c(
    "jaspBase", "jaspGraphs\\b", "jaspTTests", "ggplot2", "svglite",
    "gridExtra", "knitr", "jaspResults", "jaspbayes-rs", "jaspbayes_rs"
  )
  for (pat in forbidden) {
    testthat::expect_false(grepl(pat, desc_txt, perl = TRUE), info = paste("Forbidden in DESCRIPTION:", pat))
    testthat::expect_false(grepl(pat, r_src, perl = TRUE), info = paste("Forbidden in R/:", pat))
  }
  # Ensure zero vl_t() calls in R/ (must use vl_text() for text labels)
  testthat::expect_false(grepl("\\bvl_t\\s*\\(", r_src, perl = TRUE))
  # Ensure zero jasp_zoom in R/
  testthat::expect_false(grepl("jasp_zoom", r_src, fixed = TRUE))
  # Ensure zero disallowed references across package files
  all_txt_files <- c(
    file.path(pkg_root, "DESCRIPTION"),
    file.path(pkg_root, "NAMESPACE"),
    file.path(pkg_root, "inst", "Description.qml"),
    file.path(pkg_root, "inst", "jasp-module.json"),
    r_files
  )
  for (f in all_txt_files) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    testthat::expect_false(grepl("\\bJMP\\b", txt, perl = TRUE), info = paste("Found JMP in:", basename(f)))
  }
})

# ---- Layer 1 + 2: Classical Analyses 1-3 (TOSTER Parity + CAS Hits) ---------

testthat::test_that("Analysis 1 (EquivalenceIndependentSamplesTTest): TOSTER::t_TOST & tsum_TOST parity + CAS hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("eq_ind_cas_"))

  x <- dbg$contNormal[dbg$contBinom == "0"]
  y <- dbg$contNormal[dbg$contBinom == "1"]
  ref_stu <- suppressMessages(TOSTER::t_TOST(
    x = x, y = y, paired = FALSE, var.equal = TRUE,
    low_eqbound = -0.05, high_eqbound = 0.05, eqbound_type = "SMD",
    alpha = 0.05, bias_correction = TRUE, smd_ci = "goulet"
  ))
  ref_sum <- suppressMessages(TOSTER::tsum_TOST(
    m1 = mean(x), sd1 = stats::sd(x), n1 = length(x),
    m2 = mean(y), sd2 = stats::sd(y), n2 = length(y),
    var.equal = TRUE, low_eqbound = -0.05, high_eqbound = 0.05,
    eqbound_type = "SMD", alpha = 0.05, bias_correction = TRUE, smd_ci = "goulet"
  ))

  r1 <- jaspNg::jasp_test_run(
    EquivalenceIndependentSamplesTTest,
    data = dbg,
    options = list(
      variables             = c("contNormal"),
      groupingVariable      = "contBinom",
      tests                 = "students",
      boundstype            = "cohensD",
      lowerbound            = -0.05,
      upperbound            = 0.05,
      alpha                 = 0.05,
      descriptives          = TRUE,
      equivalenceboundsplot = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(r1$document)

  mtbl <- r1$table("equivalence_ind_main")
  testthat::expect_length(mtbl$rows, 3L)
  rt <- .row_where(mtbl, "statistic", "T-Test")
  ru <- .row_where(mtbl, "statistic", "Upper bound")
  rl <- .row_where(mtbl, "statistic", "Lower bound")

  # Match both t_TOST and tsum_TOST to machine precision (and Classic golden snapshot)
  testthat::expect_equal(rt$t,  ref_stu$TOST$t[1L],       tolerance = 1e-12)
  testthat::expect_equal(rt$df, ref_stu$TOST$df[1L],      tolerance = 1e-12)
  testthat::expect_equal(rt$p,  ref_stu$TOST$p.value[1L], tolerance = 1e-12)
  testthat::expect_equal(rl$t,  ref_stu$TOST$t[2L],       tolerance = 1e-12)
  testthat::expect_equal(rl$p,  ref_stu$TOST$p.value[2L], tolerance = 1e-12)
  testthat::expect_equal(ru$t,  ref_stu$TOST$t[3L],       tolerance = 1e-12)
  testthat::expect_equal(ru$p,  ref_stu$TOST$p.value[3L], tolerance = 1e-12)
  testthat::expect_equal(rt$t,  ref_sum$TOST$t[1L],       tolerance = 1e-12)
  testthat::expect_equal(rl$t,  ref_sum$TOST$t[2L],       tolerance = 1e-12)
  testthat::expect_equal(ru$t,  ref_sum$TOST$t[3L],       tolerance = 1e-12)

  btbl <- r1$table("equivalence_ind_bounds")
  testthat::expect_length(btbl$rows, 2L)
  rc <- .row_where(btbl, "statistic", "Cohen's d")
  rr <- .row_where(btbl, "statistic", "Raw")
  testthat::expect_equal(rc$low,   ref_stu$eqb$low_eq[2L],       tolerance = 1e-12)
  testthat::expect_equal(rc$high,  ref_stu$eqb$high_eq[2L],      tolerance = 1e-12)
  testthat::expect_equal(rc$lower, ref_stu$effsize$lower.ci[2L], tolerance = 1e-12)
  testthat::expect_equal(rc$upper, ref_stu$effsize$upper.ci[2L], tolerance = 1e-12)
  testthat::expect_equal(rr$low,   ref_stu$eqb$low_eq[1L],       tolerance = 1e-12)
  testthat::expect_equal(rr$high,  ref_stu$eqb$high_eq[1L],      tolerance = 1e-12)
  testthat::expect_equal(rr$lower, ref_stu$effsize$lower.ci[1L], tolerance = 1e-12)
  testthat::expect_equal(rr$upper, ref_stu$effsize$upper.ci[1L], tolerance = 1e-12)

  dtbl <- r1$table("equivalence_ind_descriptives")
  testthat::expect_length(dtbl$rows, 2L)
  testthat::expect_equal(dtbl$rows[[1L]]$N,    58L)
  testthat::expect_equal(dtbl$rows[[1L]]$mean, mean(x), tolerance = 1e-12)
  testthat::expect_equal(dtbl$rows[[2L]]$N,    42L)
  testthat::expect_equal(dtbl$rows[[2L]]$mean, mean(y), tolerance = 1e-12)

  # Layer 2: toggling descriptives & plot hits CAS!
  r_warm <- jaspNg::jasp_test_run(
    EquivalenceIndependentSamplesTTest,
    data = dbg,
    options = list(
      variables             = c("contNormal"),
      groupingVariable      = "contBinom",
      tests                 = "students",
      boundstype            = "cohensD",
      lowerbound            = -0.05,
      upperbound            = 0.05,
      alpha                 = 0.05,
      descriptives          = FALSE,
      equivalenceboundsplot = FALSE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 1L)

  # Adding a 2nd variable reuses CAS hit for `contNormal`
  r_two <- jaspNg::jasp_test_run(
    EquivalenceIndependentSamplesTTest,
    data = dbg,
    options = list(
      variables        = c("contNormal", "contGamma"),
      groupingVariable = "contBinom",
      tests            = "students",
      boundstype       = "cohensD",
      lowerbound       = -0.05,
      upperbound       = 0.05
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_two$stats$hits, 1L)
  testthat::expect_length(r_two$table("equivalence_ind_main")$rows, 6L)

  # Welch + raw + one-sided equivalence regions ("lower" and "upper")
  ref_w_lo <- suppressMessages(TOSTER::t_TOST(
    x = x, y = y, var.equal = FALSE, low_eqbound = -Inf, high_eqbound = 0.5,
    eqbound_type = "raw", alpha = 0.05, bias_correction = TRUE, smd_ci = "goulet"
  ))
  r_wl <- jaspNg::jasp_test_run(
    EquivalenceIndependentSamplesTTest, dbg,
    options = list(
      variables = "contNormal", groupingVariable = "contBinom",
      tests = "welchs", boundstype = "raw",
      equivalenceRegion = "lower", lower_max = 0.5,
      equivalenceboundsplot = TRUE
    )
  )
  testthat::expect_equal(.row_where(r_wl$table("equivalence_ind_main"), "statistic", "T-Test")$df,
                         ref_w_lo$TOST$df[1L], tolerance = 1e-12)
  testthat::expect_equal(.row_where(r_wl$table("equivalence_ind_main"), "statistic", "Upper bound")$p,
                         ref_w_lo$TOST$p.value[3L], tolerance = 1e-12)
  testthat::expect_equal(.row_where(r_wl$table("equivalence_ind_main"), "statistic", "Lower bound")$p,
                         0.0, tolerance = 1e-12)
})

testthat::test_that("Analysis 2 (EquivalencePairedSamplesTTest): TOSTER::t_TOST & tsum_TOST parity + CAS hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("eq_pair_cas_"))

  x <- dbg$contNormal
  y <- dbg$contGamma
  ref_p <- suppressMessages(TOSTER::t_TOST(
    x = x, y = y, paired = TRUE,
    low_eqbound = -0.05, high_eqbound = 0.05, eqbound_type = "SMD",
    alpha = 0.05, bias_correction = TRUE, smd_ci = "goulet"
  ))
  ref_ps <- suppressMessages(TOSTER::tsum_TOST(
    m1 = mean(x), sd1 = stats::sd(x), n1 = length(x),
    m2 = mean(y), sd2 = stats::sd(y), n2 = length(y),
    r12 = stats::cor(x, y), paired = TRUE,
    low_eqbound = -0.05, high_eqbound = 0.05, eqbound_type = "SMD",
    alpha = 0.05, bias_correction = TRUE, smd_ci = "goulet"
  ))

  r1 <- jaspNg::jasp_test_run(
    EquivalencePairedSamplesTTest,
    data = dbg,
    options = list(
      pairs                 = list(c("contNormal", "contGamma")),
      boundstype            = "cohensD",
      lowerbound            = -0.05,
      upperbound            = 0.05,
      alpha                 = 0.05,
      descriptives          = TRUE,
      equivalenceboundsplot = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(r1$document)

  mtbl <- r1$table("equivalence_paired_main")
  testthat::expect_equal(.row_where(mtbl, "statistic", "T-Test")$t,      ref_p$TOST$t[1L],       tolerance = 1e-12)
  testthat::expect_equal(.row_where(mtbl, "statistic", "Upper bound")$t, ref_p$TOST$t[3L],       tolerance = 1e-12)
  testthat::expect_equal(.row_where(mtbl, "statistic", "Lower bound")$t, ref_p$TOST$t[2L],       tolerance = 1e-12)
  testthat::expect_equal(.row_where(mtbl, "statistic", "T-Test")$p,      ref_ps$TOST$p.value[1L], tolerance = 1e-12)

  btbl <- r1$table("equivalence_paired_bounds")
  testthat::expect_equal(.row_where(btbl, "statistic", "Cohen's d")$lower, ref_p$effsize$lower.ci[2L], tolerance = 1e-12)
  testthat::expect_equal(.row_where(btbl, "statistic", "Cohen's d")$upper, ref_p$effsize$upper.ci[2L], tolerance = 1e-12)
  testthat::expect_equal(.row_where(btbl, "statistic", "Raw")$low,         ref_p$eqb$low_eq[1L],       tolerance = 1e-12)
  testthat::expect_equal(.row_where(btbl, "statistic", "Raw")$lower,       ref_p$effsize$lower.ci[1L], tolerance = 1e-12)

  # Layer 2: CAS hit on toggling display/plot options
  r_warm <- jaspNg::jasp_test_run(
    EquivalencePairedSamplesTTest,
    data = dbg,
    options = list(
      pairs                 = list(c("contNormal", "contGamma")),
      boundstype            = "cohensD",
      lowerbound            = -0.05,
      upperbound            = 0.05,
      alpha                 = 0.05,
      descriptives          = FALSE,
      equivalenceboundsplot = FALSE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 1L)
})

testthat::test_that("Analysis 3 (EquivalenceOneSampleTTest): TOSTER parity (mu=0 & mu!=0) + CAS hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("eq_one_cas_"))

  x <- dbg$contGamma
  ref_o <- suppressMessages(TOSTER::t_TOST(
    x = x, mu = 0, low_eqbound = -0.05, high_eqbound = 0.05,
    eqbound_type = "SMD", alpha = 0.05, bias_correction = TRUE, smd_ci = "goulet"
  ))
  ref_os <- suppressMessages(TOSTER::tsum_TOST(
    m1 = mean(x), sd1 = stats::sd(x), n1 = length(x),
    mu = 0, low_eqbound = -0.05, high_eqbound = 0.05,
    eqbound_type = "SMD", alpha = 0.05, bias_correction = TRUE, smd_ci = "goulet"
  ))

  r1 <- jaspNg::jasp_test_run(
    EquivalenceOneSampleTTest,
    data = dbg,
    options = list(
      variables             = c("contGamma"),
      mu                    = 0.0,
      boundstype            = "cohensD",
      lowerbound            = -0.05,
      upperbound            = 0.05,
      alpha                 = 0.05,
      descriptives          = TRUE,
      equivalenceboundsplot = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(r1$document)
  mtbl <- r1$table("equivalence_one_main")
  testthat::expect_equal(.row_where(mtbl, "statistic", "T-Test")$t,      ref_o$TOST$t[1L],       tolerance = 1e-12)
  testthat::expect_equal(.row_where(mtbl, "statistic", "Upper bound")$t, ref_o$TOST$t[3L],       tolerance = 1e-12)
  testthat::expect_equal(.row_where(mtbl, "statistic", "Lower bound")$p, ref_os$TOST$p.value[2L], tolerance = 1e-12)

  btbl <- r1$table("equivalence_one_bounds")
  testthat::expect_equal(.row_where(btbl, "statistic", "Cohen's d")$lower, ref_o$effsize$lower.ci[2L], tolerance = 1e-12)
  testthat::expect_equal(.row_where(btbl, "statistic", "Raw")$upper,       ref_o$effsize$upper.ci[1L], tolerance = 1e-12)

  # Layer 2: CAS hit on toggling descriptives/plot
  r_warm <- jaspNg::jasp_test_run(
    EquivalenceOneSampleTTest,
    data = dbg,
    options = list(
      variables             = c("contGamma"),
      mu                    = 0.0,
      boundstype            = "cohensD",
      lowerbound            = -0.05,
      upperbound            = 0.05,
      alpha                 = 0.05,
      descriptives          = FALSE,
      equivalenceboundsplot = FALSE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 1L)

  # Nonzero mu=3 with both raw and cohensD bounds (matches Classic test-equivalenceonesamplettest.R)
  xv <- 1:5
  df_mu <- data.frame(score = c(xv, NA))
  se_v <- stats::sd(xv) / sqrt(length(xv))
  for (bt in c("raw", "cohensD")) {
    rmu <- jaspNg::jasp_test_run(
      EquivalenceOneSampleTTest,
      data = df_mu,
      options = list(
        variables  = "score",
        mu         = 3,
        boundstype = bt,
        lowerbound = if (bt == "raw") 2.5 else -0.5,
        upperbound = if (bt == "raw") 3.5 else 0.5,
        descriptives = TRUE
      )
    )
    bnds_raw <- if (bt == "raw") c(2.5, 3.5) else 3 + c(-0.5, 0.5) * stats::sd(xv)
    bt_exp   <- (mean(xv) - bnds_raw) / se_v
    tm <- rmu$table("equivalence_one_main")
    tb <- rmu$table("equivalence_one_bounds")
    testthat::expect_equal(.row_where(tm, "statistic", "T-Test")$t, 0.0, tolerance = 1e-12)
    testthat::expect_equal(.row_where(tm, "statistic", "Lower bound")$t, bt_exp[1L], tolerance = 1e-12)
    testthat::expect_equal(.row_where(tm, "statistic", "Upper bound")$t, bt_exp[2L], tolerance = 1e-12)
    rr_mu <- .row_where(tb, "statistic", "Raw")
    testthat::expect_equal(c(rr_mu$low, rr_mu$high), bnds_raw, tolerance = 1e-12)
    testthat::expect_equal(c(rr_mu$lower, rr_mu$upper), mean(xv) + c(-1, 1) * stats::qt(0.95, 4) * se_v, tolerance = 1e-12)
  }
})

# ---- Layer 1 + 2: Bayesian Analyses 4-6 (BayesFactor + Classic Parity + CAS) -

testthat::test_that("Analysis 4 (EquivalenceBayesianIndependentSamplesTTest): BayesFactor & Classic parity + CAS hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("eq_bind_cas_"))

  x <- dbg$contNormal[dbg$contBinom == "0"]
  y <- dbg$contNormal[dbg$contBinom == "1"]
  bf_pkg <- BayesFactor::extractBF(
    BayesFactor::ttestBF(x = x, y = y, rscale = 0.707, nullInterval = c(-0.05, 0.05))
  )
  ref_in_out <- bf_pkg$bf[1L] / bf_pkg$bf[2L]

  r1 <- jaspNg::jasp_test_run(
    EquivalenceBayesianIndependentSamplesTTest,
    data = dbg,
    options = list(
      variables                        = c("contNormal"),
      groupingVariable                 = "contBinom",
      boundstype                       = "cohensD",
      lowerbound                       = -0.05,
      upperbound                       = 0.05,
      priorWidth                       = 0.707,
      bayesFactorType                  = "BF10",
      descriptives                     = TRUE,
      massPriorPosterior               = TRUE,
      priorandposterior                = TRUE,
      priorandposteriorAdditionalInfo  = TRUE,
      plotSequentialAnalysis           = TRUE,
      plotSequentialAnalysisRobustness = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(r1$document)

  mtbl <- r1$table("equivalence_bayes_ind_main")
  testthat::expect_length(mtbl$rows, 3L)
  # Classic golden snapshot values on debug.csv:
  #   bf_in_all  = 3.6138371105223235
  #   bf_out_all = 0.8769845567383442
  #   bf_in_out  = 4.120753418923137
  testthat::expect_equal(mtbl$rows[[1L]]$bf, 3.6138371105223235, tolerance = 1e-6)
  testthat::expect_equal(mtbl$rows[[2L]]$bf, 0.8769845567383442, tolerance = 1e-6)
  testthat::expect_equal(mtbl$rows[[3L]]$bf, 4.120753418923137,  tolerance = 1e-6)
  testthat::expect_equal(mtbl$rows[[3L]]$bf, ref_in_out,         tolerance = 1e-5)

  mass_tbl <- r1$table("equivalence_bayes_ind_mass")
  testthat::expect_equal(mass_tbl$rows[[1L]]$priorMass,     0.044947778824100094, tolerance = 1e-7)
  testthat::expect_equal(mass_tbl$rows[[1L]]$posteriorMass, 0.16243395115008236,  tolerance = 1e-6)
  testthat::expect_equal(mass_tbl$rows[[2L]]$priorMass,     0.9550522211758999,   tolerance = 1e-7)
  testthat::expect_equal(mass_tbl$rows[[2L]]$posteriorMass, 0.8375660488499177,   tolerance = 1e-6)

  dtbl <- r1$table("equivalence_bayes_ind_descriptives")
  testthat::expect_equal(dtbl$rows[[1L]]$lowerCI, -0.41088034054385886, tolerance = 1e-10)
  testthat::expect_equal(dtbl$rows[[1L]]$upperCI,  0.1706091108886864,  tolerance = 1e-10)
  testthat::expect_equal(dtbl$rows[[2L]]$lowerCI, -0.5934428805967629,  tolerance = 1e-10)
  testthat::expect_equal(dtbl$rows[[2L]]$upperCI,  0.026443209453905825, tolerance = 1e-10)

  # Layer 2: switching BF10 -> BF01 & toggling additional info hits CAS across BF + curve + sequential steps!
  r_bf01 <- jaspNg::jasp_test_run(
    EquivalenceBayesianIndependentSamplesTTest,
    data = dbg,
    options = list(
      variables                        = c("contNormal"),
      groupingVariable                 = "contBinom",
      boundstype                       = "cohensD",
      lowerbound                       = -0.05,
      upperbound                       = 0.05,
      priorWidth                       = 0.707,
      bayesFactorType                  = "BF01",
      descriptives                     = FALSE,
      massPriorPosterior               = FALSE,
      priorandposterior                = TRUE,
      priorandposteriorAdditionalInfo  = FALSE,
      plotSequentialAnalysis           = TRUE,
      plotSequentialAnalysisRobustness = FALSE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  # BF step + curve step + user sequential step all hit CAS!
  testthat::expect_gte(r_bf01$stats$hits, 3L)
  m01 <- r_bf01$table("equivalence_bayes_ind_main")
  testthat::expect_equal(m01$rows[[1L]]$bf, 1 / 3.6138371105223235, tolerance = 1e-6)
  testthat::expect_equal(m01$rows[[3L]]$bf, 1 / 4.120753418923137,  tolerance = 1e-6)
  testthat::expect_identical(m01$rows[[1L]]$type, "Overlapping (all vs. inside)")
  testthat::expect_identical(m01$rows[[3L]]$type, "Non-overlapping (outside vs. inside)")

  # LogBF10 also hits CAS!
  r_log <- jaspNg::jasp_test_run(
    EquivalenceBayesianIndependentSamplesTTest,
    data = dbg,
    options = list(
      variables       = c("contNormal"),
      groupingVariable = "contBinom",
      bayesFactorType = "LogBF10"
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_log$stats$hits, 1L)
  testthat::expect_equal(r_log$table("equivalence_bayes_ind_main")$rows[[3L]]$bf,
                         log(4.120753418923137), tolerance = 1e-6)

  # Informative Normal / t / Cauchy + raw-scale priors + one-sided greater/less
  for (cfg in list(
    list(effectSizeStandardized = "informative", informativeStandardizedEffectSize = "normal",
         informativeNormalMean = 0.1, informativeNormalStd = 0.5),
    list(effectSizeStandardized = "informative", informativeStandardizedEffectSize = "t",
         informativeTLocation = 0.0, informativeTScale = 0.5, informativeTDf = 3),
    list(effectSizeStandardized = "informative", informativeStandardizedEffectSize = "t",
         informativeTLocation = 0.0, informativeTScale = 0.5, informativeTDf = 2.5),
    list(boundstype = "raw", effectSizeStandardized = "raw", rawEffectSize = "normal",
         lowerbound = -0.2, upperbound = 0.2, rawNormalMean = 0, rawNormalStd = 0.8),
    list(alternative = "greater", upperbound_greater = 0.2),
    list(alternative = "less", lowerbound_less = -0.2),
    list(equivalenceRegion = "lower", lower_max = 0.2),
    list(equivalenceRegion = "upper", upper_min = -0.2)
  )) {
    opts_c <- c(
      list(variables = "contNormal", groupingVariable = "contBinom", massPriorPosterior = TRUE, priorandposterior = TRUE),
      cfg
    )
    rc <- jaspNg::jasp_test_run(EquivalenceBayesianIndependentSamplesTTest, dbg, opts_c)
    jaspNg::expect_valid_document(rc$document)
    tm <- rc$table("equivalence_bayes_ind_main")
    testthat::expect_true(all(vapply(tm$rows, function(r) is.finite(r$bf) && r$bf > 0, logical(1L))))
    tma <- rc$table("equivalence_bayes_ind_mass")
    testthat::expect_equal(tma$rows[[1L]]$priorMass + tma$rows[[2L]]$priorMass, 1.0, tolerance = 1e-8)
    testthat::expect_equal(tma$rows[[1L]]$posteriorMass + tma$rows[[2L]]$posteriorMass, 1.0, tolerance = 1e-8)
  }

  # Sequential analysis excludes rows without a group (matches Classic test)
  df_nag <- data.frame(
    y = c(3, 5, 6, 8, 10, 11, 12, 13, 1),
    g = factor(c("a", "a", "a", "a", "b", "b", "b", "b", NA))
  )
  r_nag <- jaspNg::jasp_test_run(
    EquivalenceBayesianIndependentSamplesTTest, df_nag,
    options = list(
      variables = "y", groupingVariable = "g",
      plotSequentialAnalysis = TRUE, plotSequentialAnalysisRobustness = TRUE
    )
  )
  jaspNg::expect_valid_document(r_nag$document)
  testthat::expect_length(.collect_doc_plots(r_nag$document, "nag"), 1L)
})

testthat::test_that("Analysis 5 (EquivalenceBayesianPairedSamplesTTest): BayesFactor & Classic parity + CAS hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("eq_bpair_cas_"))

  # Case A: contNormal - contGamma with [-1.5, 0] (Classic snapshot)
  bf_a <- BayesFactor::extractBF(
    BayesFactor::ttestBF(dbg$contNormal, dbg$contGamma, paired = TRUE, rscale = 0.707, nullInterval = c(-1.5, 0))
  )
  r1 <- jaspNg::jasp_test_run(
    EquivalenceBayesianPairedSamplesTTest,
    data = dbg,
    options = list(
      pairs                            = list(c("contNormal", "contGamma")),
      lowerbound                       = -1.5,
      upperbound                       = 0.0,
      priorWidth                       = 0.707,
      descriptives                     = TRUE,
      massPriorPosterior               = TRUE,
      priorandposterior                = TRUE,
      plotSequentialAnalysis           = TRUE,
      plotSequentialAnalysisRobustness = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(r1$document)
  mt <- r1$table("equivalence_bayes_paired_main")
  testthat::expect_equal(mt$rows[[1L]]$bf, 2.7704775513062976,    tolerance = 1e-5)
  testthat::expect_equal(mt$rows[[2L]]$bf, 0.004972148082314044,  tolerance = 1e-5)
  testthat::expect_equal(mt$rows[[3L]]$bf, 557.1993242037381,     tolerance = 1e-4)
  testthat::expect_equal(mt$rows[[3L]]$bf, bf_a$bf[1L] / bf_a$bf[2L], tolerance = 1e-3)

  ma <- r1$table("equivalence_bayes_paired_mass")
  testthat::expect_equal(ma$rows[[1L]]$priorMass,     0.35979964123653413, tolerance = 1e-7)
  testthat::expect_equal(ma$rows[[1L]]$posteriorMass, 0.9968168290138775,  tolerance = 1e-6)

  # Case B: contNormal - contcor1 with [-0.5, 0.5] (Classic paired t-stat check!)
  bf_b <- BayesFactor::extractBF(
    BayesFactor::ttestBF(dbg$contNormal, dbg$contcor1, paired = TRUE, rscale = 0.707, nullInterval = c(-0.5, 0.5))
  )
  r2 <- jaspNg::jasp_test_run(
    EquivalenceBayesianPairedSamplesTTest,
    data = dbg,
    options = list(
      pairs              = list(c("contNormal", "contcor1")),
      lowerbound         = -0.5,
      upperbound         = 0.5,
      priorWidth         = 0.707,
      massPriorPosterior = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  mt2 <- r2$table("equivalence_bayes_paired_main")
  testthat::expect_equal(mt2$rows[[1L]]$bf, 2.550506488826454,    tolerance = 1e-5)
  testthat::expect_equal(mt2$rows[[2L]]$bf, 0.0008686288533802055, tolerance = 1e-5)
  testthat::expect_equal(mt2$rows[[3L]]$bf, 2936.244264626192,    tolerance = 1e-2)
  testthat::expect_equal(mt2$rows[[3L]]$bf, bf_b$bf[1L] / bf_b$bf[2L], tolerance = 1e-2)

  # Layer 2: CAS hit when switching BF01 on Case A
  r_warm <- jaspNg::jasp_test_run(
    EquivalenceBayesianPairedSamplesTTest,
    data = dbg,
    options = list(
      pairs              = list(c("contNormal", "contGamma")),
      lowerbound         = -1.5,
      upperbound         = 0.0,
      priorWidth         = 0.707,
      bayesFactorType    = "BF01",
      priorandposterior  = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 2L)
})

testthat::test_that("Analysis 6 (EquivalenceBayesianOneSampleTTest): BayesFactor & Classic parity + CAS hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("eq_bone_cas_"))

  bf_o <- BayesFactor::extractBF(
    BayesFactor::ttestBF(dbg$contNormal, rscale = 0.707, nullInterval = c(-0.05, 0.05))
  )
  r1 <- jaspNg::jasp_test_run(
    EquivalenceBayesianOneSampleTTest,
    data = dbg,
    options = list(
      variables                        = c("contNormal"),
      mu                               = 0.0,
      lowerbound                       = -0.05,
      upperbound                       = 0.05,
      priorWidth                       = 0.707,
      descriptives                     = TRUE,
      massPriorPosterior               = TRUE,
      priorandposterior                = TRUE,
      plotSequentialAnalysis           = TRUE,
      plotSequentialAnalysisRobustness = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(r1$document)

  mt <- r1$table("equivalence_bayes_one_main")
  testthat::expect_equal(mt$rows[[1L]]$bf, 2.134984198020312,  tolerance = 1e-6)
  testthat::expect_equal(mt$rows[[2L]]$bf, 0.9465840531330801, tolerance = 1e-6)
  testthat::expect_equal(mt$rows[[3L]]$bf, 2.2554618271391424, tolerance = 1e-6)
  testthat::expect_equal(mt$rows[[3L]]$bf, bf_o$bf[1L] / bf_o$bf[2L], tolerance = 1e-5)

  ma <- r1$table("equivalence_bayes_one_mass")
  testthat::expect_equal(ma$rows[[1L]]$priorMass,     0.044947778824100094, tolerance = 1e-7)
  testthat::expect_equal(ma$rows[[1L]]$posteriorMass, 0.09596279752556569,  tolerance = 1e-6)

  dt <- r1$table("equivalence_bayes_one_descriptives")
  testthat::expect_equal(dt$rows[[1L]]$lowerCI, -0.39876081005508346, tolerance = 1e-10)
  testthat::expect_equal(dt$rows[[1L]]$upperCI,  0.021263634975083406, tolerance = 1e-10)

  # Layer 2: CAS hit on toggling BF01 / descriptives / massPriorPosterior
  r_warm <- jaspNg::jasp_test_run(
    EquivalenceBayesianOneSampleTTest,
    data = dbg,
    options = list(
      variables          = c("contNormal"),
      mu                 = 0.0,
      lowerbound         = -0.05,
      upperbound         = 0.05,
      priorWidth         = 0.707,
      bayesFactorType    = "BF01",
      descriptives       = FALSE,
      massPriorPosterior = FALSE,
      priorandposterior  = TRUE
    ),
    cache            = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r_warm$stats$hits, 2L)

  # Nonzero mu=0.5 matches BayesFactor::ttestBF(x - 0.5)
  bf_mu <- BayesFactor::extractBF(
    BayesFactor::ttestBF(dbg$contNormal - 0.5, rscale = 0.707, nullInterval = c(-0.2, 0.2))
  )
  r_mu <- jaspNg::jasp_test_run(
    EquivalenceBayesianOneSampleTTest, dbg,
    options = list(variables = "contNormal", mu = 0.5, lowerbound = -0.2, upperbound = 0.2)
  )
  testthat::expect_equal(r_mu$table("equivalence_bayes_one_main")$rows[[3L]]$bf,
                         bf_mu$bf[1L] / bf_mu$bf[2L], tolerance = 1e-5)
})

# ---- Layer 3: D11 `_end` Encoding + QML Envelopes + Strict Node VL6 Check ---

testthat::test_that("Layer 3: D11 _end tokens, QML envelopes, factor order, zero leaks, and Node VL6 compile check", {
  rplots_before <- file.exists("Rplots.pdf")
  dbg <- .load_debug_csv()
  n <- nrow(dbg)

  raw_df <- stats::setNames(
    data.frame(
      dbg$contNormal,
      dbg$contGamma,
      dbg$contcor1,
      factor(dbg$contBinom, levels = c("0", "1")),
      factor(ifelse(dbg$contBinom == "0", "High", "Low"), levels = c("High", "Low")),
      stringsAsFactors = FALSE
    ),
    c("Score (\u03b1)", "L\u00e4nge (cm)", "Post #1", "Group (0/1)", "Tier (H/L)")
  )

  enc <- jaspNg::jasp_make_encoded_dataset(raw_df, tempfile("eq_d11_"))
  ds  <- enc$dataset
  tok <- enc$display_to_token

  qml_var  <- function(nm, tp = "scale") list(types = list(tp), value = unname(tok[[nm]]))
  qml_vars <- function(nms, tp = "scale") list(types = as.list(rep(tp, length(nms))), value = as.list(unname(tok[nms])))

  all_plots <- list()
  check_doc <- function(res, aname, expect_legend = FALSE) {
    jaspNg::expect_valid_document(res$document)
    jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
    doc_json <- jaspNg::jasp_to_json(res$document)
    testthat::expect_false(grepl("jasp_zoom", doc_json, fixed = TRUE))
    all_plots <<- c(all_plots, .collect_doc_plots(res$document, aname, expect_legend = expect_legend))
  }

  # 1. Classical Independent (D11 + numeric 0/1 factor + raw & cohensD bounds plots)
  r1a <- jaspNg::jasp_test_run(
    EquivalenceIndependentSamplesTTest, ds,
    options = list(
      variables             = qml_vars(c("Score (\u03b1)", "L\u00e4nge (cm)")),
      groupingVariable      = qml_var("Group (0/1)", "nominal"),
      tests                 = "students",
      boundstype            = "cohensD",
      lowerbound            = -0.5,
      upperbound            = 0.5,
      descriptives          = TRUE,
      equivalenceboundsplot = TRUE
    )
  )
  check_doc(r1a, "EqInd_cohensD", expect_legend = FALSE)
  testthat::expect_identical(r1a$table("equivalence_ind_descriptives")$rows[[1L]]$variable, "Score (\u03b1)")
  testthat::expect_identical(r1a$table("equivalence_ind_descriptives")$rows[[1L]]$level, "0")
  testthat::expect_identical(r1a$table("equivalence_ind_descriptives")$rows[[2L]]$level, "1")

  # Non-alphabetical factor order preserved ("High" before "Low", NOT sorted!)
  r1b <- jaspNg::jasp_test_run(
    EquivalenceIndependentSamplesTTest, ds,
    options = list(
      variables             = qml_vars(c("Score (\u03b1)")),
      groupingVariable      = qml_var("Tier (H/L)", "nominal"),
      tests                 = "welchs",
      boundstype            = "raw",
      equivalenceRegion     = "lower",
      lower_max             = 0.5,
      descriptives          = TRUE,
      equivalenceboundsplot = TRUE
    )
  )
  check_doc(r1b, "EqInd_welch_lower_raw", expect_legend = FALSE)
  testthat::expect_identical(r1b$table("equivalence_ind_descriptives")$rows[[1L]]$level, "High")
  testthat::expect_identical(r1b$table("equivalence_ind_descriptives")$rows[[2L]]$level, "Low")

  # 2. Classical Paired (D11 + QML pairs envelope)
  r2 <- jaspNg::jasp_test_run(
    EquivalencePairedSamplesTTest, ds,
    options = list(
      pairs = list(
        types = list(list("scale", "scale")),
        value = list(list(unname(tok[["Score (\u03b1)"]]), unname(tok[["Post #1"]])))
      ),
      boundstype            = "raw",
      lowerbound            = -0.5,
      upperbound            = 0.5,
      descriptives          = TRUE,
      equivalenceboundsplot = TRUE
    )
  )
  check_doc(r2, "EqPaired_raw", expect_legend = FALSE)
  testthat::expect_identical(r2$table("equivalence_paired_main")$rows[[1L]]$variable1, "Score (\u03b1)")
  testthat::expect_identical(r2$table("equivalence_paired_main")$rows[[1L]]$variable2, "Post #1")

  # 3. Classical One Sample (D11 + upper unbounded region)
  r3 <- jaspNg::jasp_test_run(
    EquivalenceOneSampleTTest, ds,
    options = list(
      variables             = qml_vars(c("L\u00e4nge (cm)")),
      mu                    = 2.0,
      boundstype            = "raw",
      equivalenceRegion     = "upper",
      upper_min             = 1.5,
      descriptives          = TRUE,
      equivalenceboundsplot = TRUE
    )
  )
  check_doc(r3, "EqOne_upper_raw", expect_legend = FALSE)

  # 4a. Bayesian Independent (Prior/Posterior with additional info + Sequential with Robustness check)
  r4a <- jaspNg::jasp_test_run(
    EquivalenceBayesianIndependentSamplesTTest, ds,
    options = list(
      variables                        = qml_vars(c("Score (\u03b1)")),
      groupingVariable                 = qml_var("Group (0/1)", "nominal"),
      boundstype                       = "cohensD",
      lowerbound                       = -0.2,
      upperbound                       = 0.2,
      bayesFactorType                  = "BF10",
      descriptives                     = TRUE,
      massPriorPosterior               = TRUE,
      priorandposterior                = TRUE,
      priorandposteriorAdditionalInfo  = TRUE,
      plotSequentialAnalysis           = TRUE,
      plotSequentialAnalysisRobustness = TRUE
    )
  )
  check_doc(r4a, "EqBayesInd_all_plots", expect_legend = TRUE)

  # 4b. Bayesian Independent (Prior/Posterior WITHOUT additional info + raw scale + BF01)
  r4b <- jaspNg::jasp_test_run(
    EquivalenceBayesianIndependentSamplesTTest, ds,
    options = list(
      variables                       = qml_vars(c("Score (\u03b1)")),
      groupingVariable                = qml_var("Group (0/1)", "nominal"),
      boundstype                      = "raw",
      effectSizeStandardized          = "raw",
      rawEffectSize                   = "cauchy",
      lowerbound                      = -0.2,
      upperbound                      = 0.2,
      bayesFactorType                 = "BF01",
      priorandposterior               = TRUE,
      priorandposteriorAdditionalInfo = FALSE
    )
  )
  check_doc(r4b, "EqBayesInd_raw_noinfo", expect_legend = TRUE)

  # 5. Bayesian Paired (LogBF10 + Sequential + Robustness + Prior/Posterior)
  r5 <- jaspNg::jasp_test_run(
    EquivalenceBayesianPairedSamplesTTest, ds,
    options = list(
      pairs = list(
        types = list(list("scale", "scale")),
        value = list(list(unname(tok[["Score (\u03b1)"]]), unname(tok[["Post #1"]])))
      ),
      lowerbound                       = -0.5,
      upperbound                       = 0.5,
      bayesFactorType                  = "LogBF10",
      descriptives                     = TRUE,
      massPriorPosterior               = TRUE,
      priorandposterior                = TRUE,
      priorandposteriorAdditionalInfo  = TRUE,
      plotSequentialAnalysis           = TRUE,
      plotSequentialAnalysisRobustness = TRUE
    )
  )
  check_doc(r5, "EqBayesPaired_logbf", expect_legend = TRUE)

  # 6. Bayesian One Sample (one-sided greater + Prior/Posterior + Sequential without robustness)
  r6 <- jaspNg::jasp_test_run(
    EquivalenceBayesianOneSampleTTest, ds,
    options = list(
      variables                        = qml_vars(c("Score (\u03b1)")),
      mu                               = 0.0,
      alternative                      = "greater",
      upperbound_greater               = 0.25,
      bayesFactorType                  = "BF01",
      descriptives                     = TRUE,
      massPriorPosterior               = TRUE,
      priorandposterior                = TRUE,
      priorandposteriorAdditionalInfo  = TRUE,
      plotSequentialAnalysis           = TRUE,
      plotSequentialAnalysisRobustness = FALSE
    )
  )
  check_doc(r6, "EqBayesOne_greater", expect_legend = TRUE)

  # Strict Node vega-lite@6.5.0 + vega.parse() compile check on ALL emitted plots!
  testthat::expect_gte(length(all_plots), 12L)
  vl_res <- .compile_vl6_specs(all_plots)
  if (vl_res$errs > 0L || vl_res$warns > 0L || vl_res$missingLegends > 0L) {
    testthat::fail(paste(
      sprintf("VL6 (%s) check failed: %d error(s), %d warning(s), %d missing legend(s) across %d specs:",
              vl_res$vlVersion, vl_res$errs, vl_res$warns, vl_res$missingLegends, vl_res$checked),
      paste(unlist(vl_res$messages), collapse = "\n"),
      sep = "\n"
    ))
  }
  testthat::expect_true(grepl("^6\\.", vl_res$vlVersion))
  testthat::expect_identical(as.integer(vl_res$errs), 0L)
  testthat::expect_identical(as.integer(vl_res$warns), 0L)
  testthat::expect_identical(as.integer(vl_res$missingLegends), 0L)
  testthat::expect_gte(as.integer(vl_res$checked), 12L)
  testthat::expect_gte(as.integer(vl_res$legendCount), 7L)

  # Zero Rplots.pdf leak
  if (!rplots_before) {
    testthat::expect_false(file.exists("Rplots.pdf"))
  }
})

# ---- Edge Cases & Validation Gate -------------------------------------------

testthat::test_that("Edge cases: empty states, validation errors, zero variance, Inf, same-var pairs, microscopic bounds", {
  dbg <- .load_debug_csv()

  # 1. Not-ready states across all 6 analyses emit valid empty documents + setup hint
  for (fn in list(
    EquivalenceIndependentSamplesTTest,
    EquivalencePairedSamplesTTest,
    EquivalenceOneSampleTTest,
    EquivalenceBayesianIndependentSamplesTTest,
    EquivalenceBayesianPairedSamplesTTest,
    EquivalenceBayesianOneSampleTTest
  )) {
    er <- jaspNg::jasp_test_run(fn, dbg, list())
    jaspNg::expect_valid_document(er$document)
  }

  # 2. Grouping variable != 2 levels raises jasp_validation_error with decoded D11 display name
  df3 <- stats::setNames(
    data.frame(y = stats::rnorm(30), g = factor(rep(c("A", "B", "C"), each = 10))),
    c("Outcome #1", "Three-Level Group")
  )
  enc3 <- jaspNg::jasp_make_encoded_dataset(df3, tempfile("eq_3lvl_"))
  err3 <- tryCatch({
    jaspNg::jasp_run_analysis(
      EquivalenceIndependentSamplesTTest, enc3$dataset,
      list(variables = enc3$display_to_token[["Outcome #1"]],
           groupingVariable = enc3$display_to_token[["Three-Level Group"]])
    )
    NULL
  }, jasp_validation_error = function(e) e)
  testthat::expect_s3_class(err3, "jasp_validation_error")
  testthat::expect_false(grepl("jasp_enc_hex_", conditionMessage(err3), fixed = TRUE))
  testthat::expect_true(grepl("Three-Level Group", conditionMessage(err3), fixed = TRUE))

  # 3. Same-variable pair & zero-variance & Inf columns emit clean per-variable footnotes without crashing
  df_bad <- data.frame(
    const_x = rep(5.0, 10),
    inf_x   = c(1:9, Inf),
    good_x  = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10),
    grp     = factor(rep(c("A", "B"), each = 5))
  )
  r_bad_ind <- jaspNg::jasp_test_run(
    EquivalenceIndependentSamplesTTest, df_bad,
    list(variables = c("const_x", "inf_x", "good_x"), groupingVariable = "grp", descriptives = TRUE)
  )
  jaspNg::expect_valid_document(r_bad_ind$document)
  testthat::expect_gte(length(r_bad_ind$table("equivalence_ind_main")$footnotes), 4L)

  r_bad_pair <- jaspNg::jasp_test_run(
    EquivalencePairedSamplesTTest, df_bad,
    list(pairs = list(c("good_x", "good_x"), c("const_x", "good_x")))
  )
  jaspNg::expect_valid_document(r_bad_pair$document)
  testthat::expect_gte(length(r_bad_pair$table("equivalence_paired_main")$footnotes), 2L)

  # 4. Informative / raw sequential analysis emits informative callout rather than crashing
  r_seq_inf <- jaspNg::jasp_test_run(
    EquivalenceBayesianOneSampleTTest, dbg,
    list(
      variables = "contNormal",
      effectSizeStandardized = "informative",
      informativeStandardizedEffectSize = "normal",
      plotSequentialAnalysis = TRUE
    )
  )
  jaspNg::expect_valid_document(r_seq_inf$document)
  callouts <- Filter(function(n) identical(n$type, "callout"), r_seq_inf$document$nodes)
  testthat::expect_gte(length(callouts), 1L)

  # 5. Microscopic interval [-1e-10, 1e-10] computes cleanly without quadrature error
  r_micro <- jaspNg::jasp_test_run(
    EquivalenceBayesianOneSampleTTest, dbg,
    list(variables = "contNormal", lowerbound = -1e-10, upperbound = 1e-10, massPriorPosterior = TRUE)
  )
  jaspNg::expect_valid_document(r_micro$document)
  testthat::expect_true(is.finite(r_micro$table("equivalence_bayes_one_main")$rows[[3L]]$bf))
})

testthat::test_that("Regression: Paired sequential plot matches BayesFactor::ttestBF(paired=TRUE) with non-colliding right-margin labels", {
  set.seed(42)
  base <- stats::rnorm(48, mean = 50, sd = 9)
  post <- base + stats::rnorm(48, mean = 1.0, sd = 3.0)
  df_corr <- data.frame(pre = base, post = post)

  bf_ref_int <- BayesFactor::ttestBF(x = base, y = post, paired = TRUE, rscale = 0.707, nullInterval = c(-0.4, 0.4))
  ex_ref <- BayesFactor::extractBF(bf_ref_int, logbf = FALSE, onlybf = FALSE)
  exp_in_out <- ex_ref[1L, "bf"] / ex_ref[2L, "bf"]

  emitted <- list()
  for (bf_type in c("BF10", "BF01", "LogBF10")) {
    r <- jaspNg::jasp_test_run(
      EquivalenceBayesianPairedSamplesTTest,
      df_corr,
      options = list(
        pairs = list(c("pre", "post")),
        alternative = "twoSided",
        equivalenceRegion = "region",
        boundstype = "cohensD",
        lowerbound = -0.4,
        upperbound = 0.4,
        effectSizeStandardized = "default",
        priorWidth = 0.707,
        bayesFactorType = bf_type,
        plotSequentialAnalysis = TRUE,
        plotSequentialAnalysisRobustness = FALSE
      )
    )
    jaspNg::expect_valid_document(r$document)
    mtbl <- r$table("equivalence_bayes_paired_main")
    got_bf <- mtbl$rows[[3L]]$bf
    exp_bf <- if (identical(bf_type, "BF10")) exp_in_out else if (identical(bf_type, "BF01")) 1 / exp_in_out else log(exp_in_out)
    testthat::expect_equal(got_bf, exp_bf, tolerance = 1e-4)

    plots <- .collect_doc_plots(r$document, paste0("paired_seq_", bf_type), expect_legend = TRUE)
    testthat::expect_length(plots, 1L)
    emitted <- c(emitted, plots)

    spec <- plots[[1L]]$spec
    layers <- spec$vconcat[[2L]]$layer
    text_layers <- Filter(function(ly) identical(ly$mark$type, "text"), layers)
    testthat::expect_length(text_layers, 1L)
    tl <- text_layers[[1L]]
    testthat::expect_identical(tl$encoding$x$value, "width")
    testthat::expect_identical(tl$mark$align, "left")
    testthat::expect_gt(tl$mark$dx, 0)
    testthat::expect_null(tl$mark$clip)

    lbl_df <- tl$data$values
    null_y <- if (identical(bf_type, "LogBF10")) 0.0 else 1.0
    above_lbls <- lbl_df$evidence[lbl_df$y > null_y]
    below_lbls <- lbl_df$evidence[lbl_df$y < null_y]
    if (identical(bf_type, "BF01")) {
      testthat::expect_true(all(grepl("H\u2209", above_lbls, fixed = TRUE)))
      testthat::expect_true(all(grepl("H\u2208", below_lbls, fixed = TRUE)))
    } else {
      testthat::expect_true(all(grepl("H\u2208", above_lbls, fixed = TRUE)))
      testthat::expect_true(all(grepl("H\u2209", below_lbls, fixed = TRUE)))
    }

    line_layers <- Filter(function(ly) identical(ly$mark$type, "line"), layers)
    testthat::expect_length(line_layers, 1L)
    line_df <- line_layers[[1L]]$data$values
    testthat::expect_equal(line_df$n[nrow(line_df)], 48L)
    testthat::expect_equal(line_df$y[nrow(line_df)], got_bf, tolerance = 1e-4)
    y_ticks <- as.numeric(line_layers[[1L]]$encoding$y$axis$values)
    if (identical(bf_type, "LogBF10")) {
      testthat::expect_true(all(abs(y_ticks - round(y_ticks)) < 1e-9))
      testthat::expect_true(any(abs(y_ticks) < 1e-9))
    } else {
      testthat::expect_true(any(abs(y_ticks - 1.0) < 1e-9))
    }
  }

  vl_res <- .compile_vl6_specs(emitted)
  testthat::expect_identical(as.integer(vl_res$errs), 0L, info = paste(vl_res$messages, collapse = "\n"))
  testthat::expect_identical(as.integer(vl_res$warns), 0L, info = paste(vl_res$messages, collapse = "\n"))
})
