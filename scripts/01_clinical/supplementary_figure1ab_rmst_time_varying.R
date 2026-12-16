# V4-PRJ2 Figure 1 RMST and parsimonious time-varying sensitivity
# Version 1.0.3 (2026-09-06)
#
# Source-safe: sourcing this file defines functions only.  Execution is
# enabled only when V4PRJ2_F01_RMST_TV_EXECUTE=1.  Only aggregate tables, curves
# and QC are written.

V4PRJ2_F01_RMST_TV_VERSION <- "1.0.3"

.f1rt_stop <- function(...) stop(paste0(...), call. = FALSE)

.f1rt_num <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", ".", "-")] <- NA_character_
  x <- gsub(",", "", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

.f1rt_parse_date <- function(x) {
  raw <- trimws(as.character(x))
  raw[raw %in% c("", "NA", "N/A", ".", "-")] <- NA_character_
  out <- as.Date(rep(NA_character_, length(raw)))
  numeric_like <- suppressWarnings(as.numeric(raw))
  excel <- !is.na(numeric_like) & numeric_like > 10000 & numeric_like < 100000
  out[excel] <- as.Date(numeric_like[excel], origin = "1899-12-30")
  formats <- c("%Y-%m-%d", "%Y/%m/%d", "%Y.%m.%d", "%m/%d/%Y", "%d/%m/%Y")
  for (fmt in formats) {
    idx <- which(is.na(out) & !is.na(raw))
    if (!length(idx)) break
    z <- suppressWarnings(as.Date(raw[idx], format = fmt))
    ok <- !is.na(z)
    out[idx[ok]] <- z[ok]
  }
  out
}

.f1rt_sha256 <- function(path) {
  if (!file.exists(path) || isTRUE(file.info(path)$isdir)) return(NA_character_)
  bin <- Sys.which("sha256sum")
  if (!nzchar(bin)) return(NA_character_)
  z <- system2(bin, shQuote(path), stdout = TRUE, stderr = FALSE)
  if (!length(z)) return(NA_character_)
  h <- sub("[[:space:]].*$", "", z[[1L]])
  if (!grepl("^[0-9a-fA-F]{64}$", h)) return(NA_character_)
  tolower(h)
}

.f1rt_write_tsv <- function(x, path) {
  if (file.exists(path)) .f1rt_stop("Output collision: ", path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = TRUE, na = "NA", fileEncoding = "UTF-8")
  invisible(path)
}

.f1rt_write_text <- function(x, path) {
  if (file.exists(path)) .f1rt_stop("Output collision: ", path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(enc2utf8(as.character(x)), path, useBytes = TRUE)
  invisible(path)
}

.f1rt_read_clinical <- function(path, expected_sha256) {
  if (!file.exists(path)) .f1rt_stop("Clinical input is missing: ", path)
  observed <- .f1rt_sha256(path)
  if (!is.na(expected_sha256) && !identical(observed, tolower(expected_sha256))) {
    .f1rt_stop("Clinical input SHA256 mismatch: observed=", observed,
               " expected=", expected_sha256)
  }
  d <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                       fileEncoding = "UTF-8-BOM")
  required <- c("ID", "ABO", "NAT=1", "死亡=1",
                "Survival from initial tratment (days)")
  miss <- setdiff(required, names(d))
  if (length(miss)) .f1rt_stop("Missing clinical columns: ", paste(miss, collapse = " | "))
  ids <- trimws(as.character(d[["ID"]]))
  if (any(!nzchar(ids)) || anyDuplicated(ids)) .f1rt_stop("ID uniqueness gate failed")
  d
}

.f1rt_build_primary <- function(raw) {
  abo_raw <- trimws(as.character(raw[["ABO"]]))
  trt_raw <- .f1rt_num(raw[["NAT=1"]])
  event <- .f1rt_num(raw[["死亡=1"]])
  days <- .f1rt_num(raw[["Survival from initial tratment (days)"]])
  if (any(!is.na(trt_raw) & !trt_raw %in% c(0, 1))) .f1rt_stop("Unexpected NAT=1 values")
  if (any(!is.na(event) & !event %in% c(0, 1))) .f1rt_stop("Unexpected event values")
  if (any(!is.na(days) & (!is.finite(days) | days < 0))) .f1rt_stop("Invalid initial-treatment days")
  out <- data.frame(
    ABO = factor(ifelse(abo_raw == "O", "O",
                        ifelse(abo_raw %in% c("A", "B", "AB"), "Non-O", NA_character_)),
                 levels = c("O", "Non-O")),
    TRT = factor(ifelse(trt_raw == 0, "SFT",
                        ifelse(trt_raw == 1, "NAT", NA_character_)),
                   levels = c("SFT", "NAT")),
    event = event,
    time_months = days / 30.4375,
    stringsAsFactors = FALSE
  )
  optional <- list(
    age = "Age", sex = "Gender man=1", resect = "R=0, BR=1, UR=2",
    ca199 = "CA19-9 (初診時)", init_date = "初回治療日（NAT or Surgery）"
  )
  for (nm in names(optional)) {
    col <- optional[[nm]]
    out[[nm]] <- if (col %in% names(raw)) raw[[col]] else NA
  }
  out$age_num <- .f1rt_num(out$age)
  out$sex_factor <- factor(trimws(as.character(out$sex)))
  out$resect_factor <- factor(trimws(as.character(out$resect)))
  ca <- .f1rt_num(out$ca199)
  out$logca <- ifelse(!is.na(ca) & ca >= 0, log1p(ca), NA_real_)
  out$date_parsed <- .f1rt_parse_date(out$init_date)
  out$year <- suppressWarnings(as.integer(format(out$date_parsed, "%Y")))
  out$yearc <- out$year - stats::median(out$year, na.rm = TRUE)
  out
}

.f1rt_endpoint_cohort <- function(d) {
  keep <- !is.na(d$ABO) & !is.na(d$TRT) & !is.na(d$event) &
    !is.na(d$time_months) & is.finite(d$time_months)
  d[keep, , drop = FALSE]
}

.f1rt_risk_audit <- function(d, horizons = c(36, 60), min_risk_primary = 10,
                             min_risk_sensitivity = 5, min_events = 5) {
  rows <- lapply(horizons, function(h) {
    by_group <- lapply(levels(d$ABO), function(g) {
      z <- d[d$TRT == "SFT" & d$ABO == g, , drop = FALSE]
      data.frame(horizon_months = h, group = g, n = nrow(z),
                 at_risk = sum(z$time_months >= h),
                 events_by_horizon = sum(z$event == 1 & z$time_months <= h),
                 stringsAsFactors = FALSE)
    })
    tab <- do.call(rbind, by_group)
    min_risk <- min(tab$at_risk)
    min_events_seen <- min(tab$events_by_horizon)
    data.frame(
      horizon_months = h,
      min_at_risk = min_risk,
      min_events_by_horizon = min_events_seen,
      primary_support_rule = paste0("min_at_risk>=", min_risk_primary,
                                    "; min_events>=", min_events),
      sensitivity_support_rule = paste0("min_at_risk>=", min_risk_sensitivity,
                                        "; min_events>=", min_events),
      primary_supported = min_risk >= min_risk_primary && min_events_seen >= min_events,
      sensitivity_supported = min_risk >= min_risk_sensitivity && min_events_seen >= min_events,
      stringsAsFactors = FALSE
    )
  })
  list(summary = do.call(rbind, rows), by_group = do.call(rbind, lapply(horizons, function(h) {
    do.call(rbind, lapply(levels(d$ABO), function(g) {
      z <- d[d$TRT == "SFT" & d$ABO == g, , drop = FALSE]
      data.frame(horizon_months = h, group = g, n = nrow(z),
                 at_risk = sum(z$time_months >= h),
                 events_by_horizon = sum(z$event == 1 & z$time_months <= h),
                 stringsAsFactors = FALSE)
    }))
  })))
}

.f1rt_rmst <- function(time, event, tau) {
  ok <- is.finite(time) & !is.na(event) & time >= 0
  time <- time[ok]; event <- event[ok]
  if (!length(time)) return(NA_real_)
  event_times <- sort(unique(time[event == 1 & time < tau]))
  surv <- 1
  last <- 0
  area <- 0
  if (length(event_times)) {
    for (tt in event_times) {
      area <- area + surv * (tt - last)
      n_risk <- sum(time >= tt)
      d <- sum(event == 1 & time == tt)
      if (n_risk > 0) surv <- surv * (1 - d / n_risk)
      last <- tt
    }
  }
  area + surv * max(0, tau - last)
}

.f1rt_unadjusted_rmst <- function(d, tau) {
  o <- d[d$TRT == "SFT" & d$ABO == "O", , drop = FALSE]
  no <- d[d$TRT == "SFT" & d$ABO == "Non-O", , drop = FALSE]
  ro <- .f1rt_rmst(o$time_months, o$event, tau)
  rno <- .f1rt_rmst(no$time_months, no$event, tau)
  data.frame(tau_months = tau, group_O_rmst = ro, group_nonO_rmst = rno,
             rmst_O_minus_nonO = ro - rno,
             n_O = nrow(o), n_nonO = nrow(no), events_O = sum(o$event),
             events_nonO = sum(no$event), stringsAsFactors = FALSE)
}

.f1rt_boot_rmst <- function(d, tau, B = 1000, seed = 20260906) {
  o <- d[d$TRT == "SFT" & d$ABO == "O", , drop = FALSE]
  no <- d[d$TRT == "SFT" & d$ABO == "Non-O", , drop = FALSE]
  set.seed(seed)
  vals <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    so <- o[sample.int(nrow(o), nrow(o), replace = TRUE), , drop = FALSE]
    sno <- no[sample.int(nrow(no), nrow(no), replace = TRUE), , drop = FALSE]
    vals[b] <- .f1rt_rmst(so$time_months, so$event, tau) -
      .f1rt_rmst(sno$time_months, sno$event, tau)
  }
  vals <- vals[is.finite(vals)]
  u <- .f1rt_unadjusted_rmst(d, tau)
  u$ci95_lower <- as.numeric(stats::quantile(vals, 0.025, names = FALSE, na.rm = TRUE))
  u$ci95_upper <- as.numeric(stats::quantile(vals, 0.975, names = FALSE, na.rm = TRUE))
  u$bootstrap_reps_requested <- B
  u$bootstrap_reps_success <- length(vals)
  u$bootstrap_seed <- seed
  u
}

.f1rt_standardized_curve <- function(fit, newdata, group, tau) {
  nd <- newdata
  nd$ABO <- factor(group, levels = levels(newdata$ABO))
  # Use the same zero-covariate reference for both the linear predictor and
  # the baseline cumulative hazard.  Mixing the default sample-centered LP
  # with basehaz(centered=FALSE) changes absolute survival under harmless
  # covariate reparameterizations (e.g. age <- age + 100).
  lp <- as.numeric(stats::predict(fit, newdata = nd, type = "lp", reference = "zero"))
  bh <- survival::basehaz(fit, centered = FALSE)
  tt <- sort(unique(c(0, bh$time[bh$time < tau], tau)))
  if (length(tt) < 2) return(list(rmst = NA_real_, time = tt, survival = matrix(numeric(0), nrow = length(tt), ncol = nrow(nd))))
  h0 <- vapply(tt, function(t) {
    if (t <= 0 || !any(bh$time <= t)) 0 else tail(bh$hazard[bh$time <= t], 1)
  }, numeric(1))
  surv <- outer(h0, exp(lp), function(h, e) exp(-h * e))
  surv <- pmin(pmax(surv, 0), 1)
  rmst <- sum(vapply(seq_len(length(tt) - 1L), function(i) {
    mean(surv[i, ]) * (tt[i + 1L] - tt[i])
  }, numeric(1)))
  list(rmst = rmst, time = tt, survival = surv)
}

.f1rt_standardized_rmst <- function(fit, newdata, group, tau) {
  .f1rt_standardized_curve(fit, newdata, group, tau)$rmst
}

.f1rt_adjusted_fit <- function(d) {
  vars <- c("time_months", "event", "ABO", "age_num", "sex_factor",
            "resect_factor", "logca", "yearc")
  z <- d[d$TRT == "SFT" & stats::complete.cases(d[, vars, drop = FALSE]), , drop = FALSE]
  if (nrow(z) < 40 || length(unique(z$ABO)) < 2 || any(table(z$ABO) < 10)) {
    return(list(status = "NOT_ESTIMABLE", reason = "baseline-adjusted SFT complete cases/group support insufficient", data = z))
  }
  fit <- tryCatch(
    survival::coxph(survival::Surv(time_months, event) ~ ABO + age_num + sex_factor +
                      resect_factor + logca + yearc, data = z, ties = "efron",
                    x = TRUE, model = TRUE),
    error = function(e) e
  )
  if (inherits(fit, "error")) return(list(status = "NOT_ESTIMABLE", reason = conditionMessage(fit), data = z))
  list(status = "COMPLETED", fit = fit, data = z)
}

.f1rt_adjusted_unit_tests <- function() {
  set.seed(20260906)
  n <- 160L
  z <- data.frame(
    time_months = rexp(n, rate = 0.03), event = rbinom(n, 1, 0.5),
    ABO = factor(sample(c("O", "Non-O"), n, TRUE), levels = c("O", "Non-O")),
    age_num = rnorm(n, 60, 5),
    sex_factor = factor(sample(c("0", "1"), n, TRUE)),
    resect_factor = factor(sample(c("0", "1", "2"), n, TRUE)),
    logca = runif(n), yearc = rnorm(n), stringsAsFactors = FALSE
  )
  f <- survival::coxph(survival::Surv(time_months, event) ~ ABO + age_num +
                         sex_factor + resect_factor + logca + yearc,
                       data = z, ties = "efron", x = TRUE, model = TRUE)
  z_shift <- z
  z_shift$age_num <- z_shift$age_num + 100
  f_shift <- survival::coxph(survival::Surv(time_months, event) ~ ABO + age_num +
                               sex_factor + resect_factor + logca + yearc,
                             data = z_shift, ties = "efron", x = TRUE, model = TRUE)
  tau <- 36
  rows <- list()
  for (g in c("O", "Non-O")) {
    a <- .f1rt_standardized_curve(f, z, g, tau)
    b <- .f1rt_standardized_curve(f_shift, z_shift, g, tau)
    nd <- z; nd$ABO <- factor(g, levels = levels(z$ABO))
    direct <- vapply(seq_len(nrow(nd)), function(i) {
      sf <- survival::survfit(f, newdata = nd[i, , drop = FALSE])
      as.numeric(summary(sf, times = a$time, extend = TRUE)$surv)
    }, numeric(length(a$time)))
    direct <- matrix(direct, nrow = length(a$time), ncol = nrow(nd))
    direct_rmst <- sum(vapply(seq_len(length(a$time) - 1L), function(i) {
      mean(direct[i, ]) * (a$time[i + 1L] - a$time[i])
    }, numeric(1)))
    rows[[length(rows) + 1L]] <- data.frame(
      test = paste0("direct_survfit_agreement_", g),
      status = if (is.finite(direct_rmst) && abs(a$rmst - direct_rmst) <= 1e-8 &&
                   max(abs(a$survival - direct)) <= 1e-8) "PASS" else "FAIL",
      max_abs_diff = max(abs(c(a$rmst - direct_rmst, a$survival - direct))),
      tolerance = 1e-8, details = "zero-reference helper vs survival::survfit(newdata=...)"
    )
    rows[[length(rows) + 1L]] <- data.frame(
      test = paste0("age_origin_invariance_", g),
      status = if (is.finite(a$rmst) && is.finite(b$rmst) && abs(a$rmst - b$rmst) <= 1e-8) "PASS" else "FAIL",
      max_abs_diff = abs(a$rmst - b$rmst), tolerance = 1e-8,
      details = "age_num <- age_num + 100 reparameterization"
    )
    rows[[length(rows) + 1L]] <- data.frame(
      test = paste0("survival_bounds_", g),
      status = if (all(is.finite(a$survival)) && min(a$survival) >= -1e-12 && max(a$survival) <= 1 + 1e-12) "PASS" else "FAIL",
      max_abs_diff = max(c(abs(min(a$survival)), abs(max(a$survival) - 1)), na.rm = TRUE),
      tolerance = 1e-12, details = "predicted standardized survival constrained to [0,1]"
    )
  }
  out <- do.call(rbind, rows)
  if (any(out$status != "PASS")) .f1rt_stop("Adjusted RMST reference unit test failure")
  out
}

.f1rt_adjusted_rmst <- function(adjusted, tau) {
  if (!identical(adjusted$status, "COMPLETED")) {
    return(data.frame(tau_months = tau, status = adjusted$status, reason = adjusted$reason,
                      n_complete = nrow(adjusted$data), n_O = NA, n_nonO = NA,
                      group_O_rmst = NA, group_nonO_rmst = NA, rmst_O_minus_nonO = NA,
                      ci95_lower = NA, ci95_upper = NA,
                      bootstrap_reps_success = 0, stringsAsFactors = FALSE))
  }
  z <- adjusted$data
  ro <- .f1rt_standardized_rmst(adjusted$fit, z, "O", tau)
  rno <- .f1rt_standardized_rmst(adjusted$fit, z, "Non-O", tau)
  data.frame(tau_months = tau, status = "COMPLETED", reason = "",
             n_complete = nrow(z), n_O = sum(z$ABO == "O"), n_nonO = sum(z$ABO == "Non-O"),
             group_O_rmst = ro, group_nonO_rmst = rno,
             rmst_O_minus_nonO = ro - rno, ci95_lower = NA, ci95_upper = NA,
             bootstrap_reps_success = 0, stringsAsFactors = FALSE)
}

.f1rt_adjusted_boot <- function(adjusted, tau, B = 400, seed = 20260906) {
  if (!identical(adjusted$status, "COMPLETED")) return(.f1rt_adjusted_rmst(adjusted, tau))
  z <- adjusted$data
  o <- z[z$ABO == "O", , drop = FALSE]
  no <- z[z$ABO == "Non-O", , drop = FALSE]
  set.seed(seed)
  vals <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    boot <- rbind(o[sample.int(nrow(o), nrow(o), replace = TRUE), , drop = FALSE],
                  no[sample.int(nrow(no), nrow(no), replace = TRUE), , drop = FALSE])
    fit <- tryCatch(survival::coxph(survival::Surv(time_months, event) ~ ABO + age_num +
                                      sex_factor + resect_factor + logca + yearc,
                                    data = boot, ties = "efron", x = TRUE, model = TRUE),
                    error = function(e) NULL)
    if (!is.null(fit)) {
      ro <- tryCatch(.f1rt_standardized_rmst(fit, boot, "O", tau), error = function(e) NA_real_)
      rno <- tryCatch(.f1rt_standardized_rmst(fit, boot, "Non-O", tau), error = function(e) NA_real_)
      vals[b] <- ro - rno
    }
  }
  out <- .f1rt_adjusted_rmst(adjusted, tau)
  vals <- vals[is.finite(vals)]
  out$ci95_lower <- if (length(vals)) as.numeric(stats::quantile(vals, .025, names = FALSE)) else NA_real_
  out$ci95_upper <- if (length(vals)) as.numeric(stats::quantile(vals, .975, names = FALSE)) else NA_real_
  out$bootstrap_reps_requested <- B
  out$bootstrap_reps_success <- length(vals)
  out$bootstrap_seed <- seed
  out
}

.f1rt_time_varying <- function(d, times = seq(0, 60, by = 6)) {
  z <- d
  z$nonO <- as.numeric(z$ABO == "Non-O")
  z$NAT <- as.numeric(z$TRT == "NAT")
  z$ABO_NAT <- z$nonO * z$NAT
  fit <- tryCatch(
    survival::coxph(survival::Surv(time_months, event) ~ nonO + NAT + ABO_NAT +
                      tt(nonO) + tt(ABO_NAT), data = z, ties = "efron",
                    x = TRUE,
                    tt = function(x, t, ...) x * log1p(pmax(t, 0))),
    error = function(e) e
  )
  if (inherits(fit, "error")) return(list(status = "NOT_ESTIMABLE", reason = conditionMessage(fit)))
  b <- stats::coef(fit); V <- stats::vcov(fit)
  required <- c("nonO", "ABO_NAT", "tt(nonO)", "tt(ABO_NAT)")
  if (!all(required %in% names(b))) {
    return(list(status = "NOT_ESTIMABLE", reason = paste0("time-varying coefficient names missing: ", paste(setdiff(required, names(b)), collapse = ","))))
  }
  curve <- function(base, tv, label) {
    l <- log1p(times)
    est <- b[[base]] + b[[tv]] * l
    se <- sqrt(V[base, base] + 2 * l * V[base, tv] + l^2 * V[tv, tv])
    data.frame(endpoint = "OS_INITIAL_TREATMENT", time_months = times, estimand = label,
               HR = exp(est), CI95_lower = exp(est - 1.959964 * se),
               CI95_upper = exp(est + 1.959964 * se), log_time_basis = "log1p(time_months)",
               stringsAsFactors = FALSE)
  }
  curves <- rbind(
    curve("nonO", "tt(nonO)", "HR(non-O vs O | SFT, t)"),
    curve("ABO_NAT", "tt(ABO_NAT)", "HR(NAT vs SFT | non-O, t) / HR(NAT vs SFT | O, t)")
  )
  list(status = "COMPLETED", fit = fit, curves = curves,
       n = nrow(z), events = sum(z$event), coefficient_names = names(b))
}

.f1rt_draw_figure <- function(pdf_path, png_path, rmst_tab, tv_tab, support_tab) {
  if (file.exists(pdf_path) || file.exists(png_path)) .f1rt_stop("Figure collision")
  draw <- function() {
    old <- par(no.readonly = TRUE); on.exit(par(old), add = TRUE)
    par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.7, 1.2), oma = c(0, 0, 1, 0))
    tv_i <- tv_tab[tv_tab$estimand == "HR(NAT vs SFT | non-O, t) / HR(NAT vs SFT | O, t)", , drop = FALSE]
    if (nrow(tv_i)) {
      yr <- range(c(tv_i$CI95_lower, tv_i$CI95_upper), finite = TRUE)
      plot(tv_i$time_months, tv_i$HR, type = "n", ylim = yr, xlab = "Months from first treatment",
           ylab = "Interaction HR ratio", main = "Time-varying interaction")
      polygon(c(tv_i$time_months, rev(tv_i$time_months)),
              c(tv_i$CI95_lower, rev(tv_i$CI95_upper)), col = grDevices::adjustcolor("#0072B2", .18), border = NA)
      lines(tv_i$time_months, tv_i$HR, col = "#0072B2", lwd = 2)
      abline(h = 1, lty = 2, col = "#555555")
      points(tv_i$time_months, tv_i$HR, pch = 16, col = "#0072B2", cex = .65)
      abline(v = intersect(c(36, 60), support_tab$horizon_months[support_tab$sensitivity_supported]), lty = 3, col = "#777777")
    } else plot.new()
    if (nrow(rmst_tab)) {
      rt <- rmst_tab[rmst_tab$method == "unadjusted", , drop = FALSE]
      if (nrow(rt)) {
        y <- rt$rmst_O_minus_nonO; lo <- rt$ci95_lower; hi <- rt$ci95_upper
        plot(rt$tau_months, y, pch = 16, ylim = range(c(lo, hi, 0), finite = TRUE),
             xlab = "RMST horizon (months)", ylab = "RMST O - non-O (months)",
             main = "SFT restricted mean survival")
        arrows(rt$tau_months, lo, rt$tau_months, hi, angle = 90, code = 3, length = .06)
        abline(h = 0, lty = 2, col = "#555555")
        text(rt$tau_months, y, labels = sprintf("%.2f", y), pos = 3, cex = .75)
      } else plot.new()
    } else plot.new()
    mtext("Exploratory robustness; primary Cox result retained", outer = TRUE, cex = .8)
  }
  grDevices::pdf(pdf_path, width = 8.5, height = 4.8, useDingbats = FALSE)
  draw(); grDevices::dev.off()
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(png_path, width = 8.5, height = 4.8, units = "in", res = 300)
  } else {
    grDevices::png(png_path, width = 8.5, height = 4.8, units = "in", res = 300, type = "cairo")
  }
  draw(); grDevices::dev.off()
}

.f1rt_run <- function(clinical_input_path, output_root,
                      expected_clinical_sha256 = NA_character_,
                      source_manifest_path = NA_character_,
                      source_script_path = NA_character_,
                      expected_source_manifest_sha256 = NA_character_,
                      expected_source_script_sha256 = NA_character_,
                      execute = TRUE, rmst_bootstrap_reps = 1000,
                      adjusted_bootstrap_reps = 400) {
  if (!execute) {
    raw <- .f1rt_read_clinical(clinical_input_path, expected_clinical_sha256)
    d <- .f1rt_endpoint_cohort(.f1rt_build_primary(raw))
    risk <- .f1rt_risk_audit(d)
    return(list(status = "DRY_RUN_PASS", n_source = nrow(raw), n_primary = nrow(d),
                events_primary = sum(d$event), risk_support = risk$summary,
                package_survival = as.character(utils::packageVersion("survival")),
                reference_unit_tests = .f1rt_adjusted_unit_tests()))
  }
  if (dir.exists(output_root)) .f1rt_stop("Output root exists; refusing overwrite: ", output_root)
  raw <- .f1rt_read_clinical(clinical_input_path, expected_clinical_sha256)
  d <- .f1rt_endpoint_cohort(.f1rt_build_primary(raw))
  if (nrow(d) != 395 || sum(d$event) != 205) {
    .f1rt_stop("Primary cohort anchor mismatch: n=", nrow(d), " events=", sum(d$event))
  }
  reference_tests <- .f1rt_adjusted_unit_tests()
  risk <- .f1rt_risk_audit(d)
  primary_horizon <- if (any(risk$summary$horizon_months == 36 & risk$summary$primary_supported)) 36 else NA_real_
  sensitivity_horizon <- if (any(risk$summary$horizon_months == 60 & risk$summary$sensitivity_supported)) 60 else NA_real_
  if (is.na(primary_horizon)) {
    supported <- risk$summary$horizon_months[risk$summary$primary_supported]
    primary_horizon <- if (length(supported)) min(supported) else NA_real_
  }
  horizons <- unique(c(primary_horizon, sensitivity_horizon))
  horizons <- horizons[is.finite(horizons)]
  if (!length(horizons)) .f1rt_stop("No pre-effect at-risk-supported RMST horizon")

  rmst_rows <- lapply(horizons, function(h) {
    z <- .f1rt_boot_rmst(d, h, B = rmst_bootstrap_reps, seed = 20260906 + as.integer(h))
    z$method <- "unadjusted"
    z$sample_definition <- "all primary SFT rows with complete ABO/treatment/initial-treatment OS"
    z$horizon_role <- if (h == primary_horizon) "primary_supported_horizon" else "predeclared_sensitivity"
    z$status <- "COMPLETED"
    z
  })
  rmst_tab <- do.call(rbind, rmst_rows)

  sft <- d[d$TRT == "SFT", , drop = FALSE]
  miss_vars <- c("age_num", "sex_factor", "resect_factor", "logca", "yearc")
  miss_tab <- do.call(rbind, lapply(miss_vars, function(v) {
    data.frame(variable = v, n_sft = nrow(sft), n_missing = sum(is.na(sft[[v]])),
               n_complete = sum(complete.cases(sft[, c("time_months", "event", "ABO", v), drop = FALSE])),
               stringsAsFactors = FALSE)
  }))
  adjusted <- .f1rt_adjusted_fit(d)
  cc_vars <- c("time_months", "event", "ABO", "age_num", "sex_factor",
               "resect_factor", "logca", "yearc")
  d_cc <- d[d$TRT == "SFT" & stats::complete.cases(d[, cc_vars, drop = FALSE]), , drop = FALSE]
  if (nrow(d_cc) < 40 || length(unique(d_cc$ABO)) < 2 || any(table(d_cc$ABO) < 10)) {
    .f1rt_stop("Complete-case unadjusted SFT support insufficient: n=", nrow(d_cc))
  }
  cc_rows <- lapply(horizons, function(h) {
    z <- .f1rt_boot_rmst(d_cc, h, B = rmst_bootstrap_reps, seed = 20260906 + as.integer(h))
    z$method <- "unadjusted_complete_case"
    z$sample_definition <- "SFT rows complete for baseline-adjustment covariates; unadjusted KM-RMST"
    z$horizon_role <- if (h == primary_horizon) "primary_supported_horizon" else "predeclared_sensitivity"
    z$status <- "COMPLETED"
    z
  })
  cc_tab <- do.call(rbind, cc_rows)
  adj_rows <- lapply(horizons, function(h) {
    z <- .f1rt_adjusted_boot(adjusted, h, B = adjusted_bootstrap_reps, seed = 20260960 + as.integer(h))
    z$method <- "baseline_adjusted_standardized"
    z$sample_definition <- "SFT complete-case Cox PH standardization (age/sex/resectability/log1p CA19-9/centered calendar year)"
    z$horizon_role <- if (h == primary_horizon) "primary_supported_horizon" else "predeclared_sensitivity"
    z
  })
  adj_tab <- do.call(rbind, adj_rows)
  # Keep all three estimands in one schema while preserving their distinct
  # analysis populations and QC fields.
  tables <- list(rmst_tab, cc_tab, adj_tab)
  all_cols <- Reduce(union, lapply(tables, names))
  tables <- lapply(tables, function(tab) {
    for (cc in setdiff(all_cols, names(tab))) tab[[cc]] <- NA
    tab[, all_cols, drop = FALSE]
  })
  rmst_all <- do.call(rbind, tables)

  tv <- .f1rt_time_varying(d, times = seq(0, max(60, max(d$time_months, na.rm = TRUE), na.rm = TRUE), by = 6))

  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  .f1rt_write_tsv(risk$summary, file.path(output_root, "01_qc/RMST_HORIZON_SUPPORT.tsv"))
  .f1rt_write_tsv(risk$by_group, file.path(output_root, "01_qc/RMST_HORIZON_SUPPORT_BY_GROUP.tsv"))
  .f1rt_write_tsv(reference_tests, file.path(output_root, "01_qc/RMST_REFERENCE_UNIT_TESTS.tsv"))
  .f1rt_write_tsv(miss_tab, file.path(output_root, "01_qc/BASELINE_MISSINGNESS_SFT.tsv"))
  .f1rt_write_tsv(data.frame(n_source = nrow(raw), n_primary = nrow(d), events_primary = sum(d$event),
                             n_sft = sum(d$TRT == "SFT"), n_nat = sum(d$TRT == "NAT"),
                             n_sft_o = sum(d$TRT == "SFT" & d$ABO == "O"),
                             n_sft_nonO = sum(d$TRT == "SFT" & d$ABO == "Non-O"),
                             n_sft_complete_case = nrow(d_cc),
                             n_sft_complete_case_o = sum(d_cc$ABO == "O"),
                             n_sft_complete_case_nonO = sum(d_cc$ABO == "Non-O"),
                             events_sft_o = sum(d$TRT == "SFT" & d$ABO == "O" & d$event == 1),
                             events_sft_nonO = sum(d$TRT == "SFT" & d$ABO == "Non-O" & d$event == 1),
                             stringsAsFactors = FALSE),
                   file.path(output_root, "01_qc/ANALYSIS_POPULATION.tsv"))
  .f1rt_write_tsv(rmst_all, file.path(output_root, "02_results/RMST_ROBUSTNESS_TABLE.tsv"))
  if (identical(tv$status, "COMPLETED")) {
    .f1rt_write_tsv(tv$curves, file.path(output_root, "02_results/TIME_VARYING_EFFECT_CURVE.tsv"))
    tv_summary <- data.frame(status = tv$status, n = tv$n, events = tv$events,
                             model = "coxph Surv(time,event) ~ nonO + NAT + ABO_NAT + tt(nonO) + tt(ABO_NAT)",
                             time_basis = "log1p(time_months)", stringsAsFactors = FALSE)
  } else {
    .f1rt_write_tsv(data.frame(status = tv$status, reason = tv$reason, stringsAsFactors = FALSE),
                    file.path(output_root, "02_results/TIME_VARYING_EFFECT_CURVE.tsv"))
    tv_summary <- data.frame(status = tv$status, n = NA, events = NA,
                             model = "coxph time-varying sensitivity", time_basis = "log1p(time_months)", stringsAsFactors = FALSE)
  }
  .f1rt_write_tsv(tv_summary, file.path(output_root, "02_results/TIME_VARYING_MODEL_SUMMARY.tsv"))

  # Aggregate reference to the immutable released Cox values; no model replacement.
  .f1rt_write_tsv(data.frame(
    endpoint = "OS_INITIAL_TREATMENT", n = 395, events = 205,
    sft_nonO_vs_O_hr = 1.67430639980996, sft_nonO_vs_O_ci95_lower = 1.07795914021703,
    sft_nonO_vs_O_ci95_upper = 2.60056417340658, sft_nonO_vs_O_p = 0.0217818479292652,
    interaction_hr_ratio = 0.452356162379964, interaction_ci95_lower = 0.244448369061276,
    interaction_ci95_upper = 0.837093323342379, interaction_lrt_p = 0.0113278338156213,
    source_role = "immutable released formal Cox reference; not replaced by RMST/time-varying sensitivity",
    stringsAsFactors = FALSE), file.path(output_root, "02_results/FORMAL_COX_REFERENCE.tsv"))

  pdf_path <- file.path(output_root, "03_figures/F01_RMST_TIME_VARYING_ROBUSTNESS.pdf")
  png_path <- file.path(output_root, "03_figures/F01_RMST_TIME_VARYING_ROBUSTNESS.png")
  if (identical(tv$status, "COMPLETED")) {
    dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
    .f1rt_draw_figure(pdf_path, png_path, rmst_all, tv$curves, risk$summary)
  }

  source_rows <- data.frame(
    role = c("clinical_input", "source_manifest", "source_script"),
    path = c(clinical_input_path, source_manifest_path, source_script_path),
    exists = c(file.exists(clinical_input_path), file.exists(source_manifest_path), file.exists(source_script_path)),
    sha256 = c(.f1rt_sha256(clinical_input_path), .f1rt_sha256(source_manifest_path), .f1rt_sha256(source_script_path)),
    expected_sha256 = c(expected_clinical_sha256, expected_source_manifest_sha256, expected_source_script_sha256),
    stringsAsFactors = FALSE
  )
  .f1rt_write_tsv(source_rows, file.path(output_root, "00_input_audit/SOURCE_POINTERS.tsv"))
  .f1rt_write_text(c(
    "P0 F1 RMST/time-varying sensitivity is exploratory and result-informed.",
    "Primary initial-treatment OS authority and the released formal Cox result are unchanged.",
    "Patient-level rows, IDs and bootstrap draws are not exported.",
    "36 months is primary only under the pre-effect support rule; 60 months is sensitivity only under its rule.",
    "Baseline-adjusted standardized RMST uses a Cox PH model; it does not remove PH assumptions.",
    "Interpretation remains association-only; resection selection and residual-confounding limitations remain.",
    "Complete-case unadjusted RMST is reported separately from the all-primary-SFT unadjusted RMST.",
    paste0("PRIMARY_RMST_HORIZON=", primary_horizon),
    paste0("SENSITIVITY_RMST_HORIZON=", ifelse(is.na(sensitivity_horizon), "UNSUPPORTED", sensitivity_horizon)),
    paste0("TIME_VARYING_STATUS=", tv$status),
    "REFERENCE_UNIT_TESTS=PASS"
  ), file.path(output_root, "99_manifest/INTERPRETATION_BOUNDARY.txt"))
  .f1rt_write_text(c(
    paste0("V4PRJ2_F01_RMST_TV_SENSITIVITY_v", V4PRJ2_F01_RMST_TV_VERSION, " COMPLETE"),
    paste0("source_analysis_rerun=FALSE"), paste0("new_patient_level_export=FALSE")
  ), file.path(output_root, "99_manifest/COMPLETE.marker"))
  files <- list.files(output_root, recursive = TRUE, full.names = TRUE)
  files <- files[!grepl("RESULT_MANIFEST.tsv$|RESULT_MANIFEST.sha256$", files)]
  manifest <- data.frame(artifact_id = sprintf("F01RMSTTV-%03d", seq_along(files)),
                         relative_path = sub(paste0("^", output_root, "/"), "", files),
                         size_bytes = file.info(files)$size,
                         sha256 = vapply(files, .f1rt_sha256, character(1)),
                         status = "COMPLETED", stringsAsFactors = FALSE)
  .f1rt_write_tsv(manifest, file.path(output_root, "99_manifest/RESULT_MANIFEST.tsv"))
  .f1rt_write_text(paste0(.f1rt_sha256(file.path(output_root, "99_manifest/RESULT_MANIFEST.tsv")), "  RESULT_MANIFEST.tsv"),
                   file.path(output_root, "99_manifest/RESULT_MANIFEST.sha256"))
  utils::capture.output(utils::sessionInfo(), file = file.path(output_root, "99_manifest/sessionInfo.txt"))
  list(status = "COMPLETED", output_root = output_root, n = nrow(d), events = sum(d$event),
       primary_horizon = primary_horizon, sensitivity_horizon = sensitivity_horizon,
       time_varying_status = tv$status, result_manifest = file.path(output_root, "99_manifest/RESULT_MANIFEST.tsv"))
}

V4PRJ2_F01_RMST_TV_SENSITIVITY_v1_0_3 <- .f1rt_run

if (!interactive() && identical(Sys.getenv("V4PRJ2_F01_RMST_TV_EXECUTE", ""), "1")) {
  result <- .f1rt_run(
    clinical_input_path = Sys.getenv("V4PRJ2_F01_RMST_TV_CLINICAL"),
    output_root = Sys.getenv("V4PRJ2_F01_RMST_TV_OUTPUT"),
    expected_clinical_sha256 = Sys.getenv("V4PRJ2_F01_RMST_TV_CLINICAL_SHA256"),
    source_manifest_path = Sys.getenv("V4PRJ2_F01_RMST_TV_SOURCE_MANIFEST"),
    source_script_path = Sys.getenv("V4PRJ2_F01_RMST_TV_SOURCE_SCRIPT"),
    expected_source_manifest_sha256 = Sys.getenv("V4PRJ2_F01_RMST_TV_SOURCE_MANIFEST_SHA256"),
    expected_source_script_sha256 = Sys.getenv("V4PRJ2_F01_RMST_TV_SOURCE_SCRIPT_SHA256"),
    execute = TRUE,
    rmst_bootstrap_reps = as.integer(Sys.getenv("V4PRJ2_F01_RMST_TV_BOOT", "1000")),
    adjusted_bootstrap_reps = as.integer(Sys.getenv("V4PRJ2_F01_RMST_TV_ADJ_BOOT", "400"))
  )
  print(result)
}
