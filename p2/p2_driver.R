# p2_driver.R -- P2 driver, one panel per run (R 4.4.3; base R + Matrix; RANN only for spatial).
# Sourcing defines functions only; nothing is read or written until run_p2(cfg) is called.
# Module bodies are separate files named in cfg$module_paths and are not modified here.

.p2_driver_file <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA_character_)

p2_now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
is_str <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
is_file <- function(x) is_str(x) && file.exists(x)
is_md5 <- function(x) is_str(x) && grepl("^[0-9a-f]{32}$", x)
is_flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
is_pos <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
is_count <- function(x) is_pos(x) && x == round(x)
is_labels <- function(x) is.character(x) && length(x) > 0L && !anyNA(x) && all(nzchar(trimws(x))) &&
  !anyDuplicated(x) && !any(grepl("[[:cntrl:]]", x))
bad_ids <- function(x) { x <- as.character(x); is.na(x) | !nzchar(trimws(x)) | grepl("[[:cntrl:]]", x) }
p2_reserved <- c("gene", "present", "n_cells", "n_positive", "fraction_positive", "mean_count", "panel",
                 "evaluation", "weighting", "n_observed_cores", "core_mean_fraction_positive", "core_mean_raw_mean_count")

# Returns missing/invalid config items per scope; global items block the run, component items hold that component.
p2_check_cfg <- function(cfg) {
  req <- function(ok, what) if (isTRUE(ok)) NULL else what
  comps <- c("expression", "score", "spatial", "niche")
  out <- list(global = c(
    req(is_str(cfg$panel), "panel"),
    req(isTRUE(cfg$resource_confirmed), "resource_confirmed (must be TRUE)"),
    req(is_pos(cfg$resource_estimate$memory_gb), "resource_estimate$memory_gb"),
    req(is_pos(cfg$resource_estimate$walltime_h), "resource_estimate$walltime_h"),
    req(is_str(cfg$output_dir) && !file.exists(cfg$output_dir) && dir.exists(dirname(cfg$output_dir)),
        "output_dir (must not exist; parent must exist)"),
    req(all(vapply(comps, function(k) is_flag(cfg$components[[k]]), NA)), "components$* (each TRUE/FALSE)"),
    req(requireNamespace("Matrix", quietly = TRUE), "package Matrix")))
  cl <- cfg$columns; ids <- list(cl$cell_id, cl$patient, cl$core, cl$lineage)
  out$expression <- c(
    req(is_file(cfg$module_paths$expression), "module_paths$expression"),
    req(is_file(cfg$inputs$counts_rds), "inputs$counts_rds"), req(is_md5(cfg$inputs$counts_md5), "inputs$counts_md5"),
    req(is_file(cfg$inputs$meta_rds), "inputs$meta_rds"), req(is_md5(cfg$inputs$meta_md5), "inputs$meta_md5"),
    req(all(vapply(ids, is_str, NA)) && !anyDuplicated(unlist(ids)) && !any(unlist(ids) %in% p2_reserved),
        "columns$cell_id/patient/core/lineage (distinct, not reserved output names)"),
    req(is_flag(cfg$library_size_check), "library_size_check (TRUE/FALSE)"),
    req(!isTRUE(cfg$library_size_check) || (is_str(cl$library_size) && !cl$library_size %in% unlist(ids)),
        "columns$library_size"),
    req(is_labels(cfg$fixed_genes), "fixed_genes"),
    req(is_pos(cfg$max_gene_group_entries), "max_gene_group_entries"))
  s <- cfg$score; fg <- s$fixed_genes
  out$score <- c(
    req(is_file(cfg$module_paths$score), "module_paths$score"),
    req(is_file(s$logcpm_rds), "score$logcpm_rds"), req(is_md5(s$logcpm_md5), "score$logcpm_md5"),
    req(if (is.list(fg)) length(fg) > 0 && all(vapply(fg, is_labels, NA)) else is_labels(fg), "score$fixed_genes"),
    req(is_count(s$min_patients), "score$min_patients"))
  canon <- c(req(is_file(cfg$canonical$meta_rds), "canonical$meta_rds"), req(is_md5(cfg$canonical$meta_md5), "canonical$meta_md5"))
  sp <- cfg$spatial
  out$spatial <- c(canon,
    req(is_file(cfg$module_paths$spatial), "module_paths$spatial"),
    req(is_labels(sp$sender_types) && is_labels(sp$receiver_types) && !length(intersect(sp$sender_types, sp$receiver_types)),
        "spatial$sender_types/receiver_types (explicit, disjoint)"),
    req(identical(sp$unit, "um"), 'spatial$unit (must be explicitly "um")'),
    req(is_count(sp$chunk_size), "spatial$chunk_size"),
    req(requireNamespace("RANN", quietly = TRUE), "package RANN"))
  out$niche <- c(canon, req(is_file(cfg$module_paths$niche), "module_paths$niche"),
                 req(is_labels(cfg$niche$niche_levels), "niche$niche_levels"))
  out
}

run_p2 <- function(cfg) {
  t_run <- proc.time()[["elapsed"]]; started <- p2_now(); invisible(gc(reset = TRUE))
  chk <- p2_check_cfg(cfg)
  if (length(chk$global)) stop("P2 config incomplete; nothing read or written: ", paste(chk$global, collapse = "; "))
  comps <- c("expression", "score", "spatial", "niche")
  req_k <- vapply(comps, function(k) isTRUE(cfg$components[[k]]), NA)
  st <- data.frame(component = comps, requested = req_k, status = ifelse(req_k, "PENDING", "NOT_REQUESTED"),
                   detail = "", started = NA_character_, finished = NA_character_, row.names = NULL)
  for (i in which(req_k & lengths(chk[comps]) > 0)) {
    st$status[i] <- "BLOCKED_INPUT"
    st$detail[i] <- paste("missing/invalid config:", paste(chk[[comps[i]]], collapse = "; "))
  }
  out <- cfg$output_dir
  if (!dir.create(out, showWarnings = FALSE)) stop("cannot create new output_dir: ", out)
  res <- list()
  inputs_log <- data.frame(label = character(), path = character(), expected_md5 = character(), actual_md5 = character())
  meas_log <- data.frame(item = character(), elapsed_s = numeric(), object_bytes = numeric())
  wr <- function(obj, name, kind = "csv") {
    p <- file.path(out, name)
    if (file.exists(p)) stop("refusing to overwrite ", p)
    ok <- tryCatch({ switch(kind, csv = utils::write.csv(obj, p, row.names = FALSE), rds = saveRDS(obj, p),
                            txt = writeLines(obj, p)); TRUE }, error = function(e) FALSE)
    if (!ok || !file.exists(p)) stop("write failed: ", p)
    invisible(p)
  }
  log_meas <- function(item, secs, obj)
    meas_log <<- rbind(meas_log, data.frame(item = item, elapsed_s = secs, object_bytes = as.numeric(utils::object.size(obj))))
  vread <- function(path, md5, label) {
    act <- unname(tools::md5sum(path))
    inputs_log <<- rbind(inputs_log, data.frame(label = label, path = normalizePath(path), expected_md5 = md5, actual_md5 = act))
    if (!identical(act, md5)) stop(label, " MD5 mismatch (expected ", md5, ", got ", act, "); not read")
    t <- system.time(x <- readRDS(path))[["elapsed"]]
    log_meas(paste0("read:", label), t, x)
    x
  }
  code_log <- data.frame(file = "driver", path = .p2_driver_file,
                         md5 = if (is.na(.p2_driver_file)) NA_character_ else unname(tools::md5sum(.p2_driver_file)))
  load_mod <- function(k, fn) {
    p <- normalizePath(cfg$module_paths[[k]])
    code_log <<- rbind(code_log, data.frame(file = k, path = p, md5 = unname(tools::md5sum(p))))
    e <- new.env(parent = globalenv()); sys.source(p, envir = e)
    if (!is.function(e[[fn]])) stop(fn, " not defined in ", p)
    e[[fn]]
  }
  wr(cfg, "cfg.rds", "rds"); wr(utils::capture.output(dput(cfg)), "cfg_dput.txt", "txt")

  expr_step <- function() {
    cl <- cfg$columns; idc <- cl$cell_id; keys <- c(cl$patient, cl$core, cl$lineage); genes <- cfg$fixed_genes
    fn <- load_mod("expression", "summarise_expression")
    counts <- vread(cfg$inputs$counts_rds, cfg$inputs$counts_md5, "counts")
    meta <- vread(cfg$inputs$meta_rds, cfg$inputs$meta_md5, "metadata")
    if (!inherits(counts, "dgCMatrix")) stop("counts must be a sparse dgCMatrix (genes x cells); dense input refused")
    if (any(!is.finite(counts@x) | counts@x < 0 | counts@x != round(counts@x))) stop("counts must be raw finite nonnegative integers")
    gn <- rownames(counts); cid <- colnames(counts)
    if (is.null(gn) || any(bad_ids(gn)) || anyDuplicated(gn)) stop("counts gene rownames missing, invalid or duplicated")
    if (is.null(cid) || any(bad_ids(cid)) || anyDuplicated(cid)) stop("counts cell colnames missing, invalid or duplicated")
    nm <- names(meta)
    if (!is.data.frame(meta) || is.null(nm) || anyNA(nm) || !all(nzchar(trimws(nm))) || anyDuplicated(nm))
      stop("metadata must be a data.frame with unique, non-empty column names")
    need <- c(idc, keys, if (cfg$library_size_check) cl$library_size)
    if (length(miss <- setdiff(need, nm))) stop("metadata lacks configured columns: ", paste(miss, collapse = ", "))
    for (k in c(idc, keys)) if (any(bad_ids(meta[[k]]))) stop("metadata '", k, "' has NA, empty or control-character values")
    mid <- as.character(meta[[idc]])
    if (anyDuplicated(mid)) stop("duplicate metadata cell IDs")
    if (length(mid) != length(cid) || !all(cid %in% mid)) stop("metadata and counts cell ID sets do not match one-to-one")
    meta <- meta[match(cid, mid), , drop = FALSE]
    if (cfg$library_size_check) {
      ls <- meta[[cl$library_size]]
      if (!is.numeric(ls) || any(!is.finite(ls)) || any(Matrix::colSums(counts) != ls))
        stop("library_size disagrees with exact per-cell colSums(counts), aligned by cell ID")
    }
    ngroups <- nrow(unique(meta[keys]))
    if (length(genes) * ngroups > cfg$max_gene_group_entries)
      stop(sprintf("%d genes x %d observed patient-core-lineage groups exceeds max_gene_group_entries", length(genes), ngroups))
    t <- system.time(ex <- fn(counts, meta, genes, cl$patient, cl$core, cl$lineage, idc))[["elapsed"]]
    log_meas("analysis:summarise_expression", t, ex)
    ncell <- ncol(counts); rm(counts); invisible(gc())
    if (!is.data.frame(ex) || !all(c(keys, "gene", "present", "n_cells", "n_positive", "fraction_positive", "mean_count") %in% names(ex)))
      stop("expression module output lacks required columns")
    ex$gene <- as.character(ex$gene)
    if (nrow(ex) != length(genes) * ngroups || !setequal(ex$gene, genes)) stop("expression output is not genes x observed groups")
    pr <- ex$present
    if (!is.logical(pr) || anyNA(pr) || any(tapply(pr, ex$gene, function(v) any(v) != all(v))) ||
        !setequal(unique(ex$gene[pr]), intersect(genes, gn))) stop("present flags inconsistent with counts rownames")
    P <- ex[pr, , drop = FALSE]; A <- ex[!pr, , drop = FALSE]
    bad <- with(P, !is.finite(n_cells) | !is.finite(n_positive) | n_cells < 1 | n_cells != round(n_cells) |
      n_positive < 0 | n_positive > n_cells | n_positive != round(n_positive) | !is.finite(fraction_positive) |
      abs(fraction_positive - n_positive / n_cells) > 1e-9 | !is.finite(mean_count) | mean_count < 0)
    if (any(bad) || any(tapply(P$n_cells, P$gene, sum) != ncell)) stop("present-gene aggregates fail finiteness/count/fraction/range checks")
    if (any(!is.na(A$n_positive) | !is.na(A$fraction_positive) | !is.na(A$mean_count)))
      stop("absent genes carry values; they must remain NA, not zero")
    ex$evaluation <- ifelse(pr, "MEASURED_RAW_COUNT", "GENE_ABSENT_FROM_PANEL_NOT_EVALUATED")
    pk <- c(cl$patient, cl$lineage, "gene")
    pt <- stats::aggregate(list(n_observed_cores = pr), by = ex[pk], FUN = length)
    if (nrow(P)) {
      pt <- merge(pt, stats::aggregate(list(core_mean_fraction_positive = P$fraction_positive,
                  core_mean_raw_mean_count = P$mean_count), by = P[pk], FUN = mean), by = pk, all.x = TRUE)
    } else pt$core_mean_fraction_positive <- pt$core_mean_raw_mean_count <- NA_real_
    pt$evaluation <- ifelse(pt$gene %in% gn, "MEASURED_RAW_COUNT", "GENE_ABSENT_FROM_PANEL_NOT_EVALUATED")
    pt$weighting <- "equal weight per observed core (core with >=1 cell of lineage); not cell-weighted; descriptive only"
    ex$panel <- pt$panel <- cfg$panel
    wr(ex, "expression_core_lineage.csv"); wr(pt, "expression_patient_lineage.csv")
    res$expression_core <<- ex; res$expression_patient <<- pt
    list(status = "PASS", detail = sprintf("%d genes (%d absent from panel) x %d observed groups; %d cells",
                                           length(genes), sum(!genes %in% gn), ngroups, ncell))
  }

  score_step <- function() {
    fn <- load_mod("score", "score_fixed_program")
    v <- vread(cfg$score$logcpm_rds, cfg$score$logcpm_md5, "patient_logCPM")
    kc <- c("panel", "patient", "group", "gene")
    if (!is.data.frame(v) || !all(c(kc, "logCPM") %in% names(v)) || !is.numeric(v$logCPM))
      stop("patient logCPM table needs columns panel,patient,group,gene and numeric logCPM")
    for (k in kc) if (any(bad_ids(v[[k]]))) stop("logCPM key '", k, "' has NA, empty or control characters (scorer keys are CR-joined)")
    if (!all(as.character(v$panel) == cfg$panel)) stop("logCPM table contains panels other than cfg$panel")
    t <- system.time(sc <- fn(v, cfg$score$fixed_genes, cfg$score$min_patients))[["elapsed"]]
    log_meas("analysis:score_fixed_program", t, sc)
    if (!is.list(sc) || !all(c("scores", "gene_audit", "z_values") %in% names(sc))) stop("scorer returned unexpected structure")
    for (n in c("scores", "gene_audit", "z_values")) wr(sc[[n]], paste0("score_", n, ".csv"))
    res$score <<- sc
    blocked <- is.data.frame(sc$scores) && any(vapply(sc$scores, function(z) any(as.character(z) %in% "BLOCKED_INPUT"), NA))
    if (blocked) list(status = "PARTIAL", detail = "some scores NA/BLOCKED_INPUT (fixed genes lacked finite Z); see score_gene_audit.csv")
    else list(status = "PASS", detail = "fixed-vector scores from owner-supplied patient logCPM")
  }

  canon <- NULL
  get_canon <- function() {
    if (!is.null(canon)) return(canon)
    m <- vread(cfg$canonical$meta_rds, cfg$canonical$meta_md5, "canonical_metadata")
    kc <- c("panel", "section", "patient", "core", "cell_id", "cell_type")
    if (!is.data.frame(m) || anyDuplicated(names(m)) || !all(c(kc, "x", "y") %in% names(m)))
      stop("canonical metadata must already contain panel,section,patient,core,cell_id,cell_type,x,y (nothing inferred)")
    for (k in kc) if (any(bad_ids(m[[k]]))) stop("canonical '", k, "' has NA, empty or control-character values")
    if (anyDuplicated(m[kc[1:5]])) stop("duplicate canonical panel/section/patient/core/cell_id keys")
    if (!all(as.character(m$panel) == cfg$panel)) stop("canonical metadata contains panels other than cfg$panel")
    if (!is.numeric(m$x) || !is.numeric(m$y) || any(!is.finite(m$x) | !is.finite(m$y))) stop("canonical x/y must be finite numeric")
    canon <<- m
  }

  spatial_step <- function() {
    m <- get_canon(); fn <- load_mod("spatial", "nearest_within_core"); s <- cfg$spatial
    t <- system.time(r <- fn(m, s$sender_types, s$receiver_types, s$unit, s$chunk_size))[["elapsed"]]
    log_meas("analysis:nearest_within_core", t, r)
    if (!is.list(r) || !all(c("distances", "core_audit") %in% names(r))) stop("spatial module returned unexpected structure")
    wr(r$distances, "spatial_nearest_distances.csv"); wr(r$core_audit, "spatial_core_audit.csv")
    res$spatial <<- r
    list(status = "PASS", detail = sprintf("%d directed nearest-centroid rows (um), same core only", NROW(r$distances)))
  }

  niche_step <- function() {
    m <- get_canon()
    if (!all(c("niche", "eligible_focal") %in% names(m)))
      return(list(status = "BLOCKED_INPUT", detail = "no frozen niche/eligible_focal columns supplied; clustering is never refit"))
    if (!is.logical(m$eligible_focal) || anyNA(m$eligible_focal)) stop("eligible_focal must be non-NA logical")
    fn <- load_mod("niche", "niche_composition")
    t <- system.time(r <- fn(m, cfg$niche$niche_levels))[["elapsed"]]
    log_meas("analysis:niche_composition", t, r)
    if (!is.data.frame(r)) stop("niche module returned unexpected structure")
    wr(r, "niche_composition.csv"); res$niche <<- r
    list(status = "PASS", detail = "composition of owner-frozen assignments; provenance not verified by driver")
  }

  steps <- list(expression = expr_step, score = score_step, spatial = spatial_step, niche = niche_step)
  for (i in seq_along(comps)) {
    if (st$status[i] != "PENDING") next
    st$started[i] <- p2_now()
    r <- tryCatch(steps[[comps[i]]](), error = function(e) list(status = "FAILED", detail = conditionMessage(e)))
    st$status[i] <- r$status; st$detail[i] <- r$detail; st$finished[i] <- p2_now()
  }
  run_status <- if (any(st$status == "FAILED")) "FAILED" else if (all(st$status == "PASS")) "ALL_DRIVER_COMPONENTS_PASS" else "PARTIAL"
  g <- gc(); gmax <- sum(g[, which(colnames(g) == "max used") + 1L])
  finished <- p2_now(); elapsed <- proc.time()[["elapsed"]] - t_run
  wr(st, "component_status.csv"); wr(inputs_log, "input_checksums.csv"); wr(code_log, "code_checksums.csv")
  wr(meas_log, "measured_resources.csv")
  wr(c(paste("panel:", cfg$panel), paste("run_status:", run_status), paste("started:", started), paste("finished:", finished),
       sprintf("measured: total elapsed_s=%.1f; R gc max used Mb=%.0f", elapsed, gmax),
       sprintf("configured estimate (not measured): memory_gb=%s walltime_h=%s",
               cfg$resource_estimate$memory_gb, cfg$resource_estimate$walltime_h),
       "scope: driver components only; the P2 scientific project is NOT complete (see README_P2.md matrix)."),
     "run_summary.txt", "txt")
  wr(utils::capture.output(utils::sessionInfo()), "sessionInfo.txt", "txt")
  message("P2 run_status: ", run_status, " -> ", out)
  list(run_status = run_status, status = st, inputs = inputs_log, code = code_log, measured = meas_log,
       tables = res, output_dir = out, started = started, finished = finished)
}
