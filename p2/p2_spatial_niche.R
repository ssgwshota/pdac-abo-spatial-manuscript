# p2_spatial_niche.R -- R 4.4.3, base R + RANN 2.6.2 only.
# Region = panel x section x patient x core; cells are never pooled across regions.
# distance_um is a directed centroid-to-centroid Euclidean distance (sender -> nearest
# receiver). It does not represent contact, vessel contours, pathological boundaries,
# infiltration, or an established mechanism. With tied distances the distance is
# correct, but which tied receiver_id is returned is not guaranteed.
# niche_composition only describes frozen, pre-existing annotations as observations.

.KEY_COLS <- c("panel", "section", "patient", "core")
.UNASSIGNED <- "<UNASSIGNED>"
.SEP <- "\x1f"  # control chars are rejected in keys, so this separator cannot collide

.bad_string <- function(v) {
  is.na(v) | trimws(v) == "" | grepl("[[:cntrl:]]", v, perl = TRUE)
}

.check_labels <- function(v, what) {
  if (!is.character(v) || length(v) == 0L) stop(what, " must be a non-empty character vector")
  if (any(.bad_string(v))) stop(what, " contains NA/empty/control-character values")
  if (anyDuplicated(v)) stop(what, " contains duplicated values")
  invisible(v)
}

# unit = NULL means coordinates are not used (only key/ID validation is applied).
.validate_meta <- function(meta, unit, extra = character()) {
  if (!is.data.frame(meta)) stop("meta must be a data.frame")
  if (nrow(meta) == 0L) stop("meta has no rows")
  nm <- names(meta)
  if (is.null(nm) || anyNA(nm) || anyDuplicated(nm)) stop("meta has missing or duplicated column names")
  use_xy <- !is.null(unit)
  if (use_xy && !identical(unit, "um")) stop("unit must be \"um\"; other units are not supported")
  req <- c(.KEY_COLS, "cell_id", "cell_type", if (use_xy) c("x", "y"), extra)
  miss <- setdiff(req, nm)
  if (length(miss)) stop("missing required columns: ", paste(miss, collapse = ", "))
  for (cl in c(.KEY_COLS, "cell_id", "cell_type")) {
    v <- meta[[cl]]
    if (!(is.character(v) || is.factor(v) || is.numeric(v))) stop("column ", cl, " has unsupported type")
    v <- as.character(v)
    if (any(.bad_string(v))) stop("column ", cl, " has NA/empty/control-character values")
    meta[[cl]] <- v
  }
  if (anyDuplicated(meta[, c("panel", "cell_id")])) stop("duplicated panel x cell_id")
  if (use_xy) for (cl in c("x", "y")) {
    if (!is.numeric(meta[[cl]]) || any(!is.finite(meta[[cl]]))) stop("column ", cl, " must be finite numeric")
  }
  region <- do.call(paste, c(unname(as.list(meta[.KEY_COLS])), sep = .SEP))
  regs <- unique(region)
  list(meta = meta, regs = regs,
       idx_by = split(seq_len(nrow(meta)), factor(region, levels = regs)))
}

nearest_within_core <- function(meta, sender_types, receiver_types, unit, chunk_size) {
  v <- .validate_meta(meta, unit)
  meta <- v$meta
  .check_labels(sender_types, "sender_types")
  .check_labels(receiver_types, "receiver_types")
  ov <- intersect(sender_types, receiver_types)
  if (length(ov)) stop("ambiguous types in both sender and receiver: ", paste(ov, collapse = ", "))
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L || !is.finite(chunk_size) ||
      chunk_size < 1 || chunk_size != round(chunk_size) || chunk_size > .Machine$integer.max)
    stop("chunk_size must be a single positive integer")
  is_s <- meta$cell_type %in% sender_types
  is_r <- meta$cell_type %in% receiver_types
  audit <- vector("list", length(v$regs))
  out <- vector("list", length(v$regs))
  for (i in seq_along(v$regs)) {
    ii <- v$idx_by[[i]]
    s <- ii[is_s[ii]]
    r <- ii[is_r[ii]]
    ns <- length(s)
    nr <- length(r)
    status <- if (ns == 0L) "NO_SENDER" else if (nr == 0L) "NO_RECEIVER" else "OK"
    audit[[i]] <- data.frame(meta[ii[1L], .KEY_COLS, drop = FALSE], n_sender = ns,
                             n_receiver = nr, status = status, row.names = NULL)
    if (ns == 0L) next  # no fabricated distance rows; region is kept in core_audit
    d <- rep(NA_real_, ns)
    rid <- rep(NA_character_, ns)
    if (nr > 0L) {
      rxy <- as.matrix(meta[r, c("x", "y")])
      for (st in seq(1, ns, by = chunk_size)) {
        q <- st:min(ns, st + chunk_size - 1)
        nn <- RANN::nn2(rxy, as.matrix(meta[s[q], c("x", "y")]), k = 1L, eps = 0,
                        searchtype = "standard")
        d[q] <- nn$nn.dists[, 1L]
        rid[q] <- meta$cell_id[r[nn$nn.idx[, 1L]]]
      }
    }
    out[[i]] <- data.frame(
      meta[s, .KEY_COLS, drop = FALSE],
      sender_id = meta$cell_id[s], sender_type = meta$cell_type[s],
      distance_um = d, receiver_id = rid,
      status = if (nr > 0L) "OK" else "NO_RECEIVER",
      reason = if (nr > 0L) "directed centroid distance to nearest receiver in same region; tied receiver_id not guaranteed"
               else "no receiver-type cell in same panel/section/patient/core",
      row.names = NULL)
  }
  dist <- do.call(rbind, out)
  if (is.null(dist)) {
    dist <- data.frame(panel = character(), section = character(), patient = character(),
                       core = character(), sender_id = character(), sender_type = character(),
                       distance_um = numeric(), receiver_id = character(),
                       status = character(), reason = character())
  }
  rownames(dist) <- NULL
  core_audit <- do.call(rbind, audit)
  rownames(core_audit) <- NULL
  list(distances = dist, core_audit = core_audit)
}

niche_composition <- function(meta, niche_levels) {
  v <- .validate_meta(meta, NULL, c("niche", "eligible_focal"))
  meta <- v$meta
  .check_labels(niche_levels, "niche_levels")
  if (.UNASSIGNED %in% niche_levels) stop("\"", .UNASSIGNED, "\" is reserved")
  el <- meta$eligible_focal
  if (!is.logical(el) || anyNA(el)) stop("eligible_focal must be logical without NA")
  ni <- meta$niche
  if (!(is.character(ni) || is.factor(ni) || all(is.na(ni)))) stop("niche must be character or factor")
  ni <- as.character(ni)
  unassigned <- is.na(ni) | trimws(ni) == ""
  # Any non-empty label outside the frozen levels (incl. literal "<UNASSIGNED>") is an error.
  unknown <- !unassigned & !(ni %in% niche_levels)
  if (any(unknown))
    stop("unknown non-empty niche labels: ", paste(head(unique(ni[unknown]), 5L), collapse = ", "))
  ni[unassigned] <- .UNASSIGNED
  levs <- c(niche_levels, .UNASSIGNED)
  res <- lapply(seq_along(v$regs), function(i) {
    ii <- v$idx_by[[i]]
    e <- ii[el[ii]]
    ne <- length(e)
    cnt <- as.vector(table(factor(ni[e], levels = levs)))
    data.frame(meta[rep(ii[1L], length(levs)), .KEY_COLS, drop = FALSE],
               niche = levs, n_total_observed = length(ii), n_eligible = ne,
               n_niche = cnt, fraction = if (ne > 0L) cnt / ne else NA_real_,
               status = if (ne > 0L) "OK" else "NO_ELIGIBLE", row.names = NULL)
  })
  out <- do.call(rbind, res)
  rownames(out) <- NULL
  out
}
