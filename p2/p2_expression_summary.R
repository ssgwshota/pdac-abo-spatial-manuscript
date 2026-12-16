# p2_expression_summary.R
# Descriptive summary of observed expression per patient x core x lineage group.
# Requires base R + Matrix only. Defines functions only; performs no I/O or analysis.

library(Matrix)

.p2_fail <- function(...) stop(paste0(...), call. = FALSE)
.p2_show <- function(x, k = 5L) paste(utils::head(x, k), collapse = ", ")

summarise_expression <- function(counts, meta, genes, patient_col, core_col,
                                 lineage_col, cell_id_col) {
  # ---- argument validation ----
  if (!inherits(counts, "sparseMatrix")) .p2_fail("`counts` must be a Matrix sparse matrix")
  if (!is.data.frame(meta)) .p2_fail("`meta` must be a data.frame")
  cols <- list(patient_col, core_col, lineage_col, cell_id_col)
  ok <- vapply(cols, function(z) is.character(z) && length(z) == 1L && !is.na(z) && nzchar(z),
               logical(1))
  if (!all(ok)) .p2_fail("column arguments must each be a single non-empty string")
  cols <- unlist(cols)
  if (anyDuplicated(cols)) .p2_fail("patient/core/lineage/cell_id columns must be distinct")
  miss <- setdiff(cols, names(meta))
  if (length(miss)) .p2_fail("`meta` lacks required column(s): ", .p2_show(miss))
  key_cols <- c(patient_col, core_col, lineage_col)
  out_cols <- c("gene", "present", "n_cells", "n_positive", "fraction_positive", "mean_count")
  if (any(key_cols %in% out_cols)) .p2_fail("group column names clash with output columns")
  if (!is.character(genes) || length(genes) == 0L || anyNA(genes) || any(!nzchar(genes)))
    .p2_fail("`genes` must be a non-empty character vector without NA/empty values")
  if (anyDuplicated(genes)) .p2_fail("duplicated gene(s) requested: ", .p2_show(genes[duplicated(genes)]))

  # ---- counts validation (sparse; no densification) ----
  counts <- methods::as(methods::as(methods::as(counts, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  if (nrow(counts) < 1L || ncol(counts) < 1L) .p2_fail("`counts` must have at least one row and column")
  rn <- rownames(counts); cn <- colnames(counts)
  if (is.null(rn) || anyNA(rn) || any(!nzchar(rn))) .p2_fail("`counts` needs complete gene rownames")
  if (is.null(cn) || anyNA(cn) || any(!nzchar(cn))) .p2_fail("`counts` needs complete cell ID colnames")
  if (anyDuplicated(rn)) .p2_fail("duplicated gene rownames: ", .p2_show(rn[duplicated(rn)]))
  if (anyDuplicated(cn)) .p2_fail("duplicated cell IDs in counts: ", .p2_show(cn[duplicated(cn)]))
  x <- counts@x
  if (any(!is.finite(x))) .p2_fail("`counts` contains NA/NaN/Inf values")
  if (any(x < 0)) .p2_fail("`counts` contains negative values")

  # ---- meta validation and strict one-to-one alignment ----
  if (nrow(meta) < 1L) .p2_fail("`meta` has no rows")
  for (k in cols) {
    v <- meta[[k]]
    if (!is.atomic(v) || anyNA(v)) .p2_fail("`meta$", k, "` must be an atomic vector without NA")
  }
  ids <- as.character(meta[[cell_id_col]])
  if (any(!nzchar(ids))) .p2_fail("empty cell ID(s) in meta")
  if (anyDuplicated(ids)) .p2_fail("duplicated cell IDs in meta: ", .p2_show(ids[duplicated(ids)]))
  only_counts <- setdiff(cn, ids); only_meta <- setdiff(ids, cn)
  if (length(only_counts)) .p2_fail(length(only_counts), " cell(s) in counts missing from meta: ", .p2_show(only_counts))
  if (length(only_meta)) .p2_fail(length(only_meta), " cell(s) in meta missing from counts: ", .p2_show(only_meta))
  meta <- meta[match(cn, ids), , drop = FALSE]

  # ---- observed groups only (collision-free integer keys) ----
  codes <- lapply(key_cols, function(k) { v <- meta[[k]]; match(v, sort(unique(v))) })
  gkey <- do.call(paste, c(codes, sep = "_"))
  first <- match(unique(gkey), gkey)
  first <- first[do.call(order, lapply(codes, `[`, first))]
  gid <- match(gkey, gkey[first])
  ng <- length(first)
  n_cells <- tabulate(gid, ng)
  G <- Matrix::sparseMatrix(i = seq_along(gid), j = gid, x = 1, dims = c(length(gid), ng))

  # ---- sparse aggregation of requested, present genes only ----
  present <- genes %in% rn
  sums <- npos <- matrix(NA_real_, length(genes), ng)
  if (any(present)) {
    sub <- counts[genes[present], , drop = FALSE]
    pos <- sub
    pos@x <- as.numeric(pos@x > 0)
    sums[present, ] <- as.matrix(sub %*% G)
    npos[present, ] <- as.matrix(pos %*% G)
  }

  # ---- long output: groups x requested genes ----
  gi <- rep(seq_len(ng), each = length(genes))
  ji <- rep(seq_along(genes), times = ng)
  ix <- cbind(ji, gi)
  out <- meta[first[gi], key_cols, drop = FALSE]
  rownames(out) <- NULL
  out$gene <- genes[ji]
  out$present <- present[ji]
  out$n_cells <- n_cells[gi]
  out$n_positive <- as.integer(round(npos[ix]))
  out$fraction_positive <- out$n_positive / out$n_cells
  out$mean_count <- sums[ix] / out$n_cells
  out
}
