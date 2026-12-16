# p2_fixed_score.R -- base R only (R 4.4.3)
score_fixed_program <- function(values, fixed_genes, min_patients) {
  req <- c("panel", "patient", "group", "gene", "logCPM")
  if (!is.data.frame(values)) stop("values must be a data.frame")
  miss <- setdiff(req, names(values))
  if (length(miss)) stop("missing required columns: ", paste(miss, collapse = ", "))
  if (!is.character(fixed_genes) || length(fixed_genes) == 0L ||
      anyNA(fixed_genes) || any(!nzchar(trimws(fixed_genes))))
    stop("fixed_genes must be a non-empty character vector without NA/empty")
  if (anyDuplicated(fixed_genes)) stop("fixed_genes contains duplicates")
  if (length(min_patients) != 1L || !is.numeric(min_patients) || !is.finite(min_patients) ||
      min_patients != round(min_patients) || min_patients < 2)
    stop("min_patients must be a single integer >= 2")
  for (col in c("panel", "patient", "group", "gene")) {
    x <- values[[col]]
    if (is.factor(x)) x <- as.character(x)
    if (!is.character(x)) stop("column '", col, "' must be character/factor")
    if (anyNA(x) || any(!nzchar(trimws(x)))) stop("column '", col, "' has NA/empty values")
    values[[col]] <- x
  }
  y <- values$logCPM
  if (!is.numeric(y)) stop("logCPM must be numeric")
  if (any(is.nan(y))) stop("logCPM contains NaN")
  if (any(is.infinite(y))) stop("logCPM contains Inf/-Inf")
  if (anyDuplicated(values[c("panel", "patient", "gene")]))
    stop("duplicate panel x patient x gene keys")
  pp <- unique(values[c("panel", "patient", "group")])
  if (anyDuplicated(pp[c("panel", "patient")]))
    stop("conflicting group assignments within panel x patient")
  pp <- pp[order(pp$panel, pp$patient), , drop = FALSE]
  rownames(pp) <- NULL

  key <- function(...) paste(..., sep = "\r")
  v <- values[values$gene %in% fixed_genes, req, drop = FALSE]

  # gene audit: observed panels x fixed genes, no pooling across panels
  panels <- unique(pp$panel)
  aud <- data.frame(panel = rep(panels, each = length(fixed_genes)),
                    gene = rep(fixed_genes, times = length(panels)),
                    stringsAsFactors = FALSE)
  aud$present <- FALSE; aud$n_finite <- 0L
  aud$mean <- NA_real_; aud$sd <- NA_real_; aud$reason <- NA_character_
  for (i in seq_len(nrow(aud))) {
    yi <- v$logCPM[v$panel == aud$panel[i] & v$gene == aud$gene[i]]
    fi <- yi[is.finite(yi)]
    aud$present[i] <- length(yi) > 0L
    aud$n_finite[i] <- length(fi)
    if (length(fi) >= 1L) aud$mean[i] <- mean(fi)
    if (length(fi) >= 2L) aud$sd[i] <- sd(fi)
    aud$reason[i] <- if (!aud$present[i]) "gene_not_in_panel"
      else if (length(fi) < min_patients) "too_few_finite_patients"
      else if (!is.finite(aud$sd[i])) "nonfinite_sd"
      else if (aud$sd[i] == 0) "zero_variance"
      else "OK"
  }

  # z values: every observed panel x patient crossed with fixed genes
  zt <- data.frame(panel = rep(pp$panel, each = length(fixed_genes)),
                   patient = rep(pp$patient, each = length(fixed_genes)),
                   group = rep(pp$group, each = length(fixed_genes)),
                   gene = rep(fixed_genes, times = nrow(pp)),
                   stringsAsFactors = FALSE)
  m <- match(key(zt$panel, zt$patient, zt$gene), key(v$panel, v$patient, v$gene))
  zt$logCPM <- v$logCPM[m]
  a <- match(key(zt$panel, zt$gene), key(aud$panel, aud$gene))
  cell_reason <- ifelse(aud$reason[a] == "gene_not_in_panel", "gene_not_in_panel",
                 ifelse(is.na(m), "missing_gene_row",
                 ifelse(is.na(zt$logCPM), "NA_logCPM", aud$reason[a])))
  ok <- cell_reason == "OK"
  zt$z <- NA_real_
  zt$z[ok] <- (zt$logCPM[ok] - aud$mean[a][ok]) / aud$sd[a][ok]
  bad_z <- ok & !is.finite(zt$z)
  zt$z[bad_z] <- NA_real_; cell_reason[bad_z] <- "nonfinite_z"

  # patient scores: equal-weight mean of z over ALL fixed genes, else NA with reason
  idx <- split(seq_len(nrow(zt)), factor(key(zt$panel, zt$patient),
                                         levels = key(pp$panel, pp$patient)))
  n <- nrow(pp)
  sc <- data.frame(pp, score = rep(NA_real_, n), n_genes_scored = rep(0L, n),
                   status = rep("BLOCKED_INPUT", n), reason = rep(NA_character_, n),
                   stringsAsFactors = FALSE)
  for (i in seq_len(n)) {
    j <- idx[[i]]
    zf <- is.finite(zt$z[j])
    sc$n_genes_scored[i] <- sum(zf)
    if (length(j) == length(fixed_genes) && all(zf)) {
      sc$score[i] <- mean(zt$z[j])
      sc$status[i] <- "COMPLETE"
      sc$reason[i] <- "all_fixed_genes_finite_z"
    } else {
      sc$reason[i] <- paste0(cell_reason[j][!zf], ":", zt$gene[j][!zf], collapse = ";")
    }
  }
  rownames(zt) <- NULL
  list(scores = sc, gene_audit = aud, z_values = zt)
}
