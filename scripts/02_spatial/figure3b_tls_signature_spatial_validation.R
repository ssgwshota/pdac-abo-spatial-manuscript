
# ============================================================
# v13 Track A
# TLS signature biological spatial validation
#
# Patient is the inferential unit.
# Main contrast:
# source-selected TLS inside vs non-TLS cells from the SAME TLS-associated core.
# No "distal" label is used here.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})


PROJECT_ROOT <- "/path/to/project/runs/test/20260821_xenium_testrun"

COORD_DIR <- file.path(
  PROJECT_ROOT,
  "add_tls_abo_nat_upgrade_001_v11",
  "00I_raw_coordinate_mapping_v1"
)

INPUTS <- c(
  `5K` = file.path(
    COORD_DIR,
    "step02e_final_annotation_5K_patient_mapped_coordinate_enriched.rds"
  ),
  `2K` = file.path(
    COORD_DIR,
    "step02e_final_annotation_2K_patient_mapped_coordinate_enriched.rds"
  )
)

for (p in INPUTS) {
  if (!file.exists(p)) stop("Required coordinate-enriched RDS not found: ", p, call. = FALSE)
}

safe_new_output <- function(path) {
  if (dir.exists(path) && length(list.files(path, all.files=TRUE, no..=TRUE)) > 0L) {
    stop("Refusing to overwrite non-empty output directory:\n", path, call. = FALSE)
  }
  dir.create(path, recursive=TRUE, showWarnings=FALSE)
  path
}

exact_did_test <- function(dt, value_col) {
  stopifnot(all(c("patient_id_project","ABO_project","treatment_project", value_col) %in% colnames(dt)))
  d <- as.data.table(dt)
  d <- d[is.finite(get(value_col))]
  if (nrow(d) != 16L || uniqueN(d$patient_id_project) != 16L) {
    return(data.table(
      metric=value_col, n_patients=nrow(d),
      observed_DID=NA_real_, exact_p=NA_real_,
      O_SFT=NA_real_, O_NAT=NA_real_,
      NonO_SFT=NA_real_, NonO_NAT=NA_real_
    ))
  }

  gtab <- table(d$ABO_project, d$treatment_project)
  if (!all(c("O","Non-O") %in% rownames(gtab)) ||
      !all(c("NAT","SFT") %in% colnames(gtab)) ||
      !all(gtab[c("O","Non-O"), c("NAT","SFT")] == 4L)) {
    return(data.table(
      metric=value_col, n_patients=nrow(d),
      observed_DID=NA_real_, exact_p=NA_real_,
      O_SFT=NA_real_, O_NAT=NA_real_,
      NonO_SFT=NA_real_, NonO_NAT=NA_real_
    ))
  }

  vals <- d[[value_col]]
  trt <- as.character(d$treatment_project)
  abo <- as.character(d$ABO_project)

  group_mean <- function(a, t, aa, tt) mean(vals[a == aa & t == tt])
  o_sft <- group_mean(abo, trt, "O", "SFT")
  o_nat <- group_mean(abo, trt, "O", "NAT")
  no_sft <- group_mean(abo, trt, "Non-O", "SFT")
  no_nat <- group_mean(abo, trt, "Non-O", "NAT")
  obs <- (no_nat - no_sft) - (o_nat - o_sft)

  nat_idx <- which(trt == "NAT")
  sft_idx <- which(trt == "SFT")
  if (length(nat_idx) != 8L || length(sft_idx) != 8L) {
    stop("Expected 8 NAT and 8 SFT patients.", call. = FALSE)
  }

  nat_o_combs <- combn(nat_idx, 4L, simplify=FALSE)
  sft_o_combs <- combn(sft_idx, 4L, simplify=FALSE)

  perm <- numeric(length(nat_o_combs) * length(sft_o_combs))
  k <- 1L

  for (cn in nat_o_combs) {
    for (cs in sft_o_combs) {
      pa <- rep("Non-O", 16L)
      pa[c(cn, cs)] <- "O"

      p_o_sft <- mean(vals[pa == "O" & trt == "SFT"])
      p_o_nat <- mean(vals[pa == "O" & trt == "NAT"])
      p_no_sft <- mean(vals[pa == "Non-O" & trt == "SFT"])
      p_no_nat <- mean(vals[pa == "Non-O" & trt == "NAT"])

      perm[[k]] <- (p_no_nat - p_no_sft) - (p_o_nat - p_o_sft)
      k <- k + 1L
    }
  }

  p_exact <- mean(abs(perm) >= abs(obs) - .Machine$double.eps^0.5)

  data.table(
    metric=value_col,
    n_patients=16L,
    observed_DID=obs,
    exact_p=p_exact,
    O_SFT=o_sft,
    O_NAT=o_nat,
    NonO_SFT=no_sft,
    NonO_NAT=no_nat
  )
}


COVERAGE_FILE <- file.path(
  PROJECT_ROOT,
  "add_tls_abo_nat_upgrade_001_v12",
  "01_tls_signature_coverage_v1",
  "FINAL_tls_signature_coverage.tsv"
)
SIGNATURE_FILE <- file.path(PROJECT_ROOT, "PRJ02_ADD_TLS_ABONAT_UPGRADE_001_v13_parallel_patch2", "config", "tls_signatures.tsv")

if (!file.exists(COVERAGE_FILE)) stop("Coverage file missing: ", COVERAGE_FILE, call. = FALSE)
if (!file.exists(SIGNATURE_FILE)) stop("Signature file missing: ", SIGNATURE_FILE, call. = FALSE)

OUT <- safe_new_output("/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0/Figure3B_signature_corrected_v1_1")

cov <- fread(COVERAGE_FILE)
sig <- fread(SIGNATURE_FILE)

usable_ids <- cov[
  , .(usable_both = all(technical_gate_usable), n_panels=uniqueN(panel)),
  by=signature_id
][usable_both == TRUE & n_panels == 2L, signature_id]

sig <- sig[signature_id %in% usable_ids]
sig[, gene_list := strsplit(genes, ";", fixed=TRUE)]

get_expression_subset <- function(obj, features) {
  assay_name <- DefaultAssay(obj)
  layers <- tryCatch(SeuratObject::Layers(obj[[assay_name]]), error=function(e) character(0))

  if ("data" %in% layers) {
    mat <- SeuratObject::LayerData(
      object=obj, assay=assay_name, layer="data", features=features
    )
    return(list(mat=mat, source="data"))
  }

  if (!"counts" %in% layers) {
    stop("Neither data nor counts layer available in assay ", assay_name, call. = FALSE)
  }

  mat <- SeuratObject::LayerData(
    object=obj, assay=assay_name, layer="counts", features=features
  )
  mat <- as(mat, "dgCMatrix")
  mat@x <- log1p(mat@x)
  list(mat=mat, source="log1p_counts")
}

all_patient_scores <- list()
all_tests <- list()
all_stage <- list()
input_audit <- list()

for (panel in names(INPUTS)) {
  message("Track A reading ", panel)
  obj <- readRDS(INPUTS[[panel]])
  md <- obj[[]]

  required <- c(
    "patient_id_project","ABO_project","treatment_project",
    "core_id","core_region","actual_tls_project","tls_id","tls_stage"
  )
  miss <- setdiff(required, colnames(md))
  if (length(miss)) stop(panel, ": missing metadata ", paste(miss, collapse=", "), call. = FALSE)

  feature_upper <- toupper(rownames(obj))
  if (anyDuplicated(feature_upper)) stop(panel, ": case-insensitive duplicate feature names.", call. = FALSE)

  gene_map <- list()

  for (sid in usable_ids) {
    genes_req <- strsplit(sig[signature_id == sid, genes][[1]], ";", fixed=TRUE)[[1]]
    idx <- match(toupper(genes_req), feature_upper)
    gene_map[[sid]] <- rownames(obj)[idx[!is.na(idx)]]
  }

  union_genes <- unique(unlist(gene_map))
  ex <- get_expression_subset(obj, union_genes)
  mat <- ex$mat

  if (!identical(colnames(mat), colnames(obj))) {
    mcell <- match(colnames(obj), colnames(mat))
    if (anyNA(mcell)) stop(panel, ": expression matrix cell order could not be aligned.", call. = FALSE)
    mat <- mat[, mcell, drop=FALSE]
  }

  input_audit[[panel]] <- data.table(
    panel=panel,
    n_cells=ncol(obj),
    n_features=nrow(obj),
    expression_source=ex$source,
    n_union_signature_genes=length(union_genes)
  )

  # Source-selected ROI membership, independently joined to the SAME legacy expression object.
  ledger <- fread("/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0/00_inputs/CORRECTED_SELECTED_CELLS.tsv.gz")
  current_panel_for_ledger <- panel
  ledger <- ledger[source_panel == current_panel_for_ledger]
  cell_key <- paste(as.character(md$patient_id_project), sub("^.*_", "", rownames(md)), sep="::")
  ledger[, key := paste(source_patient, raw_cell_id, sep="::")]
  stopifnot(!anyDuplicated(cell_key), !anyDuplicated(ledger$key))
  matched <- match(cell_key, ledger$key)
  role <- ledger$source_role[matched]
  old_inside <- as.logical(md$actual_tls_project); old_inside[is.na(old_inside)] <- FALSE
  inside <- !is.na(role) & role == "TLS"
  reference_cell <- !is.na(role) & role != "TLS"
  core_id_vec <- trimws(as.character(md$core_id))
  expected_core <- ledger$source_core_id[matched]
  mismatch <- inside & (is.na(core_id_vec) | core_id_vec != expected_core)
  fwrite(data.table(cell_id=rownames(md)[mismatch], core_id=core_id_vec[mismatch], expected_core=expected_core[mismatch]),
    file.path(OUT,paste0(panel,"_core_mismatch.tsv")),sep="\t")
  stopifnot(!any(mismatch))
  mapped_ledger <- ledger[key %in% cell_key]
  fwrite(mapped_ledger[,.(n_matched=.N),by=.(source_role,pathology_roi_id)],
    file.path(OUT,paste0(panel,"_matched_source_ROIs.tsv")),sep="\t")
  fwrite(ledger[!key %in% cell_key],file.path(OUT,paste0(panel,"_source_cells_unmatched_in_expression.tsv")),sep="\t")
  stopifnot(uniqueN(mapped_ledger[source_role=="TLS",pathology_roi_id]) == if(panel=="2K") 26L else 23L)
  # No new annotation/lineage filters: preserve the original program-score estimand.
  valid_core <- !is.na(core_id_vec) & nzchar(core_id_vec) & !reference_cell
  core_context <- rep(NA_character_, nrow(md))
  core_context[inside & valid_core] <- "inside"
  core_context[!inside & valid_core] <- "same_core_nonTLS"
  md$tls_id <- ledger$pathology_roi_id[matched]
  md$tls_stage <- tolower(ledger$source_stage[matched])
  fwrite(data.table(panel=panel,n_expression_cells=nrow(md),n_old_inside=sum(old_inside),
    n_corrected_inside=sum(inside),n_reference_excluded=sum(reference_cell),
    old_inside_removed=sum(old_inside & !inside),inside_added=sum(!old_inside & inside)),
    file.path(OUT,paste0(panel,"_ROI_context_audit.tsv")),sep="\t")

  for (sid in usable_ids) {
    genes_panel <- gene_map[[sid]]
    row_idx <- match(genes_panel, rownames(mat))
    row_idx <- row_idx[!is.na(row_idx)]

    if (length(row_idx) < 3L) next

    score <- Matrix::colMeans(mat[row_idx, , drop=FALSE])

    dt <- data.table(
      panel=panel,
      patient_id_project=as.character(md$patient_id_project),
      ABO_project=as.character(md$ABO_project),
      treatment_project=as.character(md$treatment_project),
      core_id=core_id_vec,
      context=core_context,
      tls_id=as.character(md$tls_id),
      tls_stage=tolower(trimws(as.character(md$tls_stage))),
      actual_tls=inside,
      score=as.numeric(score)
    )

    # First aggregate within each physical core. Only cores containing source-selected TLS
    # contribute to the paired inside-vs-same-core comparison. This avoids mixing
    # Tumor-core TLS with non-TLS cells from a different TLS-associated core.
    core_score <- dt[context %in% c("inside","same_core_nonTLS") & !is.na(core_id) & nzchar(core_id),
      .(mean_score=mean(score), n_cells=.N),
      by=.(panel, patient_id_project, ABO_project, treatment_project, core_id, context)
    ]

    core_wide <- dcast(
      core_score,
      panel + patient_id_project + ABO_project + treatment_project + core_id ~ context,
      value.var="mean_score"
    )

    if (all(c("inside","same_core_nonTLS") %in% colnames(core_wide))) {
      core_wide <- core_wide[is.finite(inside) & is.finite(same_core_nonTLS)]
      if (nrow(core_wide)) {
        core_wide[, paired_difference := inside - same_core_nonTLS]
        pat <- core_wide[, .(
          n_eligible_cores=.N,
          mean_inside=mean(inside),
          mean_same_core_nonTLS=mean(same_core_nonTLS),
          paired_difference=mean(paired_difference)
        ), by=.(panel, patient_id_project, ABO_project, treatment_project)]
        pat[, signature_id := sid]
        all_patient_scores[[paste(panel,sid,sep="__")]] <- pat

        if (nrow(pat) >= 5L) {
          wt <- suppressWarnings(wilcox.test(
            pat$paired_difference, mu=0, exact=FALSE
          ))
          all_tests[[paste(panel,sid,sep="__")]] <- data.table(
            panel=panel,
            signature_id=sid,
            n_patients=nrow(pat),
            n_eligible_cores=sum(pat$n_eligible_cores),
            mean_inside=mean(pat$mean_inside),
            mean_same_core_nonTLS=mean(pat$mean_same_core_nonTLS),
            mean_paired_difference=mean(pat$paired_difference),
            median_paired_difference=median(pat$paired_difference),
            wilcoxon_p=wt$p.value
          )
        }
      }
    }

    # Descriptive stage summary only. Mature is never inferential.
    st <- dt[
      actual_tls & tls_stage %in% c("early","immature","mature") &
      !is.na(tls_id) & nzchar(tls_id),
      .(mean_score=mean(score), n_cells=.N),
      by=.(panel, patient_id_project, ABO_project, treatment_project, tls_id, tls_stage)
    ]
    if (nrow(st)) {
      st[, signature_id := sid]
      all_stage[[paste(panel,sid,sep="__")]] <- st
    }
  }

  rm(obj, md, mat)
  gc()
}

patient_scores <- rbindlist(all_patient_scores, fill=TRUE)
tests <- rbindlist(all_tests, fill=TRUE)
stage_scores <- rbindlist(all_stage, fill=TRUE)
audit <- rbindlist(input_audit, fill=TRUE)

if (nrow(tests)) {
  tests[, BH_FDR := p.adjust(wilcoxon_p, method="BH"), by=panel]
}

fwrite(patient_scores, file.path(OUT, "patient_context_signature_scores.tsv"), sep="\t")
fwrite(tests, file.path(OUT, "FINAL_pathology_TLS_signature_validation.tsv"), sep="\t")
fwrite(stage_scores, file.path(OUT, "tls_structure_stage_signature_scores_descriptive.tsv"), sep="\t")
fwrite(audit, file.path(OUT, "input_audit.tsv"), sep="\t")

if (nrow(tests)) {
  p <- ggplot(tests, aes(x=reorder(signature_id, mean_paired_difference), y=mean_paired_difference, shape=panel)) +
    geom_hline(yintercept=0, linewidth=0.4) +
    geom_point(size=2.5, position=position_dodge(width=0.3)) +
    coord_flip() +
    labs(
      x=NULL, y="Mean patient-level score difference",
      title="Source-selected TLS enrichment of technically usable signatures",
      subtitle="Inside source-selected TLS minus non-TLS cells in the same TLS-associated core"
    ) +
    theme_bw(base_size=10)
  ggsave(file.path(OUT,"pathology_TLS_signature_validation.pdf"), p, width=8, height=5.5)
  ggsave(file.path(OUT,"pathology_TLS_signature_validation.png"), p, width=8, height=5.5, dpi=300)
}

capture.output(sessionInfo(), file=file.path(OUT,"sessionInfo.txt"))

cat("\n=== FINAL PATHOLOGY TLS SIGNATURE VALIDATION ===\n")
print(tests[order(panel, BH_FDR, -mean_paired_difference)])
cat("\nPASS: Track A completed.\n")
cat("Output: ", OUT, "\n", sep="")
