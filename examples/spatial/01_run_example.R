# From the extracted directory run Rscript --vanilla 01_run_example.R
# An optional argument supplies a new output directory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L, file.exists("02_config_example.R"))
out_dir <- if (length(args)) args[[1L]] else "demo_output"
source("02_config_example.R")
stopifnot(file.exists(cells_file), file.exists(values_file), file.exists(driver_file),
          all(file.exists(unlist(cfg$module_paths))), nzchar(out_dir),
          dir.exists(dirname(out_dir)))
if (file.exists(out_dir)) stop("Choose a new output directory. Existing files will be preserved.")
for (pkg in c("Matrix", "RANN")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install package ", pkg, " first.")
}

# 1. Validate and split the two independent synthetic inputs.
cells <- read.csv(cells_file, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
values <- read.csv(values_file, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(identical(names(cells), c(cell_columns, count_columns)),
          identical(names(values), score_columns), nrow(cells) == 9L, nrow(values) == 12L,
          !anyDuplicated(cells$cell_id), is.logical(cells$eligible_focal),
          all(cells$panel == cfg$panel), all(values$panel == cfg$panel),
          is.numeric(cells$x), is.numeric(cells$y), is.numeric(values$logCPM),
          all(vapply(cells[count_columns], is.numeric, logical(1))))
x <- t(as.matrix(cells[count_columns]))
stopifnot(all(is.finite(x)), all(x >= 0), all(x == round(x)))
storage.mode(x) <- "double"
colnames(x) <- cells$cell_id
counts <- Matrix::Matrix(x, sparse = TRUE)
meta <- cells[cell_columns]
meta$total_count <- as.numeric(Matrix::colSums(counts))
stopifnot(inherits(counts, "dgCMatrix"), !anyDuplicated(meta$cell_id))

# 2. Prepare local inputs and record checksums expected by the driver.
if (!dir.create(out_dir, showWarnings = FALSE)) stop("Cannot create output directory.")
paths <- file.path(out_dir, c("counts.rds", "metadata.rds", "values.rds"))
saveRDS(counts, paths[1])
saveRDS(meta[nrow(meta):1L, ], paths[2])  # test alignment by cell ID
saveRDS(values, paths[3])
hashes <- unname(tools::md5sum(paths))
cfg$output_dir <- file.path(out_dir, "results")
cfg$inputs <- list(counts_rds = paths[1], counts_md5 = hashes[1],
                   meta_rds = paths[2], meta_md5 = hashes[2])
cfg$canonical <- list(meta_rds = paths[2], meta_md5 = hashes[2])
cfg$score$logcpm_rds <- paths[3]
cfg$score$logcpm_md5 <- hashes[3]

# 3. Run the four components and stop on any failure.
source(driver_file)
analysis <- run_p2(cfg)
if (!identical(analysis$run_status, "ALL_DRIVER_COMPONENTS_PASS")) {
  print(analysis$status[, c("component", "status", "detail")], row.names = FALSE)
  stop("Demo failed. Check results/component_status.csv.")
}

# 4. Check independently calculated quantities and missing-value rules.
tab <- analysis$tables
ex <- tab$expression_patient
row <- ex$patient == "D01" & ex$cell_type == "T" & ex$gene == "G1"
stopifnot(sum(row) == 1L, ex$n_observed_cores[row] == 2L,
          ex$core_mean_raw_mean_count[row] == 3.5,
          ex$core_mean_fraction_positive[row] == 0.75)
absent <- tab$expression_core$gene == "G_absent"
stopifnot(any(absent), all(!tab$expression_core$present[absent]),
          all(is.na(tab$expression_core$mean_count[absent])))
distances <- tab$spatial$distances
i <- match(c("C01", "C02", "C04", "C06", "C08"), distances$sender_id)
stopifnot(!anyNA(i), identical(as.numeric(distances$distance_um[i]), c(5,4,2,10,NA_real_)),
          distances$status[i[5]] == "NO_RECEIVER",
          any(tab$spatial$core_audit$status == "NO_SENDER"))
sc <- tab$score$scores
# G1 and G2 z scores cancel. G3 has values 3,1,2,4 and sample SD sqrt(5/3).
truth <- (c(3,1,2,4) - 2.5) / sqrt(5/3) / 3
stopifnot(all(sc$status == "COMPLETE"), isTRUE(all.equal(
  sc$score[match(c("D01","D02","D03","D04"), sc$patient)], truth, tolerance = 1e-9)))
ni <- tab$niche
i <- ni$patient == "D01" & ni$core == "B" & ni$niche == "<UNASSIGNED>"
j <- ni$patient == "D03"
stopifnot(sum(i) == 1L, ni$fraction[i] == 0.5, any(j),
          all(ni$status[j] == "NO_ELIGIBLE"), all(is.na(ni$fraction[j])))

# 5. Compare all numerical and categorical results to the supplied synthetic reference.
reference_files <- c("expression_core_lineage.csv", "expression_patient_lineage.csv",
                     "score_gene_audit.csv", "score_scores.csv", "score_z_values.csv",
                     "spatial_nearest_distances.csv", "spatial_core_audit.csv",
                     "niche_composition.csv")
stopifnot(all(file.exists(file.path(expected_dir, reference_files))))
for (f in reference_files) {
  expected <- read.csv(file.path(expected_dir, f), stringsAsFactors = FALSE, check.names = FALSE)
  actual <- read.csv(file.path(cfg$output_dir, f), stringsAsFactors = FALSE, check.names = FALSE)
  # Character sorting may depend on the system locale. Match on stable keys.
  keys <- intersect(c("panel","section","patient","core","cell_type","sender_id","niche","gene"), names(expected))
  stopifnot(length(keys) > 0L, identical(names(actual), names(expected)),
            nrow(expected) == nrow(actual), !anyDuplicated(actual[keys]), !anyDuplicated(expected[keys]))
  expected <- expected[do.call(order, expected[keys]), , drop = FALSE]
  actual <- actual[do.call(order, actual[keys]), , drop = FALSE]
  rownames(expected) <- rownames(actual) <- NULL
  if (!isTRUE(all.equal(expected, actual, tolerance = 1e-8))) stop("Reference mismatch in ", f)
}
message("PASS: four components and eight synthetic reference tables agree.")
