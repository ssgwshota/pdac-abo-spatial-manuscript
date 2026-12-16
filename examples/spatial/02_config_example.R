# Configuration for the bundled, fully synthetic example.
# Paths are relative to the examples/spatial directory.
cells_file <- "example/cells.csv"
values_file <- "example/logcpm.csv"
count_columns <- c("G1", "G2")
cell_columns <- c("panel", "section", "patient", "core", "cell_id",
                  "cell_type", "x", "y", "niche", "eligible_focal")
score_columns <- c("panel", "patient", "group", "gene", "logCPM")
driver_file <- "code/p2_driver.R"
expected_dir <- "expected"
cfg <- list(
  panel = "Demo",
  resource_confirmed = TRUE,
  resource_estimate = list(memory_gb = 1, walltime_h = 0.1),
  components = list(expression = TRUE, score = TRUE, spatial = TRUE, niche = TRUE),
  module_paths = list(expression = "code/p2_expression_summary.R",
                      score = "code/p2_fixed_score.R",
                      spatial = "code/p2_spatial_niche.R",
                      niche = "code/p2_spatial_niche.R"),
  columns = list(cell_id = "cell_id", patient = "patient", core = "core",
                 lineage = "cell_type", library_size = "total_count"),
  library_size_check = TRUE,
  fixed_genes = c(count_columns, "G_absent"),
  max_gene_group_entries = 10000L,
  score = list(fixed_genes = c("G1", "G2", "G3"), min_patients = 3L),
  spatial = list(sender_types = "T", receiver_types = "B", unit = "um", chunk_size = 1L),
  niche = list(niche_levels = c("N1", "N2"))
)
