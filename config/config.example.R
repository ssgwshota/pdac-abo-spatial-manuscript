# Copy this file to config/config.R (git-ignored) and set every path for your system.
# Scripts read only these values; they contain no absolute paths of their own.

cfg <- list(
  # --- inputs -------------------------------------------------------------
  clinical_table      = "/path/to/clinical_table.csv",       # one row per patient
  xenium_5k_dir       = "/path/to/xenium_5k/",                # Xenium output folders, 5K panel
  xenium_2k_dir       = "/path/to/xenium_2k/",                # Xenium output folders, 2K panel
  annotation_5k_rds   = "/path/to/annotated_5k.rds",          # produced by 02_xenium_preprocessing
  annotation_2k_rds   = "/path/to/annotated_2k.rds",
  reference_dir       = "/path/to/public_references/",        # filled by 05_public_data

  # --- outputs ------------------------------------------------------------
  output_root         = "/path/to/results/",                  # a new sub-directory is made per run

  # --- analysis settings --------------------------------------------------
  seed                = 1L
)
