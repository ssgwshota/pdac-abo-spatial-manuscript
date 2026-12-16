# Config_P2.R -- explicit TEMPLATE for one P2 run (exactly one panel). Nothing here is confirmed.
# Copy to a run-specific file and set every NULL deliberately. The driver reads no RDS until all
# global fields are set and resource_confirmed is TRUE; requested components with missing fields
# are held as BLOCKED_INPUT. Nothing is defaulted. Paths are not OS isolation or read-only guarantees.
cfg <- list(
  panel = NULL,                         # one panel per run, e.g. "2K" or "5K"; 2K/5K are never pooled
  resource_confirmed = FALSE,           # set TRUE only after memory/walltime are confirmed for this job
  resource_estimate = list(memory_gb = NULL, walltime_h = NULL),  # configured estimate, not a measurement
  output_dir = NULL,                    # brand-new run directory: must not exist, parent must exist

  components = list(expression = FALSE, score = FALSE, spatial = FALSE, niche = FALSE),
  module_paths = list(expression = NULL, score = NULL, spatial = NULL, niche = NULL),

  # Expression: sparse raw counts (dgCMatrix genes x cells) and metadata are separate RDS files.
  inputs = list(counts_rds = NULL, counts_md5 = NULL,   # md5: 32 lowercase hex characters
                meta_rds = NULL, meta_md5 = NULL),
  columns = list(cell_id = NULL, patient = NULL, core = NULL, lineage = NULL,  # distinct metadata columns
                 library_size = NULL),  # used only when library_size_check is TRUE
  library_size_check = NULL,            # TRUE or FALSE; must be decided explicitly
  fixed_genes = NULL,                   # illustrative NOTCH list only, not confirmed:
                                        # c("JAG1","NOTCH1","NOTCH2","HES1","HEY1","CXCL9","CXCL10")
  max_gene_group_entries = NULL,        # finite positive cap on length(fixed_genes) x observed groups

  # Optional fixed-program score: owner-supplied patient-level logCPM table and fixed vectors.
  score = list(logcpm_rds = NULL, logcpm_md5 = NULL, fixed_genes = NULL, min_patients = NULL),

  # Optional spatial/niche: an already-canonical metadata RDS (panel,section,patient,core,cell_id,
  # cell_type,x,y; plus niche,eligible_focal for niche). Nothing is inferred from other column names.
  canonical = list(meta_rds = NULL, meta_md5 = NULL),
  spatial = list(sender_types = NULL, receiver_types = NULL,  # explicit, disjoint cell_type labels
                 unit = NULL,                                  # must be explicitly "um"
                 chunk_size = NULL),
  niche = list(niche_levels = NULL)     # frozen owner-provided levels; clustering is never refit
)
