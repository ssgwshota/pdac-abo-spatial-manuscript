# P2 driver (one panel per run)

Small driver around four separately generated modules. It is **not** a complete P2 analysis.

## Status of testing
- The four modules were tested separately on synthetic data only.
- **This driver, the config and their integration have not been executed or tested.**
- No real data has been run.

## Requirements
- R 4.4.3, base R and `Matrix`.
- `RANN` is needed only when the spatial component is requested.
- Module files are listed in `cfg$module_paths`. They are sourced only for requested, fully configured components.

## Invocation
Copy `Config_P2.R` to a run-specific file, set every `NULL` explicitly, then run:

```sh
Rscript -e 'source("Config_P2_run01.R"); source("p2_driver.R"); res <- run_p2(cfg); quit(status = as.integer(res$run_status == "FAILED"))'
```

Sourcing `p2_driver.R` does no work. `run_p2(cfg)` returns a results list containing `run_status`, the component status table, checksums, measured resources and tables.

## Resource and input gate
Before any `readRDS`, the driver checks the following:
- `resource_confirmed = TRUE` and the estimate fields are set.
- `panel` is set.
- `output_dir` does not exist yet.
- Component booleans are set.

If any of these is missing, it stops and writes nothing.

For a requested component with missing or invalid fields, the driver holds that component as `BLOCKED_INPUT`. The other components still run. Each RDS is read only after its actual MD5 matches the configured expected MD5. Both values are recorded.

Existing directories and files are never overwritten. A failed write is an error. Note that filesystem paths are not OS-level isolation.

## Raw counts vs normalized
Expression summaries use **raw integer counts**. `mean_count` is a raw-count mean, not normalized expression.

The only normalized quantity is the owner-supplied patient-level logCPM table used by the optional scorer. The driver does not normalize, aggregate cores into logCPM, or derive scores itself.

## Cells, cores, patients
- `expression_core_lineage.csv` is descriptive per patient × core × lineage × gene.
- `expression_patient_lineage.csv` averages observed cores with **equal weight** per patient × lineage × gene. It includes `n_observed_cores` and a weighting statement.
- Genes absent from the panel are marked `GENE_ABSENT_FROM_PANEL_NOT_EVALUATED` with NA values. They are never treated as measured zeros.
- No statistical tests are run. Cells and cores are never treated as independent patients.
- Spatial output is a directed nearest sender→receiver centroid distance within the same core, in µm. It is not vessel contour or contact, and no all-cell distance matrix is built.
- Expression tables and canonical spatial tables are never joined. They share no assumed columns.

## Outputs (per new run directory)
- Configuration: `cfg.rds`, `cfg_dput.txt`.
- Status and checksums: `component_status.csv`, `input_checksums.csv`, `code_checksums.csv`.
- Measured resources: `measured_resources.csv` has elapsed time and `object.size`. These are measured values, separate from the configured estimate in `run_summary.txt`.
- Session: `sessionInfo.txt`.
- Module tables, saved separately: `expression_*.csv`, `score_*.csv`, `spatial_*.csv`, `niche_composition.csv`.

Component statuses are `PASS`, `PARTIAL`, `BLOCKED_INPUT`, `NOT_REQUESTED` or `FAILED`. Run status is one of:
- `FAILED`: any component failed.
- `PARTIAL`: any component is held, not requested or partial.
- `ALL_DRIVER_COMPONENTS_PASS`: every component passed. Even then, the scientific project is not complete.

## Scope matrix
Row labels are this README's own. Reconcile them with the owner's plan numbering.

| ID | Item | State |
|----|------|-------|
| N1 | Raw-count fixed-gene summary per patient × core × lineage | Implemented in driver (untested) |
| N2 | Equal-weight patient table over observed cores | Implemented, descriptive only (untested) |
| N3 | Panel absence kept distinct from measured zero | Implemented (untested) |
| N4 | Fixed NOTCH program score | Partial: needs owner fixed vectors, logCPM table, min_patients |
| N5 | LR12 / EC44 / CAF6 fixed-formula scores | Needs input: formula inputs held |
| N6 | T13 / metabolic3 programs | Needs input: owner-supplied |
| N7 | CAF EMT definition | Not implemented: definition held |
| N8 | Patient-group contrasts, inference, minimum N, FDR family, LOPO | Not implemented |
| N9 | 2K/5K comparison | Not implemented: panels are complementary on the same patients and run separately; not independent replication |
| S1 | Directed nearest sender→receiver distance within core | Implemented via module; needs canonical metadata, labels, unit |
| S2 | Composition of frozen niches | Partial: needs frozen assignments and levels |
| S3 | Frozen niche provenance | Needs input: not verified by driver |
| S4 | Whole-section topology, vessel masks/contours, TLS boundaries, pathology, maturity | Not implemented |
| S5 | Survival / clinical association / independent cohort | Not implemented |

Nothing here supports clinical adoption or proves a mechanism. Unimplemented items have no placeholder functions. The repository contains no input data or examples with personal identifiers.
