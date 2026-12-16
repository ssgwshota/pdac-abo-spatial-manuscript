# Spatial immune states explain divergent prognostic and chemotherapy responses across ABO blood groups in pancreatic cancer

Analysis code for the manuscript of the same title.

> **Authors / journal / DOI:** *to be added on publication*

## Overview

This repository contains analysis code for a study of ABO blood group (O vs non-O),
neoadjuvant therapy (NAT) and tertiary lymphoid structures (TLS) in pancreatic ductal
adenocarcinoma (PDAC). The study combines clinical survival analysis with Xenium spatial
transcriptomics (5K and 2K panels) of a tissue microarray.

| Directory | Content |
|---|---|
| `scripts/01_clinical/` | The scripts that produced Figure 1 and Supplementary Figure 1 |
| `scripts/02_spatial/` | Scripts for Figures 2–5 and Supplementary Figures 2–8 (Xenium and protein imaging) |
| `scripts/03_bulk/` | Scripts for Figure 6a,b and Supplementary Figure 9a |
| `scripts/04_pbmc/` | Scripts for Supplementary Figure 10a–d |
| `scripts/05_additional_specimens/` | Scripts for Figure 6c,d and Supplementary Figure 9b |
| `examples/clinical/` | A synthetic clinical table and a runner that executes the clinical scripts on it |
| `examples/additional/` | Synthetic input tables and a runner for Figure 4e (display), Figure 6a,b and Supplementary Figures 2e, 6c and 7a |
| `examples/spatial/` | Four spatial transcriptomic routines with synthetic input and reference output |

The table below lists the scripts for every figure panel. Synthetic demos are provided for
the panels marked "demo"; demos for further panels are being added. This repository always
holds the latest version. A ZIP archive supplied to editors and
reviewers is a snapshot of the repository at the time of submission. The routines in
`examples/spatial/` illustrate the calculations on synthetic data; they have not been
verified as the versions that generated the manuscript figures.

No patient data, clinical tables, Xenium outputs, intermediate objects or manuscript figures
are included. All example data are synthetic and carry no scientific meaning.

## Figures and scripts

| Figure | Content | Script (`scripts/`) | Synthetic demo |
|---|---|---|---|
| Fig. 1a | Overall survival from initial treatment, O vs non-O, surgery-first treatment (SFT) | `01_clinical/figure1a_initial_os.R` | demo |
| Fig. 1b | Overall survival, SFT vs neoadjuvant treatment (NAT), non-O patients | `01_clinical/figure1b_initial_os.R` | demo |
| Fig. 1c | Overall survival, SFT vs NAT, O patients | `01_clinical/figure1c_initial_os.R` | demo |
| Fig. 1d | Hazard ratios for non-O vs O within SFT and NAT, and their interaction ratio | `01_clinical/figure1d_interaction_forest.R`, `01_clinical/verify_figure1d_independent.R` | demo |
| Fig. 2a | Major-lineage UMAPs | `02_spatial/figure2a_supplementary_figure2c_umap.R` |  |
| Fig. 2b | Paired tumour and TLS-associated core fractions | `02_spatial/figure2b_paired_composition.R` |  |
| Fig. 2c | Median paired differences across compartments | `02_spatial/figure2c_lineage_concordance.R` |  |
| Fig. 2d,e | Representative maps in 5K and 2K | `02_spatial/figure2d_representative_maps_5k.R`, `02_spatial/figure2e_representative_maps_2k.R` |  |
| Fig. 2f | Selected Hallmark pathways | `02_spatial/figure2f_hallmark_pathways.R` |  |
| Fig. 3a | Histological reference images | none (images) |  |
| Fig. 3b | Selected-TLS-region minus same-core-remainder program scores | `02_spatial/figure3b_tls_signature_spatial_validation.R` (analysis), `02_spatial/figure3b_program_differences.R` (display) |  |
| Fig. 3c | Early and Immature TLS maps | `02_spatial/figure3c_tls_maps.R` |  |
| Fig. 3d,e | CD21 images, overlays and patient-level CD21 differences | `02_spatial/figure3de_supplementary_figure5bc_cd21.py` |  |
| Fig. 4a | Major lineages and 50-µm neighbourhood classes | `02_spatial/figure4_local_niche_classification.R`, `02_spatial/figure4_local_neighborhood_engine.py` (analysis), `02_spatial/figure4a_supplementary_figure6b_niches.py` (display) |  |
| Fig. 4b | Niche fractions in TLS interiors and outside categories | `02_spatial/figure4b_distance_niche_composition.py`, `02_spatial/figure4b_supplementary_figure6e_panel_letters.py` |  |
| Fig. 4c | Lineage-restricted transcripts | `02_spatial/figure4c_lineage_restricted_transcripts.py` |  |
| Fig. 4d | Lineage-restricted program scores across distance categories | `02_spatial/figure4d_supplementary_figure8_distance_programs.R` (analysis), `02_spatial/figure4d_program_profiles.py` (display) |  |
| Fig. 4e | Paired EMT scores in 2K CAF subtypes | `02_spatial/figure4e_supplementary_figure7a_caf_subtype_emt_scores.R`, `02_spatial/figure4e_supplementary_figure7a_caf_subtype_emt_plot.py` | demo (display) |
| Fig. 4f | Paired combined-CAF EMT scores | `02_spatial/figure4f_caf_emt.py` |  |
| Fig. 5a,b | Schematic and HK2/PKM/SLC2A1 scores | `02_spatial/figure5a_schematic_and_scores.py`, `02_spatial/figure5b_metabolic_scores.py` |  |
| Fig. 5c | Scores by ABO and treatment, interaction contrast | `02_spatial/figure5c_metabolic_interaction.py`, `02_spatial/figure5cd_display.py` |  |
| Fig. 5d | Proliferation-associated scores in T-lineage cells of TLS interiors | `02_spatial/figure5d_supplementary_figure8a_t_cell_scores.R` (analysis), `02_spatial/figure5d_t_cell_proliferation.py`, `02_spatial/figure5cd_display.py` (display) |  |
| Fig. 6a,b | Bulk-score associations with overall survival, delayed entry at resection | `03_bulk/figure6ab_delayed_entry_survival.R` | demo |
| Fig. 6c | Additional specimens, protein and spatial fields | `05_additional_specimens/figure6c_supplementary_figure9b_additional_specimens.py` |  |
| Fig. 6d | Fractions of marker-detecting cells | `05_additional_specimens/figure6d_marker_detection_fractions.py` |  |
| Suppl. Fig. 1a | 36-month RMST, O minus non-O, SFT patients | `01_clinical/supplementary_figure1ab_rmst_time_varying.R` | demo |
| Suppl. Fig. 1b,c | Time-varying interaction ratios | `01_clinical/supplementary_figure1ab_rmst_time_varying.R`, `01_clinical/supplementary_figure1b_time_varying_reproduction.R`, `01_clinical/supplementary_figure1c_time_varying_treatment_sensitivity.R`, `01_clinical/supplementary_figure1bc_render.R` | demo |
| Suppl. Fig. 2a,b | Major-lineage and fine-annotation spatial maps | `02_spatial/supplementary_figure2ab_slide_maps.R`, `02_spatial/supplementary_figure2b_fine_map_page.py` |  |
| Suppl. Fig. 2c | Fine-annotation UMAPs | `02_spatial/figure2a_supplementary_figure2c_umap.R` |  |
| Suppl. Fig. 2d | Gene-feature overlap between panels | `02_spatial/supplementary_figure2d_gene_overlap.R` |  |
| Suppl. Fig. 2e | Concordance of epithelial pseudobulk log2 fold changes | `02_spatial/supplementary_figure2e_gene_concordance.R` | demo |
| Suppl. Fig. 2f | Hallmark pathways in both panels | `02_spatial/supplementary_figure2f_hallmark_comparison.R` |  |
| Suppl. Fig. 3a–c | Program gene coverage and paired program scores | `02_spatial/supplementary_figure3abc_4cd_program_support.py` |  |
| Suppl. Fig. 3d–g | Cell counts and percentages in TLS regions | `02_spatial/supplementary_figure3defg_tls_composition.R` |  |
| Suppl. Fig. 3h | Mature TLS and lymph-node references | `02_spatial/supplementary_figure3h_spatial_references.R` |  |
| Suppl. Fig. 4a,b | B/T compartmentalization and radius sensitivity | `02_spatial/supplementary_figure4_tls_structure_organization.R` (analysis), `02_spatial/supplementary_figure4a_bt_compartmentalization.R`, `02_spatial/supplementary_figure4b_radius_sensitivity.R` (display) |  |
| Suppl. Fig. 4c,d | Endpoint availability and null expectations | `02_spatial/supplementary_figure3abc_4cd_program_support.py` |  |
| Suppl. Fig. 5a | DAPI overlay and registration diagnostics | `02_spatial/supplementary_figure5a_registration_qc.py`, `02_spatial/supplementary_figure5a_dapi_overlay.R` |  |
| Suppl. Fig. 5b,c | CD21 reference images and FDC-candidate gene coverage | `02_spatial/figure3de_supplementary_figure5bc_cd21.py` |  |
| Suppl. Fig. 5d | CD21 differences, centroid five-pixel-cross medians | `02_spatial/supplementary_figure5d_cd21_centroid.py` |  |
| Suppl. Fig. 6a | Schematic of neighbourhood classification | `02_spatial/supplementary_figure6a_niche_schematic.py` |  |
| Suppl. Fig. 6b | Mean compartment fractions of the four classes | `02_spatial/figure4a_supplementary_figure6b_niches.py` |  |
| Suppl. Fig. 6c | Agreement between 50- and 100-µm assignments | `02_spatial/supplementary_figure6c_radius_support.py`, `02_spatial/supplementary_figure6c_radius_agreement.py` | demo (display) |
| Suppl. Fig. 6d | Patient-specific niche fractions | `02_spatial/supplementary_figure6d_patient_niche_composition.py` |  |
| Suppl. Fig. 6e | TLS membership, distance categories and niche maps | `02_spatial/supplementary_figure6e_distance_maps.py`, `02_spatial/figure4b_supplementary_figure6e_panel_letters.py` |  |
| Suppl. Fig. 7a | Paired EMT scores in 5K CAF subtypes | same scripts as Fig. 4e | demo (display) |
| Suppl. Fig. 7b,c | Total CAF fractions and subtype fractions | `02_spatial/supplementary_figure7b_caf_fraction.R`, `02_spatial/supplementary_figure7c_caf_subtype_composition.R` |  |
| Suppl. Fig. 8a | Subtype-specific proliferation scores | `02_spatial/figure5d_supplementary_figure8a_t_cell_scores.R`, `02_spatial/supplementary_figure8a_t_subtype_proliferation.R` |  |
| Suppl. Fig. 8b,c | CD8 GZMB/GZMK/PRF1 scores and component genes | `02_spatial/supplementary_figure8bc_cd8_state.R` |  |
| Suppl. Fig. 8d–g | B, endothelial, stromal, myeloid and other programs | `02_spatial/figure4d_supplementary_figure8_distance_programs.R` (analysis), `02_spatial/supplementary_figure8defg_other_cell_states.py` (display) |  |
| Suppl. Fig. 8h–k | GLUT1/Xenium fields | `02_spatial/supplementary_figure8hijk_glut1_fields.py` |  |
| Suppl. Fig. 9a | Whole-tissue bulk vs spatial HK2/PKM/SLC2A1 scores | `03_bulk/supplementary_figure9a_matched_bulk_spatial.R` |  |
| Suppl. Fig. 9b | Transcript detection in additional fields | `05_additional_specimens/figure6c_supplementary_figure9b_additional_specimens.py` |  |
| Suppl. Fig. 10a | Healthy-donor UMAP | `04_pbmc/supplementary_figure10a_extract_umap.py`, `04_pbmc/supplementary_figure10ad_umap_whole_t.R` |  |
| Suppl. Fig. 10b | Donor-level composition contrasts | `04_pbmc/supplementary_figure10b_composition.R` |  |
| Suppl. Fig. 10c | Cytotoxic T-cell program scores | `04_pbmc/supplementary_figure10c_ctl_programs.R` |  |
| Suppl. Fig. 10d | Whole-CD4/CD8 scores | `04_pbmc/supplementary_figure10ad_umap_whole_t.R` |  |
| Suppl. Fig. 10e | External pancreatic-cancer survival | none (computed with the KM plotter web tool) |  |

Scripts marked "demo" run on the synthetic data in `examples/`. The other scripts are
provided as they were used: they read the study's annotated Xenium objects, images and
intermediate tables, which are not distributed, and they have not been run outside the
study environment. In these scripts:

- site-specific paths were replaced by placeholders (`/path/to/project`,
  `/path/to/local_project`, `/path/to/home`, `/path/to/tmp`); several display scripts
  locate their inputs relative to the working tree of the study
  (`output/pdf/...`, `outputs/...`);
- patient, specimen and region identifiers were replaced by placeholders
  (`PATIENT_01`–`PATIENT_16`, `SPECIMEN_01`–`SPECIMEN_04`, `REGION_01`, `REGION_02`);
  these are not the patient labels of the manuscript (P01, P02, ...);
- panel letters and file names inside a script can follow an earlier figure numbering;
  the table above gives the numbering of the manuscript.
- the group of each spatial-cohort patient (ABO group and treatment context) is not
  written in the scripts; the analysis scripts read it from a three-column table
  (`patient_id`, `ABO_group` = `O`/`NonO`, `treatment` = `SFT`/`NAT`) named by the
  environment variable `PATIENT_GROUP_MAP`.
  `examples/additional/synthetic/patient_group_map.tsv` shows the layout with arbitrary
  example rows;
- status notes that the scripts write into their log and manifest files, and working
  labels drawn on draft pages, were shortened for this release; computations, inputs,
  outputs and plotted values were not changed.

### Helper scripts and internal file names

Several scripts load another script by the file name it had in the study's working tree.
`scripts/02_spatial/helpers/` holds the helper scripts that are loaded in this way, and
the table gives the file in this repository for each such name. To run a script on the
study data, place or link the files under the names the script expects, or edit the path
at the top of the script.

| Name used inside the scripts | File in this repository (under `scripts/`) |
|---|---|
| `cd21_local_registration_qc.py` | `02_spatial/supplementary_figure5a_registration_qc.py` |
| `R08F_local_neighborhood_engine.py` | `02_spatial/figure4_local_neighborhood_engine.py` |
| `build_figure5a_results.py` | `02_spatial/figure5a_schematic_and_scores.py` |
| `build_figure5b_interaction_A.py` | `02_spatial/figure5c_metabolic_interaction.py` |
| `build_figure5bc_clean.py` | `02_spatial/figure5cd_display.py` |
| `tcell_priority.R` | `02_spatial/figure5d_supplementary_figure8a_t_cell_scores.R` |
| `70_fig2_planB_shared_helpers_20260826_v1.R` | `02_spatial/helpers/figure2_shared_helpers.R` |
| `15_R03B_TLS_niche_celltype_expression_GO_v1_2.R` | `02_spatial/helpers/tls_niche_celltype_expression_helpers.R` |
| `V4PRJ2_PHENOCYCLER_XENIUM_ALL_CORE_REGISTRATION_v0.1.0.py` | `02_spatial/helpers/phenocycler_xenium_registration.py` |
| `build_figure5a.py` | `02_spatial/helpers/tissue_context_schematic.py` |
| `build_st_figures.py` | `02_spatial/helpers/spatial_feature_figures.py` |
| `clean_F3_S03.R` | `02_spatial/helpers/registration_overlay_base.R` |
| `close_analysis.R` | `02_spatial/helpers/caf_fraction_analysis.R` |
| `emt_decompose.R` | `02_spatial/helpers/caf_emt_decomposition.R` |
| `V4PRJ2_PHENOCYCLER_XENIUM_NUCLEAR_AUDIT_v0.1.2.py` | `02_spatial/helpers/phenocycler_xenium_nuclear_qc.py` |
| `build_figure5_ROI_corrected.py` | `02_spatial/helpers/figure5_region_corrected_scores.py` |

Three analysis scripts (`figure4_local_niche_classification.R`,
`figure4d_supplementary_figure8_distance_programs.R`,
`supplementary_figure4_tls_structure_organization.R`) mention an earlier file name in a
commented-out `source()` line; these lines are not executed.

## 1. System requirements

**Software.** R 4.3 or later with the following CRAN packages, and Python 3.10 or later
for the two `.py` scripts.

| Part | Packages |
|---|---|
| Clinical scripts | survival, survminer, ggplot2, gridExtra, ragg, digest (grid is part of R) |
| Additional examples | R: survival, survminer, ggplot2, gridExtra, jsonlite, data.table. Python: reportlab, pypdfium2, numpy, pillow |
| Scripts without a demo | R: data.table, ggplot2, patchwork, Matrix, Seurat/SeuratObject, edgeR and limma (Bioconductor), and the packages loaded at the top of each script. Python: numpy, pandas, pillow, reportlab, pypdf, pypdfium2, and the modules imported at the top of each script |
| Spatial examples | Matrix, RANN |

The clinical scripts also call the `sha256sum` command (GNU coreutils; present on Linux and
on recent macOS). R must run in a UTF-8 locale, because the clinical table uses non-ASCII
column names.

**Operating systems and versions tested.**

| Part | Operating system | R | Package versions |
|---|---|---|---|
| Fig. 1a–d (manuscript runs) | Red Hat Enterprise Linux 8.8 | 4.4.3 | survival 3.8-3, survminer 0.5.0, ggplot2 4.0.3, gridExtra 2.3.1, ragg 1.4.0, digest 0.6.39 |
| Suppl. Fig. 1a,b (manuscript run) | Red Hat Enterprise Linux 8.8 | 4.3.2 | survival 3.8-3 |
| Display scripts for Figs. 2–6 and Suppl. Figs. 2–10 (manuscript runs) | macOS 26.0.1 | 4.4.2 | as loaded in each script |
| Analysis scripts for Figs. 3–5 and Suppl. Figs. 4, 8 (manuscript runs) | Red Hat Enterprise Linux 8.8 | as recorded by each run | as loaded in each script |
| Suppl. Fig. 1b,c (manuscript runs) | macOS 26.0.1 | 4.4.2 | survival 3.7-0, ggplot2 4.0.2, gridExtra 2.3 |
| Fig. 6a,b (manuscript run) | macOS 26.0.1 | 4.4.2 | survival 3.7-0, survminer 0.5.2, ggplot2 4.0.2, gridExtra 2.3, jsonlite 2.0.0 |
| Suppl. Fig. 2e (manuscript run) | macOS 26.0.1 | 4.4.2 | data.table 1.18.2.1, ggplot2 4.0.2 |
| Clinical and additional examples | macOS 26.1 (Apple silicon) | 4.3.1 | survival 3.5-5, survminer 0.5.0, ggplot2 3.4.4, gridExtra 2.3, ragg 1.2.5, digest 0.6.33, jsonlite 1.8.7, data.table 1.14.8; Python 3.12.2 with reportlab 5.1.3, pypdfium2 5.15.2, numpy 2.5.5, pillow 13.0.0 |
| Clinical (Fig. 1, Suppl. Fig. 1a,b steps) and spatial examples | macOS 26.7 (Apple M4) | 4.4.2 | survival 3.7-0, survminer 0.5.2, ggplot2 4.0.2, gridExtra 2.3, ragg 1.5.0, digest 0.6.37, Matrix 1.7-1, RANN 2.6.2 |
| Spatial examples | Linux | 4.5.0 | Matrix 1.7-3, RANN 2.6.2 |

**Hardware.** No non-standard hardware is required. The examples run on a laptop with less
than 1 GB of memory.

## 2. Installation guide

1. Install R from <https://cran.r-project.org>.
2. Download this repository (**Code → Download ZIP**, or `git clone`) and extract it.
3. Install the packages from an R console.

   ```r
   install.packages(c("survival", "survminer", "ggplot2", "gridExtra", "ragg", "digest",
                      "jsonlite", "data.table", "Matrix", "RANN"),
                    repos = "https://cloud.r-project.org")
   ```

4. For the two Python scripts, install the Python packages.

   ```sh
   python3 -m pip install reportlab pypdfium2 numpy pillow
   ```

There is nothing to compile or build in this repository itself. Installing the packages
typically takes about 5–10 minutes on a desktop computer where CRAN provides binary
packages (Windows, macOS), and longer where packages are compiled from source (Linux).

## 3. Demo

All three demos use synthetic data only. Run them from a terminal.

### Clinical scripts (Figure 1, Supplementary Figure 1)

From the repository root:

```sh
Rscript --vanilla examples/clinical/run_clinical_demo.R demo_clinical
```

The runner executes the nine scripts in `scripts/01_clinical/` on
`examples/clinical/synthetic_clinical.csv` and writes to the new directory `demo_clinical/`.
If R reports that the locale is not UTF-8, prefix the command with `LC_ALL=en_US.UTF-8`.

Expected output:

- The run ends with `PASS: all clinical scripts completed on the synthetic table.`
- The Figure 1d step prints `N: 395 EVENTS: 205` and the check prints
  `INDEPENDENT_RECOMPUTATION_PASS`.
- `demo_clinical/figure1a/` to `figure1d/` each contain `figures/` (Kaplan–Meier curves or
  the forest plot as PDF/PNG), `results/` (tables as TSV) and `provenance/`.
- `demo_clinical/supplementary_figure1ab/` contains `02_results/` (RMST and time-varying
  effect tables) and `03_figures/`.
- The Supplementary Figure 1b step prints
  `PASS: same input and original function; all 56 exported rows reproduced.`
- `demo_clinical/supplementary_figure1bc/SuppFig1BC/` contains `SuppFig_1B.pdf`,
  `SuppFig_1C.pdf` and their source tables.

Expected run time: about 20 seconds on a desktop computer (18 seconds on the macOS 26.1
system listed above). The demo uses 200 and 50 bootstrap replicates for Supplementary Figure 1a;
the manuscript used 1,000 and 400.

The synthetic table is generated by `examples/clinical/make_synthetic_clinical.R` with a
fixed seed. It has the column layout and the cohort sizes that the scripts check before
running. Its values are random, so the resulting curves, hazard ratios and P values have no
meaning and do not match the manuscript.

### Additional scripts (Figure 4e, Figure 6a,b, Supplementary Figures 2e, 6c and 7a)

From the repository root:

```sh
Rscript --vanilla examples/additional/run_additional_demo.R demo_additional
```

A second argument names the Python interpreter if it is not `python3`. The runner executes
the display script for Figure 4e / Supplementary Figure 7a, the Figure 6a,b script and the
scripts for Supplementary Figures 2e and 6c on the tables in `examples/additional/synthetic/`
and writes to the new directory `demo_additional/`.

Expected output:

- The run ends with `PASS: all additional scripts completed on the synthetic tables.`
- `demo_additional/figure6ab/` contains `Figure6a.pdf`, `Figure6b.pdf`, `COX_COMPARISON.tsv`,
  `KM_GROUP_STATISTICS.tsv` and `NUMBER_AT_RISK.tsv`.
- `demo_additional/supplementary_figure2e/`, `supplementary_figure6c/` and
  `caf_subtype_emt/` each contain the figure as PDF and the plotted table.

Expected run time: about 10 seconds (7 seconds on the macOS 26.1 system listed above).

The input tables are generated by `examples/additional/make_synthetic_inputs.R` with a fixed
seed; their values are random and have no meaning. The score script for Figure 4e /
Supplementary Figure 7a (`figure4e_supplementary_figure7a_caf_subtype_emt_scores.R`) reads
annotated Xenium objects and is not part of the demo.

### Spatial routines

```sh
cd examples/spatial
Rscript --vanilla 01_run_example.R
```

Expected output: the run ends with
`PASS: four components and eight synthetic reference tables agree.` and writes the tables to
`examples/spatial/demo_output/results/`. The script compares them with the reference tables
in `examples/spatial/expected/`. Expected run time: about 2 seconds.
`examples/spatial/README.txt` describes each routine and the hand-checkable values.

## 4. Instructions for use

### Clinical scripts on your own data

Input: one clinical table (CSV, UTF-8, one row per patient) with the columns `ID`, `ABO`,
`NAT=1`, `死亡=1` (death, 1 = event), `Overall (days)`,
`Survival from initial tratment (days)`, `Operation day` and
`初回治療日（NAT or Surgery）` (date of initial treatment). The covariate-standardized
analysis in Supplementary Figure 1a also uses `Age`, `Gender man=1`, `R=0, BR=1, UR=2`
(resectability) and `CA19-9 (初診時)` (CA19-9 at diagnosis). Column names are used exactly
as in the original table. `examples/clinical/synthetic_clinical.csv` shows the layout.

```sh
cd scripts/01_clinical

# Figure 1a-c: set `src` at the top of each script, then
Rscript figure1a_initial_os.R <new_output_dir> figure1a_initial_os.R

# Figure 1d
Rscript figure1d_interaction_forest.R <clinical.csv> <new_output_dir>

# Independent re-computation of Figure 1d
Rscript verify_figure1d_independent.R <clinical.csv> <figure1d_output_dir>
```

Supplementary Figure 1a,b is run through environment variables:

```sh
V4PRJ2_F01_RMST_TV_EXECUTE=1 \
V4PRJ2_F01_RMST_TV_CLINICAL=<clinical.csv> \
V4PRJ2_F01_RMST_TV_CLINICAL_SHA256=<sha256 of clinical.csv> \
V4PRJ2_F01_RMST_TV_OUTPUT=<new_output_dir> \
Rscript supplementary_figure1ab_rmst_time_varying.R
```

It uses 1,000 bootstrap replicates for the unadjusted RMST and 400 for the standardized RMST
(`V4PRJ2_F01_RMST_TV_BOOT`, `V4PRJ2_F01_RMST_TV_ADJ_BOOT`).

Each script refuses to write into an existing directory. The scripts check the cohort sizes
of the manuscript table before running (for example 397 rows for Figure 1a–c); a table of a
different size requires those checks to be edited. Figure 1a–c also check the sha256 of the
input table against the table used for the manuscript; set `expected_sha256 <- NA` to skip.

### Supplementary Figure 1b,c

Run in `scripts/01_clinical/` after Supplementary Figure 1a,b, with one output root:

```sh
export SUPPFIG1_CLINICAL=<clinical.csv>
export SUPPFIG1_TV_CURVE=<supplementary figure 1a,b output>/02_results/TIME_VARYING_EFFECT_CURVE.tsv
export SUPPFIG1_OUT=<existing_output_root>
Rscript supplementary_figure1b_time_varying_reproduction.R
Rscript supplementary_figure1c_time_varying_treatment_sensitivity.R
Rscript supplementary_figure1bc_render.R
```

### Additional scripts on your own data

The header of each script in `scripts/02_spatial/` and `scripts/03_bulk/` lists its input
columns and its command line. `examples/additional/synthetic/` shows the layouts. The Figure
6a,b script checks the cohort size of the manuscript (84 patients, 24 deaths) and uses the
TLS12 median of the manuscript cohort as a fixed cut-point.

### Spatial routines on your own data

Copy `examples/spatial/02_config_example.R` and the input-preparation section of
`01_run_example.R` to a new working folder, point them to your cell table and expression
table, and revise the example-specific checks. Section 6 of `examples/spatial/README.txt`
gives the details.

### Reproducing the manuscript results

Figure 1 and Supplementary Figure 1 are reproduced by running the commands above on the
study's clinical table; the other figures by running the scripts in the table above on
the study's Xenium objects, images and tables, after setting the paths and identifiers.
These inputs contain patient-level data and are not distributed here (see Data
availability).

## Data availability

Access to patient-level clinical data and Xenium data will be described in the Data
Availability statement of the publication.

## License

[MIT](LICENSE)
