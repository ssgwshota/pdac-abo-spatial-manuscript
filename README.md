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
| `scripts/02_spatial/` | Scripts for Figure 4e and Supplementary Figures 2e, 6c and 7a |
| `scripts/03_bulk/` | The script that produced Figure 6a,b |
| `examples/clinical/` | A synthetic clinical table and a runner that executes the clinical scripts on it |
| `examples/additional/` | Synthetic input tables and a runner for the scripts in `scripts/02_spatial/` and `scripts/03_bulk/` |
| `examples/spatial/` | Four spatial transcriptomic routines with synthetic input and reference output |

**The code is being added progressively.** Scripts are uploaded figure by figure after they
have been checked against the manuscript; the table below gives the status of every figure.
This repository always holds the latest version. A ZIP archive supplied to editors and
reviewers is a snapshot of the repository at the time of submission. The routines in
`examples/spatial/` illustrate the calculations on synthetic data; they have not been
verified as the versions that generated the manuscript figures.

No patient data, clinical tables, Xenium outputs, intermediate objects or manuscript figures
are included. All example data are synthetic and carry no scientific meaning.

## Figures and scripts

| Figure | Content | Script (`scripts/`) | Status |
|---|---|---|---|
| Fig. 1a | Overall survival from initial treatment, O vs non-O, surgery-first treatment (SFT) | `01_clinical/figure1a_initial_os.R` | added |
| Fig. 1b | Overall survival, SFT vs neoadjuvant treatment (NAT), non-O patients | `01_clinical/figure1b_initial_os.R` | added |
| Fig. 1c | Overall survival, SFT vs NAT, O patients | `01_clinical/figure1c_initial_os.R` | added |
| Fig. 1d | Hazard ratios for non-O vs O within SFT and NAT, and their interaction ratio (Cox model, likelihood-ratio test) | `01_clinical/figure1d_interaction_forest.R` (independent re-computation: `01_clinical/verify_figure1d_independent.R`) | added |
| Fig. 2 | Cellular composition and transcriptional contrasts across sampled cores | | to be added |
| Fig. 3 | Selected TLS programs and FDC-related protein spatial support | | to be added |
| Fig. 4a–d,f | Selected TLS regions and their surrounding stromal environment | | to be added |
| Fig. 4e | Paired EMT scores in 2K CAF subtypes, TLS interior vs distal tissue (exact sign-flip tests) | `02_spatial/figure4e_supplementary_figure7a_caf_subtype_emt_scores.R` (scores and tests), `02_spatial/figure4e_supplementary_figure7a_caf_subtype_emt_plot.py` (display) | added; the upstream pseudobulk step and its helper functions are to be added |
| Fig. 5 | ABO and treatment context in compartment-specific RNA programs | | to be added |
| Fig. 6a,b | Bulk-score associations with overall survival, delayed entry at resection (Cox models; fixed-median TLS12 groups) | `03_bulk/figure6ab_delayed_entry_survival.R` | added |
| Fig. 6c,d | Additional specimens | | to be added |
| Suppl. Fig. 1a | 36-month restricted mean survival time (RMST), O minus non-O, SFT patients (unadjusted, complete-case and covariate-standardized) | `01_clinical/supplementary_figure1ab_rmst_time_varying.R` | added |
| Suppl. Fig. 1b | Time-varying interaction ratio, HR(non-O/O \| NAT) / HR(non-O/O \| SFT), treatment main effect constant | `01_clinical/supplementary_figure1ab_rmst_time_varying.R` | added |
| Suppl. Fig. 1b,c | Time-varying interaction ratio with a time-varying treatment main effect (c), and the forest displays of b and c at 12, 24, 36 and 60 months | `01_clinical/supplementary_figure1b_time_varying_reproduction.R`, `01_clinical/supplementary_figure1c_time_varying_treatment_sensitivity.R`, `01_clinical/supplementary_figure1bc_render.R` | added |
| Suppl. Fig. 2e | Concordance of epithelial pseudobulk log2 fold changes between panels | `02_spatial/supplementary_figure2e_gene_concordance.R` | added (display and concordance statistics; the differential-expression step is to be added) |
| Suppl. Fig. 6c | Agreement between 50- and 100-µm neighbourhood assignments | `02_spatial/supplementary_figure6c_radius_agreement.py` | added (display; the neighbourhood classification is to be added) |
| Suppl. Fig. 7a | Paired EMT scores in 5K CAF subtypes | same scripts as Fig. 4e | added |
| Suppl. Figs. 2a–d,f, 3–5, 6a,b,d,e, 7b,c, 8–10 | | | to be added |

## 1. System requirements

**Software.** R 4.3 or later with the following CRAN packages, and Python 3.10 or later
for the two `.py` scripts.

| Part | Packages |
|---|---|
| Clinical scripts | survival, survminer, ggplot2, gridExtra, ragg, digest (grid is part of R) |
| `scripts/02_spatial/`, `scripts/03_bulk/` | R: survival, survminer, ggplot2, gridExtra, jsonlite, data.table. Python: reportlab, pypdfium2, numpy, pillow |
| Fig. 4e / Suppl. Fig. 7a scores (not part of the demo) | R: data.table, Matrix, SeuratObject, edgeR (Bioconductor) |
| Spatial examples | Matrix, RANN |

The clinical scripts also call the `sha256sum` command (GNU coreutils; present on Linux and
on recent macOS). R must run in a UTF-8 locale, because the clinical table uses non-ASCII
column names.

**Operating systems and versions tested.**

| Part | Operating system | R | Package versions |
|---|---|---|---|
| Fig. 1a–d (manuscript runs) | Red Hat Enterprise Linux 8.8 | 4.4.3 | survival 3.8-3, survminer 0.5.0, ggplot2 4.0.3, gridExtra 2.3.1, ragg 1.4.0, digest 0.6.39 |
| Suppl. Fig. 1a,b (manuscript run) | Red Hat Enterprise Linux 8.8 | 4.3.2 | survival 3.8-3 |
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
study's clinical table; Figure 4e, Figure 6a,b and Supplementary Figures 2e, 6c and 7a by
running the scripts on the study's tables. These contain patient-level data and are not
distributed here (see Data availability).

## Data availability

Access to patient-level clinical data and Xenium data will be described in the Data
Availability statement of the publication.

## License

[MIT](LICENSE)
