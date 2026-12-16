# Spatial immune states explain divergent prognostic and chemotherapy responses across ABO blood groups in pancreatic cancer

Analysis code for the manuscript of the same title.

> **Authors / journal / DOI:** *to be added on publication*

## Overview

This repository contains analysis code for a study of ABO blood group (O vs non-O),
neoadjuvant therapy (NAT) and tertiary lymphoid structures (TLS) in pancreatic ductal
adenocarcinoma (PDAC). The study combines clinical survival analysis with Xenium spatial
transcriptomics (5K and 2K panels) of a tissue microarray.

The repository has three parts.

| Directory | Content |
|---|---|
| `scripts/01_clinical/` | The scripts that produced Figure 1 and Supplementary Figure 1a,b |
| `examples/clinical/` | A synthetic clinical table and a runner that executes those scripts on it |
| `examples/spatial/` | Four spatial transcriptomic routines with synthetic input and reference output |

**The code is being added progressively.** Scripts are uploaded figure by figure after they
have been checked against the manuscript. The scripts for Figures 2–6 and Supplementary
Figures 1c–10 are not yet included. The routines in `examples/spatial/` illustrate the
calculations on synthetic data; they have not been verified as the versions that generated
the manuscript figures.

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
| Fig. 4 | Selected TLS regions and their surrounding stromal environment | | to be added |
| Fig. 5 | ABO and treatment context in compartment-specific RNA programs | | to be added |
| Fig. 6 | Bulk molecular outcome associations and additional spatial examples | | to be added |
| Suppl. Fig. 1a | 36-month restricted mean survival time (RMST), O minus non-O, SFT patients (unadjusted, complete-case and covariate-standardized) | `01_clinical/supplementary_figure1ab_rmst_time_varying.R` | added |
| Suppl. Fig. 1b | Time-varying interaction ratio, HR(non-O/O \| NAT) / HR(non-O/O \| SFT), treatment main effect constant | `01_clinical/supplementary_figure1ab_rmst_time_varying.R` | added |
| Suppl. Fig. 1c | Time-varying interaction ratio, treatment main effect time varying | | to be added |
| Suppl. Figs. 2–10 | | | to be added |

## 1. System requirements

**Software.** R 4.3 or later with the following CRAN packages.

| Part | Packages |
|---|---|
| Clinical scripts | survival, survminer, ggplot2, gridExtra, ragg, digest (grid is part of R) |
| Spatial examples | Matrix, RANN |

The clinical scripts also call the `sha256sum` command (GNU coreutils; present on Linux and
on recent macOS). R must run in a UTF-8 locale, because the clinical table uses non-ASCII
column names.

**Operating systems and versions tested.**

| Part | Operating system | R | Package versions |
|---|---|---|---|
| Fig. 1a–d (manuscript runs) | Red Hat Enterprise Linux 8.8 | 4.4.3 | survival 3.8-3, survminer 0.5.0, ggplot2 4.0.3, gridExtra 2.3.1, ragg 1.4.0, digest 0.6.39 |
| Suppl. Fig. 1a,b (manuscript run) | Red Hat Enterprise Linux 8.8 | 4.3.2 | survival 3.8-3 |
| Clinical and spatial examples | macOS 26.7 (Apple M4) | 4.4.2 | survival 3.7-0, survminer 0.5.2, ggplot2 4.0.2, gridExtra 2.3, ragg 1.5.0, digest 0.6.37, Matrix 1.7-1, RANN 2.6.2 |
| Spatial examples | Linux | 4.5.0 | Matrix 1.7-3, RANN 2.6.2 |

**Hardware.** No non-standard hardware is required. The examples run on a laptop with less
than 1 GB of memory.

## 2. Installation guide

1. Install R from <https://cran.r-project.org>.
2. Download this repository (**Code → Download ZIP**, or `git clone`) and extract it.
3. Install the packages from an R console.

   ```r
   install.packages(c("survival", "survminer", "ggplot2", "gridExtra", "ragg", "digest",
                      "Matrix", "RANN"), repos = "https://cloud.r-project.org")
   ```

There is nothing to compile or build in this repository itself. Installing the packages
typically takes about 5–10 minutes on a desktop computer where CRAN provides binary
packages (Windows, macOS), and longer where packages are compiled from source (Linux).

## 3. Demo

Both demos use synthetic data only. Run them from a terminal.

### Clinical scripts (Figure 1, Supplementary Figure 1a,b)

From the repository root:

```sh
Rscript --vanilla examples/clinical/run_clinical_demo.R demo_clinical
```

The runner executes the six scripts in `scripts/01_clinical/` on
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

Expected run time: about 15 seconds on a desktop computer (11 seconds on the macOS system
listed above). The demo uses 200 and 50 bootstrap replicates for Supplementary Figure 1a;
the manuscript used 1,000 and 400.

The synthetic table is generated by `examples/clinical/make_synthetic_clinical.R` with a
fixed seed. It has the column layout and the cohort sizes that the scripts check before
running. Its values are random, so the resulting curves, hazard ratios and P values have no
meaning and do not match the manuscript.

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

### Spatial routines on your own data

Copy `examples/spatial/02_config_example.R` and the input-preparation section of
`01_run_example.R` to a new working folder, point them to your cell table and expression
table, and revise the example-specific checks. Section 6 of `examples/spatial/README.txt`
gives the details.

### Reproducing the manuscript results

Figure 1 and Supplementary Figure 1a,b are reproduced by running the commands above on the
study's clinical table. That table contains patient-level data and is not distributed here
(see Data availability).

## Data availability

Access to patient-level clinical data and Xenium data will be described in the Data
Availability statement of the publication.

## License

[MIT](LICENSE)
