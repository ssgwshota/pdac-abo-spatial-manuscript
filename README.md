# ABO blood group, neoadjuvant therapy and tertiary lymphoid structures in pancreatic cancer

Analysis code for the manuscript on ABO blood group (O vs non-O), neoadjuvant therapy (NAT) and
tertiary lymphoid structures (TLS) in pancreatic ductal adenocarcinoma (PDAC), using clinical
survival data and Xenium spatial transcriptomics (5K and 2K panels) of a tissue microarray.

> **Status: in preparation.** The code is being added panel by panel. The table below lists the
> scripts that produced each figure panel; entries marked *pending* are still being cleaned and
> checked before upload. The citation, data accessions and license will be added on publication.

## What this repository contains

Code only. No patient data, clinical tables, Xenium outputs, intermediate objects, figures, logs
or site-specific paths are included. All input and output locations are set in one
configuration file (see [Configuration](#configuration)).

```
config/        config.example.R  - copy to config.R and set your local paths
scripts/
  01_clinical/              Figure 1, Extended Data Fig. 1 (survival, Cox, interaction)
  02_xenium_preprocessing/  Xenium QC and cell-type annotation (5K and 2K panels)
  03_tls_detection/         TLS-associated region / core definition
  04_xenium_figures/        Figure 2, Extended Data Fig. 2
  05_public_data/           Download and checksum of public single-cell references
docs/          figure_script_map.tsv - machine-readable version of the table below
environment/   R and Python package versions used for the manuscript
```

## Figures and the scripts that produced them

| Figure | Content | Script | Input |
|---|---|---|---|
| Fig. 1a | Overall survival, O vs non-O, surgery-first patients (Kaplan–Meier, log-rank) | `scripts/01_clinical/figure1a_initial_os.R` | clinical table |
| Fig. 1b | Overall survival, NAT vs surgery-first, non-O patients | `scripts/01_clinical/figure1b_initial_os.R` | clinical table |
| Fig. 1c | Overall survival, NAT vs surgery-first, O patients | `scripts/01_clinical/figure1c_initial_os.R` | clinical table |
| Fig. 1d | Stratified hazard ratios and ABO × treatment interaction (Cox, likelihood-ratio test) | `scripts/01_clinical/figure1d_interaction_forest.R` | clinical table |
| Ext. Data Fig. 1a–d | Sensitivity analysis with postoperative overall survival (same contrasts as Fig. 1) | `scripts/01_clinical/extended_data_figure1_postoperative_os.R` and `render_extended_data_figure1{a,b,c,d}.R` | clinical table |
| Fig. 2a | 5K whole-slide spatial overview of final cell-class annotations | `scripts/04_xenium_figures/render_figure2a.py` | annotated Xenium object (5K) |
| Fig. 2b–c, Ext. Data Fig. 2a–b | Major-lineage and fine cell-type annotation (*panel assignment pending*) | `scripts/04_xenium_figures/build_figure2_major_fine.R` | annotated Xenium objects (5K, 2K) |
| Fig. 2d | Patient-level paired major-lineage composition, TLS-associated core vs tumor; 5K vs 2K concordance | `scripts/04_xenium_figures/build_figure2d_and_ed2c.py` | composition tables |
| Fig. 2e–i | *pending* | *pending* | |
| Ext. Data Fig. 2c | Study design schematic | `scripts/04_xenium_figures/build_figure2d_and_ed2c.py` | none |
| Upstream | Xenium QC and cell-type annotation (5K, 2K) | `scripts/02_xenium_preprocessing/xenium_annotation_finalize.R` | Xenium outputs |
| Upstream | Public single-cell references (download and checksum) | `scripts/05_public_data/` | Zenodo, GEO |

Patients are the unit of inference. Cells and cores are not treated as independent
observations. The 5K and 2K panels are adjacent sections from the same patients and are not
independent validation cohorts.

## Run order

1. `scripts/05_public_data/`: download public references and verify checksums.
2. `scripts/02_xenium_preprocessing/`: Xenium QC and annotation (5K and 2K run separately).
3. `scripts/03_tls_detection/`: TLS-associated region / core definition.
4. `scripts/01_clinical/`: Figure 1 and Extended Data Fig. 1 (independent of steps 1–3).
5. `scripts/04_xenium_figures/`: Figure 2 and Extended Data Fig. 2.

Each script reads `config/config.R` and writes only to a new output directory.

## Configuration

```sh
cp config/config.example.R config/config.R   # config.R is git-ignored
```

Set the paths in `config/config.R` to your local copies of the input data. The scripts contain
no absolute paths, sample identifiers or job-scheduler settings; on an HPC cluster, submit them
with your own job wrapper.

## Requirements

R 4 (survival, ggplot2, Seurat and others) and Python 3 (for Fig. 2a and 2d). The exact package
versions used for the manuscript will be listed in `environment/`.

## Data availability

Patient-level clinical data and Xenium data are not distributed with this repository. Access
conditions will be described in the Data Availability statement of the publication. Public
single-cell references are obtained by the scripts in `scripts/05_public_data/`.

## Citation and license

To be added on publication.
