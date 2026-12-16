suppressPackageStartupMessages(library(data.table))
# ROI correction 2026-09-13: source-selected TLS, reference ROI cells excluded.
# Distance = nearest original TLS-selected centroid within actual core; NOT polygon-edge distance.
# Original statistical definitions, cutoffs and patient-level contrasts retained.
# ==================================================================================================
# PRJ-2 | R08-F | Cell-centric local neighborhood / niche classification
# Version: v1.1
#
# REVISION v1.1
#   - FIX: data.table::merge() does not support `by = NULL` as a Cartesian join.
#   - Step 09 patient x niche zero-frequency completion now uses an explicit temporary cross key.
#   - Step 10 patient x fine-distance-bin x niche zero completion uses the same safe cross-key pattern.
#   - The temporary key is removed immediately after each Cartesian expansion.
#   - No niche training, K selection, centroids, 2K/5K assignment, pseudobulk, or statistics changed.
#
# PURPOSE
#   Define local tissue niches independently of the TLS-edge distance bins.
#
# PRIMARY NEIGHBORHOOD
#   50 um radius around each focal cell.
#
# SENSITIVITY
#   100 um radius.
#
# LOCAL COMPOSITION FEATURES
#   B
#   T
#   Plasma
#   FDC_like
#   Endothelial
#   CAF
#   Epithelial
#   Other
#
# DATA-DRIVEN NICHE DEFINITION
#   - Build 2K 50-um local composition vectors.
#   - Hellinger transform of local cell fractions.
#   - Patient-balanced 2K training sample.
#   - Evaluate K=4..8.
#   - If package `cluster` is available, select K by mean silhouette on a patient-balanced
#     evaluation subset. Otherwise use Calinski-Harabasz.
#   - Fit final k-means on the 2K training sample.
#   - Assign ALL 2K cells and ALL 5K cells to the SAME 2K-derived centroids.
#   - Niche names are descriptive labels generated from centroid composition only.
#   - TLS distance is NOT used to train or label niches.
#
# PATIENT-LEVEL INFERENCE
#   1. Niche abundance / frequency by patient.
#   2. Fixed ABO/treatment contrasts on patient niche logit-fractions.
#   3. Niche x fine-distance relationship (descriptive; distance was not used for classification).
#   4. Niche-resolved cell-state pseudobulk:
#        B_AntigenPresentation
#        B_GC_like
#        T_Proliferation
#        T_CXCL13_Tfh_like
#        T_Cytotoxicity
#        Plasma_Differentiation
#        FDC_Chemokine
#        Endothelial_Adhesion
#        CAF_myCAF
#        Epithelial_Glycolysis
#        PDACC_metabolic_3gene
#   5. Fixed ABO/treatment contrasts within each niche/state.
#   6. 2K/5K same-patient niche-frequency reproducibility.
#   7. 2K/5K same-patient niche-state reproducibility.
#   8. 50-vs-100um niche assignment sensitivity.
#
# GROUP CONTRASTS
#   SFT_NonO_vs_O
#   NonO_NAT_vs_SFT
#   ABOxTreatment_interaction
#   NAT_NonO_vs_O
#   O_NAT_vs_SFT
#
# DESIGN
#   - 2K PRIMARY.
#   - 5K same-patient / different-Z-section SUPPORT.
#   - Patient is the biological replicate.
#   - Existing final annotation is authoritative.
#   - No re-annotation.
#   - No cell-level pseudoreplication for group inference.
#
# IMPORTANT
#   Niche labels describe local cell composition. They are NOT inferred cell-cell signaling.
#   Formal ligand-receptor/contact evidence remains in R03-F.
#
# EXECUTION
# source("/path/to/project/runs/20260907_Manuscripts/scripts/20_R08F_cellcentric_local_niche_classification_v1_1.R")
# ==================================================================================================


# ==================================================================================================
# 00. Paths / run identity
# ==================================================================================================

PROJECT_ROOT <- "/path/to/project"

MANUSCRIPT_ROOT <- "/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0"

TEST_ROOT <- file.path(
  PROJECT_ROOT,
  "runs/test/20260821_xenium_testrun"
)

RDS_2K <- file.path(
  TEST_ROOT,
  "step02e_final_annotation_all_lineages/step02e_final_annotation_2K.rds"
)

RDS_5K <- file.path(
  TEST_ROOT,
  "step02e_final_annotation_all_lineages/step02e_final_annotation_5K.rds"
)

DISTANCE_PATH <- "/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0/00_inputs/CORRECTED_DISTANCE.tsv.gz"

PYTHON_CANDIDATES <- c(
  "/path/to/workspace/.venvs/phenocycler-v0.1.2/bin/python",
  Sys.which(
    "python3"
  ),
  Sys.which(
    "python"
  )
)

PYTHON_CANDIDATES <- unique(
  PYTHON_CANDIDATES[
    nzchar(
      PYTHON_CANDIDATES
    )
  ]
)

PYTHON_EXE <- PYTHON_CANDIDATES[
  file.exists(
    PYTHON_CANDIDATES
  )
][1L]

PYTHON_EXE <- "/path/to/home/miniconda3/bin/python"

SCRIPT_DIR <- file.path(
  MANUSCRIPT_ROOT,
  "scripts"
)

SCRIPT_PATH <- "/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0/scripts/20_R08F_cellcentric_local_niche_classification_v1_1_ROI_v1.R"

TZ <- "Asia/Tokyo"

run_start <- Sys.time()
attr(run_start, "tzone") <- TZ

RUN_ID <- paste0(
  format(
    run_start,
    "%Y%m%d_%H%M%S_JST"
  ),
  "_pid",
  Sys.getpid()
)

OUTPUT_ROOT <- file.path(
  MANUSCRIPT_ROOT,
  "20_R08F_cellcentric_local_niche_classification",
  RUN_ID
)

DIR_AUDIT <- file.path(
  OUTPUT_ROOT,
  "00_audit"
)

DIR_NEIGHBOR <- file.path(
  OUTPUT_ROOT,
  "01_local_neighborhood"
)

DIR_CLUSTER <- file.path(
  OUTPUT_ROOT,
  "02_niche_classification"
)

DIR_FREQ <- file.path(
  OUTPUT_ROOT,
  "03_niche_frequency"
)

DIR_STATE <- file.path(
  OUTPUT_ROOT,
  "04_niche_state"
)

DIR_STATS <- file.path(
  OUTPUT_ROOT,
  "05_group_statistics"
)

DIR_PANEL <- file.path(
  OUTPUT_ROOT,
  "06_cross_panel"
)

DIR_FIGDATA <- file.path(
  OUTPUT_ROOT,
  "07_figure_data"
)

DIR_FIG <- file.path(
  OUTPUT_ROOT,
  "08_figures"
)

DIR_CODE <- file.path(
  OUTPUT_ROOT,
  "09_code"
)

for (
  d in c(
    OUTPUT_ROOT,
    DIR_AUDIT,
    DIR_NEIGHBOR,
    DIR_CLUSTER,
    DIR_FREQ,
    DIR_STATE,
    DIR_STATS,
    DIR_PANEL,
    DIR_FIGDATA,
    DIR_FIG,
    DIR_CODE
  )
) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

stopifnot(
  file.exists(
    RDS_2K
  ),
  file.exists(
    RDS_5K
  ),
  file.exists(
    DISTANCE_PATH
  ),
  length(
    PYTHON_EXE
  ) ==
    1L,
  !is.na(
    PYTHON_EXE
  ),
  file.exists(
    PYTHON_EXE
  ),
  dir.exists(
    OUTPUT_ROOT
  )
)


# ==================================================================================================
# 01. Fixed cohort / niche definitions
# ==================================================================================================

GROUP4_LEVELS <- c(
  "O_SFT",
  "O_NAT",
  "NonO_SFT",
  "NonO_NAT"
)

PATIENT_MAP <- data.table::fread(
  Sys.getenv("PATIENT_GROUP_MAP", "patient_group_map.tsv"),
  colClasses = "character"
)
stopifnot(all(c("patient_id", "ABO_group", "treatment") %in% names(PATIENT_MAP)))
PATIENT_MAP <- PATIENT_MAP[, .(patient_id, ABO_group, treatment)]

PATIENT_MAP[
  ,
  group4 :=
    factor(
      paste(
        ABO_group,
        treatment,
        sep = "_"
      ),
      levels =
        GROUP4_LEVELS
    )
]

stopifnot(
  nrow(
    PATIENT_MAP
  ) ==
    16L,
  all(
    table(
      PATIENT_MAP$
        group4
    ) ==
      4L
  )
)

PANELS <- c(
  "2K",
  "5K"
)

BROAD_CLASSES <- c(
  "B",
  "T",
  "Plasma",
  "FDC_like",
  "Endothelial",
  "CAF",
  "Epithelial",
  "Other"
)

PRIMARY_RADIUS_UM <- 50

SENSITIVITY_RADIUS_UM <- 100

RADII_UM <- c(
  PRIMARY_RADIUS_UM,
  SENSITIVITY_RADIUS_UM
)

MIN_LOCAL_NEIGHBORS <- 10L

K_CANDIDATES <- 4:8

MAX_TRAIN_PER_PATIENT <- 2500L

MAX_SILHOUETTE_PER_PATIENT <- 250L

KMEANS_NSTART <- 30L

KMEANS_ITER_MAX <- 100L

CLUSTER_SEED <- 20260910L

MIN_PATIENTS_PER_GROUP <- 2L

MIN_PATIENTS_CORRELATION <- 5L

MIN_CPM <- 1

MIN_SAMPLES_GENE <- 2L

MIN_CELLS_BY_SUBSET <- c(
  B = 15L,
  T = 15L,
  Plasma = 8L,
  FDC_like = 5L,
  Endothelial = 8L,
  CAF = 15L,
  Epithelial = 20L,
  PDAC_classical = 15L
)

STATE_SUBSETS <- names(
  MIN_CELLS_BY_SUBSET
)

PROGRAM_SPECS <- data.table(
  analysis_subset = c(
    "B",
    "B",
    "T",
    "T",
    "T",
    "Plasma",
    "FDC_like",
    "Endothelial",
    "CAF",
    "Epithelial",
    "PDAC_classical"
  ),
  program = c(
    "B_AntigenPresentation",
    "B_GC_like",
    "T_Proliferation",
    "T_CXCL13_Tfh_like",
    "T_Cytotoxicity",
    "Plasma_Differentiation",
    "FDC_Chemokine",
    "Endothelial_Adhesion",
    "CAF_myCAF",
    "Epithelial_Glycolysis",
    "PDACC_metabolic_3gene"
  ),
  tier = c(
    "PRIMARY",
    "SECONDARY",
    "PRIMARY",
    "PRIMARY",
    "SECONDARY",
    "SECONDARY",
    "PRIMARY",
    "PRIMARY",
    "PRIMARY",
    "PRIMARY",
    "PRIMARY"
  )
)

PROGRAM_GENES <- list(
  B_AntigenPresentation = c(
    "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "B2M", "TAP1"
  ),
  B_GC_like = c(
    "AICDA", "BCL6", "MEF2B", "CD83", "MYC", "MKI67"
  ),
  T_Proliferation = c(
    "MKI67", "TOP2A", "BIRC5", "CCNB2", "RRM2", "PCNA", "TYMS",
    "UBE2C", "STMN1", "CENPF", "NUSAP1", "TK1", "TUBA1B"
  ),
  T_CXCL13_Tfh_like = c(
    "CXCL13", "IL21", "PDCD1", "ICOS", "CXCR5"
  ),
  T_Cytotoxicity = c(
    "NKG7", "GZMB", "GZMK", "PRF1", "GNLY", "CCL5", "IFNG"
  ),
  Plasma_Differentiation = c(
    "PRDM1", "XBP1", "MZB1", "JCHAIN", "SDC1", "TNFRSF17", "SLAMF7"
  ),
  FDC_Chemokine = c(
    "CXCL13", "CXCL12", "CCL19", "CCL21", "CR2"
  ),
  Endothelial_Adhesion = c(
    "ICAM1", "VCAM1", "SELE", "SELP"
  ),
  CAF_myCAF = c(
    "ACTA2", "TAGLN", "MYL9", "COL1A1", "COL3A1", "POSTN", "LRRC15"
  ),
  Epithelial_Glycolysis = c(
    "SLC2A1", "HK2", "PKM", "LDHA", "ALDOA"
  ),
  PDACC_metabolic_3gene = c(
    "SLC2A1", "HK2", "PKM"
  )
)

FINE_BIN_LEVELS <- c(
  "inside",
  "0-25",
  "25-50",
  "50-100",
  "100-150",
  "150-200",
  ">200"
)


# ==================================================================================================
# 02. Packages
# ==================================================================================================

required_packages <- c(
  "data.table",
  "Matrix",
  "edgeR",
  "ggplot2",
  "SeuratObject"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (
  length(
    missing_packages
  ) >
    0L
) {
  stop(
    "Missing required R packages: ",
    paste(
      missing_packages,
      collapse = ", "
    ),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(edgeR)
  library(ggplot2)
  library(SeuratObject)
})

CLUSTER_PACKAGE_AVAILABLE <- requireNamespace(
  "cluster",
  quietly = TRUE
)

options(width = 240)

set.seed(
  CLUSTER_SEED
)


# ==================================================================================================
# 03. Helpers
# ==================================================================================================

safe_utf8 <- function(x) {
  y <- as.character(
    x
  )

  out <- suppressWarnings(
    iconv(
      y,
      from = "",
      to = "UTF-8",
      sub = NA
    )
  )

  bad <- is.na(
    out
  ) &
    !is.na(
      y
    )

  if (
    any(
      bad
    )
  ) {
    out[
      bad
    ] <- suppressWarnings(
      iconv(
        y[
          bad
        ],
        from = "CP932",
        to = "UTF-8",
        sub = NA
      )
    )
  }

  out
}

normalize_name <- function(x) {
  tolower(
    gsub(
      "[^a-zA-Z0-9]+",
      "",
      safe_utf8(
        x
      ),
      perl = FALSE
    )
  )
}

safe_fwrite <- function(
  x,
  path
) {
  if (
    is.null(
      x
    ) ||
      ncol(
        x
      ) ==
      0L
  ) {
    x <- data.table(
      status =
        "EMPTY"
    )
  }

  fwrite(
    x,
    path,
    sep = "\t",
    na = "NA",
    quote = FALSE
  )
}

extract_metadata <- function(
  obj,
  panel_name
) {
  meta <- tryCatch(
    obj[[]],
    error =
      function(e) NULL
  )

  if (
    is.null(
      meta
    ) &&
      "meta.data" %in%
      slotNames(
        obj
      )
  ) {
    meta <- obj@
      meta.data
  }

  if (
    is.null(
      meta
    )
  ) {
    stop(
      "Could not extract metadata for ",
      panel_name,
      call. = FALSE
    )
  }

  meta <- as.data.table(
    meta,
    keep.rownames =
      "seurat_cell_id"
  )

  required <- c(
    "sample_id",
    "annotation_final",
    "annotation_final_lineage",
    "core_id"
  )

  missing_required <- setdiff(
    required,
    names(
      meta
    )
  )

  if (
    length(
      missing_required
    ) >
      0L
  ) {
    stop(
      panel_name,
      " final metadata missing: ",
      paste(
        missing_required,
        collapse = ", "
      ),
      call. = FALSE
    )
  }

  data.table(
    panel_source =
      panel_name,
    seurat_cell_id =
      as.character(
        meta$
          seurat_cell_id
      ),
    patient_id =
      as.character(
        meta$
          sample_id
      ),
    raw_cell_id =
      sub(
        "^.*_",
        "",
        as.character(
          meta$
            seurat_cell_id
        )
      ),
    core_id =
      as.character(
        meta$
          core_id
      ),
    annotation_final =
      as.character(
        meta$
          annotation_final
      ),
    annotation_final_lineage =
      as.character(
        meta$
          annotation_final_lineage
      )
  )
}

extract_counts <- function(
  obj,
  panel_name
) {
  assay_names <- names(
    obj@
      assays
  )

  default_assay <- tryCatch(
    SeuratObject::DefaultAssay(
      obj
    ),
    error =
      function(e) NA_character_
  )

  assay_candidates <- unique(
    c(
      default_assay,
      "Xenium",
      "RNA",
      assay_names
    )
  )

  assay_candidates <- assay_candidates[
    !is.na(
      assay_candidates
    ) &
      assay_candidates %in%
        assay_names
  ]

  for (
    assay_now in
    assay_candidates
  ) {
    count_layers <- tryCatch(
      SeuratObject::Layers(
        object =
          obj[[assay_now]],
        search =
          "^counts"
      ),
      error =
        function(e) character()
    )

    if (
      length(
        count_layers
      ) >
        1L
    ) {
      mats <- lapply(
        count_layers,
        function(layer_now) {
          tryCatch(
            SeuratObject::LayerData(
              object =
                obj,
              assay =
                assay_now,
              layer =
                layer_now
            ),
            error =
              function(e) NULL
          )
        }
      )

      valid <- vapply(
        mats,
        function(m) {
          !is.null(
            m
          ) &&
            nrow(
              m
            ) >
              0L &&
            ncol(
              m
            ) >
              0L
        },
        FUN.VALUE =
          logical(1)
      )

      mats <- mats[
        valid
      ]

      if (
        length(
          mats
        ) >
          1L
      ) {
        same_genes <- all(
          vapply(
            mats[
              -1L
            ],
            function(m) {
              identical(
                rownames(
                  mats[[1L]]
                ),
                rownames(
                  m
                )
              )
            },
            FUN.VALUE =
              logical(1)
          )
        )

        if (
          !same_genes
        ) {
          stop(
            panel_name,
            " multiple counts layers have non-identical gene rows.",
            call. = FALSE
          )
        }

        combined <- do.call(
          cbind,
          mats
        )

        if (
          anyDuplicated(
            colnames(
              combined
            )
          ) >
            0L
        ) {
          stop(
            panel_name,
            " reconstructed counts contain duplicate cell IDs.",
            call. = FALSE
          )
        }

        return(
          list(
            matrix =
              combined,
            assay =
              assay_now,
            source =
              paste0(
                "cbind(",
                paste(
                  count_layers[
                    valid
                  ],
                  collapse = ","
                ),
                ")"
              )
          )
        )
      }
    }

    counts_now <- tryCatch(
      SeuratObject::LayerData(
        object =
          obj,
        assay =
          assay_now,
        layer =
          "counts"
      ),
      error =
        function(e) NULL
    )

    if (
      !is.null(
        counts_now
      ) &&
        nrow(
          counts_now
        ) >
          0L &&
        ncol(
          counts_now
        ) >
          0L
    ) {
      return(
        list(
          matrix =
            counts_now,
          assay =
            assay_now,
          source =
            "LayerData(counts)"
        )
      )
    }
  }

  stop(
    "Could not resolve complete raw counts for ",
    panel_name,
    call. = FALSE
  )
}

resolve_coordinate_pair <- function(
  dt
) {
  nms <- names(
    dt
  )

  nn <- normalize_name(
    nms
  )

  candidate_pairs <- list(
    c(
      "spatial_x",
      "spatial_y"
    ),
    c(
      "x_centroid",
      "y_centroid"
    ),
    c(
      "x_centroid_um",
      "y_centroid_um"
    ),
    c(
      "centroid_x",
      "centroid_y"
    ),
    c(
      "x_center",
      "y_center"
    ),
    c(
      "x_coordinate",
      "y_coordinate"
    ),
    c(
      "x_coord",
      "y_coord"
    ),
    c(
      "x_um",
      "y_um"
    ),
    c(
      "x",
      "y"
    )
  )

  rows <- list()
  ri <- 0L

  for (
    pair_now in
    candidate_pairs
  ) {
    ix <- which(
      nn ==
        normalize_name(
          pair_now[[1L]]
        )
    )

    iy <- which(
      nn ==
        normalize_name(
          pair_now[[2L]]
        )
    )

    ri <- ri + 1L

    rows[[ri]] <- data.table(
      candidate_x =
        pair_now[[1L]],
      candidate_y =
        pair_now[[2L]],
      resolved_x =
        if (
          length(
            ix
          ) >
            0L
        ) {
          nms[
            ix[[1L]]
          ]
        } else {
          NA_character_
        },
      resolved_y =
        if (
          length(
            iy
          ) >
            0L
        ) {
          nms[
            iy[[1L]]
          ]
        } else {
          NA_character_
        },
      found =
        length(
          ix
        ) >
          0L &&
        length(
          iy
        ) >
          0L
    )
  }

  audit <- rbindlist(
    rows,
    use.names = TRUE,
    fill = TRUE
  )

  found <- audit[
    found %in%
      TRUE
  ]

  if (
    nrow(
      found
    ) ==
      0L
  ) {
    return(
      list(
        x =
          NA_character_,
        y =
          NA_character_,
        audit =
          audit
      )
    )
  }

  list(
    x =
      found$
        resolved_x[[1L]],
    y =
      found$
        resolved_y[[1L]],
    audit =
      audit
  )
}

add_cell_classes <- function(
  dt
) {
  x <- copy(
    dt
  )

  lineage <- tolower(
    safe_utf8(
      x$
        annotation_final_lineage
    )
  )

  lineage_norm <- normalize_name(
    x$
      annotation_final_lineage
  )

  ann <- tolower(
    safe_utf8(
      x$
        annotation_final
    )
  )

  ann_norm <- normalize_name(
    x$
      annotation_final
  )

  x[
    ,
    flag_B :=
      lineage_norm %in%
        c(
          "b",
          "bcell",
          "bcelllineage",
          "blymphocyte"
        ) |
        grepl(
          "bcell|blymph",
          lineage_norm
        )
  ]

  x[
    ,
    flag_T :=
      lineage_norm %in%
        c(
          "t",
          "tcell",
          "tcelllineage",
          "tlymphocyte"
        ) |
        grepl(
          "tcell|tlymph",
          lineage_norm
        )
  ]

  x[
    ,
    flag_Plasma :=
      grepl(
        "plasma",
        lineage_norm
      ) |
        grepl(
          "plasma",
          ann_norm
        )
  ]

  x[
    ,
    flag_FDC_like :=
      !flag_B &
        (
          grepl(
            "fdc",
            ann_norm
          ) |
            grepl(
              "follicular.?dendritic",
              ann,
              perl = TRUE
            ) |
            grepl(
              "cr2",
              ann_norm
            )
        )
  ]

  x[
    ,
    flag_Endothelial :=
      grepl(
        "endothelial|vascular|hev",
        lineage
      ) |
        grepl(
          "endothelial|vascular|hev",
          ann
        )
  ]

  x[
    ,
    flag_CAF :=
      !flag_FDC_like &
        (
          grepl(
            "caf|fibroblast",
            lineage
          ) |
            grepl(
              "caf|fibroblast|icaf|mycaf|lrrc15|pdgfra",
              ann
            )
        )
  ]

  x[
    ,
    flag_Epithelial :=
      grepl(
        "epithelial|ductal|pdac|malignant",
        lineage
      ) |
        grepl(
          "epithelial|ductal|pdac|malignant",
          ann
        )
  ]

  x[
    ,
    flag_PDAC_classical :=
      ann_norm ==
        "pdacclassical" |
        (
          grepl(
            "pdac",
            ann_norm
          ) &
            grepl(
              "classical",
              ann_norm
            )
        )
  ]

  x[
    ,
    broad_class :=
      fcase(
        flag_FDC_like,
        "FDC_like",
        flag_Plasma,
        "Plasma",
        flag_B,
        "B",
        flag_T,
        "T",
        flag_Endothelial,
        "Endothelial",
        flag_CAF,
        "CAF",
        flag_Epithelial,
        "Epithelial",
        default =
          "Other"
      )
  ]

  x
}

get_subset_flag <- function(
  dt,
  subset_name
) {
  flag_col <- paste0(
    "flag_",
    subset_name
  )

  if (
    !flag_col %in%
      names(
        dt
      )
  ) {
    stop(
      "Missing subset flag: ",
      flag_col,
      call. = FALSE
    )
  }

  dt[[flag_col]]
}

contrast_vectors <- function() {
  list(
    SFT_NonO_vs_O = c(
      O_SFT = -1,
      O_NAT = 0,
      NonO_SFT = 1,
      NonO_NAT = 0
    ),
    NonO_NAT_vs_SFT = c(
      O_SFT = 0,
      O_NAT = 0,
      NonO_SFT = -1,
      NonO_NAT = 1
    ),
    ABOxTreatment_interaction = c(
      O_SFT = 1,
      O_NAT = -1,
      NonO_SFT = -1,
      NonO_NAT = 1
    ),
    NAT_NonO_vs_O = c(
      O_SFT = 0,
      O_NAT = -1,
      NonO_SFT = 0,
      NonO_NAT = 1
    ),
    O_NAT_vs_SFT = c(
      O_SFT = -1,
      O_NAT = 1,
      NonO_SFT = 0,
      NonO_NAT = 0
    )
  )
}

run_group_contrasts <- function(
  dt,
  value_col,
  endpoint_name
) {
  x <- copy(
    dt[
      is.finite(
        get(
          value_col
        )
      ) &
        !is.na(
          group4
        )
    ]
  )

  if (
    nrow(
      x
    ) ==
      0L
  ) {
    return(
      data.table()
    )
  }

  x[
    ,
    group4 :=
      factor(
        as.character(
          group4
        ),
        levels =
          GROUP4_LEVELS
      )
  ]

  counts <- table(
    factor(
      x$
        group4,
      levels =
        GROUP4_LEVELS
    )
  )

  if (
    any(
      counts <
        MIN_PATIENTS_PER_GROUP
    )
  ) {
    return(
      data.table()
    )
  }

  fit <- lm(
    get(
      value_col
    ) ~
      0 +
      group4,
    data =
      x
  )

  beta <- coef(
    fit
  )

  V <- vcov(
    fit
  )

  df_resid <- df.residual(
    fit
  )

  rows <- list()
  ri <- 0L

  for (
    cname in
    names(
      contrast_vectors()
    )
  ) {
    cv <- contrast_vectors()[[cname]]

    cvec <- setNames(
      rep(
        0,
        length(
          beta
        )
      ),
      names(
        beta
      )
    )

    for (
      g in
      names(
        cv
      )
    ) {
      coef_name <- paste0(
        "group4",
        g
      )

      if (
        coef_name %in%
          names(
            cvec
          )
      ) {
        cvec[[coef_name]] <- cv[[g]]
      }
    }

    effect <- as.numeric(
      sum(
        cvec *
          beta
      )
    )

    se <- as.numeric(
      sqrt(
        t(
          cvec
        ) %*%
          V %*%
          cvec
      )
    )

    if (
      !is.finite(
        se
      ) ||
        se <=
          0
    ) {
      next
    }

    tval <- effect /
      se

    p <- 2 *
      pt(
        abs(
          tval
        ),
        df =
          df_resid,
        lower.tail =
          FALSE
      )

    crit <- qt(
      0.975,
      df =
        df_resid
    )

    ri <- ri + 1L

    rows[[ri]] <- data.table(
      endpoint =
        endpoint_name,
      contrast =
        cname,
      effect =
        effect,
      SE =
        se,
      t =
        tval,
      df =
        df_resid,
      P.Value =
        p,
      CI95_low =
        effect -
        crit *
        se,
      CI95_high =
        effect +
        crit *
        se,
      n =
        nrow(
          x
      ),
      O_SFT =
        as.integer(
          counts[["O_SFT"]]
        ),
      O_NAT =
        as.integer(
          counts[["O_NAT"]]
        ),
      NonO_SFT =
        as.integer(
          counts[["NonO_SFT"]]
        ),
      NonO_NAT =
        as.integer(
          counts[["NonO_NAT"]]
        )
    )
  }

  if (
    length(
      rows
    ) ==
      0L
  ) {
    return(
      data.table()
    )
  }

  rbindlist(
    rows,
    use.names = TRUE,
    fill = TRUE
  )
}

balanced_sample_indices <- function(
  dt,
  max_per_patient,
  seed
) {
  set.seed(
    seed
  )

  rows <- dt[
    ,
    {
      n_take <- min(
        .N,
        max_per_patient
      )

      .(
        row_index =
          sample(
            .I,
            size =
              n_take,
            replace =
              FALSE
          )
      )
    },
    by =
      patient_id
  ]

  rows$
    row_index
}

nearest_centroid <- function(
  x,
  centers
) {
  d <- matrix(
    0,
    nrow =
      nrow(
        x
      ),
    ncol =
      nrow(
        centers
      )
  )

  for (
    kk in seq_len(
      nrow(
        centers
      )
    )
  ) {
    diff <- sweep(
      x,
      2L,
      centers[
        kk,
        ,
        drop = TRUE
      ],
      "-"
    )

    d[
      ,
      kk
    ] <- rowSums(
      diff^2
    )
  }

  max.col(
    -d,
    ties.method =
      "first"
  )
}

spearman_result <- function(
  x,
  y
) {
  keep <- is.finite(
    x
  ) &
    is.finite(
      y
    )

  if (
    sum(
      keep
    ) <
      MIN_PATIENTS_CORRELATION
  ) {
    return(
      c(
        n =
          sum(
            keep
          ),
        rho =
          NA_real_,
        P =
          NA_real_
      )
    )
  }

  ct <- suppressWarnings(
    cor.test(
      x[
        keep
      ],
      y[
        keep
      ],
      method =
        "spearman",
      exact =
        FALSE
    )
  )

  c(
    n =
      sum(
        keep
      ),
    rho =
      unname(
        ct$
          estimate
      ),
    P =
      ct$
        p.value
  )
}


# ==================================================================================================
# 04. Read distance table / resolve coordinates / fine distance
# ==================================================================================================

message(
  "[04] Reading locked distance table and resolving coordinates..."
)

distance_dt <- fread(
  DISTANCE_PATH,
  na.strings = c(
    "",
    "NA",
    "N/A"
  ),
  showProgress =
    TRUE
)

required_distance <- c(
  "panel_source",
  "patient_id",
  "raw_cell_id",
  "distance_zone"
)

missing_distance <- setdiff(
  required_distance,
  names(
    distance_dt
  )
)

if (
  length(
    missing_distance
  ) >
      0L
) {
  stop(
    "Distance table missing: ",
    paste(
      missing_distance,
      collapse = ", "
    ),
    call. = FALSE
  )
}

coord <- resolve_coordinate_pair(
  distance_dt
)

safe_fwrite(
  coord$
    audit,
  file.path(
    DIR_AUDIT,
    "01_coordinate_resolution_audit.tsv"
  )
)

if (
  is.na(
    coord$
      x
  ) ||
    is.na(
      coord$
        y
    )
) {
  stop(
    "Could not resolve coordinate pair from distance table.",
    call. = FALSE
  )
}

X_COL <- coord$
  x

Y_COL <- coord$
  y

numeric_distance_candidates <- names(
  distance_dt
)[
  vapply(
    distance_dt,
    is.numeric,
    FUN.VALUE =
      logical(1)
  ) &
    grepl(
      "dist",
      names(
        distance_dt
      ),
      ignore.case =
        TRUE
    )
]

distance_candidate_rows <- list()
dci <- 0L

for (
  cc in
  numeric_distance_candidates
) {
  x <- distance_dt[
    as.character(
      distance_zone
    ) %in%
      c(
        "boundary",
        "proximal",
        "distal"
      ) &
      is.finite(
        get(
          cc
        )
      )
  ]

  if (
    nrow(
      x
    ) ==
      0L
  ) {
    next
  }

  vv <- abs(
    x[[cc]]
  )

  expected_match <- (
    as.character(
      x$
        distance_zone
    ) ==
      "boundary" &
      vv <=
        50
  ) |
    (
      as.character(
        x$
          distance_zone
      ) ==
        "proximal" &
        vv >
          50 &
        vv <=
          200
    ) |
    (
      as.character(
        x$
          distance_zone
      ) ==
        "distal" &
        vv >
          200
    )

  dci <- dci + 1L

  distance_candidate_rows[[dci]] <- data.table(
    column =
      cc,
    zone_consistency =
      mean(
        expected_match
      ),
    evaluated_cells =
      nrow(
        x
      )
  )
}

distance_candidate_audit <- if (
  length(
    distance_candidate_rows
  ) >
    0L
) {
  rbindlist(
    distance_candidate_rows,
    use.names = TRUE,
    fill = TRUE
  )[
    order(
      -zone_consistency
    )
  ]
} else {
  data.table()
}

safe_fwrite(
  distance_candidate_audit,
  file.path(
    DIR_AUDIT,
    "02_continuous_distance_audit.tsv"
  )
)

DISTANCE_COL <- NA_character_

if (
  nrow(
    distance_candidate_audit
  ) >
    0L &&
    distance_candidate_audit$
      zone_consistency[[1L]] >=
      0.95
) {
  DISTANCE_COL <-
    distance_candidate_audit$
      column[[1L]]
}

distance_core <- distance_dt[
  ,
  .(
    panel_source =
      as.character(
        panel_source
      ),
    patient_id =
      as.character(
        patient_id
      ),
    raw_cell_id =
      as.character(
        raw_cell_id
      ),
    distance_zone =
      as.character(
        distance_zone
      ),
    x_um =
      as.numeric(
        get(
          X_COL
        )
      ),
    y_um =
      as.numeric(
        get(
          Y_COL
        )
      ),
    continuous_distance_um =
      if (
        !is.na(
          DISTANCE_COL
        )
      ) {
        as.numeric(
          get(
            DISTANCE_COL
          )
        )
      } else {
        NA_real_
      }
  )
]

distance_core <- distance_core[
  panel_source %in%
    PANELS &
    patient_id %in%
      PATIENT_MAP$
        patient_id &
    is.finite(
      x_um
    ) &
    is.finite(
      y_um
    ) &
    !is.na(
      raw_cell_id
    )
]

distance_core[
  ,
  abs_distance_um :=
    abs(
      continuous_distance_um
    )
]

if (
  !is.na(
    DISTANCE_COL
  )
) {
  distance_core[
    ,
    fine_distance_bin :=
      fifelse(
        distance_zone ==
          "inside",
        "inside",
        fifelse(
          abs_distance_um <=
            25,
          "0-25",
          fifelse(
            abs_distance_um <=
              50,
            "25-50",
            fifelse(
              abs_distance_um <=
                100,
              "50-100",
              fifelse(
                abs_distance_um <=
                  150,
                "100-150",
                fifelse(
                  abs_distance_um <=
                    200,
                  "150-200",
                  ">200"
                )
              )
            )
          )
        )
      )
  ]
} else {
  distance_core[
    ,
    fine_distance_bin :=
      NA_character_
  ]
}

safe_fwrite(
  data.table(
    x_column =
      X_COL,
    y_column =
      Y_COL,
    continuous_distance_column =
      DISTANCE_COL,
    python_executable =
      PYTHON_EXE
  ),
  file.path(
    DIR_AUDIT,
    "03_resolved_spatial_fields.tsv"
  )
)


# ==================================================================================================
# 05. Map authoritative final identity / broad class / core
# ==================================================================================================

message(
  "[05] Mapping final identities and broad cell classes..."
)

mapped_rows <- list()
mri <- 0L
mapping_audit_rows <- list()
mai <- 0L

for (
  panel_now in
  PANELS
) {
  obj <- readRDS(
    if (
      panel_now ==
        "2K"
    ) {
      RDS_2K
    } else {
      RDS_5K
    }
  )

  meta <- extract_metadata(
    obj,
    panel_now
  )

  rm(
    obj
  )

  gc(
    verbose = FALSE
  )

  meta <- meta[
    patient_id %in%
      PATIENT_MAP$
        patient_id
  ]

  if (
    anyDuplicated(
      paste(
        meta$
          patient_id,
        meta$
          raw_cell_id,
        sep = "||"
      )
    ) >
      0L
  ) {
    stop(
      panel_now,
      " metadata patient+raw_cell_id duplicated.",
      call. = FALSE
    )
  }

  map_now <- merge(
    distance_core[
      panel_source ==
        panel_now
    ],
    meta[
      ,
      .(
        panel_source,
        patient_id,
        raw_cell_id,
        seurat_cell_id,
        core_id,
        annotation_final,
        annotation_final_lineage
      )
    ],
    by = c(
      "panel_source",
      "patient_id",
      "raw_cell_id"
    ),
    all.x =
      TRUE,
    sort =
      FALSE
  )

  id_fraction <- mean(
    !is.na(
      map_now$
        seurat_cell_id
    )
  )

  core_fraction <- mean(
    !is.na(
      map_now$
        core_id
    ) &
      nzchar(
        map_now$
          core_id
      )
  )

  mai <- mai + 1L

  mapping_audit_rows[[mai]] <- data.table(
    panel_source =
      panel_now,
    distance_cells =
      nrow(
        map_now
      ),
    ID_mapping_fraction =
      id_fraction,
    core_id_fraction =
      core_fraction
  )

  if (
    id_fraction <
      0.999
  ) {
    stop(
      panel_now,
      " distance-to-final-metadata ID mapping <99.9%.",
      call. = FALSE
    )
  }

  if (
    core_fraction <
      0.999
  ) {
    stop(
      panel_now,
      " core_id availability <99.9%; local neighborhoods must not cross cores.",
      call. = FALSE
    )
  }

  map_now <- map_now[
    !is.na(
      seurat_cell_id
    ) &
      !is.na(
        core_id
      ) &
      nzchar(
        core_id
      )
  ]

  annotation_present <- !is.na(
    map_now$
      annotation_final
  ) &
    nzchar(
      trimws(
        map_now$
          annotation_final
      )
    )

  lineage_present <- !is.na(
    map_now$
      annotation_final_lineage
  ) &
    nzchar(
      trimws(
        map_now$
          annotation_final_lineage
      )
    )

  bad_ann <- grepl(
    "doublet|flag|unresolved",
    tolower(
      safe_utf8(
        map_now$
          annotation_final
      )
    )
  )

  bad_lin <- grepl(
    "doublet|flag|unresolved",
    tolower(
      safe_utf8(
        map_now$
          annotation_final_lineage
      )
    )
  )

  bad_ann[
    is.na(
      bad_ann
    )
  ] <- FALSE

  bad_lin[
    is.na(
      bad_lin
    )
  ] <- FALSE

  map_now[
    ,
    final_identity_eligible :=
      annotation_present &
        lineage_present &
        !bad_ann &
        !bad_lin
  ]

  map_now <- map_now[
    final_identity_eligible %in%
      TRUE
  ]

  map_now <- add_cell_classes(
    map_now
  )

  map_now <- merge(
    map_now,
    PATIENT_MAP,
    by =
      "patient_id",
    all.x =
      TRUE,
    sort =
      FALSE
  )

  if (
    any(
      is.na(
        map_now$
          group4
      )
    )
  ) {
    stop(
      panel_now,
      " invalid group4 mapping.",
      call. = FALSE
    )
  }

  mri <- mri + 1L

  mapped_rows[[mri]] <-
    map_now
}

mapped_all <- rbindlist(
  mapped_rows,
  use.names = TRUE,
  fill = TRUE
)

mapping_audit <- rbindlist(
  mapping_audit_rows,
  use.names = TRUE,
  fill = TRUE
)

safe_fwrite(
  mapping_audit,
  file.path(
    DIR_AUDIT,
    "04_mapping_core_QC.tsv"
  )
)

safe_fwrite(
  mapped_all[
    ,
    .(
      cells =
        .N,
      patients =
        uniqueN(
          patient_id
        )
    ),
    by = .(
      panel_source,
      broad_class
    )
  ],
  file.path(
    DIR_AUDIT,
    "05_broad_class_counts.tsv"
  )
)

NEIGHBOR_INPUT <- file.path(
  DIR_NEIGHBOR,
  "01_neighborhood_cell_input.tsv.gz"
)

fwrite(
  mapped_all[
    ,
    .(
      panel_source,
      patient_id,
      group4 =
        as.character(
          group4
        ),
      raw_cell_id,
      seurat_cell_id,
      core_id,
      distance_zone,
      fine_distance_bin,
      x_um,
      y_um,
      broad_class
    )
  ],
  NEIGHBOR_INPUT,
  sep = "\t",
  na = "NA",
  quote = FALSE,
  compress =
    "gzip"
)


# ==================================================================================================
# 06. Embedded Python local-neighborhood engine
# ==================================================================================================

message(
  "[06] Computing local cell-composition neighborhoods..."
)

PY_HELPER <- file.path(
  DIR_CODE,
  "R08F_local_neighborhood_engine.py"
)

py <- c(
"import os, sys, json, gzip, csv",
"import numpy as np",
"import pandas as pd",
"from scipy.spatial import cKDTree",
"",
"input_path = sys.argv[1]",
"output_path = sys.argv[2]",
"radii = [float(x) for x in sys.argv[3].split(',')]",
"chunk_size = int(sys.argv[4])",
"",
"classes = ['B','T','Plasma','FDC_like','Endothelial','CAF','Epithelial','Other']",
"class_to_idx = {c:i for i,c in enumerate(classes)}",
"",
"df = pd.read_csv(",
"    input_path, sep='\\t', compression='gzip',",
"    dtype={",
"        'panel_source':str,'patient_id':str,'group4':str,'raw_cell_id':str,",
"        'seurat_cell_id':str,'core_id':str,'distance_zone':str,",
"        'fine_distance_bin':str,'broad_class':str",
"    }",
")",
"",
"required = ['panel_source','patient_id','group4','raw_cell_id','seurat_cell_id','core_id','x_um','y_um','broad_class']",
"missing = [c for c in required if c not in df.columns]",
"if missing:",
"    raise RuntimeError(f'Missing neighborhood input columns: {missing}')",
"",
"fieldnames = [",
"    'panel_source','patient_id','group4','core_id','raw_cell_id','seurat_cell_id',",
"    'distance_zone','fine_distance_bin','focal_class','radius_um','neighbor_count'",
"]",
"for cls in classes:",
"    fieldnames.extend([f'count_{cls}', f'frac_{cls}'])",
"",
"group_cols = ['panel_source','patient_id','group4','core_id']",
"total_output_rows = 0",
"groups_processed = 0",
"",
"with gzip.open(output_path, 'wt', newline='') as fh:",
"    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\\t', extrasaction='ignore')",
"    writer.writeheader()",
"",
"    for group_index, (keys, sub) in enumerate(df.groupby(group_cols, sort=True, observed=True)):",
"        panel, patient, group4, core_id = keys",
"        sub = sub.reset_index(drop=True)",
"        coords = sub[['x_um','y_um']].to_numpy(dtype=float)",
"        labels = sub['broad_class'].astype(str).to_numpy()",
"        label_idx = np.array([class_to_idx.get(x, class_to_idx['Other']) for x in labels], dtype=np.int16)",
"        tree = cKDTree(coords)",
"        n_cells = len(sub)",
"        groups_processed += 1",
"",
"        for radius in radii:",
"            for start_idx in range(0, n_cells, chunk_size):",
"                end_idx = min(start_idx + chunk_size, n_cells)",
"                neigh_lists = tree.query_ball_point(coords[start_idx:end_idx], r=radius, workers=-1)",
"                chunk_rows = []",
"",
"                for offset, neigh in enumerate(neigh_lists):",
"                    focal = start_idx + offset",
"                    if len(neigh) > 0:",
"                        arr = np.asarray(neigh, dtype=np.int64)",
"                        arr = arr[arr != focal]",
"                    else:",
"                        arr = np.asarray([], dtype=np.int64)",
"",
"                    if len(arr) > 0:",
"                        counts = np.bincount(label_idx[arr], minlength=len(classes)).astype(float)",
"                        total = float(counts.sum())",
"                        fracs = counts / total",
"                    else:",
"                        counts = np.zeros(len(classes), dtype=float)",
"                        total = 0.0",
"                        fracs = np.zeros(len(classes), dtype=float)",
"",
"                    row = {",
"                        'panel_source':panel,",
"                        'patient_id':patient,",
"                        'group4':group4,",
"                        'core_id':core_id,",
"                        'raw_cell_id':sub.at[focal,'raw_cell_id'],",
"                        'seurat_cell_id':sub.at[focal,'seurat_cell_id'],",
"                        'distance_zone':sub.at[focal,'distance_zone'] if 'distance_zone' in sub.columns else None,",
"                        'fine_distance_bin':sub.at[focal,'fine_distance_bin'] if 'fine_distance_bin' in sub.columns else None,",
"                        'focal_class':sub.at[focal,'broad_class'],",
"                        'radius_um':radius,",
"                        'neighbor_count':int(total)",
"                    }",
"                    for ci, cls in enumerate(classes):",
"                        row[f'count_{cls}'] = int(counts[ci])",
"                        row[f'frac_{cls}'] = float(fracs[ci])",
"                    chunk_rows.append(row)",
"",
"                writer.writerows(chunk_rows)",
"                total_output_rows += len(chunk_rows)",
"",
"print(json.dumps({",
"    'input_cells':len(df),",
"    'output_rows':total_output_rows,",
"    'radii':radii,",
"    'groups':groups_processed",
"}))"
)

writeLines(
  py,
  PY_HELPER
)

NEIGHBOR_OUTPUT <- file.path(
  DIR_NEIGHBOR,
  "02_cell_local_composition.tsv.gz"
)

PY_STDOUT <- file.path(
  DIR_NEIGHBOR,
  "00_python.stdout.txt"
)

PY_STDERR <- file.path(
  DIR_NEIGHBOR,
  "00_python.stderr.txt"
)

status <- system2(
  PYTHON_EXE,
  args = c(
    PY_HELPER,
    NEIGHBOR_INPUT,
    NEIGHBOR_OUTPUT,
    paste(
      RADII_UM,
      collapse = ","
    ),
    "10000"
  ),
  stdout =
    PY_STDOUT,
  stderr =
    PY_STDERR
)

if (
  !identical(
    as.integer(
      status
    ),
    0L
  )
) {
  if (
    file.exists(
      PY_STDERR
    )
  ) {
    cat(
      readLines(
        PY_STDERR,
        warn = FALSE
      ),
      sep = "\n"
    )
  }

  stop(
    "Local-neighborhood Python engine failed. Return 01_local_neighborhood/00_python.stderr.txt",
    call. = FALSE
  )
}

stopifnot(
  file.exists(
    NEIGHBOR_OUTPUT
  )
)


# ==================================================================================================
# 07. Read local composition and select 2K primary K
# ==================================================================================================

message(
  "[07] Training 2K data-driven local niche model..."
)

local_dt <- fread(
  NEIGHBOR_OUTPUT,
  na.strings = c(
    "",
    "NA",
    "N/A"
  )
)

fraction_cols <- paste0(
  "frac_",
  BROAD_CLASSES
)

missing_fraction_cols <- setdiff(
  fraction_cols,
  names(
    local_dt
  )
)

if (
  length(
    missing_fraction_cols
  ) >
      0L
) {
  stop(
    "Neighborhood output missing fraction columns: ",
    paste(
      missing_fraction_cols,
      collapse = ", "
    ),
    call. = FALSE
  )
}

local_dt[
  ,
  group4 :=
    factor(
      as.character(
        group4
      ),
      levels =
        GROUP4_LEVELS
    )
]

eligible_primary <- local_dt[
  panel_source ==
    "2K" &
  radius_um ==
    PRIMARY_RADIUS_UM &
  neighbor_count >=
    MIN_LOCAL_NEIGHBORS
]

if (
  uniqueN(
    eligible_primary$
      patient_id
  ) <
    8L
) {
  stop(
    "Too few 2K patients eligible for niche training.",
    call. = FALSE
  )
}

train_idx <- balanced_sample_indices(
  eligible_primary,
  MAX_TRAIN_PER_PATIENT,
  CLUSTER_SEED
)

train_dt <- eligible_primary[
  train_idx
]

X_train_raw <- as.matrix(
  train_dt[
    ,
    ..fraction_cols
  ]
)

X_train <- sqrt(
  pmax(
    X_train_raw,
    0
  )
)

selection_rows <- list()
seli <- 0L
kmeans_fits <- list()

eval_idx <- balanced_sample_indices(
  train_dt,
  MAX_SILHOUETTE_PER_PATIENT,
  CLUSTER_SEED +
    1L
)

X_eval <- X_train[
  eval_idx,
  ,
  drop = FALSE
]

for (
  k_now in
  K_CANDIDATES
) {
  set.seed(
    CLUSTER_SEED +
      k_now
  )

  km <- kmeans(
    X_train,
    centers =
      k_now,
    nstart =
      KMEANS_NSTART,
    iter.max =
      KMEANS_ITER_MAX
  )

  kmeans_fits[[as.character(
    k_now
  )]] <- km

  n_train <- nrow(
    X_train
  )

  total_ss <- sum(
    scale(
      X_train,
      center = TRUE,
      scale = FALSE
    )^2
  )

  between_ss <- total_ss -
    km$
      tot.withinss

  CH <- (
    between_ss /
      (
        k_now -
          1
      )
  ) /
    (
      km$
        tot.withinss /
        (
          n_train -
            k_now
        )
    )

  mean_silhouette <- NA_real_

  if (
    CLUSTER_PACKAGE_AVAILABLE &&
      nrow(
        X_eval
      ) >=
      max(
        100L,
        5L *
          k_now
      )
  ) {
    eval_cluster <- nearest_centroid(
      X_eval,
      km$
        centers
    )

    sil <- tryCatch(
      cluster::silhouette(
        eval_cluster,
        dist(
          X_eval
        )
      ),
      error =
        function(e) NULL
    )

    if (
      !is.null(
        sil
      )
    ) {
      mean_silhouette <- mean(
        sil[
          ,
          "sil_width"
        ]
      )
    }
  }

  seli <- seli + 1L

  selection_rows[[seli]] <- data.table(
    K =
      k_now,
    training_cells =
      n_train,
    evaluation_cells =
      nrow(
        X_eval
      ),
    Calinski_Harabasz =
      CH,
    mean_silhouette =
      mean_silhouette
  )
}

selection <- rbindlist(
  selection_rows,
  use.names = TRUE,
  fill = TRUE
)

if (
  any(
    is.finite(
      selection$
        mean_silhouette
    )
  )
) {
  best_row <- selection[
    is.finite(
      mean_silhouette
    )
  ][
    order(
      -mean_silhouette,
      K
    )
  ][1L]

  K_SELECTED <- best_row$
    K[[1L]]

  K_SELECTION_METHOD <- "max_mean_silhouette"
} else {
  best_row <- selection[
    order(
      -Calinski_Harabasz,
      K
    )
  ][1L]

  K_SELECTED <- best_row$
    K[[1L]]

  K_SELECTION_METHOD <- "max_Calinski_Harabasz"
}

safe_fwrite(
  selection,
  file.path(
    DIR_CLUSTER,
    "01_K_selection_metrics.tsv"
  )
)

safe_fwrite(
  data.table(
    K_selected =
      K_SELECTED,
    selection_method =
      K_SELECTION_METHOD,
    primary_radius_um =
      PRIMARY_RADIUS_UM,
    training_cells =
      nrow(
        train_dt
      ),
    training_patients =
      uniqueN(
        train_dt$
          patient_id
      ),
    cluster_package_available =
      CLUSTER_PACKAGE_AVAILABLE
  ),
  file.path(
    DIR_CLUSTER,
    "02_K_selection_decision.tsv"
  )
)

final_km <- kmeans_fits[[as.character(
  K_SELECTED
)]]

centers_hellinger <- final_km$
  centers


# ==================================================================================================
# 08. Assign all 2K/5K cells at 50 and 100 um to 2K centroids
# ==================================================================================================

message(
  "[08] Assigning 2K/5K local neighborhoods to the 2K niche centroids..."
)

eligible_all <- local_dt[
  neighbor_count >=
    MIN_LOCAL_NEIGHBORS
]

X_all_raw <- as.matrix(
  eligible_all[
    ,
    ..fraction_cols
  ]
)

X_all <- sqrt(
  pmax(
    X_all_raw,
    0
  )
)

eligible_all[
  ,
  niche_cluster :=
    nearest_centroid(
      X_all,
      centers_hellinger
    )
]

# Centroid labels are generated from 2K 50-um observed raw fractions.
centroid_raw <- eligible_all[
  panel_source ==
    "2K" &
  radius_um ==
    PRIMARY_RADIUS_UM,
  lapply(
    .SD,
    mean,
    na.rm = TRUE
  ),
  by =
    niche_cluster,
  .SDcols =
    fraction_cols
]

setorder(
  centroid_raw,
  niche_cluster
)

niche_label_rows <- list()
nli <- 0L

for (
  ii in seq_len(
    nrow(
      centroid_raw
    )
  )
) {
  row_now <- centroid_raw[
    ii
  ]

  vals <- as.numeric(
    row_now[
      ,
      ..fraction_cols
    ]
  )

  names(
    vals
  ) <- BROAD_CLASSES

  ord <- order(
    vals,
    decreasing = TRUE
  )

  top1 <- names(
    vals
  )[
    ord[[1L]]
  ]

  top2 <- names(
    vals
  )[
    ord[[2L]]
  ]

  f1 <- vals[
    ord[[1L]]
  ]

  f2 <- vals[
    ord[[2L]]
  ]

  descriptive <- if (
    f1 >=
      0.55
  ) {
    paste0(
      top1,
      "_dominant"
    )
  } else if (
    f2 >=
      0.18
  ) {
    paste0(
      top1,
      "_",
      top2,
      "_mixed"
    )
  } else {
    paste0(
      top1,
      "_enriched"
    )
  }

  nli <- nli + 1L

  niche_label_rows[[nli]] <- data.table(
    niche_cluster =
      row_now$
        niche_cluster[[1L]],
    dominant_class =
      top1,
    second_class =
      top2,
    dominant_fraction =
      f1,
    second_fraction =
      f2,
    niche_label =
      paste0(
        sprintf(
          "Niche%02d",
          row_now$
            niche_cluster[[1L]]
        ),
        "__",
        descriptive
      )
  )
}

niche_labels <- rbindlist(
  niche_label_rows,
  use.names = TRUE,
  fill = TRUE
)

eligible_all <- merge(
  eligible_all,
  niche_labels,
  by =
    "niche_cluster",
  all.x =
    TRUE,
  sort =
    FALSE
)

centroid_raw <- merge(
  centroid_raw,
  niche_labels,
  by =
    "niche_cluster",
  all.x =
    TRUE,
  sort =
    FALSE
)

centroid_hellinger_dt <- as.data.table(
  centers_hellinger
)

setnames(
  centroid_hellinger_dt,
  fraction_cols
)

centroid_hellinger_dt[
  ,
  niche_cluster :=
    seq_len(
      .N
    )
]

centroid_hellinger_dt <- merge(
  centroid_hellinger_dt,
  niche_labels,
  by =
    "niche_cluster",
  all.x =
    TRUE,
  sort =
    FALSE
)

safe_fwrite(
  centroid_raw,
  file.path(
    DIR_CLUSTER,
    "03_2K_50um_niche_centroid_raw_composition.tsv"
  )
)

safe_fwrite(
  centroid_hellinger_dt,
  file.path(
    DIR_CLUSTER,
    "04_2K_50um_niche_centroid_hellinger.tsv"
  )
)

ASSIGNMENT_PATH <- file.path(
  DIR_CLUSTER,
  "05_all_cell_niche_assignments.tsv.gz"
)

fwrite(
  eligible_all[
    ,
    .(
      panel_source,
      patient_id,
      group4,
      core_id,
      raw_cell_id,
      seurat_cell_id,
      focal_class,
      distance_zone,
      fine_distance_bin,
      radius_um,
      neighbor_count,
      niche_cluster,
      niche_label
    )
  ],
  ASSIGNMENT_PATH,
  sep = "\t",
  na = "NA",
  quote = FALSE,
  compress =
    "gzip"
)


# ==================================================================================================
# 09. Patient-level niche frequency / group contrasts
# ==================================================================================================

message(
  "[09] Testing patient-level niche abundance..."
)

frequency_observed <- eligible_all[
  ,
  .(
    niche_cells =
      .N
  ),
  by = .(
    panel_source,
    patient_id,
    group4,
    radius_um,
    niche_cluster,
    niche_label
  )
]

frequency_total <- eligible_all[
  ,
  .(
    total_eligible_cells =
      .N
  ),
  by = .(
    panel_source,
    patient_id,
    group4,
    radius_um
  )
]

frequency_grid_left <- frequency_total[
  ,
  .(
    panel_source,
    patient_id,
    group4,
    radius_um,
    total_eligible_cells
  )
]

frequency_grid_right <- niche_labels[
  ,
  .(
    niche_cluster,
    niche_label
  )
]

frequency_grid_left[
  ,
  cross_key :=
    1L
]

frequency_grid_right[
  ,
  cross_key :=
    1L
]

frequency_grid <- merge(
  frequency_grid_left,
  frequency_grid_right,
  by =
    "cross_key",
  allow.cartesian =
    TRUE,
  sort =
    FALSE
)

frequency_grid[
  ,
  cross_key :=
    NULL
]

rm(
  frequency_grid_left,
  frequency_grid_right
)

frequency <- merge(
  frequency_grid,
  frequency_observed,
  by = c(
    "panel_source",
    "patient_id",
    "group4",
    "radius_um",
    "niche_cluster",
    "niche_label"
  ),
  all.x =
    TRUE,
  sort =
    FALSE
)

frequency[
  is.na(
    niche_cells
  ),
  niche_cells :=
    0L
]

frequency[
  ,
  niche_fraction :=
    niche_cells /
    total_eligible_cells
]

frequency[
  ,
  niche_logit_fraction :=
    qlogis(
      (
        niche_cells +
          0.5
      ) /
        (
          total_eligible_cells +
            1
        )
    )
]

safe_fwrite(
  frequency,
  file.path(
    DIR_FREQ,
    "01_patient_niche_frequency.tsv"
  )
)

frequency_stat_rows <- list()
fsi <- 0L

for (
  panel_now in
  PANELS
) {
  for (
    radius_now in
    RADII_UM
  ) {
    for (
      niche_now in
      niche_labels$
        niche_label
    ) {
      x <- frequency[
        panel_source ==
          panel_now &
        radius_um ==
          radius_now &
        niche_label ==
          niche_now
      ]

      rr <- run_group_contrasts(
        x,
        "niche_logit_fraction",
        paste(
          panel_now,
          paste0(
            radius_now,
            "um"
          ),
          niche_now,
          sep = "__"
        )
      )

      if (
        nrow(
          rr
        ) ==
          0L
      ) {
        next
      }

      rr[
        ,
        `:=`(
          panel_source =
            panel_now,
          radius_um =
            radius_now,
          niche_label =
            niche_now
        )
      ]

      fsi <- fsi + 1L

      frequency_stat_rows[[fsi]] <-
        rr
    }
  }
}

frequency_stats <- if (
  length(
    frequency_stat_rows
  ) >
    0L
) {
  rbindlist(
    frequency_stat_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    frequency_stats
  ) >
    0L
) {
  frequency_stats[
    ,
    FDR_niche_frequency :=
      p.adjust(
        P.Value,
        method =
          "BH"
      ),
    by = .(
      panel_source,
      radius_um,
      contrast
    )
  ]
}

safe_fwrite(
  frequency_stats,
  file.path(
    DIR_STATS,
    "01_niche_frequency_group_contrasts.tsv"
  )
)


# ==================================================================================================
# 10. Niche x TLS-edge distance relationship
# ==================================================================================================

message(
  "[10] Mapping data-driven niches back onto the independent TLS-distance axis..."
)

niche_distance_observed <- eligible_all[
  radius_um ==
    PRIMARY_RADIUS_UM &
  !is.na(
    fine_distance_bin
  ),
  .(
    cells =
      .N
  ),
  by = .(
    panel_source,
    patient_id,
    group4,
    niche_label,
    fine_distance_bin
  )
]

distance_totals <- eligible_all[
  radius_um ==
    PRIMARY_RADIUS_UM &
  !is.na(
    fine_distance_bin
  ),
  .(
    total_cells =
      .N
  ),
  by = .(
    panel_source,
    patient_id,
    group4,
    fine_distance_bin
  )
]

niche_distance_grid_left <- copy(
  distance_totals
)

niche_distance_grid_right <- niche_labels[
  ,
  .(
    niche_label
  )
]

niche_distance_grid_left[
  ,
  cross_key :=
    1L
]

niche_distance_grid_right[
  ,
  cross_key :=
    1L
]

niche_distance_grid <- merge(
  niche_distance_grid_left,
  niche_distance_grid_right,
  by =
    "cross_key",
  allow.cartesian =
    TRUE,
  sort =
    FALSE
)

niche_distance_grid[
  ,
  cross_key :=
    NULL
]

rm(
  niche_distance_grid_left,
  niche_distance_grid_right
)

niche_distance <- merge(
  niche_distance_grid,
  niche_distance_observed,
  by = c(
    "panel_source",
    "patient_id",
    "group4",
    "fine_distance_bin",
    "niche_label"
  ),
  all.x =
    TRUE,
  sort =
    FALSE
)

niche_distance[
  is.na(
    cells
  ),
  cells :=
    0L
]

niche_distance[
  ,
  fraction_of_bin :=
    cells /
    total_cells
]

safe_fwrite(
  niche_distance,
  file.path(
    DIR_FREQ,
    "02_patient_niche_by_fine_distance.tsv"
  )
)

niche_distance_summary <- niche_distance[
  ,
  .(
    mean_fraction_of_bin =
      mean(
        fraction_of_bin
      ),
    median_fraction_of_bin =
      median(
        fraction_of_bin
      ),
    n_patients =
      .N
  ),
  by = .(
    panel_source,
    niche_label,
    fine_distance_bin
  )
]

safe_fwrite(
  niche_distance_summary,
  file.path(
    DIR_FREQ,
    "03_niche_distance_summary.tsv"
  )
)


# ==================================================================================================
# 11. Niche 50-vs-100um sensitivity
# ==================================================================================================

message(
  "[11] Testing 50-vs-100um niche assignment sensitivity..."
)

assignment50 <- eligible_all[
  radius_um ==
    PRIMARY_RADIUS_UM,
  .(
    panel_source,
    patient_id,
    seurat_cell_id,
    niche_50um =
      niche_label
  )
]

assignment100 <- eligible_all[
  radius_um ==
    SENSITIVITY_RADIUS_UM,
  .(
    panel_source,
    patient_id,
    seurat_cell_id,
    niche_100um =
      niche_label
  )
]

radius_match <- merge(
  assignment50,
  assignment100,
  by = c(
    "panel_source",
    "patient_id",
    "seurat_cell_id"
  ),
  all =
    FALSE,
  sort =
    FALSE
)

radius_match[
  ,
  same_niche :=
    niche_50um ==
    niche_100um
]

radius_summary <- radius_match[
  ,
  .(
    cells =
      .N,
    same_niche_fraction =
      mean(
        same_niche
      )
  ),
  by = .(
    panel_source,
    patient_id
  )
]

safe_fwrite(
  radius_summary,
  file.path(
    DIR_PANEL,
    "01_50_vs_100um_assignment_sensitivity.tsv"
  )
)

safe_fwrite(
  radius_match[
    ,
    .N,
    by = .(
      panel_source,
      niche_50um,
      niche_100um
    )
  ],
  file.path(
    DIR_PANEL,
    "02_50_vs_100um_niche_transition_matrix.tsv"
  )
)


# ==================================================================================================
# 12. 2K/5K same-patient niche-frequency reproducibility
# ==================================================================================================

message(
  "[12] Testing 2K/5K niche-frequency reproducibility..."
)

frequency50 <- frequency[
  radius_um ==
    PRIMARY_RADIUS_UM
]

frequency_cor_rows <- list()
fci <- 0L

for (
  niche_now in
  niche_labels$
    niche_label
) {
  x2 <- frequency50[
    panel_source ==
      "2K" &
    niche_label ==
      niche_now,
    .(
      patient_id,
      fraction_2K =
        niche_fraction
    )
  ]

  x5 <- frequency50[
    panel_source ==
      "5K" &
    niche_label ==
      niche_now,
    .(
      patient_id,
      fraction_5K =
        niche_fraction
    )
  ]

  mm <- merge(
    x2,
    x5,
    by =
      "patient_id",
    all =
      FALSE,
    sort =
      FALSE
  )

  rr <- spearman_result(
    mm$
      fraction_2K,
    mm$
      fraction_5K
  )

  fci <- fci + 1L

  frequency_cor_rows[[fci]] <- data.table(
    niche_label =
      niche_now,
    n =
      as.integer(
        rr[["n"]]
      ),
    Spearman_rho =
      as.numeric(
        rr[["rho"]]
      ),
    P.Value =
      as.numeric(
        rr[["P"]]
      )
  )
}

frequency_cor <- rbindlist(
  frequency_cor_rows,
  use.names = TRUE,
  fill = TRUE
)

frequency_cor[
  ,
  FDR :=
    p.adjust(
      P.Value,
      method =
        "BH"
    )
]

safe_fwrite(
  frequency_cor,
  file.path(
    DIR_PANEL,
    "03_niche_frequency_2K_5K_reproducibility.tsv"
  )
)


# ==================================================================================================
# 13. Niche-resolved patient pseudobulk state analysis
# ==================================================================================================

message(
  "[13] Building niche-resolved patient pseudobulk cell states..."
)

assignment50_full <- eligible_all[
  radius_um ==
    PRIMARY_RADIUS_UM,
  .(
    panel_source,
    patient_id,
    seurat_cell_id,
    niche_label
  )
]

state_rows <- list()
sti <- 0L
state_gene_audit_rows <- list()
sgi <- 0L
state_pb_audit_rows <- list()
spi <- 0L

for (
  panel_now in
  PANELS
) {
  message(
    "  - niche-state panel ",
    panel_now
  )

  obj <- readRDS(
    if (
      panel_now ==
        "2K"
    ) {
      RDS_2K
    } else {
      RDS_5K
    }
  )

  meta <- extract_metadata(
    obj,
    panel_now
  )

  count_info <- extract_counts(
    obj,
    panel_now
  )

  counts <- count_info$
    matrix

  # Use the already validated final-identity map and primary 50um assignment.
  map_now <- mapped_all[
    panel_source ==
      panel_now
  ]

  map_now <- merge(
    map_now,
    assignment50_full[
      panel_source ==
        panel_now,
      .(
        patient_id,
        seurat_cell_id,
        niche_label
      )
    ],
    by = c(
      "patient_id",
      "seurat_cell_id"
    ),
    all =
      FALSE,
    sort =
      FALSE
  )

  if (
    nrow(
      map_now
    ) ==
      0L
  ) {
    rm(
      obj,
      meta,
      counts
    )

    gc(
      verbose = FALSE
    )

    next
  }

  count_idx <- match(
    map_now$
      seurat_cell_id,
    colnames(
      counts
    )
  )

  if (
    any(
      is.na(
        count_idx
      )
    )
  ) {
    stop(
      panel_now,
      " niche-assigned cell missing from counts matrix.",
      call. = FALSE
    )
  }

  counts <- counts[
    ,
    count_idx,
    drop = FALSE
  ]

  colnames(
    counts
  ) <- map_now$
    seurat_cell_id

  for (
    subset_now in
    STATE_SUBSETS
  ) {
    flag <- get_subset_flag(
      map_now,
      subset_now
    )

    sub_meta <- map_now[
      which(
        flag
      )
    ]

    if (
      nrow(
        sub_meta
      ) <
        MIN_CELLS_BY_SUBSET[[subset_now]]
    ) {
      next
    }

    idx <- match(
      sub_meta$
        seurat_cell_id,
      colnames(
        counts
      )
    )

    sub_counts <- counts[
      ,
      idx,
      drop = FALSE
    ]

    sub_meta[
      ,
      sample_id :=
        paste(
          patient_id,
          niche_label,
          sep = "__"
        )
    ]

    sample_factor <- factor(
      sub_meta$
        sample_id,
      levels =
        unique(
          sub_meta$
            sample_id
        )
    )

    agg <- sparse.model.matrix(
      ~ 0 +
        sample_factor
    )

    colnames(
      agg
    ) <- levels(
      sample_factor
    )

    pb_counts <- sub_counts %*%
      agg

    colnames(
      pb_counts
    ) <- levels(
      sample_factor
    )

    cell_counts <- sub_meta[
      ,
      .(
        cell_count =
          .N
      ),
      by =
        sample_id
    ]

    sample_meta <- unique(
      sub_meta[
        ,
        .(
          sample_id,
          patient_id,
          group4,
          niche_label
        )
      ]
    )

    sample_meta <- merge(
      sample_meta,
      cell_counts,
      by =
        "sample_id",
      all.x =
        TRUE,
      sort =
        FALSE
    )

    sample_meta <- sample_meta[
      match(
        colnames(
          pb_counts
        ),
        sample_id
      )
    ]

    spi <- spi + 1L

    state_pb_audit_rows[[spi]] <- data.table(
      panel_source =
        panel_now,
      analysis_subset =
        subset_now,
      cells =
        nrow(
          sub_meta
        ),
      pseudobulk_samples =
        ncol(
          pb_counts
        ),
      patients =
        uniqueN(
          sample_meta$
            patient_id
        ),
      niches =
        uniqueN(
          sample_meta$
            niche_label
        )
    )

    y <- DGEList(
      counts =
        pb_counts
    )

    keep_gene <- rowSums(
      cpm(
        y
      ) >=
        MIN_CPM
    ) >=
      MIN_SAMPLES_GENE

    y <- y[
      keep_gene,
      ,
      keep.lib.sizes =
        FALSE
    ]

    y <- calcNormFactors(
      y
    )

    logcpm <- cpm(
      y,
      log =
        TRUE,
      prior.count =
        0.5
    )

    programs_now <- PROGRAM_SPECS[
      analysis_subset ==
        subset_now,
      program
    ]

    for (
      program_now in
      programs_now
    ) {
      requested <- PROGRAM_GENES[[program_now]]

      available <- intersect(
        requested,
        rownames(
          logcpm
        )
      )

      minimum_gene_count <- if (
        program_now ==
          "PDACC_metabolic_3gene"
      ) {
        3L
      } else {
        2L
      }

      sgi <- sgi + 1L

      state_gene_audit_rows[[sgi]] <- data.table(
        panel_source =
          panel_now,
        analysis_subset =
          subset_now,
        program =
          program_now,
        requested_gene_n =
          length(
            requested
          ),
        available_gene_n =
          length(
            available
          ),
        available_genes =
          paste(
            available,
            collapse = ";"
          ),
        eligible =
          length(
            available
          ) >=
          minimum_gene_count
      )

      if (
        length(
          available
        ) <
          minimum_gene_count
      ) {
        next
      }

      z <- t(
        scale(
          t(
            logcpm[
              available,
              ,
              drop = FALSE
            ]
          )
        )
      )

      z[
        !is.finite(
          z
        )
      ] <- 0

      score <- colMeans(
        z,
        na.rm =
          TRUE
      )

      values <- copy(
        sample_meta
      )

      values[
        ,
        `:=`(
          panel_source =
            panel_now,
          analysis_subset =
            subset_now,
          program =
            program_now,
          program_score =
            score[
              match(
                sample_id,
                names(
                  score
                )
              )
            ],
          available_gene_n =
            length(
              available
            ),
          available_genes =
            paste(
              available,
              collapse = ";"
            )
        )
      ]

      sti <- sti + 1L

      state_rows[[sti]] <-
        values
    }

    rm(
      sub_counts,
      agg,
      pb_counts,
      y,
      logcpm
    )

    gc(
      verbose = FALSE
    )
  }

  rm(
    obj,
    meta,
    counts
  )

  gc(
    verbose = FALSE
  )
}

state_values <- if (
  length(
    state_rows
  ) >
    0L
) {
  rbindlist(
    state_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

state_gene_audit <- if (
  length(
    state_gene_audit_rows
  ) >
    0L
) {
  rbindlist(
    state_gene_audit_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

state_pb_audit <- if (
  length(
    state_pb_audit_rows
  ) >
    0L
) {
  rbindlist(
    state_pb_audit_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

safe_fwrite(
  state_values,
  file.path(
    DIR_STATE,
    "01_patient_niche_program_scores.tsv"
  )
)

safe_fwrite(
  state_gene_audit,
  file.path(
    DIR_AUDIT,
    "06_niche_state_gene_availability.tsv"
  )
)

safe_fwrite(
  state_pb_audit,
  file.path(
    DIR_AUDIT,
    "07_niche_state_pseudobulk_audit.tsv"
  )
)


# ==================================================================================================
# 14. Group contrasts within niche-state programs
# ==================================================================================================

message(
  "[14] Testing ABO/treatment contrasts within each niche-state program..."
)

state_stat_rows <- list()
ssi <- 0L

if (
  nrow(
    state_values
  ) >
    0L
) {
  for (
    panel_now in
    PANELS
  ) {
    for (
      niche_now in
      niche_labels$
        niche_label
    ) {
      for (
        program_now in
        unique(
          state_values$
            program
        )
      ) {
        x <- state_values[
          panel_source ==
            panel_now &
          niche_label ==
            niche_now &
          program ==
            program_now &
          cell_count >=
            MIN_CELLS_BY_SUBSET[
              analysis_subset
            ]
        ]

        rr <- run_group_contrasts(
          x,
          "program_score",
          paste(
            panel_now,
            niche_now,
            program_now,
            sep = "__"
          )
        )

        if (
          nrow(
            rr
          ) ==
            0L
        ) {
          next
        }

        rr[
          ,
          `:=`(
            panel_source =
              panel_now,
            niche_label =
              niche_now,
            program =
              program_now
          )
        ]

        ssi <- ssi + 1L

        state_stat_rows[[ssi]] <-
          rr
      }
    }
  }
}

state_stats <- if (
  length(
    state_stat_rows
  ) >
    0L
) {
  rbindlist(
    state_stat_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    state_stats
  ) >
    0L
) {
  state_stats[
    ,
    FDR_niche_state :=
      p.adjust(
        P.Value,
        method =
          "BH"
      ),
    by = .(
      panel_source,
      contrast
    )
  ]
}

safe_fwrite(
  state_stats,
  file.path(
    DIR_STATS,
    "02_niche_state_group_contrasts.tsv"
  )
)


# ==================================================================================================
# 15. Niche-state descriptive profile / 2K-5K reproducibility
# ==================================================================================================

message(
  "[15] Building niche-state profiles and 2K/5K reproducibility..."
)

state_summary <- if (
  nrow(
    state_values
  ) >
    0L
) {
  state_values[
    is.finite(
      program_score
    ),
    .(
      n =
        .N,
      mean_score =
        mean(
          program_score
        ),
      median_score =
        median(
          program_score
        )
    ),
    by = .(
      panel_source,
      niche_label,
      program
    )
  ]
} else {
  data.table()
}

safe_fwrite(
  state_summary,
  file.path(
    DIR_STATE,
    "02_niche_program_profile_summary.tsv"
  )
)

state_cor_rows <- list()
sci <- 0L

if (
  nrow(
    state_values
  ) >
    0L
) {
  combinations <- unique(
    state_values[
      ,
      .(
        niche_label,
        program
      )
    ]
  )

  for (
    ii in seq_len(
      nrow(
        combinations
      )
    )
  ) {
    niche_now <- combinations$
      niche_label[[ii]]

    program_now <- combinations$
      program[[ii]]

    x2 <- state_values[
      panel_source ==
        "2K" &
      niche_label ==
        niche_now &
      program ==
        program_now,
      .(
        patient_id,
        score_2K =
          program_score
      )
    ]

    x5 <- state_values[
      panel_source ==
        "5K" &
      niche_label ==
        niche_now &
      program ==
        program_now,
      .(
        patient_id,
        score_5K =
          program_score
      )
    ]

    mm <- merge(
      x2,
      x5,
      by =
        "patient_id",
      all =
        FALSE,
      sort =
        FALSE
    )

    rr <- spearman_result(
      mm$
        score_2K,
      mm$
        score_5K
    )

    sci <- sci + 1L

    state_cor_rows[[sci]] <- data.table(
      niche_label =
        niche_now,
      program =
        program_now,
      n =
        as.integer(
          rr[["n"]]
        ),
      Spearman_rho =
        as.numeric(
          rr[["rho"]]
        ),
      P.Value =
        as.numeric(
          rr[["P"]]
        )
    )
  }
}

state_cor <- if (
  length(
    state_cor_rows
  ) >
    0L
) {
  rbindlist(
    state_cor_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    state_cor
  ) >
    0L
) {
  state_cor[
    ,
    FDR :=
      p.adjust(
        P.Value,
        method =
          "BH"
      )
  ]
}

safe_fwrite(
  state_cor,
  file.path(
    DIR_PANEL,
    "04_niche_state_2K_5K_reproducibility.tsv"
  )
)


# ==================================================================================================
# 16. Figure data / PDFs
# ==================================================================================================

message(
  "[16] Building niche Figure bridge..."
)

centroid_plot <- melt(
  centroid_raw,
  id.vars = c(
    "niche_cluster",
    "dominant_class",
    "second_class",
    "dominant_fraction",
    "second_fraction",
    "niche_label"
  ),
  measure.vars =
    fraction_cols,
  variable.name =
    "cell_class",
  value.name =
    "mean_fraction"
)

centroid_plot[
  ,
  cell_class :=
    sub(
      "^frac_",
      "",
      cell_class
    )
]

safe_fwrite(
  centroid_plot,
  file.path(
    DIR_FIGDATA,
    "01_niche_centroid_composition.tsv"
  )
)

frequency_summary <- frequency[
  radius_um ==
    PRIMARY_RADIUS_UM,
  .(
    mean_fraction =
      mean(
        niche_fraction
      ),
    median_fraction =
      median(
        niche_fraction
      )
  ),
  by = .(
    panel_source,
    group4,
    niche_label
  )
]

safe_fwrite(
  frequency_summary,
  file.path(
    DIR_FIGDATA,
    "02_group_niche_frequency.tsv"
  )
)

safe_fwrite(
  niche_distance_summary,
  file.path(
    DIR_FIGDATA,
    "03_niche_vs_TLS_distance.tsv"
  )
)

safe_fwrite(
  state_summary,
  file.path(
    DIR_FIGDATA,
    "04_niche_state_profiles.tsv"
  )
)

# Centroid composition heatmap.
if (
  nrow(
    centroid_plot
  ) >
    0L
) {
  p_centroid <- ggplot(
    centroid_plot,
    aes(
      x =
        cell_class,
      y =
        niche_label,
      fill =
        mean_fraction
    )
  ) +
    geom_tile() +
    theme_bw(
      base_size =
        8
    ) +
    theme(
      axis.text.x =
        element_text(
          angle =
            45,
          hjust =
            1
        )
    ) +
    labs(
      title =
        "2K-derived 50um local niche centroids",
      subtitle =
        "TLS distance was not used for clustering",
      x =
        NULL,
      y =
        NULL,
      fill =
        "Local fraction"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "01_2K_50um_niche_centroid_heatmap.pdf"
    ),
    plot =
      p_centroid,
    width =
      8,
    height =
      max(
        4.5,
        0.6 *
          K_SELECTED +
          2
      )
  )
}

# Niche x radial distance.
if (
  nrow(
    niche_distance_summary
  ) >
    0L
) {
  p_distance <- ggplot(
    niche_distance_summary[
      panel_source ==
        "2K"
    ],
    aes(
      x =
        factor(
          fine_distance_bin,
          levels =
            FINE_BIN_LEVELS
        ),
      y =
        mean_fraction_of_bin,
      group =
        niche_label,
      shape =
        niche_label
    )
  ) +
    geom_line() +
    geom_point(
      size =
        1.8
    ) +
    theme_bw(
      base_size =
        8
    ) +
    theme(
      axis.text.x =
        element_text(
          angle =
            45,
          hjust =
            1
        )
    ) +
    labs(
      title =
        "2K data-driven niches mapped onto TLS-edge distance",
      subtitle =
        "Distance is used only after niche classification",
      x =
        "TLS-edge distance",
      y =
        "Mean niche fraction within bin",
      shape =
        "Niche"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "02_2K_niches_across_TLS_distance.pdf"
    ),
    plot =
      p_distance,
    width =
      9,
    height =
      6
  )
}

# Group niche frequency.
if (
  nrow(
    frequency_summary
  ) >
    0L
) {
  p_freq <- ggplot(
    frequency_summary[
      panel_source ==
        "2K"
    ],
    aes(
      x =
        group4,
      y =
        mean_fraction,
      group =
        niche_label,
      shape =
        niche_label
    )
  ) +
    geom_line() +
    geom_point(
      size =
        2
    ) +
    theme_bw(
      base_size =
        8
    ) +
    theme(
      axis.text.x =
        element_text(
          angle =
            45,
          hjust =
            1
        )
    ) +
    labs(
      title =
        "2K patient local-niche frequency by ABO/treatment context",
      x =
        NULL,
      y =
        "Mean patient niche fraction",
      shape =
        "Niche"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "03_2K_group_niche_frequency.pdf"
    ),
    plot =
      p_freq,
    width =
      9,
    height =
      6
  )
}

# Niche-state heatmap.
if (
  nrow(
    state_summary
  ) >
    0L
) {
  p_state <- ggplot(
    state_summary[
      panel_source ==
        "2K"
    ],
    aes(
      x =
        niche_label,
      y =
        program,
      fill =
        mean_score
    )
  ) +
    geom_tile() +
    theme_bw(
      base_size =
        7
    ) +
    theme(
      axis.text.x =
        element_text(
          angle =
            60,
          hjust =
            1
        )
    ) +
    labs(
      title =
        "2K cell-state programs across data-driven local niches",
      x =
        NULL,
      y =
        NULL,
      fill =
        "Mean score"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "04_2K_niche_state_heatmap.pdf"
    ),
    plot =
      p_state,
    width =
      10,
    height =
      7
  )
}


# ==================================================================================================
# 17. Main summaries
# ==================================================================================================

message(
  "[17] Building R08-F summary tables..."
)

frequency_summary_main <- frequency_stats[
  panel_source ==
    "2K" &
  radius_um ==
    PRIMARY_RADIUS_UM
][
  order(
    contrast,
    FDR_niche_frequency,
    P.Value
  )
]

frequency_summary_main <- merge(
  frequency_summary_main,
  frequency_cor[
    ,
    .(
      niche_label,
      patient_2K_5K_n =
        n,
      patient_2K_5K_rho =
        Spearman_rho,
      patient_2K_5K_P =
        P.Value,
      patient_2K_5K_FDR =
        FDR
    )
  ],
  by =
    "niche_label",
  all.x =
    TRUE,
  sort =
    FALSE
)

safe_fwrite(
  frequency_summary_main,
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_NICHE_FREQUENCY.tsv"
  )
)

state_summary_main <- if (
  nrow(
    state_stats
  ) >
    0L
) {
  state_stats[
    panel_source ==
      "2K"
  ][
    order(
      contrast,
      FDR_niche_state,
      P.Value
    )
  ]
} else {
  data.table()
}

if (
  nrow(
    state_summary_main
  ) >
    0L &&
    nrow(
      state_cor
    ) >
    0L
) {
  state_summary_main <- merge(
    state_summary_main,
    state_cor[
      ,
      .(
        niche_label,
        program,
        patient_2K_5K_n =
          n,
        patient_2K_5K_rho =
          Spearman_rho,
        patient_2K_5K_P =
          P.Value,
        patient_2K_5K_FDR =
          FDR
      )
    ],
    by = c(
      "niche_label",
      "program"
    ),
    all.x =
      TRUE,
    sort =
      FALSE
  )
}

safe_fwrite(
  state_summary_main,
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_NICHE_STATE.tsv"
  )
)


# ==================================================================================================
# 18. README / completion
# ==================================================================================================

readme_lines <- c(
  "PRJ-2 R08-F Cell-centric local neighborhood / niche classification",
  "=================================================================",
  "",
  paste0(
    "Run ID: ",
    RUN_ID
  ),
  "",
  "PRIMARY LOCAL NEIGHBORHOOD",
  "--------------------------",
  paste0(
    PRIMARY_RADIUS_UM,
    " um"
  ),
  "",
  "SENSITIVITY",
  "-----------",
  paste0(
    SENSITIVITY_RADIUS_UM,
    " um"
  ),
  "",
  "NICHE DEFINITION",
  "----------------",
  paste0(
    "Selected K = ",
    K_SELECTED,
    " by ",
    K_SELECTION_METHOD
  ),
  "2K 50-um Hellinger-transformed broad-cell composition.",
  "Patient-balanced training sample.",
  "5K assigned to the same 2K-derived centroids.",
  "TLS-edge distance was not used for clustering.",
  "",
  "BROAD CLASSES",
  "-------------",
  paste(
    BROAD_CLASSES,
    collapse =
      " / "
  ),
  "",
  "INTERPRETATION",
  "--------------",
  "Niche identity = local composition, not molecular signaling.",
  "Patient is the biological replicate.",
  "2K is primary; 5K is different-Z support.",
  "",
  "KEY OUTPUTS",
  "-----------",
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_NICHE_FREQUENCY.tsv"
  ),
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_NICHE_STATE.tsv"
  ),
  file.path(
    DIR_CLUSTER,
    "03_2K_50um_niche_centroid_raw_composition.tsv"
  ),
  file.path(
    DIR_CLUSTER,
    "05_all_cell_niche_assignments.tsv.gz"
  ),
  file.path(
    DIR_FREQ,
    "01_patient_niche_frequency.tsv"
  ),
  file.path(
    DIR_FREQ,
    "03_niche_distance_summary.tsv"
  ),
  file.path(
    DIR_STATE,
    "01_patient_niche_program_scores.tsv"
  ),
  file.path(
    DIR_PANEL,
    "03_niche_frequency_2K_5K_reproducibility.tsv"
  ),
  file.path(
    DIR_PANEL,
    "04_niche_state_2K_5K_reproducibility.tsv"
  ),
  file.path(
    DIR_FIG,
    "01_2K_50um_niche_centroid_heatmap.pdf"
  ),
  file.path(
    DIR_FIG,
    "02_2K_niches_across_TLS_distance.pdf"
  ),
  file.path(
    DIR_FIG,
    "04_2K_niche_state_heatmap.pdf"
  )
)

writeLines(
  readme_lines,
  file.path(
    OUTPUT_ROOT,
    "00_README.txt"
  )
)

capture.output(
  sessionInfo(),
  file =
    file.path(
      DIR_AUDIT,
      "08_sessionInfo.txt"
    )
)

if (
  file.exists(
    SCRIPT_PATH
  )
) {
  file.copy(
    SCRIPT_PATH,
    file.path(
      DIR_CODE,
      basename(
        SCRIPT_PATH
      )
    ),
    overwrite =
      TRUE
  )
}

writeLines(
  c(
    "PRJ-2 R08-F local neighborhood / niche classification completed.",
    paste0(
      "Run ID: ",
      RUN_ID
    ),
    paste0(
      "Output root: ",
      OUTPUT_ROOT
    ),
    "",
    "Please ZIP the entire output folder."
  ),
  file.path(
    OUTPUT_ROOT,
    "99_COMPLETION.txt"
  )
)

message("\n============================================================")
message("PRJ-2 R08-F local neighborhood / niche classification completed")
message("============================================================")
message(
  "Selected K: ",
  K_SELECTED,
  " (",
  K_SELECTION_METHOD,
  ")"
)
message(
  "Output root:\n",
  OUTPUT_ROOT
)
message("\nPlease return the entire output ZIP.")
