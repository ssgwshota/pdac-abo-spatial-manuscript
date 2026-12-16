suppressPackageStartupMessages(library(data.table))
# ROI correction 2026-09-13: source-selected TLS, reference ROI cells excluded.
# Distance = nearest original TLS-selected centroid within actual core; NOT polygon-edge distance.
# Original statistical definitions, cutoffs and patient-level contrasts retained.
# ==================================================================================================
# PRJ-2 | R08-E | Fine-distance radial TLS ecosystem
# Version: v1.0
#
# PURPOSE
#   Build the final radial TLS ecosystem representation using the continuous nearest-TLS-cell-centroid distance.
#
# FIXED FINE-DISTANCE AXIS
#   inside
#   0-25 um
#   25-50 um
#   50-100 um
#   100-150 um
#   150-200 um
#   >200 um
#
# PRIMARY / REPRESENTATIVE CELL-STATE PROGRAMS
#   B:
#     - B_AntigenPresentation
#     - B_GC_like
#   T:
#     - T_Proliferation
#     - T_CXCL13_Tfh_like
#     - T_Cytotoxicity
#   Plasma:
#     - Plasma_Differentiation
#   FDC_like:
#     - FDC_Chemokine
#   Endothelial:
#     - Endothelial_Adhesion
#   CAF:
#     - CAF_myCAF
#   Epithelial:
#     - Epithelial_Glycolysis
#   PDAC_classical:
#     - PDACC_metabolic_3gene (SLC2A1/HK2/PKM)
#
# ANALYSES
#   1. Patient x fine-distance-bin cell composition.
#   2. Patient pseudobulk expression for each cell subset x fine-distance bin.
#   3. Standardized program scores across the radial axis.
#   4. Fixed ABO/treatment contrasts within each fine-distance bin.
#   5. Paired inside-minus-0-25um "edge jump".
#   6. Patient-level continuous outside-TLS radial slope using median nearest-TLS-cell-centroid distance.
#   7. 2K/5K same-patient reproducibility by program/bin.
#   8. 2K/5K group-effect direction concordance.
#   9. Figure-bridge tables/PDFs for radial ecosystem display.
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
#   Program scores are descriptive standardized pseudobulk states.
#   Fine-distance profiles define spatial organization, not causal diffusion/signaling.
#
# EXECUTION
# source("/path/to/project/runs/20260907_Manuscripts/scripts/19_R08E_fine_distance_radial_ecosystem_v1.R")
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

SCRIPT_DIR <- file.path(
  MANUSCRIPT_ROOT,
  "scripts"
)

SCRIPT_PATH <- "/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0/scripts/19_R08E_fine_distance_radial_ecosystem_v1_ROI_v1.R"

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
  "19_R08E_fine_distance_radial_ecosystem",
  RUN_ID
)

DIR_AUDIT <- file.path(
  OUTPUT_ROOT,
  "00_audit"
)

DIR_COMP <- file.path(
  OUTPUT_ROOT,
  "01_finebin_composition"
)

DIR_PB <- file.path(
  OUTPUT_ROOT,
  "02_finebin_pseudobulk"
)

DIR_PROGRAM <- file.path(
  OUTPUT_ROOT,
  "03_finebin_programs"
)

DIR_STATS <- file.path(
  OUTPUT_ROOT,
  "04_group_statistics"
)

DIR_SLOPE <- file.path(
  OUTPUT_ROOT,
  "05_radial_slopes"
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
    DIR_COMP,
    DIR_PB,
    DIR_PROGRAM,
    DIR_STATS,
    DIR_SLOPE,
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
  dir.exists(
    OUTPUT_ROOT
  )
)


# ==================================================================================================
# 01. Fixed cohort / radial definitions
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

FINE_BIN_LEVELS <- c(
  "inside",
  "0-25",
  "25-50",
  "50-100",
  "100-150",
  "150-200",
  ">200"
)

FINE_BIN_ORDER <- setNames(
  seq_along(
    FINE_BIN_LEVELS
  ),
  FINE_BIN_LEVELS
)

FINE_BIN_MIDPOINT <- c(
  inside = NA_real_,
  "0-25" = 12.5,
  "25-50" = 37.5,
  "50-100" = 75,
  "100-150" = 125,
  "150-200" = 175,
  ">200" = 250
)

MIN_PATIENTS_PER_GROUP <- 2L

MIN_PATIENTS_CORRELATION <- 5L

MIN_PAIRED_PATIENTS <- 4L

MIN_OUTSIDE_BINS_FOR_SLOPE <- 3L

MIN_CPM <- 1

MIN_SAMPLES_GENE <- 2L

SUBSETS <- c(
  "B",
  "T",
  "Plasma",
  "FDC_like",
  "Endothelial",
  "CAF",
  "Epithelial",
  "PDAC_classical"
)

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

PRIMARY_FIGURE_PROGRAMS <- c(
  "B_AntigenPresentation",
  "T_Proliferation",
  "T_CXCL13_Tfh_like",
  "FDC_Chemokine",
  "Endothelial_Adhesion",
  "CAF_myCAF",
  "Epithelial_Glycolysis",
  "PDACC_metabolic_3gene"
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
    "Missing required packages: ",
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

options(width = 240)

set.seed(1L)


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
    "annotation_final_lineage"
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
      " final annotation metadata missing: ",
      paste(
        missing_required,
        collapse = ", "
      ),
      call. = FALSE
    )
  }

  out <- data.table(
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

  out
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

add_subset_flags <- function(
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
# 04. Read locked distance table and validate continuous distance
# ==================================================================================================

message(
  "[04] Reading locked TLS-distance table..."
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

candidate_rows <- list()
ci <- 0L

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

  ci <- ci + 1L

  candidate_rows[[ci]] <- data.table(
    column =
      cc,
    evaluated_cells =
      nrow(
        x
      ),
    zone_consistency =
      mean(
        expected_match
      )
  )
}

candidate_audit <- if (
  length(
    candidate_rows
  ) >
    0L
) {
  rbindlist(
    candidate_rows,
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
  candidate_audit,
  file.path(
    DIR_AUDIT,
    "01_continuous_distance_candidate_audit.tsv"
  )
)

if (
  nrow(
    candidate_audit
  ) ==
    0L ||
    candidate_audit$
      zone_consistency[[1L]] <
      0.95
) {
  stop(
    "No continuous TLS-distance column passed >=95% zone-consistency validation.",
    call. = FALSE
  )
}

DISTANCE_COL <- candidate_audit$
  column[[1L]]

safe_fwrite(
  data.table(
    selected_distance_column =
      DISTANCE_COL,
    zone_consistency =
      candidate_audit$
        zone_consistency[[1L]]
  ),
  file.path(
    DIR_AUDIT,
    "02_selected_continuous_distance.tsv"
  )
)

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
    continuous_distance_um =
      as.numeric(
        get(
          DISTANCE_COL
        )
      )
  )
]

distance_core <- distance_core[
  panel_source %in%
    PANELS &
    patient_id %in%
      PATIENT_MAP$
        patient_id &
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

distance_core[
  ,
  fine_distance_bin :=
    factor(
      fine_distance_bin,
      levels =
        FINE_BIN_LEVELS
    )
]

unassigned_finebin <- distance_core[
  is.na(
    fine_distance_bin
  )
]

safe_fwrite(
  unassigned_finebin[
    ,
    .(
      cells =
        .N
    ),
    by = .(
      panel_source,
      distance_zone
    )
  ],
  file.path(
    DIR_AUDIT,
    "03a_unassigned_fine_distance_cells.tsv"
  )
)

distance_core <- distance_core[
  !is.na(
    fine_distance_bin
  )
]

if (
  anyDuplicated(
    paste(
      distance_core$
        panel_source,
      distance_core$
        patient_id,
      distance_core$
        raw_cell_id,
      sep = "||"
    )
  ) >
      0L
) {
  stop(
    "Distance table panel+patient+raw_cell_id keys are duplicated.",
    call. = FALSE
  )
}

safe_fwrite(
  distance_core[
    ,
    .(
      cells =
        .N,
      patients =
        uniqueN(
          patient_id
        ),
      median_abs_distance_um =
        median(
          abs_distance_um,
          na.rm = TRUE
        )
    ),
    by = .(
      panel_source,
      fine_distance_bin
    )
  ],
  file.path(
    DIR_AUDIT,
    "03_fine_distance_bin_counts.tsv"
  )
)


# ==================================================================================================
# 05. Panel loop: mapping, composition, pseudobulk, programs
# ==================================================================================================

message(
  "[05] Building fine-distance patient pseudobulk programs..."
)

mapping_rows <- list()
composition_rows <- list()
program_rows <- list()
gene_availability_rows <- list()
pseudobulk_audit_rows <- list()

mai <- 0L
coi <- 0L
pri <- 0L
gai <- 0L
pai <- 0L

for (
  panel_now in
  PANELS
) {
  message(
    "  - panel ",
    panel_now
  )

  object_path <- if (
    panel_now ==
      "2K"
  ) {
    RDS_2K
  } else {
    RDS_5K
  }

  obj <- readRDS(
    object_path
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

  mai <- mai + 1L

  mapping_rows[[mai]] <- map_now[
    ,
    .(
      distance_cells =
        .N,
      mapped_ID =
        sum(
          !is.na(
            seurat_cell_id
          )
        ),
      mapping_fraction =
        mean(
          !is.na(
            seurat_cell_id
          )
        ),
      patients =
        uniqueN(
          patient_id
        )
    ),
    by =
      panel_source
  ]

  if (
    mean(
      !is.na(
        map_now$
          seurat_cell_id
      )
    ) <
      0.999
  ) {
    stop(
      panel_now,
      " distance-to-Xenium ID mapping <99.9%.",
      call. = FALSE
    )
  }

  map_now <- map_now[
    !is.na(
      seurat_cell_id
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
      " mapped final-identity cells missing from counts matrix.",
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

  map_now <- add_subset_flags(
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
      " invalid patient group mapping.",
      call. = FALSE
    )
  }

  # ----------------------------------------------------------------------------------------------
  # Cell composition
  # ----------------------------------------------------------------------------------------------

  composition_now <- map_now[
    ,
    .(
      cells =
        .N
    ),
    by = .(
      panel_source,
      patient_id,
      group4,
      fine_distance_bin,
      broad_class
    )
  ]

  total_now <- map_now[
    ,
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

  composition_now <- merge(
    composition_now,
    total_now,
    by = c(
      "panel_source",
      "patient_id",
      "group4",
      "fine_distance_bin"
    ),
    all.x =
      TRUE,
    sort =
      FALSE
  )

  composition_now[
    ,
    fraction :=
      cells /
      total_cells
  ]

  coi <- coi + 1L

  composition_rows[[coi]] <-
    composition_now

  # ----------------------------------------------------------------------------------------------
  # Subset pseudobulk and program scores
  # ----------------------------------------------------------------------------------------------

  for (
    subset_now in
    SUBSETS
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

    if (
      any(
        is.na(
          idx
        )
      )
    ) {
      stop(
        panel_now,
        "/",
        subset_now,
        " subset cell missing from aligned counts.",
        call. = FALSE
      )
    }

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
          as.character(
            fine_distance_bin
          ),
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
          .N,
        median_abs_distance_um =
          median(
            abs_distance_um,
            na.rm = TRUE
          )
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
          fine_distance_bin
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

    stopifnot(
      all(
        sample_meta$
          sample_id ==
        colnames(
          pb_counts
        )
      )
    )

    pai <- pai + 1L

    pseudobulk_audit_rows[[pai]] <- data.table(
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
      genes =
        nrow(
          pb_counts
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

    program_names <- PROGRAM_SPECS[
      analysis_subset ==
        subset_now,
      program
    ]

    for (
      program_now in
      program_names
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

      gai <- gai + 1L

      gene_availability_rows[[gai]] <- data.table(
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
        requested_genes =
          paste(
            requested,
            collapse = ";"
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

      pri <- pri + 1L

      program_rows[[pri]] <-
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
    counts,
    map_now
  )

  gc(
    verbose = FALSE
  )
}


# ==================================================================================================
# 06. Save mapped/pseudobulk/program base outputs
# ==================================================================================================

mapping_audit <- rbindlist(
  mapping_rows,
  use.names = TRUE,
  fill = TRUE
)

composition <- rbindlist(
  composition_rows,
  use.names = TRUE,
  fill = TRUE
)

program_values <- rbindlist(
  program_rows,
  use.names = TRUE,
  fill = TRUE
)

gene_availability <- rbindlist(
  gene_availability_rows,
  use.names = TRUE,
  fill = TRUE
)

pseudobulk_audit <- rbindlist(
  pseudobulk_audit_rows,
  use.names = TRUE,
  fill = TRUE
)

program_values[
  ,
  fine_distance_bin :=
    factor(
      as.character(
        fine_distance_bin
      ),
      levels =
        FINE_BIN_LEVELS
    )
]

program_values[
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

safe_fwrite(
  mapping_audit,
  file.path(
    DIR_AUDIT,
    "04_mapping_audit.tsv"
  )
)

safe_fwrite(
  gene_availability,
  file.path(
    DIR_AUDIT,
    "05_program_gene_availability.tsv"
  )
)

safe_fwrite(
  pseudobulk_audit,
  file.path(
    DIR_AUDIT,
    "06_pseudobulk_audit.tsv"
  )
)

safe_fwrite(
  composition,
  file.path(
    DIR_COMP,
    "01_patient_finebin_cell_composition.tsv"
  )
)

safe_fwrite(
  program_values,
  file.path(
    DIR_PROGRAM,
    "01_patient_finebin_program_scores.tsv"
  )
)


# ==================================================================================================
# 07. Fine-bin group contrasts
# ==================================================================================================

message(
  "[07] Testing fixed group contrasts within each fine-distance bin..."
)

stat_rows <- list()
si <- 0L

for (
  panel_now in
  PANELS
) {
  for (
    program_now in
    unique(
      program_values$
        program
    )
  ) {
    for (
      bin_now in
      FINE_BIN_LEVELS
    ) {
      x <- program_values[
        panel_source ==
          panel_now &
        program ==
          program_now &
        as.character(
          fine_distance_bin
        ) ==
          bin_now &
        cell_count >=
          MIN_CELLS_BY_SUBSET[
            analysis_subset
          ]
      ]

      if (
        nrow(
          x
        ) ==
          0L
      ) {
        next
      }

      rr <- run_group_contrasts(
        x,
        "program_score",
        paste(
          panel_now,
          program_now,
          bin_now,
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
          program =
            program_now,
          fine_distance_bin =
            bin_now
        )
      ]

      si <- si + 1L

      stat_rows[[si]] <-
        rr
    }
  }
}

finebin_stats <- if (
  length(
    stat_rows
  ) >
    0L
) {
  rbindlist(
    stat_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    finebin_stats
  ) >
    0L
) {
  finebin_stats[
    ,
    FDR_finebin_family :=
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
  finebin_stats,
  file.path(
    DIR_STATS,
    "01_program_group_contrasts_by_finebin.tsv"
  )
)


# ==================================================================================================
# 08. Paired inside-minus-0-25 edge jump
# ==================================================================================================

message(
  "[08] Testing patient paired inside-minus-0-25um edge jump..."
)

edge_jump_rows <- list()
eji <- 0L
edge_stat_rows <- list()
esi <- 0L

for (
  panel_now in
  PANELS
) {
  for (
    program_now in
    unique(
      program_values$
        program
    )
  ) {
    x <- program_values[
      panel_source ==
        panel_now &
      program ==
        program_now &
      as.character(
        fine_distance_bin
      ) %in%
        c(
          "inside",
          "0-25"
        )
    ]

    inside <- x[
      as.character(
        fine_distance_bin
      ) ==
        "inside",
      .(
        patient_id,
        group4,
        inside_score =
          program_score
      )
    ]

    edge <- x[
      as.character(
        fine_distance_bin
      ) ==
        "0-25",
      .(
        patient_id,
        edge_score =
          program_score
      )
    ]

    paired <- merge(
      inside,
      edge,
      by =
        "patient_id",
      all =
        FALSE,
      sort =
        FALSE
    )

    paired <- paired[
      is.finite(
        inside_score
      ) &
        is.finite(
          edge_score
        )
    ]

    if (
      nrow(
        paired
      ) ==
        0L
    ) {
      next
    }

    paired[
      ,
      `:=`(
        panel_source =
          panel_now,
        program =
          program_now,
        inside_minus_0_25 =
          inside_score -
          edge_score
      )
    ]

    eji <- eji + 1L

    edge_jump_rows[[eji]] <-
      paired

    if (
      nrow(
        paired
      ) >=
        MIN_PAIRED_PATIENTS
    ) {
      rr <- run_group_contrasts(
        paired,
        "inside_minus_0_25",
        paste(
          panel_now,
          program_now,
          "inside_minus_0_25",
          sep = "__"
        )
      )

      if (
        nrow(
          rr
        ) >
          0L
      ) {
        rr[
          ,
          `:=`(
            panel_source =
              panel_now,
            program =
              program_now
          )
        ]

        esi <- esi + 1L

        edge_stat_rows[[esi]] <-
          rr
      }
    }
  }
}

edge_jump <- if (
  length(
    edge_jump_rows
  ) >
    0L
) {
  rbindlist(
    edge_jump_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

edge_stats <- if (
  length(
    edge_stat_rows
  ) >
    0L
) {
  rbindlist(
    edge_stat_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    edge_stats
  ) >
    0L
) {
  edge_stats[
    ,
    FDR_edge_family :=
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
  edge_jump,
  file.path(
    DIR_STATS,
    "02_patient_inside_minus_0_25_program_jump.tsv"
  )
)

safe_fwrite(
  edge_stats,
  file.path(
    DIR_STATS,
    "03_group_contrasts_inside_minus_0_25_jump.tsv"
  )
)


# ==================================================================================================
# 09. Patient continuous outside-TLS radial slopes
# ==================================================================================================

message(
  "[09] Calculating continuous outside-TLS patient radial slopes..."
)

slope_rows <- list()
sri <- 0L

for (
  panel_now in
  PANELS
) {
  for (
    program_now in
    unique(
      program_values$
        program
    )
  ) {
    x <- program_values[
      panel_source ==
        panel_now &
      program ==
        program_now &
      as.character(
        fine_distance_bin
      ) !=
        "inside" &
      is.finite(
        median_abs_distance_um
      ) &
      is.finite(
        program_score
      )
    ]

    for (
      patient_now in
      unique(
        x$
          patient_id
      )
    ) {
      xx <- x[
        patient_id ==
          patient_now
      ]

      if (
        uniqueN(
          xx$
            fine_distance_bin
        ) <
          MIN_OUTSIDE_BINS_FOR_SLOPE
      ) {
        next
      }

      fit <- lm(
        program_score ~
          median_abs_distance_um,
        data =
          xx
      )

      sri <- sri + 1L

      slope_rows[[sri]] <- data.table(
        panel_source =
          panel_now,
        patient_id =
          patient_now,
        group4 =
          xx$
            group4[[1L]],
        program =
          program_now,
        n_bins =
          nrow(
            xx
          ),
        outside_radial_slope_per_um =
          unname(
            coef(
              fit
            )[[2L]]
          ),
        outside_radial_slope_per_100um =
          100 *
          unname(
            coef(
              fit
            )[[2L]]
          )
      )
    }
  }
}

slopes <- if (
  length(
    slope_rows
  ) >
    0L
) {
  rbindlist(
    slope_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

safe_fwrite(
  slopes,
  file.path(
    DIR_SLOPE,
    "01_patient_outside_TLS_program_slopes.tsv"
  )
)

slope_stat_rows <- list()
ssi <- 0L

for (
  panel_now in
  PANELS
) {
  for (
    program_now in
    unique(
      slopes$
        program
    )
  ) {
    x <- slopes[
      panel_source ==
        panel_now &
      program ==
        program_now
    ]

    rr <- run_group_contrasts(
      x,
      "outside_radial_slope_per_100um",
      paste(
        panel_now,
        program_now,
        "outside_slope",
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
        program =
          program_now
      )
    ]

    ssi <- ssi + 1L

    slope_stat_rows[[ssi]] <-
      rr
  }
}

slope_stats <- if (
  length(
    slope_stat_rows
  ) >
    0L
) {
  rbindlist(
    slope_stat_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    slope_stats
  ) >
    0L
) {
  slope_stats[
    ,
    FDR_slope_family :=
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
  slope_stats,
  file.path(
    DIR_SLOPE,
    "02_group_contrasts_outside_TLS_program_slopes.tsv"
  )
)


# ==================================================================================================
# 10. 2K / 5K reproducibility
# ==================================================================================================

message(
  "[10] Testing same-patient 2K/5K fine-distance reproducibility..."
)

cor_rows <- list()
cri <- 0L

for (
  program_now in
  unique(
    program_values$
      program
  )
) {
  for (
    bin_now in
    FINE_BIN_LEVELS
  ) {
    x2 <- program_values[
      panel_source ==
        "2K" &
      program ==
        program_now &
      as.character(
        fine_distance_bin
      ) ==
        bin_now,
      .(
        patient_id,
        score_2K =
          program_score
      )
    ]

    x5 <- program_values[
      panel_source ==
        "5K" &
      program ==
        program_now &
      as.character(
        fine_distance_bin
      ) ==
        bin_now,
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

    cri <- cri + 1L

    cor_rows[[cri]] <- data.table(
      program =
        program_now,
      fine_distance_bin =
        bin_now,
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

panel_cor <- rbindlist(
  cor_rows,
  use.names = TRUE,
  fill = TRUE
)

panel_cor[
  ,
  FDR :=
    p.adjust(
      P.Value,
      method =
        "BH"
    )
]

safe_fwrite(
  panel_cor,
  file.path(
    DIR_PANEL,
    "01_program_finebin_2K_5K_reproducibility.tsv"
  )
)

stats_2k <- finebin_stats[
  panel_source ==
    "2K",
  .(
    program,
    fine_distance_bin,
    contrast,
    effect_2K =
      effect,
    P_2K =
      P.Value,
    FDR_2K =
      FDR_finebin_family
  )
]

stats_5k <- finebin_stats[
  panel_source ==
    "5K",
  .(
    program,
    fine_distance_bin,
    contrast,
    effect_5K =
      effect,
    P_5K =
      P.Value,
    FDR_5K =
      FDR_finebin_family
  )
]

effect_concordance <- merge(
  stats_2k,
  stats_5k,
  by = c(
    "program",
    "fine_distance_bin",
    "contrast"
  ),
  all =
    TRUE,
  sort =
    FALSE
)

if (
  nrow(
    effect_concordance
  ) >
    0L
) {
  effect_concordance[
    ,
    same_direction :=
      is.finite(
        effect_2K
      ) &
        is.finite(
          effect_5K
        ) &
        sign(
          effect_2K
        ) ==
        sign(
          effect_5K
        )
  ]
}

safe_fwrite(
  effect_concordance,
  file.path(
    DIR_PANEL,
    "02_finebin_group_effect_2K_5K_concordance.tsv"
  )
)


# ==================================================================================================
# 11. Figure data
# ==================================================================================================

message(
  "[11] Building radial ecosystem Figure data..."
)

program_summary <- program_values[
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
      ),
    SE =
      sd(
        program_score
      ) /
      sqrt(
        .N
      )
  ),
  by = .(
    panel_source,
    group4,
    analysis_subset,
    program,
    fine_distance_bin
  )
]

program_summary[
  ,
  fine_distance_bin :=
    factor(
      as.character(
        fine_distance_bin
      ),
      levels =
        FINE_BIN_LEVELS
    )
]

composition_summary <- composition[
  ,
  .(
    n =
      .N,
    mean_fraction =
      mean(
        fraction
      ),
    median_fraction =
      median(
        fraction
      ),
    SE =
      sd(
        fraction
      ) /
      sqrt(
        .N
      )
  ),
  by = .(
    panel_source,
    group4,
    broad_class,
    fine_distance_bin
  )
]

composition_summary[
  ,
  fine_distance_bin :=
    factor(
      as.character(
        fine_distance_bin
      ),
      levels =
        FINE_BIN_LEVELS
    )
]

safe_fwrite(
  program_summary,
  file.path(
    DIR_FIGDATA,
    "01_group_radial_program_profiles.tsv"
  )
)

safe_fwrite(
  composition_summary,
  file.path(
    DIR_FIGDATA,
    "02_group_radial_cell_composition.tsv"
  )
)

heatmap_data <- program_summary[
  panel_source ==
    "2K" &
  program %in%
    PRIMARY_FIGURE_PROGRAMS,
  .(
    group4,
    fine_distance_bin,
    program,
    mean_score
  )
]

heatmap_data[
  ,
  column_label :=
    paste(
      as.character(
        group4
      ),
      as.character(
        fine_distance_bin
      ),
      sep = "__"
    )
]

safe_fwrite(
  heatmap_data,
  file.path(
    DIR_FIGDATA,
    "03_2K_radial_ecosystem_heatmap_data.tsv"
  )
)

safe_fwrite(
  finebin_stats[
    panel_source ==
      "2K"
  ],
  file.path(
    DIR_FIGDATA,
    "04_2K_finebin_group_effect_data.tsv"
  )
)


# ==================================================================================================
# 12. Figure PDFs
# ==================================================================================================

message(
  "[12] Saving radial ecosystem PDFs..."
)

# Representative state profiles.
plot_program <- program_summary[
  panel_source ==
    "2K" &
  program %in%
    PRIMARY_FIGURE_PROGRAMS
]

if (
  nrow(
    plot_program
  ) >
    0L
) {
  p_program <- ggplot(
    plot_program,
    aes(
      x =
        fine_distance_bin,
      y =
        mean_score,
      group =
        group4,
      shape =
        group4
    )
  ) +
    geom_hline(
      yintercept =
        0,
      linetype =
        2
    ) +
    geom_line() +
    geom_point(
      size =
        1.7
    ) +
    facet_wrap(
      ~ program,
      scales =
        "free_y",
      ncol =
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
        "2K fine-distance radial TLS ecosystem states",
      subtitle =
        "Patient pseudobulk; TLS edge defines the spatial axis",
      x =
        "Distance from TLS edge",
      y =
        "Mean standardized program score",
      shape =
        "Group"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "01_2K_radial_program_profiles.pdf"
    ),
    plot =
      p_program,
    width =
      10,
    height =
      12
  )
}

# Cell composition profiles.
plot_comp <- composition_summary[
  panel_source ==
    "2K" &
  broad_class %in%
    c(
      "B",
      "T",
      "Plasma",
      "FDC_like",
      "Endothelial",
      "CAF",
      "Epithelial"
    )
]

if (
  nrow(
    plot_comp
  ) >
    0L
) {
  p_comp <- ggplot(
    plot_comp,
    aes(
      x =
        fine_distance_bin,
      y =
        mean_fraction,
      group =
        group4,
      shape =
        group4
    )
  ) +
    geom_line() +
    geom_point(
      size =
        1.6
    ) +
    facet_wrap(
      ~ broad_class,
      scales =
        "free_y",
      ncol =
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
        "2K fine-distance radial cell composition",
      x =
        "Distance from TLS edge",
      y =
        "Mean cell fraction",
      shape =
        "Group"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "02_2K_radial_cell_composition.pdf"
    ),
    plot =
      p_comp,
    width =
      10,
    height =
      10
  )
}

# Group x distance ecosystem heatmap.
if (
  nrow(
    heatmap_data
  ) >
    0L
) {
  heatmap_data[
    ,
    column_label :=
      factor(
        column_label,
        levels =
          as.vector(
            outer(
              GROUP4_LEVELS,
              FINE_BIN_LEVELS,
              paste,
              sep = "__"
            )
          )
      )
  ]

  p_heat <- ggplot(
    heatmap_data,
    aes(
      x =
        column_label,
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
            90,
          vjust =
            0.5,
          hjust =
            1
        )
    ) +
    labs(
      title =
        "2K radial tumor-TLS ecosystem map",
      subtitle =
        "Fixed group order x fine-distance bins",
      x =
        "Group x TLS-edge distance",
      y =
        NULL,
      fill =
        "Mean state"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "03_2K_radial_ecosystem_heatmap.pdf"
    ),
    plot =
      p_heat,
    width =
      13,
    height =
      6
  )
}

# Fine-bin group effect plot for two major contrasts.
effect_plot_data <- finebin_stats[
  panel_source ==
    "2K" &
  program %in%
    PRIMARY_FIGURE_PROGRAMS &
  contrast %in%
    c(
      "NonO_NAT_vs_SFT",
      "ABOxTreatment_interaction"
    )
]

if (
  nrow(
    effect_plot_data
  ) >
    0L
) {
  effect_plot_data[
    ,
    fine_distance_bin :=
      factor(
        fine_distance_bin,
        levels =
          FINE_BIN_LEVELS
      )
  ]

  p_effect <- ggplot(
    effect_plot_data,
    aes(
      x =
        fine_distance_bin,
      y =
        effect,
      group =
        contrast,
      shape =
        contrast
    )
  ) +
    geom_hline(
      yintercept =
        0,
      linetype =
        2
    ) +
    geom_line() +
    geom_point(
      size =
        1.8
    ) +
    facet_wrap(
      ~ program,
      scales =
        "free_y",
      ncol =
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
        "2K fine-distance group effects",
      subtitle =
        "NonO NAT vs SFT and ABO x treatment interaction",
      x =
        "Distance from TLS edge",
      y =
        "Contrast effect",
      shape =
        "Contrast"
    )

  ggsave(
    file.path(
      DIR_FIG,
      "04_2K_radial_group_effects.pdf"
    ),
    plot =
      p_effect,
    width =
      10,
    height =
      12
  )
}


# ==================================================================================================
# 13. Main summary tables
# ==================================================================================================

message(
  "[13] Building R08-E summary..."
)

summary_bin <- finebin_stats[
  panel_source ==
    "2K" &
  program %in%
    PRIMARY_FIGURE_PROGRAMS &
  contrast %in%
    c(
      "SFT_NonO_vs_O",
      "NonO_NAT_vs_SFT",
      "ABOxTreatment_interaction"
    )
]

if (
  nrow(
    summary_bin
  ) >
    0L
) {
  summary_bin <- merge(
    summary_bin,
    effect_concordance[
      ,
      .(
        program,
        fine_distance_bin,
        contrast,
        effect_5K,
        P_5K,
        FDR_5K,
        same_direction_2K_5K =
          same_direction
      )
    ],
    by = c(
      "program",
      "fine_distance_bin",
      "contrast"
    ),
    all.x =
      TRUE,
    sort =
      FALSE
  )

  summary_bin <- merge(
    summary_bin,
    panel_cor[
      ,
      .(
        program,
        fine_distance_bin,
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
      "program",
      "fine_distance_bin"
    ),
    all.x =
      TRUE,
    sort =
      FALSE
  )

  setorder(
    summary_bin,
    contrast,
    FDR_finebin_family,
    P.Value
  )
}

safe_fwrite(
  summary_bin,
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_FINEBIN.tsv"
  )
)

safe_fwrite(
  slope_stats[
    panel_source ==
      "2K"
  ][
    order(
      FDR_slope_family,
      P.Value
    )
  ],
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_OUTSIDE_SLOPES.tsv"
  )
)

safe_fwrite(
  edge_stats[
    panel_source ==
      "2K"
  ][
    order(
      FDR_edge_family,
      P.Value
    )
  ],
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_EDGE_JUMP.tsv"
  )
)


# ==================================================================================================
# 14. README / completion
# ==================================================================================================

readme_lines <- c(
  "PRJ-2 R08-E Fine-distance radial TLS ecosystem",
  "==============================================",
  "",
  paste0(
    "Run ID: ",
    RUN_ID
  ),
  "",
  "FINE-DISTANCE AXIS",
  "------------------",
  paste(
    FINE_BIN_LEVELS,
    collapse =
      " -> "
  ),
  "",
  paste0(
    "Validated continuous-distance field: ",
    DISTANCE_COL
  ),
  "",
  "PRIMARY REPRESENTATIVE STATES",
  "-----------------------------",
  paste(
    PRIMARY_FIGURE_PROGRAMS,
    collapse =
      "\n"
  ),
  "",
  "INFERENCE",
  "---------",
  "Patient pseudobulk is used for group inference.",
  "2K is primary; 5K is same-patient different-Z support.",
  "Fine-bin group tests are exploratory and FDR-corrected as a family within panel/contrast.",
  "Outside radial slopes use the median absolute continuous edge distance of each patient/bin.",
  "",
  "KEY OUTPUTS",
  "-----------",
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_FINEBIN.tsv"
  ),
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_OUTSIDE_SLOPES.tsv"
  ),
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_EDGE_JUMP.tsv"
  ),
  file.path(
    DIR_PROGRAM,
    "01_patient_finebin_program_scores.tsv"
  ),
  file.path(
    DIR_STATS,
    "01_program_group_contrasts_by_finebin.tsv"
  ),
  file.path(
    DIR_PANEL,
    "01_program_finebin_2K_5K_reproducibility.tsv"
  ),
  file.path(
    DIR_FIG,
    "01_2K_radial_program_profiles.pdf"
  ),
  file.path(
    DIR_FIG,
    "02_2K_radial_cell_composition.pdf"
  ),
  file.path(
    DIR_FIG,
    "03_2K_radial_ecosystem_heatmap.pdf"
  ),
  file.path(
    DIR_FIG,
    "04_2K_radial_group_effects.pdf"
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
      "07_sessionInfo.txt"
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
    "PRJ-2 R08-E fine-distance radial TLS ecosystem completed.",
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
message("PRJ-2 R08-E fine-distance radial TLS ecosystem completed")
message("============================================================")
message(
  "Output root:\n",
  OUTPUT_ROOT
)
message("\nPlease return the entire output ZIP.")
