# ==================================================================================================
# PRJ-2 | R03-B | TLS niche-resolved cell-type expression / state / GO
# Version: v1.2
#
# REVISION v1.2
#   - FIX: fine-distance-bin aggregation used scalar `subset_now` directly inside data.table `by=`.
#   - Aggregation now groups only by row-level columns; `analysis_subset` is appended afterward.
#   - Whole-script scan confirmed no remaining named loop scalar inside any executable `by = .(...)`.
#   - No mapping, pseudobulk, DE, radial slope, program, GO, or LR definitions changed.
#
# REVISION v1.1
#   - FIX: restore the validated R02 mapping order.
#   - v1.0 removed cells with missing/unresolved final identity BEFORE joining the locked
#     TLS-distance table to Xenium metadata. Those cells still have valid patient+raw_cell IDs,
#     so they were incorrectly counted as mapping failures.
#   - v1.1 now:
#         1) restricts metadata only to the verified 16 patients,
#         2) maps ALL cells by panel + patient_id + raw_cell_id,
#         3) hard-checks ID mapping,
#         4) then excludes missing annotation/lineage and Doublet/Flag/Unresolved states,
#         5) then aligns the retained cells to the raw counts matrix.
#   - Adds separate audits for ID mapping and final-identity eligibility.
#   - No niche zones, cell subsets, pseudobulk definition, DE, program, GO, or LR plan changed.
#
# PURPOSE
#   Extend the completed TLS structure analysis into a cell-state-resolved niche analysis.
#
# CORE QUESTIONS
#   1. Within each TLS-related cell population, which genes/states differ by ABO/treatment context?
#   2. Which expression programs change from TLS inside -> boundary -> proximal -> distal?
#   3. Does ABO/treatment modify that radial niche response?
#   4. Which GO Biological Process terms support those changes, using a panel-aware gene universe?
#   5. Which ligand/receptor genes are actually expressed in B/T/FDC/Endothelial/CAF/Epithelial
#      compartments and are therefore eligible for the NEXT explicit spatial-interaction analysis?
#
# DESIGN
#   - 2K PRIMARY.
#   - 5K same-patient / different-Z-section SUPPORT.
#   - NEVER pool 2K+5K cells as independent replicates.
#   - Patient is the biological replicate.
#   - Existing annotation_final / annotation_final_lineage are authoritative.
#   - No re-annotation.
#
# LOCKED TLS NICHE AXIS
#   inside
#   boundary = 0-50 um
#   proximal = >50-200 um
#   distal   = >200 um
#
# CELL POPULATIONS
#   B
#   T
#   CD8_T
#   Treg
#   Plasma
#   FDC_like
#   Endothelial
#   CAF
#   Epithelial
#   PDAC_classical
#
# GENE-LEVEL ANALYSES
#   A. group DE inside each zone:
#        SFT_NonO_vs_O
#        NonO_NAT_vs_SFT
#        ABOxTreatment_interaction
#        NAT_NonO_vs_O
#        O_NAT_vs_SFT
#
#   B. paired niche DE within patient:
#        inside vs boundary
#        inside vs proximal
#        inside vs distal
#
#   C. group differences in the paired niche delta:
#        e.g. whether inside-minus-proximal differs by ABO/treatment.
#
#   D. radial gene slope across zone index:
#        inside=0, boundary=1, proximal=2, distal=3
#        with group contrasts on patient-level slopes.
#
# PROGRAM-LEVEL ANALYSES
#   B antigen presentation / GC-like / plasma differentiation
#   T proliferation / cytotoxicity / checkpoint-exhaustion / CXCL13-Tfh-like
#   FDC chemokine
#   Endothelial adhesion / HEV-like
#   CAF iCAF / myCAF
#   Epithelial glycolysis / hypoxia
#
# GO
#   - GO Biological Process only.
#   - Targeted-panel-aware eligible universe.
#   - GO is run only if AnnotationDbi + org.Hs.eg.db + GO.db are available.
#   - GO failure never invalidates the expression analysis; it is audited explicitly.
#
# CELL-CELL INTERACTION PREPARATION
#   This script does NOT claim cell-cell interaction from co-expression alone.
#   It exports zone-resolved ligand/receptor expression for pre-specified axes.
#   Explicit B-T / B-FDC / T-FDC / Endothelial-T / CAF-immune nearest-neighbor,
#   contact enrichment and permutation are reserved for the next spatial-interaction script.
#
# IMPORTANT
#   Targeted Xenium panels have ascertainment bias. GO background is restricted to genes that are
#   measured in that panel AND eligible in the specific cell-type/test.
#
# EXECUTION
# source("/path/to/project/runs/20260907_Manuscripts/scripts/15_R03B_TLS_niche_celltype_expression_GO_v1_2.R")
# ==================================================================================================


# ==================================================================================================
# 00. Paths / run identity
# ==================================================================================================

PROJECT_ROOT <- "/path/to/project"

MANUSCRIPT_ROOT <- file.path(
  PROJECT_ROOT,
  "runs/20260907_Manuscripts"
)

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

DISTANCE_PATH <- file.path(
  TEST_ROOT,
  "fig4_step01_TLS_distance_zones/fig4_step01_cell_distance_zones.tsv.gz"
)

SCRIPT_DIR <- file.path(
  MANUSCRIPT_ROOT,
  "scripts"
)

SCRIPT_PATH <- file.path(
  SCRIPT_DIR,
  "15_R03B_TLS_niche_celltype_expression_GO_v1_2.R"
)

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
  "15_R03B_TLS_niche_celltype_expression_GO",
  RUN_ID
)

DIR_AUDIT <- file.path(
  OUTPUT_ROOT,
  "00_audit"
)

DIR_PB <- file.path(
  OUTPUT_ROOT,
  "01_pseudobulk"
)

DIR_GROUP_DE <- file.path(
  OUTPUT_ROOT,
  "02_group_DE_by_zone"
)

DIR_ZONE_DE <- file.path(
  OUTPUT_ROOT,
  "03_paired_zone_DE"
)

DIR_RADIAL <- file.path(
  OUTPUT_ROOT,
  "04_radial_gene_slopes"
)

DIR_PROGRAM <- file.path(
  OUTPUT_ROOT,
  "05_program_scores"
)

DIR_GO <- file.path(
  OUTPUT_ROOT,
  "06_GO_BP"
)

DIR_PANEL <- file.path(
  OUTPUT_ROOT,
  "07_cross_panel"
)

DIR_LR <- file.path(
  OUTPUT_ROOT,
  "08_interaction_ready"
)

DIR_FIG <- file.path(
  OUTPUT_ROOT,
  "09_figures"
)

DIR_CODE <- file.path(
  OUTPUT_ROOT,
  "10_code"
)

for (
  d in c(
    OUTPUT_ROOT,
    DIR_AUDIT,
    DIR_PB,
    DIR_GROUP_DE,
    DIR_ZONE_DE,
    DIR_RADIAL,
    DIR_PROGRAM,
    DIR_GO,
    DIR_PANEL,
    DIR_LR,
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
# 01. Fixed cohort / analysis constants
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

ZONE_LEVELS <- c(
  "inside",
  "boundary",
  "proximal",
  "distal"
)

ZONE_INDEX <- c(
  inside = 0,
  boundary = 1,
  proximal = 2,
  distal = 3
)

ZONE_COMPARISONS <- c(
  "boundary",
  "proximal",
  "distal"
)

ANALYSIS_SUBSETS <- c(
  "B",
  "T",
  "CD8_T",
  "Treg",
  "Plasma",
  "FDC_like",
  "Endothelial",
  "CAF",
  "Epithelial",
  "PDAC_classical"
)

MIN_CELLS_BY_SUBSET <- c(
  B = 20L,
  T = 20L,
  CD8_T = 15L,
  Treg = 10L,
  Plasma = 10L,
  FDC_like = 5L,
  Endothelial = 10L,
  CAF = 20L,
  Epithelial = 30L,
  PDAC_classical = 20L
)

MIN_PATIENTS_PER_GROUP <- 2L

MIN_SAMPLES_GENE <- 2L

MIN_CPM <- 1

MIN_PAIRED_PATIENTS <- 4L

MIN_PATIENTS_SLOPE <- 4L

TOP_N_GENES_SUMMARY <- 50L

GO_MIN_GENES <- 3L

GO_MAX_GENES <- 250L

GO_PRIMARY_CONTRASTS <- c(
  "SFT_NonO_vs_O",
  "NonO_NAT_vs_SFT",
  "ABOxTreatment_interaction"
)


# ==================================================================================================
# 02. State programs
# ==================================================================================================

PROGRAM_DEFS <- list(
  B_AntigenPresentation = c(
    "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "B2M", "TAP1"
  ),
  B_GC_like = c(
    "AICDA", "BCL6", "MEF2B", "CD83", "MYC", "MKI67"
  ),
  B_PlasmaDifferentiation = c(
    "PRDM1", "XBP1", "MZB1", "JCHAIN", "SDC1"
  ),
  T_Proliferation = c(
    "MKI67", "TOP2A", "BIRC5", "CCNB2", "RRM2", "PCNA", "TYMS",
    "UBE2C", "STMN1", "CENPF", "NUSAP1", "TK1", "TUBA1B"
  ),
  T_Cytotoxicity = c(
    "NKG7", "GZMB", "GZMK", "PRF1", "GNLY", "CCL5", "IFNG"
  ),
  T_CheckpointExhaustion = c(
    "PDCD1", "TOX", "LAG3", "CTLA4", "TIGIT", "HAVCR2", "ENTPD1"
  ),
  T_CXCL13_Tfh_like = c(
    "CXCL13", "IL21", "PDCD1", "ICOS", "CXCR5"
  ),
  FDC_Chemokine = c(
    "CXCL13", "CXCL12", "CCL19", "CCL21", "CR2"
  ),
  Endothelial_Adhesion = c(
    "ICAM1", "VCAM1", "SELE", "SELP"
  ),
  Endothelial_HEV_like = c(
    "ACKR1", "CHST4", "SELE", "ICAM1", "CCL21", "PLVAP"
  ),
  CAF_iCAF = c(
    "IL6", "CXCL12", "CXCL14", "PDGFRA", "CFD", "DPT", "COL14A1"
  ),
  CAF_myCAF = c(
    "ACTA2", "TAGLN", "MYL9", "COL1A1", "COL3A1", "POSTN", "LRRC15"
  ),
  Epithelial_Glycolysis = c(
    "SLC2A1", "HK2", "PKM", "LDHA", "ALDOA"
  ),
  Epithelial_Hypoxia = c(
    "HIF1A", "CA9", "VEGFA", "BNIP3", "LDHA", "SLC2A1"
  )
)

PROGRAM_SUBSETS <- list(
  B_AntigenPresentation = c("B"),
  B_GC_like = c("B"),
  B_PlasmaDifferentiation = c("B", "Plasma"),
  T_Proliferation = c("T", "CD8_T", "Treg"),
  T_Cytotoxicity = c("T", "CD8_T"),
  T_CheckpointExhaustion = c("T", "CD8_T", "Treg"),
  T_CXCL13_Tfh_like = c("T"),
  FDC_Chemokine = c("FDC_like"),
  Endothelial_Adhesion = c("Endothelial"),
  Endothelial_HEV_like = c("Endothelial"),
  CAF_iCAF = c("CAF"),
  CAF_myCAF = c("CAF"),
  Epithelial_Glycolysis = c("Epithelial", "PDAC_classical"),
  Epithelial_Hypoxia = c("Epithelial", "PDAC_classical")
)


# ==================================================================================================
# 03. Ligand-receptor axes for NEXT explicit spatial interaction analysis
# ==================================================================================================

LR_PAIRS <- data.table(
  axis = c(
    "FDC_to_B_CXCL13_CXCR5",
    "FDC_CAF_to_B_CXCL12_CXCR4",
    "T_to_B_IL21_IL21R",
    "T_to_B_CD40LG_CD40",
    "B_to_T_CD80_CD28",
    "B_to_T_CD86_CD28",
    "B_to_T_CD80_CTLA4",
    "B_to_T_CD86_CTLA4",
    "Endothelial_to_T_ICAM1_ITGAL",
    "Endothelial_to_T_ICAM1_ITGB2",
    "IFNG_IFNGR1",
    "IFNG_IFNGR2",
    "CCL19_CCR7",
    "CCL21_CCR7"
  ),
  ligand = c(
    "CXCL13",
    "CXCL12",
    "IL21",
    "CD40LG",
    "CD80",
    "CD86",
    "CD80",
    "CD86",
    "ICAM1",
    "ICAM1",
    "IFNG",
    "IFNG",
    "CCL19",
    "CCL21"
  ),
  receptor = c(
    "CXCR5",
    "CXCR4",
    "IL21R",
    "CD40",
    "CD28",
    "CD28",
    "CTLA4",
    "CTLA4",
    "ITGAL",
    "ITGB2",
    "IFNGR1",
    "IFNGR2",
    "CCR7",
    "CCR7"
  ),
  source_subset = c(
    "FDC_like",
    "FDC_like",
    "T",
    "T",
    "B",
    "B",
    "B",
    "B",
    "Endothelial",
    "Endothelial",
    "T",
    "T",
    "FDC_like",
    "FDC_like"
  ),
  target_subset = c(
    "B",
    "B",
    "B",
    "B",
    "T",
    "T",
    "T",
    "T",
    "T",
    "T",
    "B",
    "B",
    "T",
    "T"
  )
)


# ==================================================================================================
# 04. Packages
# ==================================================================================================

required_packages <- c(
  "data.table",
  "Matrix",
  "edgeR",
  "limma",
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
  library(limma)
  library(ggplot2)
  library(SeuratObject)
})

GO_AVAILABLE <- all(
  vapply(
    c(
      "AnnotationDbi",
      "org.Hs.eg.db",
      "GO.db"
    ),
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
)

safe_fwrite_go_status <- data.table(
  GO_available =
    GO_AVAILABLE,
  AnnotationDbi =
    requireNamespace(
      "AnnotationDbi",
      quietly = TRUE
    ),
  org_Hs_eg_db =
    requireNamespace(
      "org.Hs.eg.db",
      quietly = TRUE
    ),
  GO_db =
    requireNamespace(
      "GO.db",
      quietly = TRUE
    )
)

options(width = 240)

set.seed(1L)


# ==================================================================================================
# 05. Helpers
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
      status = "EMPTY"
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

safe_name <- function(x) {
  gsub(
    "[^A-Za-z0-9._-]+",
    "_",
    as.character(
      x
    )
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
      "Missing final annotation metadata for ",
      panel_name,
      ": ",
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

  if (
    "core_id" %in%
      names(
        meta
      )
  ) {
    out[
      ,
      core_id :=
        as.character(
          meta$
            core_id
        )
    ]
  } else {
    out[
      ,
      core_id :=
        NA_character_
    ]
  }

  if (
    "core_region" %in%
      names(
        meta
      )
  ) {
    out[
      ,
      core_region :=
        as.character(
          meta$
            core_region
        )
    ]
  } else {
    out[
      ,
      core_region :=
        NA_character_
    ]
  }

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

    # Seurat v5 merged objects can preserve multiple disjoint counts layers.
    # Reconstruct the panel-wide raw matrix by cbind only when gene rows are identical.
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
            " has multiple counts layers with non-identical gene rows in assay ",
            assay_now,
            ".",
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
            " reconstructed multi-layer counts contain duplicated cell IDs.",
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

    # Standard single counts layer.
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

    counts_now <- tryCatch(
      SeuratObject::GetAssayData(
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
            "GetAssayData(counts)"
        )
      )
    }
  }

  stop(
    "Could not resolve a complete raw counts layer for ",
    panel_name,
    call. = FALSE
  )
}


add_analysis_flags <- function(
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
    flag_CD8_T :=
      flag_T &
        grepl(
          "cd8",
          ann_norm
        )
  ]

  x[
    ,
    flag_Treg :=
      flag_T &
        (
          grepl(
            "treg",
            ann_norm
          ) |
            grepl(
              "foxp3",
              ann_norm
            )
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
      "Missing analysis flag: ",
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

run_simple_group_metric <- function(
  dt,
  value_col,
  endpoint_name,
  panel_name,
  zone_name =
    NA_character_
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

  design <- model.matrix(
    ~ 0 +
      group4,
    data =
      x
  )

  colnames(
    design
  ) <- GROUP4_LEVELS

  fit <- lmFit(
    matrix(
      x[[value_col]],
      nrow =
        1L
    ),
    design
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

    cm <- matrix(
      cv,
      ncol =
        1L
    )

    rownames(
      cm
    ) <- GROUP4_LEVELS

    colnames(
      cm
    ) <- cname

    fit2 <- eBayes(
      contrasts.fit(
        fit,
        cm
      )
    )

    tt <- topTable(
      fit2,
      coef =
        1L,
      number =
        Inf,
      sort.by =
        "none"
    )

    ri <- ri + 1L

    rows[[ri]] <- data.table(
      panel_source =
        panel_name,
      endpoint =
        endpoint_name,
      distance_zone =
        zone_name,
      contrast =
        cname,
      effect =
        tt$
          logFC[[1L]],
      t =
        tt$
          t[[1L]],
      P.Value =
        tt$
          P.Value[[1L]],
      FDR =
        tt$
          adj.P.Val[[1L]],
      n =
        nrow(
          x
        )
    )
  }

  rbindlist(
    rows,
    use.names = TRUE,
    fill = TRUE
  )
}

build_go_sets <- function(
  gene_universe
) {
  if (
    !GO_AVAILABLE
  ) {
    return(
      NULL
    )
  }

  gene_universe <- unique(
    gene_universe
  )

  map <- tryCatch(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys =
        gene_universe,
      keytype =
        "SYMBOL",
      columns = c(
        "GOALL",
        "ONTOLOGYALL"
      )
    ),
    error =
      function(e) NULL
  )

  if (
    is.null(
      map
    ) ||
      nrow(
        map
      ) ==
        0L
  ) {
    return(
      NULL
    )
  }

  map <- as.data.table(
    map
  )

  map <- unique(
    map[
      ONTOLOGYALL ==
        "BP" &
        !is.na(
          GOALL
        ) &
        SYMBOL %in%
          gene_universe,
      .(
        SYMBOL,
        GOID =
          GOALL
      )
    ]
  )

  if (
    nrow(
      map
    ) ==
        0L
  ) {
    return(
      NULL
    )
  }

  sets <- split(
    map$
      SYMBOL,
    map$
      GOID
  )

  sets <- lapply(
    sets,
    unique
  )

  sizes <- vapply(
    sets,
    length,
    FUN.VALUE =
      integer(1)
  )

  sets <- sets[
    sizes >=
      GO_MIN_GENES &
      sizes <=
        GO_MAX_GENES
  ]

  if (
    length(
      sets
    ) ==
      0L
  ) {
    return(
      NULL
    )
  }

  terms <- tryCatch(
    AnnotationDbi::select(
      GO.db::GO.db,
      keys =
        names(
          sets
        ),
      keytype =
        "GOID",
      columns =
        "TERM"
    ),
    error =
      function(e) NULL
  )

  term_map <- data.table(
    GOID =
      names(
        sets
    ),
    TERM =
      NA_character_
  )

  if (
    !is.null(
      terms
    ) &&
      nrow(
        terms
      ) >
        0L
  ) {
    term_map <- unique(
      as.data.table(
        terms
      )[
        ,
        .(
          GOID,
          TERM
        )
      ]
    )
  }

  list(
    sets =
      sets,
    term_map =
      term_map
  )
}

run_camera_go <- function(
  statistic,
  go_object,
  test_type,
  panel_name,
  subset_name,
  zone_name,
  contrast_name
) {
  if (
    is.null(
      go_object
    ) ||
      length(
        statistic
      ) <
        10L
  ) {
    return(
      data.table()
    )
  }

  statistic <- statistic[
    is.finite(
      statistic
    )
  ]

  if (
    length(
      statistic
    ) <
      10L
  ) {
    return(
      data.table()
    )
  }

  genes <- names(
    statistic
  )

  index <- lapply(
    go_object$
      sets,
    function(gs) {
      which(
        genes %in%
          gs
      )
    }
  )

  set_sizes <- vapply(
    index,
    length,
    FUN.VALUE =
      integer(1)
  )

  keep_sets <- set_sizes >=
    GO_MIN_GENES

  index <- index[
    keep_sets
  ]

  if (
    length(
      index
    ) ==
      0L
  ) {
    return(
      data.table()
    )
  }

  cam <- tryCatch(
    cameraPR(
      statistic =
        statistic,
      index =
        index,
      inter.gene.cor =
        0.01,
      sort =
        TRUE
    ),
    error =
      function(e) NULL
  )

  if (
    is.null(
      cam
    ) ||
      nrow(
        cam
      ) ==
        0L
  ) {
    return(
      data.table()
    )
  }

  cam <- as.data.table(
    cam,
    keep.rownames =
      "GOID"
  )

  cam <- merge(
    cam,
    go_object$
      term_map,
    by =
      "GOID",
    all.x =
      TRUE,
    sort =
      FALSE
  )

  cam[
    ,
    `:=`(
      test_type =
        test_type,
      panel_source =
        panel_name,
      analysis_subset =
        subset_name,
      distance_zone =
        zone_name,
      contrast =
        contrast_name,
      eligible_gene_universe_n =
        length(
          statistic
        )
    )
  ]

  cam
}

run_edger_group_by_zone <- function(
  counts_mat,
  sample_meta,
  subset_name,
  panel_name,
  zone_name,
  go_object
) {
  sm <- sample_meta[
    distance_zone ==
      zone_name &
      cell_count >=
        MIN_CELLS_BY_SUBSET[[subset_name]]
  ]

  eligible_sample_ids <- sm$
    sample_id

  keep_cols <- colnames(
    counts_mat
  ) %in%
    eligible_sample_ids

  cm <- counts_mat[
    ,
    keep_cols,
    drop = FALSE
  ]

  if (
    ncol(
      cm
    ) ==
      0L
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            distance_zone =
              zone_name,
            status =
              "NO_ELIGIBLE_SAMPLES"
          )
      )
    )
  }

  sm <- sample_meta[
    match(
      colnames(
        cm
      ),
      sample_id
    )
  ]

  stopifnot(
    all(
      sm$
        sample_id ==
        colnames(
          cm
        )
    )
  )

  group_counts <- table(
    factor(
      sm$
        group4,
      levels =
        GROUP4_LEVELS
    )
  )

  audit <- data.table(
    panel_source =
      panel_name,
    analysis_subset =
      subset_name,
    distance_zone =
      zone_name,
    n_samples =
      nrow(
        sm
      ),
    O_SFT =
      as.integer(
        group_counts[["O_SFT"]]
      ),
    O_NAT =
      as.integer(
        group_counts[["O_NAT"]]
      ),
    NonO_SFT =
      as.integer(
        group_counts[["NonO_SFT"]]
      ),
    NonO_NAT =
      as.integer(
        group_counts[["NonO_NAT"]]
      ),
    status =
      if (
        all(
          group_counts >=
            MIN_PATIENTS_PER_GROUP
        )
      ) {
        "ELIGIBLE"
      } else {
        "INSUFFICIENT_GROUP_PATIENTS"
      }
  )

  if (
    !all(
      group_counts >=
        MIN_PATIENTS_PER_GROUP
    )
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          audit
      )
    )
  }

  y <- DGEList(
    counts =
      cm,
    group =
      sm$
        group4
  )

  cpm_mat <- cpm(
    y
  )

  keep_gene <- rowSums(
    cpm_mat >=
      MIN_CPM
  ) >=
    MIN_SAMPLES_GENE

  if (
    sum(
      keep_gene
    ) <
      10L
  ) {
    audit[
      ,
      status :=
        "TOO_FEW_ELIGIBLE_GENES"
    ]

    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          audit
      )
    )
  }

  y <- y[
    keep_gene,
    ,
    keep.lib.sizes =
      FALSE
  ]

  y <- calcNormFactors(
    y
  )

  design <- model.matrix(
    ~ 0 +
      group4,
    data =
      sm
  )

  colnames(
    design
  ) <- GROUP4_LEVELS

  y <- estimateDisp(
    y,
    design,
    robust =
      TRUE
  )

  fit <- glmQLFit(
    y,
    design,
    robust =
      TRUE
  )

  result_rows <- list()
  go_rows <- list()
  rr_i <- 0L
  go_i <- 0L

  for (
    cname in
    names(
      contrast_vectors()
    )
  ) {
    cv <- contrast_vectors()[[cname]]

    qlf <- glmQLFTest(
      fit,
      contrast =
        cv
    )

    tt <- as.data.table(
      topTags(
        qlf,
        n =
          Inf,
        sort.by =
          "none"
      )$
        table,
      keep.rownames =
        "gene"
    )

    tt[
      ,
      `:=`(
        panel_source =
          panel_name,
        analysis_subset =
          subset_name,
        distance_zone =
          zone_name,
        contrast =
          cname,
        signed_statistic =
          sign(
            logFC
          ) *
          sqrt(
            pmax(
              F,
              0
            )
          )
      )
    ]

    rr_i <- rr_i + 1L
    result_rows[[rr_i]] <-
      tt

    if (
      cname %in%
        GO_PRIMARY_CONTRASTS
    ) {
      stat <- tt$
        signed_statistic

      names(
        stat
      ) <- tt$
        gene

      go_now <- run_camera_go(
        statistic =
          stat,
        go_object =
          go_object,
        test_type =
          "group_DE_by_zone",
        panel_name =
          panel_name,
        subset_name =
          subset_name,
        zone_name =
          zone_name,
        contrast_name =
          cname
      )

      if (
        nrow(
          go_now
        ) >
          0L
      ) {
        go_i <- go_i + 1L
        go_rows[[go_i]] <-
          go_now
      }
    }
  }

  result <- rbindlist(
    result_rows,
    use.names = TRUE,
    fill = TRUE
  )

  top <- result[
    order(
      PValue
    ),
    head(
      .SD,
      TOP_N_GENES_SUMMARY
    ),
    by =
      contrast
  ]

  go_result <- if (
    length(
      go_rows
    ) >
      0L
  ) {
    rbindlist(
      go_rows,
      use.names = TRUE,
      fill = TRUE
    )
  } else {
    data.table()
  }

  list(
    result =
      result,
    top =
      top,
    go =
      go_result,
    audit =
      audit
  )
}

run_paired_zone_edger <- function(
  counts_mat,
  sample_meta,
  subset_name,
  panel_name,
  target_zone,
  go_object
) {
  sm <- sample_meta[
    distance_zone %in%
      c(
        "inside",
        target_zone
      ) &
      cell_count >=
        MIN_CELLS_BY_SUBSET[[subset_name]]
  ]

  paired_patients <- sm[
    ,
    uniqueN(
      distance_zone
    ),
    by =
      patient_id
  ][
    V1 ==
      2L,
    patient_id
  ]

  sm <- sm[
    patient_id %in%
      paired_patients
  ]

  if (
    uniqueN(
      sm$
        patient_id
    ) <
      MIN_PAIRED_PATIENTS
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            target_zone =
              target_zone,
            paired_patients =
              uniqueN(
                sm$
                  patient_id
              ),
            status =
              "INSUFFICIENT_PAIRED_PATIENTS"
          )
      )
    )
  }

  keep_cols <- colnames(
    counts_mat
  ) %in%
    sm$
      sample_id

  cm <- counts_mat[
    ,
    keep_cols,
    drop = FALSE
  ]

  sm <- sample_meta[
    match(
      colnames(
        cm
      ),
      sample_id
    )
  ]

  # Keep only patients still represented by both zones after exact column alignment.
  paired_patients <- sm[
    ,
    uniqueN(
      distance_zone
    ),
    by =
      patient_id
  ][
    V1 ==
      2L,
    patient_id
  ]

  sm <- sm[
    patient_id %in%
      paired_patients
  ]

  cm <- cm[
    ,
    colnames(
      cm
    ) %in%
      sm$
        sample_id,
    drop = FALSE
  ]

  sm <- sm[
    match(
      colnames(
        cm
      ),
      sample_id
    )
  ]

  y <- DGEList(
    counts =
      cm
  )

  keep_gene <- rowSums(
    cpm(
      y
    ) >=
      MIN_CPM
  ) >=
    MIN_SAMPLES_GENE

  if (
    sum(
      keep_gene
    ) <
      10L
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            target_zone =
              target_zone,
            paired_patients =
              uniqueN(
                sm$
                  patient_id
              ),
            status =
              "TOO_FEW_ELIGIBLE_GENES"
          )
      )
    )
  }

  y <- y[
    keep_gene,
    ,
    keep.lib.sizes =
      FALSE
  ]

  y <- calcNormFactors(
    y
  )

  sm[
    ,
    patient_factor :=
      factor(
        patient_id
      )
  ]

  sm[
    ,
    zone_factor :=
      factor(
        distance_zone,
        levels = c(
          target_zone,
          "inside"
        )
      )
  ]

  design <- model.matrix(
    ~ patient_factor +
      zone_factor,
    data =
      sm
  )

  y <- estimateDisp(
    y,
    design,
    robust =
      TRUE
  )

  fit <- glmQLFit(
    y,
    design,
    robust =
      TRUE
  )

  coef_name <- grep(
    "^zone_factorinside$",
    colnames(
      design
    ),
    value =
      TRUE
  )

  if (
    length(
      coef_name
    ) !=
      1L
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            target_zone =
              target_zone,
            paired_patients =
              uniqueN(
                sm$
                  patient_id
              ),
            status =
              "ZONE_COEFFICIENT_UNRESOLVED"
          )
      )
    )
  }

  qlf <- glmQLFTest(
    fit,
    coef =
      which(
        colnames(
          design
        ) ==
          coef_name
      )
  )

  tt <- as.data.table(
    topTags(
      qlf,
      n =
        Inf,
      sort.by =
        "none"
    )$
      table,
    keep.rownames =
      "gene"
  )

  tt[
    ,
    `:=`(
      panel_source =
        panel_name,
      analysis_subset =
        subset_name,
      contrast =
        paste0(
          "inside_vs_",
          target_zone
        ),
      paired_patients =
        uniqueN(
          sm$
            patient_id
        ),
      signed_statistic =
        sign(
          logFC
        ) *
        sqrt(
          pmax(
            F,
            0
          )
        )
    )
  ]

  top <- tt[
    order(
      PValue
    ),
    head(
      .SD,
      TOP_N_GENES_SUMMARY
    )
  ]

  stat <- tt$
    signed_statistic

  names(
    stat
  ) <- tt$
    gene

  go_result <- run_camera_go(
    statistic =
      stat,
    go_object =
      go_object,
    test_type =
      "paired_zone_DE",
    panel_name =
      panel_name,
    subset_name =
      subset_name,
    zone_name =
      paste0(
        "inside_vs_",
        target_zone
      ),
    contrast_name =
      paste0(
        "inside_vs_",
        target_zone
      )
  )

  list(
    result =
      tt,
    top =
      top,
    go =
      go_result,
    audit =
      data.table(
        panel_source =
          panel_name,
        analysis_subset =
          subset_name,
        target_zone =
          target_zone,
        paired_patients =
          uniqueN(
            sm$
              patient_id
          ),
        eligible_genes =
          nrow(
            tt
          ),
        status =
          "SUCCESS"
      )
  )
}

run_delta_group_limma <- function(
  logcpm,
  sample_meta,
  subset_name,
  panel_name,
  target_zone,
  go_object
) {
  inside_samples <- sample_meta[
    distance_zone ==
      "inside" &
      cell_count >=
        MIN_CELLS_BY_SUBSET[[subset_name]]
  ]

  target_samples <- sample_meta[
    distance_zone ==
      target_zone &
      cell_count >=
        MIN_CELLS_BY_SUBSET[[subset_name]]
  ]

  paired <- merge(
    inside_samples[
      ,
      .(
        patient_id,
        group4,
        inside_sample_id =
          sample_id
      )
    ],
    target_samples[
      ,
      .(
        patient_id,
        target_sample_id =
          sample_id
      )
    ],
    by =
      "patient_id",
    all =
      FALSE,
    sort =
      FALSE
  )

  if (
    nrow(
      paired
    ) <
      MIN_PAIRED_PATIENTS
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            target_zone =
              target_zone,
            paired_patients =
              nrow(
                paired
              ),
            status =
              "INSUFFICIENT_PAIRED_PATIENTS"
          )
      )
    )
  }

  group_counts <- table(
    factor(
      paired$
        group4,
      levels =
        GROUP4_LEVELS
    )
  )

  if (
    any(
      group_counts <
        MIN_PATIENTS_PER_GROUP
    )
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            target_zone =
              target_zone,
            paired_patients =
              nrow(
                paired
              ),
            status =
              "INSUFFICIENT_GROUP_PATIENTS_FOR_DELTA"
          )
      )
    )
  }

  inside_idx <- match(
    paired$
      inside_sample_id,
    colnames(
      logcpm
    )
  )

  target_idx <- match(
    paired$
      target_sample_id,
    colnames(
      logcpm
    )
  )

  keep_pair <- !is.na(
    inside_idx
  ) &
    !is.na(
      target_idx
    )

  paired <- paired[
    keep_pair
  ]

  inside_idx <- inside_idx[
    keep_pair
  ]

  target_idx <- target_idx[
    keep_pair
  ]

  relevant_idx <- unique(
    c(
      inside_idx,
      target_idx
    )
  )

  eligible_gene <- rowSums(
    logcpm[
      ,
      relevant_idx,
      drop = FALSE
    ] >=
      log2(
        MIN_CPM
      )
  ) >=
    MIN_SAMPLES_GENE

  delta <- logcpm[
    eligible_gene,
    inside_idx,
    drop = FALSE
  ] -
    logcpm[
      eligible_gene,
      target_idx,
      drop = FALSE
    ]

  colnames(
    delta
  ) <- paired$
    patient_id

  if (
    nrow(
      delta
    ) <
      10L
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            target_zone =
              target_zone,
            paired_patients =
              nrow(
                paired
              ),
            status =
              "TOO_FEW_ELIGIBLE_GENES_FOR_DELTA"
          )
      )
    )
  }

  design <- model.matrix(
    ~ 0 +
      group4,
    data =
      paired
  )

  colnames(
    design
  ) <- GROUP4_LEVELS

  fit <- lmFit(
    delta,
    design
  )

  rows <- list()
  go_rows <- list()
  ri <- 0L
  gi <- 0L

  for (
    cname in
    names(
      contrast_vectors()
    )
  ) {
    cv <- contrast_vectors()[[cname]]

    cm <- matrix(
      cv,
      ncol =
        1L
    )

    rownames(
      cm
    ) <- GROUP4_LEVELS

    colnames(
      cm
    ) <- cname

    fit2 <- eBayes(
      contrasts.fit(
        fit,
        cm
      )
    )

    tt <- as.data.table(
      topTable(
        fit2,
        coef =
          1L,
        number =
          Inf,
        sort.by =
          "none"
      ),
      keep.rownames =
        "gene"
    )

    tt[
      ,
      `:=`(
        panel_source =
          panel_name,
        analysis_subset =
          subset_name,
        zone_delta =
          paste0(
            "inside_minus_",
            target_zone
          ),
        contrast =
          cname
      )
    ]

    ri <- ri + 1L

    rows[[ri]] <-
      tt

    if (
      cname %in%
        GO_PRIMARY_CONTRASTS
    ) {
      stat <- tt$
        t

      names(
        stat
      ) <- tt$
        gene

      go_now <- run_camera_go(
        statistic =
          stat,
        go_object =
          go_object,
        test_type =
          "group_effect_on_zone_delta",
        panel_name =
          panel_name,
        subset_name =
          subset_name,
        zone_name =
          paste0(
            "inside_minus_",
            target_zone
          ),
        contrast_name =
          cname
      )

      if (
        nrow(
          go_now
        ) >
          0L
      ) {
        gi <- gi + 1L
        go_rows[[gi]] <-
          go_now
      }
    }
  }

  result <- rbindlist(
    rows,
    use.names = TRUE,
    fill = TRUE
  )

  top <- result[
    order(
      P.Value
    ),
    head(
      .SD,
      TOP_N_GENES_SUMMARY
    ),
    by =
      contrast
  ]

  go_result <- if (
    length(
      go_rows
    ) >
      0L
  ) {
    rbindlist(
      go_rows,
      use.names = TRUE,
      fill = TRUE
    )
  } else {
    data.table()
  }

  list(
    result =
      result,
    top =
      top,
    go =
      go_result,
    audit =
      data.table(
        panel_source =
          panel_name,
        analysis_subset =
          subset_name,
        target_zone =
          target_zone,
        paired_patients =
          nrow(
            paired
          ),
        eligible_genes =
          nrow(
            result[
              contrast ==
                names(
                  contrast_vectors()
                )[[1L]]
            ]
          ),
        status =
          "SUCCESS"
      )
  )
}

run_radial_gene_slopes <- function(
  logcpm,
  sample_meta,
  subset_name,
  panel_name,
  go_object
) {
  eligible_gene <- rowSums(
    logcpm >=
      log2(
        MIN_CPM
      )
  ) >=
    MIN_SAMPLES_GENE

  logcpm_use <- logcpm[
    eligible_gene,
    ,
    drop = FALSE
  ]

  if (
    nrow(
      logcpm_use
    ) <
      10L
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        slope_matrix =
          NULL,
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            patients_with_slope =
              0L,
            status =
              "TOO_FEW_ELIGIBLE_GENES_FOR_RADIAL_SLOPE"
          )
      )
    )
  }

  patients <- unique(
    sample_meta$
      patient_id
  )

  slope_list <- list()
  patient_group <- character()

  for (
    pid in
    patients
  ) {
    sm <- sample_meta[
      patient_id ==
        pid &
        cell_count >=
          MIN_CELLS_BY_SUBSET[[subset_name]]
    ]

    sm <- sm[
      !is.na(
        distance_zone
      )
    ]

    if (
      uniqueN(
        sm$
          distance_zone
      ) <
        3L
    ) {
      next
    }

    idx <- match(
      sm$
        sample_id,
      colnames(
        logcpm
      )
    )

    keep <- !is.na(
      idx
    )

    sm <- sm[
      keep
    ]

    idx <- idx[
      keep
    ]

    if (
      nrow(
        sm
      ) <
        3L
    ) {
      next
    }

    x <- as.numeric(
      ZONE_INDEX[
        as.character(
          sm$
            distance_zone
        )
      ]
    )

    if (
      length(
        unique(
          x
        )
      ) <
        3L
    ) {
      next
    }

    y <- logcpm_use[
      ,
      idx,
      drop = FALSE
    ]

    xc <- x -
      mean(
        x
      )

    denom <- sum(
      xc^2
    )

    if (
      denom <=
        0
    ) {
      next
    }

    slope <- as.numeric(
      y %*%
        xc /
        denom
    )

    names(
      slope
    ) <- rownames(
      logcpm_use
    )

    slope_list[[pid]] <-
      slope

    patient_group[[pid]] <-
      as.character(
        sm$
          group4[[1L]]
      )
  }

  if (
    length(
      slope_list
    ) <
      MIN_PATIENTS_SLOPE
  ) {
    return(
      list(
        result =
          data.table(),
        top =
          data.table(),
        go =
          data.table(),
        slope_matrix =
          NULL,
        audit =
          data.table(
            panel_source =
              panel_name,
            analysis_subset =
              subset_name,
            patients_with_slope =
              length(
                slope_list
              ),
            status =
              "INSUFFICIENT_PATIENT_SLOPES"
          )
      )
    )
  }

  slope_matrix <- do.call(
    cbind,
    slope_list
  )

  colnames(
    slope_matrix
  ) <- names(
    slope_list
  )

  # Overall radial slope irrespective group.
  fit0 <- eBayes(
    lmFit(
      slope_matrix,
      matrix(
        1,
        nrow =
          ncol(
            slope_matrix
          ),
        ncol =
          1L,
        dimnames = list(
          colnames(
            slope_matrix
          ),
          "Intercept"
        )
      )
    )
  )

  overall <- as.data.table(
    topTable(
      fit0,
      coef =
        1L,
      number =
        Inf,
      sort.by =
        "none"
    ),
    keep.rownames =
      "gene"
  )

  overall[
    ,
    `:=`(
      panel_source =
        panel_name,
      analysis_subset =
        subset_name,
      contrast =
        "Overall_radial_slope"
    )
  ]

  result_rows <- list(
    Overall_radial_slope =
      overall
  )

  go_rows <- list()

  stat0 <- overall$
    t

  names(
    stat0
  ) <- overall$
    gene

  go0 <- run_camera_go(
    statistic =
      stat0,
    go_object =
      go_object,
    test_type =
      "radial_gene_slope",
    panel_name =
      panel_name,
    subset_name =
      subset_name,
    zone_name =
      "inside_to_distal",
    contrast_name =
      "Overall_radial_slope"
  )

  if (
    nrow(
      go0
    ) >
      0L
  ) {
    go_rows[["Overall_radial_slope"]] <-
      go0
  }

  group_vec <- factor(
    patient_group[
      colnames(
        slope_matrix
      )
    ],
    levels =
      GROUP4_LEVELS
  )

  group_counts <- table(
    group_vec
  )

  if (
    all(
      group_counts >=
        MIN_PATIENTS_PER_GROUP
    )
  ) {
    design <- model.matrix(
      ~ 0 +
        group_vec
    )

    colnames(
      design
    ) <- GROUP4_LEVELS

    fit <- lmFit(
      slope_matrix,
      design
    )

    for (
      cname in
      names(
        contrast_vectors()
      )
    ) {
      cv <- contrast_vectors()[[cname]]

      cm <- matrix(
        cv,
        ncol =
          1L
      )

      rownames(
        cm
      ) <- GROUP4_LEVELS

      colnames(
        cm
      ) <- cname

      fit2 <- eBayes(
        contrasts.fit(
          fit,
          cm
        )
      )

      tt <- as.data.table(
        topTable(
          fit2,
          coef =
            1L,
          number =
            Inf,
          sort.by =
            "none"
        ),
        keep.rownames =
          "gene"
      )

      tt[
        ,
        `:=`(
          panel_source =
            panel_name,
          analysis_subset =
            subset_name,
          contrast =
            cname
        )
      ]

      result_rows[[cname]] <-
        tt

      if (
        cname %in%
          GO_PRIMARY_CONTRASTS
      ) {
        st <- tt$
          t

        names(
          st
        ) <- tt$
          gene

        go_now <- run_camera_go(
          statistic =
            st,
          go_object =
            go_object,
          test_type =
            "group_effect_on_radial_slope",
          panel_name =
            panel_name,
          subset_name =
            subset_name,
          zone_name =
            "inside_to_distal",
          contrast_name =
            cname
        )

        if (
          nrow(
            go_now
          ) >
            0L
        ) {
          go_rows[[cname]] <-
            go_now
        }
      }
    }
  }

  result <- rbindlist(
    result_rows,
    use.names = TRUE,
    fill = TRUE
  )

  top <- result[
    order(
      P.Value
    ),
    head(
      .SD,
      TOP_N_GENES_SUMMARY
    ),
    by =
      contrast
  ]

  go_result <- if (
    length(
      go_rows
    ) >
      0L
  ) {
    rbindlist(
      go_rows,
      use.names = TRUE,
      fill = TRUE
    )
  } else {
    data.table()
  }

  list(
    result =
      result,
    top =
      top,
    go =
      go_result,
    slope_matrix =
      slope_matrix,
    audit =
      data.table(
        panel_source =
          panel_name,
        analysis_subset =
          subset_name,
        patients_with_slope =
          ncol(
            slope_matrix
          ),
        status =
          "SUCCESS"
      )
  )
}


# ==================================================================================================
# 06. Read locked TLS distance table and audit continuous distance availability
# ==================================================================================================

message(
  "[06] Reading locked TLS-distance table..."
)

distance_dt <- fread(
  DISTANCE_PATH,
  na.strings = c(
    "",
    "NA",
    "N/A"
  ),
  showProgress = TRUE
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
    "Locked distance table missing required columns: ",
    paste(
      missing_distance,
      collapse = ", "
    ),
    call. = FALSE
  )
}

safe_fwrite(
  data.table(
    column =
      names(
        distance_dt
      ),
    class =
      vapply(
        distance_dt,
        function(x) {
          paste(
            class(
              x
            ),
            collapse = ";"
          )
        },
        FUN.VALUE =
          character(1)
      )
  ),
  file.path(
    DIR_AUDIT,
    "01_distance_table_schema.tsv"
  )
)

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

if (
  length(
    numeric_distance_candidates
  ) >
    0L
) {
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

    distance_candidate_rows[[cc]] <- data.table(
      column =
        cc,
      evaluated_cells =
        nrow(
          x
        ),
      zone_boundary_consistency =
        mean(
          expected_match
        )
    )
  }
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
      -zone_boundary_consistency
    )
  ]
} else {
  data.table()
}

safe_fwrite(
  distance_candidate_audit,
  file.path(
    DIR_AUDIT,
    "02_continuous_distance_candidate_audit.tsv"
  )
)

CONTINUOUS_DISTANCE_COL <- NA_character_

if (
  nrow(
    distance_candidate_audit
  ) >
    0L &&
    distance_candidate_audit$
      zone_boundary_consistency[[1L]] >=
      0.95
) {
  CONTINUOUS_DISTANCE_COL <-
    distance_candidate_audit$
      column[[1L]]
}

distance_dt[
  ,
  panel_source :=
    as.character(
      panel_source
    )
]

distance_dt[
  ,
  patient_id :=
    as.character(
      patient_id
    )
]

distance_dt[
  ,
  raw_cell_id :=
    as.character(
      raw_cell_id
    )
]

distance_dt[
  ,
  distance_zone :=
    factor(
      as.character(
        distance_zone
      ),
      levels =
        ZONE_LEVELS
    )
]

distance_dt <- distance_dt[
  panel_source %in%
    PANELS &
    patient_id %in%
      PATIENT_MAP$
        patient_id &
    !is.na(
      distance_zone
    ) &
    !is.na(
      raw_cell_id
    )
]

distance_for_mapping <- distance_dt[
  ,
  .(
    panel_source,
    patient_id,
    raw_cell_id,
    distance_zone
  )
]

if (
  !is.na(
    CONTINUOUS_DISTANCE_COL
  )
) {
  distance_for_mapping[
    ,
    continuous_distance_um :=
      as.numeric(
        distance_dt[[CONTINUOUS_DISTANCE_COL]]
      )
  ]

  distance_for_mapping[
    ,
    fine_distance_bin :=
      fifelse(
        distance_zone ==
          "inside",
        "inside",
        fifelse(
          abs(
            continuous_distance_um
          ) <=
            25,
          "0-25",
          fifelse(
            abs(
              continuous_distance_um
            ) <=
              50,
            "25-50",
            fifelse(
              abs(
                continuous_distance_um
              ) <=
                100,
              "50-100",
              fifelse(
                abs(
                  continuous_distance_um
                ) <=
                  150,
                "100-150",
                fifelse(
                  abs(
                    continuous_distance_um
                  ) <=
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
  distance_for_mapping[
    ,
    continuous_distance_um :=
      NA_real_
  ]

  distance_for_mapping[
    ,
    fine_distance_bin :=
      NA_character_
  ]
}

safe_fwrite(
  data.table(
    continuous_distance_column =
      CONTINUOUS_DISTANCE_COL,
    fine_distance_bins_enabled =
      !is.na(
        CONTINUOUS_DISTANCE_COL
      )
  ),
  file.path(
    DIR_AUDIT,
    "03_continuous_distance_selection.tsv"
  )
)


# ==================================================================================================
# 07. Process each panel separately
# ==================================================================================================

group_de_manifest_rows <- list()
paired_de_manifest_rows <- list()
delta_de_manifest_rows <- list()
radial_manifest_rows <- list()

group_top_rows <- list()
paired_top_rows <- list()
delta_top_rows <- list()
radial_top_rows <- list()

go_rows_all <- list()
program_value_rows <- list()
program_stat_rows <- list()
program_radial_rows <- list()
lr_expression_rows <- list()
pb_audit_rows <- list()
mapping_audit_rows <- list()
subset_audit_rows <- list()
fine_bin_composition_rows <- list()

manifest_i <- 0L
top_i <- 0L
go_i <- 0L
program_i <- 0L
program_stat_i <- 0L
program_radial_i <- 0L
lr_i <- 0L
pb_audit_i <- 0L
mapping_i <- 0L
subset_audit_i <- 0L
fine_i <- 0L

for (
  panel_now in
  PANELS
) {
  message(
    "[07] Processing panel ",
    panel_now,
    "..."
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

  panel_genes <- rownames(
    counts
  )

  if (
    anyDuplicated(
      panel_genes
    ) >
      0L
  ) {
    stop(
      panel_now,
      " counts matrix contains duplicated gene names.",
      call. = FALSE
    )
  }

  if (
    anyDuplicated(
      colnames(
        counts
      )
    ) >
      0L
  ) {
    stop(
      panel_now,
      " counts matrix contains duplicated cell IDs.",
      call. = FALSE
    )
  }

  safe_fwrite(
    data.table(
      panel_source =
        panel_now,
      assay =
        count_info$
          assay,
      counts_source =
        count_info$
          source,
      genes =
        nrow(
          counts
        ),
      cells =
        ncol(
          counts
        )
    ),
    file.path(
      DIR_AUDIT,
      paste0(
        "04_counts_source_",
        panel_now,
        ".tsv"
      )
    )
  )

  safe_fwrite(
    data.table(
      panel_source =
        panel_now,
      gene =
        panel_genes
    ),
    file.path(
      DIR_AUDIT,
      paste0(
        "04b_panel_gene_list_",
        panel_now,
        ".tsv"
      )
    )
  )

  # ----------------------------------------------------------------------------------------------
  # Validated mapping order:
  #   map ALL verified-patient cells first, then apply final-identity eligibility.
  # ----------------------------------------------------------------------------------------------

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
    duplicate_meta <- meta[
      duplicated(
        paste(
          patient_id,
          raw_cell_id,
          sep = "||"
        )
      ) |
        duplicated(
          paste(
            patient_id,
            raw_cell_id,
            sep = "||"
          ),
          fromLast = TRUE
        )
    ]

    safe_fwrite(
      duplicate_meta,
      file.path(
        DIR_AUDIT,
        paste0(
          "05a_duplicate_metadata_keys_",
          panel_now,
          ".tsv"
        )
      )
    )

    stop(
      panel_now,
      " metadata patient_id + raw_cell_id keys are duplicated.",
      call. = FALSE
    )
  }

  # Distance-centered mapping using ALL metadata rows.
  map_now <- merge(
    distance_for_mapping[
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
        annotation_final_lineage,
        core_id,
        core_region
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

  id_mapping_audit <- map_now[
    ,
    .(
      panel_source =
        panel_now,
      distance_rows =
        .N,
      mapped_by_patient_rawcell =
        sum(
          !is.na(
            seurat_cell_id
          )
        ),
      ID_mapping_fraction =
        mean(
          !is.na(
            seurat_cell_id
          )
        ),
      patients_in_distance =
        uniqueN(
          patient_id
        ),
      patients_with_ID_match =
        uniqueN(
          patient_id[
            !is.na(
              seurat_cell_id
            )
          ]
        )
    )
  ]

  mapping_i <- mapping_i + 1L

  mapping_audit_rows[[mapping_i]] <-
    id_mapping_audit

  safe_fwrite(
    id_mapping_audit,
    file.path(
      DIR_AUDIT,
      paste0(
        "05b_ID_mapping_audit_",
        panel_now,
        ".tsv"
      )
    )
  )

  if (
    id_mapping_audit$
      ID_mapping_fraction[[1L]] <
      0.999
  ) {
    unmapped_examples <- map_now[
      is.na(
        seurat_cell_id
      ),
      .(
        panel_source,
        patient_id,
        raw_cell_id,
        distance_zone,
        continuous_distance_um,
        fine_distance_bin
      )
    ][
      seq_len(
        min(
          .N,
          200L
        )
      )
    ]

    safe_fwrite(
      unmapped_examples,
      file.path(
        DIR_AUDIT,
        paste0(
          "05c_unmapped_ID_examples_",
          panel_now,
          ".tsv"
        )
      )
    )

    print(
      id_mapping_audit
    )

    stop(
      panel_now,
      " distance-to-Xenium ID mapping <99.9%. See 05b/05c audit files.",
      call. = FALSE
    )
  }

  map_now <- map_now[
    !is.na(
      seurat_cell_id
    )
  ]

  if (
    anyDuplicated(
      map_now$
        seurat_cell_id
    ) >
      0L
  ) {
    stop(
      panel_now,
      " mapped Seurat cell IDs are duplicated.",
      call. = FALSE
    )
  }

  # Final-identity eligibility is applied only AFTER successful ID mapping.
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

  final_identity_audit <- map_now[
    ,
    .(
      panel_source =
        panel_now,
      ID_mapped_cells =
        .N,
      annotation_present =
        sum(
          annotation_present
        ),
      lineage_present =
        sum(
          lineage_present
        ),
      explicit_Doublet_Flag_Unresolved =
        sum(
          bad_ann |
            bad_lin
        ),
      final_identity_eligible_cells =
        sum(
          final_identity_eligible
        ),
      final_identity_eligible_fraction =
        mean(
          final_identity_eligible
        )
    )
  ]

  safe_fwrite(
    final_identity_audit,
    file.path(
      DIR_AUDIT,
      paste0(
        "05d_final_identity_eligibility_",
        panel_now,
        ".tsv"
      )
    )
  )

  map_now <- map_now[
    final_identity_eligible %in%
      TRUE
  ]

  if (
    nrow(
      map_now
    ) ==
      0L
  ) {
    stop(
      panel_now,
      " has zero final-identity-eligible niche cells after successful ID mapping.",
      call. = FALSE
    )
  }

  # Counts are aligned only after the final-identity subset is fixed.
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
    missing_count_cells <- map_now[
      is.na(
        count_idx
      ),
      .(
        panel_source,
        patient_id,
        raw_cell_id,
        seurat_cell_id,
        annotation_final,
        annotation_final_lineage
      )
    ][
      seq_len(
        min(
          .N,
          200L
        )
      )
    ]

    safe_fwrite(
      missing_count_cells,
      file.path(
        DIR_AUDIT,
        paste0(
          "05e_final_identity_cells_missing_counts_",
          panel_now,
          ".tsv"
        )
      )
    )

    stop(
      panel_now,
      " final-identity-eligible mapped cells are missing from the counts matrix.",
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

  map_now <- add_analysis_flags(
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
      " mapped cells contain invalid patient/group assignments.",
      call. = FALSE
    )
  }

  annotation_subset_audit <- unique(
    map_now[
      ,
      .(
        annotation_final,
        annotation_final_lineage,
        flag_B,
        flag_T,
        flag_CD8_T,
        flag_Treg,
        flag_Plasma,
        flag_FDC_like,
        flag_Endothelial,
        flag_CAF,
        flag_Epithelial,
        flag_PDAC_classical
      )
    ]
  )

  safe_fwrite(
    annotation_subset_audit,
    file.path(
      DIR_AUDIT,
      paste0(
        "07a_annotation_to_subset_",
        panel_now,
        ".tsv"
      )
    )
  )

  # Analysis-subset audit.
  for (
    subset_now in
    ANALYSIS_SUBSETS
  ) {
    flag <- get_subset_flag(
      map_now,
      subset_now
    )

    subset_audit_i <- subset_audit_i + 1L

    subset_audit_rows[[subset_audit_i]] <- data.table(
      panel_source =
        panel_now,
      analysis_subset =
        subset_now,
      cells =
        sum(
          flag,
          na.rm = TRUE
        ),
      patients =
        uniqueN(
          map_now[
            which(
              flag
            ),
            patient_id
          ]
        )
    )
  }

  # Fine-bin cell-composition output when continuous distance is available.
  if (
    !is.na(
      CONTINUOUS_DISTANCE_COL
    )
  ) {
    for (
      subset_now in
      ANALYSIS_SUBSETS
    ) {
      flag <- get_subset_flag(
        map_now,
        subset_now
      )

      if (
        sum(
          flag
        ) ==
          0L
      ) {
        next
      }

      fine_i <- fine_i + 1L

      fine_now <- map_now[
        flag &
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
          fine_distance_bin
        )
      ]

      fine_now[
        ,
        analysis_subset :=
          subset_now
      ]

      setcolorder(
        fine_now,
        c(
          "panel_source",
          "patient_id",
          "group4",
          "analysis_subset",
          "fine_distance_bin",
          "cells"
        )
      )

      fine_bin_composition_rows[[fine_i]] <-
        fine_now
    }
  }

  go_object_panel <- build_go_sets(
    panel_genes
  )

  safe_fwrite(
    data.table(
      panel_source =
        panel_now,
      panel_genes =
        length(
          panel_genes
        ),
      GO_available =
        !is.null(
          go_object_panel
        ),
      GO_sets =
        if (
          is.null(
            go_object_panel
          )
        ) {
          0L
        } else {
          length(
            go_object_panel$
              sets
          )
        }
    ),
    file.path(
      DIR_AUDIT,
      paste0(
        "05_GO_universe_",
        panel_now,
        ".tsv"
      )
    )
  )

  # ----------------------------------------------------------------------------------------------
  # Per analysis subset
  # ----------------------------------------------------------------------------------------------

  for (
    subset_now in
    ANALYSIS_SUBSETS
  ) {
    message(
      "  - ",
      panel_now,
      " / ",
      subset_now
    )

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
      pb_audit_i <- pb_audit_i + 1L

      pb_audit_rows[[pb_audit_i]] <- data.table(
        panel_source =
          panel_now,
        analysis_subset =
          subset_now,
        status =
          "TOO_FEW_TOTAL_CELLS",
        total_cells =
          nrow(
            sub_meta
          )
      )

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
        " subset contains cells missing from panel count matrix.",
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
            distance_zone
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

    aggregation_matrix <- sparse.model.matrix(
      ~ 0 +
        sample_factor
    )

    colnames(
      aggregation_matrix
    ) <- levels(
      sample_factor
    )

    pb_counts <- sub_counts %*%
      aggregation_matrix

    colnames(
      pb_counts
    ) <- levels(
      sample_factor
    )

    cell_counts <- as.data.table(
      table(
        sub_meta$
          sample_id
      )
    )

    setnames(
      cell_counts,
      c(
        "sample_id",
        "cell_count"
      )
    )

    sample_meta <- unique(
      sub_meta[
        ,
        .(
          sample_id,
          patient_id,
          ABO_group,
          treatment,
          group4,
          distance_zone,
          core_id,
          core_region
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

    sample_meta[
      ,
      distance_zone :=
        factor(
          as.character(
            distance_zone
          ),
          levels =
            ZONE_LEVELS
        )
    ]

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

    pb_audit_i <- pb_audit_i + 1L

    pb_audit_rows[[pb_audit_i]] <- data.table(
      panel_source =
        panel_now,
      analysis_subset =
        subset_now,
      status =
        "PSEUDOBULK_CREATED",
      total_cells =
        nrow(
          sub_meta
        ),
      pseudobulk_samples =
        nrow(
          sample_meta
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

    pb_dir <- file.path(
      DIR_PB,
      panel_now,
      subset_now
    )

    dir.create(
      pb_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    saveRDS(
      pb_counts,
      file.path(
        pb_dir,
        "pseudobulk_counts.rds"
      ),
      compress =
        TRUE
    )

    safe_fwrite(
      sample_meta,
      file.path(
        pb_dir,
        "pseudobulk_sample_metadata.tsv"
      )
    )

    # TMM logCPM for delta / radial / program analyses.
    y_all <- DGEList(
      counts =
        pb_counts
    )

    y_all <- calcNormFactors(
      y_all
    )

    logcpm <- cpm(
      y_all,
      log =
        TRUE,
      prior.count =
        0.5
    )

    # --------------------------------------------------------------------------------------------
    # A. Group DE within each distance zone
    # --------------------------------------------------------------------------------------------

    for (
      zone_now in
      ZONE_LEVELS
    ) {
      rr <- tryCatch(
        run_edger_group_by_zone(
          counts_mat =
            pb_counts,
          sample_meta =
            sample_meta,
          subset_name =
            subset_now,
          panel_name =
            panel_now,
          zone_name =
            zone_now,
          go_object =
            go_object_panel
        ),
        error =
          function(e) {
            list(
              result =
                data.table(),
              top =
                data.table(),
              go =
                data.table(),
              audit =
                data.table(
                  panel_source =
                    panel_now,
                  analysis_subset =
                    subset_now,
                  distance_zone =
                    zone_now,
                  status =
                    paste0(
                      "ERROR: ",
                      conditionMessage(
                        e
                      )
                    )
                )
            )
          }
      )

      test_id <- paste(
        "groupDE",
        panel_now,
        subset_now,
        zone_now,
        sep = "__"
      )

      result_path <- file.path(
        DIR_GROUP_DE,
        paste0(
          safe_name(
            test_id
          ),
          ".tsv.gz"
        )
      )

      if (
        nrow(
          rr$
            result
        ) >
          0L
      ) {
        fwrite(
          rr$
            result,
          result_path,
          sep = "\t",
          na = "NA",
          quote = FALSE,
          compress =
            "gzip"
        )
      }

      manifest_i <- manifest_i + 1L

      group_de_manifest_rows[[manifest_i]] <- data.table(
        test_id =
          test_id,
        panel_source =
          panel_now,
        analysis_subset =
          subset_now,
        distance_zone =
          zone_now,
        result_path =
          if (
            file.exists(
              result_path
            )
          ) {
            result_path
          } else {
            NA_character_
          },
        status =
          rr$
            audit$
            status[[1L]]
      )

      if (
        nrow(
          rr$
            top
        ) >
          0L
      ) {
        top_i <- top_i + 1L
        group_top_rows[[top_i]] <-
          rr$
            top
      }

      if (
        nrow(
          rr$
            go
        ) >
          0L
      ) {
        go_i <- go_i + 1L
        go_rows_all[[go_i]] <-
          rr$
            go
      }
    }

    # --------------------------------------------------------------------------------------------
    # B/C. Paired zone DE + group effect on zone delta
    # --------------------------------------------------------------------------------------------

    for (
      target_zone in
      ZONE_COMPARISONS
    ) {
      paired_rr <- tryCatch(
        run_paired_zone_edger(
          counts_mat =
            pb_counts,
          sample_meta =
            sample_meta,
          subset_name =
            subset_now,
          panel_name =
            panel_now,
          target_zone =
            target_zone,
          go_object =
            go_object_panel
        ),
        error =
          function(e) {
            list(
              result =
                data.table(),
              top =
                data.table(),
              go =
                data.table(),
              audit =
                data.table(
                  panel_source =
                    panel_now,
                  analysis_subset =
                    subset_now,
                  target_zone =
                    target_zone,
                  status =
                    paste0(
                      "ERROR: ",
                      conditionMessage(
                        e
                      )
                    )
                )
            )
          }
      )

      test_id <- paste(
        "pairedZoneDE",
        panel_now,
        subset_now,
        paste0(
          "inside_vs_",
          target_zone
        ),
        sep = "__"
      )

      result_path <- file.path(
        DIR_ZONE_DE,
        paste0(
          safe_name(
            test_id
          ),
          ".tsv.gz"
        )
      )

      if (
        nrow(
          paired_rr$
            result
        ) >
          0L
      ) {
        fwrite(
          paired_rr$
            result,
          result_path,
          sep = "\t",
          na = "NA",
          quote = FALSE,
          compress =
            "gzip"
        )
      }

      manifest_i <- manifest_i + 1L

      paired_de_manifest_rows[[manifest_i]] <- data.table(
        test_id =
          test_id,
        panel_source =
          panel_now,
        analysis_subset =
          subset_now,
        zone_comparison =
          paste0(
            "inside_vs_",
            target_zone
          ),
        result_path =
          if (
            file.exists(
              result_path
            )
          ) {
            result_path
          } else {
            NA_character_
          },
        status =
          paired_rr$
            audit$
            status[[1L]]
      )

      if (
        nrow(
          paired_rr$
            top
        ) >
          0L
      ) {
        top_i <- top_i + 1L
        paired_top_rows[[top_i]] <-
          paired_rr$
            top
      }

      if (
        nrow(
          paired_rr$
            go
        ) >
          0L
      ) {
        go_i <- go_i + 1L
        go_rows_all[[go_i]] <-
          paired_rr$
            go
      }

      delta_rr <- tryCatch(
        run_delta_group_limma(
          logcpm =
            logcpm,
          sample_meta =
            sample_meta,
          subset_name =
            subset_now,
          panel_name =
            panel_now,
          target_zone =
            target_zone,
          go_object =
            go_object_panel
        ),
        error =
          function(e) {
            list(
              result =
                data.table(),
              top =
                data.table(),
              go =
                data.table(),
              audit =
                data.table(
                  panel_source =
                    panel_now,
                  analysis_subset =
                    subset_now,
                  target_zone =
                    target_zone,
                  status =
                    paste0(
                      "ERROR: ",
                      conditionMessage(
                        e
                      )
                    )
                )
            )
          }
      )

      delta_test_id <- paste(
        "zoneDeltaGroup",
        panel_now,
        subset_now,
        paste0(
          "inside_minus_",
          target_zone
        ),
        sep = "__"
      )

      delta_path <- file.path(
        DIR_ZONE_DE,
        paste0(
          safe_name(
            delta_test_id
          ),
          ".tsv.gz"
        )
      )

      if (
        nrow(
          delta_rr$
            result
        ) >
          0L
      ) {
        fwrite(
          delta_rr$
            result,
          delta_path,
          sep = "\t",
          na = "NA",
          quote = FALSE,
          compress =
            "gzip"
        )
      }

      manifest_i <- manifest_i + 1L

      delta_de_manifest_rows[[manifest_i]] <- data.table(
        test_id =
          delta_test_id,
        panel_source =
          panel_now,
        analysis_subset =
          subset_now,
        zone_delta =
          paste0(
            "inside_minus_",
            target_zone
          ),
        result_path =
          if (
            file.exists(
              delta_path
            )
          ) {
            delta_path
          } else {
            NA_character_
          },
        status =
          delta_rr$
            audit$
            status[[1L]]
      )

      if (
        nrow(
          delta_rr$
            top
        ) >
          0L
      ) {
        top_i <- top_i + 1L
        delta_top_rows[[top_i]] <-
          delta_rr$
            top
      }

      if (
        nrow(
          delta_rr$
            go
        ) >
          0L
      ) {
        go_i <- go_i + 1L
        go_rows_all[[go_i]] <-
          delta_rr$
            go
      }
    }

    # --------------------------------------------------------------------------------------------
    # D. Radial gene slopes
    # --------------------------------------------------------------------------------------------

    radial_rr <- tryCatch(
      run_radial_gene_slopes(
        logcpm =
          logcpm,
        sample_meta =
          sample_meta,
        subset_name =
          subset_now,
        panel_name =
          panel_now,
        go_object =
          go_object_panel
      ),
      error =
        function(e) {
          list(
            result =
              data.table(),
            top =
              data.table(),
            go =
              data.table(),
            slope_matrix =
              NULL,
            audit =
              data.table(
                panel_source =
                  panel_now,
                analysis_subset =
                  subset_now,
                status =
                  paste0(
                    "ERROR: ",
                    conditionMessage(
                      e
                    )
                  )
              )
          )
        }
    )

    radial_test_id <- paste(
      "radialGeneSlope",
      panel_now,
      subset_now,
      sep = "__"
    )

    radial_path <- file.path(
      DIR_RADIAL,
      paste0(
        safe_name(
          radial_test_id
        ),
        ".tsv.gz"
      )
    )

    if (
      nrow(
        radial_rr$
          result
      ) >
        0L
    ) {
      fwrite(
        radial_rr$
          result,
        radial_path,
        sep = "\t",
        na = "NA",
        quote = FALSE,
        compress =
          "gzip"
      )
    }

    manifest_i <- manifest_i + 1L

    radial_manifest_rows[[manifest_i]] <- data.table(
      test_id =
        radial_test_id,
      panel_source =
        panel_now,
      analysis_subset =
        subset_now,
      result_path =
        if (
          file.exists(
            radial_path
          )
        ) {
          radial_path
        } else {
          NA_character_
        },
      status =
        radial_rr$
          audit$
          status[[1L]]
    )

    if (
      nrow(
        radial_rr$
          top
      ) >
        0L
    ) {
      top_i <- top_i + 1L
      radial_top_rows[[top_i]] <-
        radial_rr$
          top
    }

    if (
      nrow(
        radial_rr$
          go
      ) >
        0L
    ) {
      go_i <- go_i + 1L
      go_rows_all[[go_i]] <-
        radial_rr$
          go
    }

    # --------------------------------------------------------------------------------------------
    # Program scores
    # --------------------------------------------------------------------------------------------

    programs_for_subset <- names(
      PROGRAM_SUBSETS
    )[
      vapply(
        PROGRAM_SUBSETS,
        function(x) {
          subset_now %in%
            x
        },
        FUN.VALUE =
          logical(1)
      )
    ]

    if (
      length(
        programs_for_subset
      ) >
        0L
    ) {
      for (
        program_now in
        programs_for_subset
      ) {
        requested <- PROGRAM_DEFS[[program_now]]

        available <- intersect(
          requested,
          rownames(
            logcpm
          )
        )

        if (
          length(
            available
          ) <
            2L
        ) {
          program_i <- program_i + 1L

          program_value_rows[[program_i]] <- data.table(
            panel_source =
              panel_now,
            analysis_subset =
              subset_now,
            program =
              program_now,
            status =
              "INSUFFICIENT_AVAILABLE_GENES",
            requested_genes =
              paste(
                requested,
                collapse = ";"
              ),
            available_genes =
              paste(
                available,
                collapse = ";"
              )
          )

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
              ),
            status =
              "SUCCESS"
          )
        ]

        program_i <- program_i + 1L

        program_value_rows[[program_i]] <-
          values

        # Group statistics per zone.
        for (
          zone_now in
          ZONE_LEVELS
        ) {
          stat_now <- run_simple_group_metric(
            dt =
              values[
                distance_zone ==
                  zone_now &
                  cell_count >=
                    MIN_CELLS_BY_SUBSET[[subset_now]]
              ],
            value_col =
              "program_score",
            endpoint_name =
              paste0(
                subset_now,
                "__",
                program_now
              ),
            panel_name =
              panel_now,
            zone_name =
              zone_now
          )

          if (
            nrow(
              stat_now
            ) >
              0L
          ) {
            program_stat_i <- program_stat_i + 1L
            program_stat_rows[[program_stat_i]] <-
              stat_now
          }
        }

        # Patient program radial slopes.
        patient_slope_rows <- list()
        psi <- 0L

        for (
          pid in
          unique(
            values$
              patient_id
          )
        ) {
          xx <- values[
            patient_id ==
              pid &
              cell_count >=
                MIN_CELLS_BY_SUBSET[[subset_now]] &
              is.finite(
                program_score
              )
          ]

          if (
            uniqueN(
              xx$
                distance_zone
            ) <
              3L
          ) {
            next
          }

          xz <- as.numeric(
            ZONE_INDEX[
              as.character(
                xx$
                  distance_zone
              )
            ]
          )

          fit_program <- lm(
            xx$
              program_score ~
              xz
          )

          psi <- psi + 1L

          patient_slope_rows[[psi]] <- data.table(
            panel_source =
              panel_now,
            patient_id =
              pid,
            group4 =
              xx$
                group4[[1L]],
            analysis_subset =
              subset_now,
            program =
              program_now,
            program_radial_slope =
              coef(
                fit_program
              )[[2L]]
          )
        }

        patient_program_slopes <- if (
          length(
            patient_slope_rows
          ) >
            0L
        ) {
          rbindlist(
            patient_slope_rows,
            use.names = TRUE,
            fill = TRUE
          )
        } else {
          data.table()
        }

        if (
          nrow(
            patient_program_slopes
          ) >
            0L
        ) {
          stat_slope <- run_simple_group_metric(
            dt =
              patient_program_slopes,
            value_col =
              "program_radial_slope",
            endpoint_name =
              paste0(
                subset_now,
                "__",
                program_now,
                "__radial_slope"
              ),
            panel_name =
              panel_now,
            zone_name =
              "inside_to_distal"
          )

          if (
            nrow(
              stat_slope
            ) >
              0L
          ) {
            program_radial_i <- program_radial_i + 1L
            program_radial_rows[[program_radial_i]] <-
              stat_slope
          }
        }
      }
    }

    # --------------------------------------------------------------------------------------------
    # Interaction-ready ligand/receptor expression
    # --------------------------------------------------------------------------------------------

    lr_genes <- unique(
      c(
        LR_PAIRS$
          ligand[
          LR_PAIRS$
            source_subset ==
            subset_now
        ],
        LR_PAIRS$
          receptor[
          LR_PAIRS$
            target_subset ==
            subset_now
        ]
      )
    )

    lr_genes <- intersect(
      lr_genes,
      rownames(
        logcpm
      )
    )

    if (
      length(
        lr_genes
      ) >
        0L
    ) {
      lr_long <- as.data.table(
        as.table(
          logcpm[
            lr_genes,
            ,
            drop = FALSE
          ]
        )
      )

      setnames(
        lr_long,
        c(
          "gene",
          "sample_id",
          "logCPM"
        )
      )

      lr_long <- merge(
        lr_long,
        sample_meta[
          ,
          .(
            sample_id,
            patient_id,
            group4,
            distance_zone,
            cell_count
          )
        ],
        by =
          "sample_id",
        all.x =
          TRUE,
        sort =
          FALSE
      )

      lr_long[
        ,
        `:=`(
          panel_source =
            panel_now,
          analysis_subset =
            subset_now
        )
      ]

      lr_i <- lr_i + 1L

      lr_expression_rows[[lr_i]] <-
        lr_long
    }

    rm(
      sub_counts,
      aggregation_matrix,
      pb_counts,
      logcpm,
      y_all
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
# 08. Save global audits / manifests / summaries
# ==================================================================================================

message(
  "[08] Saving combined audits and manifests..."
)

safe_fwrite(
  safe_fwrite_go_status,
  file.path(
    DIR_AUDIT,
    "00_GO_package_status.tsv"
  )
)

mapping_audit <- rbindlist(
  mapping_audit_rows,
  use.names = TRUE,
  fill = TRUE
)

subset_audit <- rbindlist(
  subset_audit_rows,
  use.names = TRUE,
  fill = TRUE
)

pb_audit <- rbindlist(
  pb_audit_rows,
  use.names = TRUE,
  fill = TRUE
)

safe_fwrite(
  mapping_audit,
  file.path(
    DIR_AUDIT,
    "06_distance_Xenium_ID_mapping.tsv"
  )
)

safe_fwrite(
  subset_audit,
  file.path(
    DIR_AUDIT,
    "07_cell_subset_eligibility.tsv"
  )
)

safe_fwrite(
  pb_audit,
  file.path(
    DIR_AUDIT,
    "08_pseudobulk_audit.tsv"
  )
)

if (
  length(
    fine_bin_composition_rows
  ) >
    0L
) {
  fine_bin_composition <- rbindlist(
    fine_bin_composition_rows,
    use.names = TRUE,
    fill = TRUE
  )

  safe_fwrite(
    fine_bin_composition,
    file.path(
      DIR_PB,
      "00_fine_distance_bin_cell_composition.tsv"
    )
  )
}

group_manifest <- if (
  length(
    group_de_manifest_rows
  ) >
    0L
) {
  rbindlist(
    group_de_manifest_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

paired_manifest <- if (
  length(
    paired_de_manifest_rows
  ) >
    0L
) {
  rbindlist(
    paired_de_manifest_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

delta_manifest <- if (
  length(
    delta_de_manifest_rows
  ) >
    0L
) {
  rbindlist(
    delta_de_manifest_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

radial_manifest <- if (
  length(
    radial_manifest_rows
  ) >
    0L
) {
  rbindlist(
    radial_manifest_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

safe_fwrite(
  group_manifest,
  file.path(
    DIR_GROUP_DE,
    "00_group_DE_manifest.tsv"
  )
)

safe_fwrite(
  paired_manifest,
  file.path(
    DIR_ZONE_DE,
    "00_paired_zone_DE_manifest.tsv"
  )
)

safe_fwrite(
  delta_manifest,
  file.path(
    DIR_ZONE_DE,
    "00_zone_delta_group_manifest.tsv"
  )
)

safe_fwrite(
  radial_manifest,
  file.path(
    DIR_RADIAL,
    "00_radial_gene_slope_manifest.tsv"
  )
)


# ==================================================================================================
# 09. Save top-gene summaries
# ==================================================================================================

group_top <- if (
  length(
    group_top_rows
  ) >
    0L
) {
  rbindlist(
    group_top_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

paired_top <- if (
  length(
    paired_top_rows
  ) >
    0L
) {
  rbindlist(
    paired_top_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

delta_top <- if (
  length(
    delta_top_rows
  ) >
    0L
) {
  rbindlist(
    delta_top_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

radial_top <- if (
  length(
    radial_top_rows
  ) >
    0L
) {
  rbindlist(
    radial_top_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

safe_fwrite(
  group_top,
  file.path(
    DIR_GROUP_DE,
    "01_top_genes_group_DE.tsv"
  )
)

safe_fwrite(
  paired_top,
  file.path(
    DIR_ZONE_DE,
    "01_top_genes_paired_zone_DE.tsv"
  )
)

safe_fwrite(
  delta_top,
  file.path(
    DIR_ZONE_DE,
    "02_top_genes_group_effect_on_zone_delta.tsv"
  )
)

safe_fwrite(
  radial_top,
  file.path(
    DIR_RADIAL,
    "01_top_genes_radial_slope.tsv"
  )
)


# ==================================================================================================
# 10. GO output
# ==================================================================================================

message(
  "[10] Saving panel-aware GO Biological Process results..."
)

go_all <- if (
  length(
    go_rows_all
  ) >
    0L
) {
  rbindlist(
    go_rows_all,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    go_all
  ) >
    0L
) {
  setorder(
    go_all,
    FDR,
    PValue
  )
}

safe_fwrite(
  go_all,
  file.path(
    DIR_GO,
    "01_GO_BP_all_tests.tsv"
  )
)

go_significant <- if (
  nrow(
    go_all
  ) >
    0L
) {
  go_all[
    FDR <
      0.10
  ]
} else {
  data.table()
}

safe_fwrite(
  go_significant,
  file.path(
    DIR_GO,
    "02_GO_BP_FDRlt0p10.tsv"
  )
)


# ==================================================================================================
# 11. Program-score outputs
# ==================================================================================================

message(
  "[11] Saving cell-state program outputs..."
)

program_values <- if (
  length(
    program_value_rows
  ) >
    0L
) {
  rbindlist(
    program_value_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

program_stats <- if (
  length(
    program_stat_rows
  ) >
    0L
) {
  rbindlist(
    program_stat_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

program_radial_stats <- if (
  length(
    program_radial_rows
  ) >
    0L
) {
  rbindlist(
    program_radial_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (
  nrow(
    program_stats
  ) >
    0L
) {
  program_stats[
    ,
    FDR_program_family :=
      p.adjust(
        P.Value,
        method =
          "BH"
      ),
    by = .(
      panel_source,
      distance_zone,
      contrast
    )
  ]
}

if (
  nrow(
    program_radial_stats
  ) >
    0L
) {
  program_radial_stats[
    ,
    FDR_program_radial :=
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
  program_values,
  file.path(
    DIR_PROGRAM,
    "01_patient_zone_program_scores.tsv"
  )
)

safe_fwrite(
  program_stats,
  file.path(
    DIR_PROGRAM,
    "02_program_group_contrasts_by_zone.tsv"
  )
)

safe_fwrite(
  program_radial_stats,
  file.path(
    DIR_PROGRAM,
    "03_program_radial_slope_group_contrasts.tsv"
  )
)


# ==================================================================================================
# 12. Interaction-ready ligand/receptor expression
# ==================================================================================================

message(
  "[12] Saving interaction-ready ligand/receptor expression..."
)

lr_expression <- if (
  length(
    lr_expression_rows
  ) >
    0L
) {
  rbindlist(
    lr_expression_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

safe_fwrite(
  LR_PAIRS,
  file.path(
    DIR_LR,
    "01_predefined_LR_axes.tsv"
  )
)

safe_fwrite(
  lr_expression,
  file.path(
    DIR_LR,
    "02_patient_zone_subset_LR_expression.tsv"
  )
)

lr_availability_rows <- list()
lai <- 0L

for (
  panel_now in
  PANELS
) {
  genes_seen <- unique(
    lr_expression[
      panel_source ==
        panel_now,
      gene
    ]
  )

  for (
    ii in seq_len(
      nrow(
        LR_PAIRS
      )
    )
  ) {
    lai <- lai + 1L

    lr_availability_rows[[lai]] <- data.table(
      panel_source =
        panel_now,
      axis =
        LR_PAIRS$
          axis[[ii]],
      ligand =
        LR_PAIRS$
          ligand[[ii]],
      receptor =
        LR_PAIRS$
          receptor[[ii]],
      source_subset =
        LR_PAIRS$
          source_subset[[ii]],
      target_subset =
        LR_PAIRS$
          target_subset[[ii]],
      ligand_available =
        LR_PAIRS$
          ligand[[ii]] %in%
        genes_seen,
      receptor_available =
        LR_PAIRS$
          receptor[[ii]] %in%
        genes_seen
    )
  }
}

lr_availability <- rbindlist(
  lr_availability_rows,
  use.names = TRUE,
  fill = TRUE
)

safe_fwrite(
  lr_availability,
  file.path(
    DIR_LR,
    "03_LR_axis_panel_availability.tsv"
  )
)


# ==================================================================================================
# 13. Cross-panel top-gene concordance
# ==================================================================================================

message(
  "[13] Comparing 2K/5K top-gene directions..."
)

cross_panel_rows <- list()
cpi <- 0L

if (
  nrow(
    group_top
  ) >
    0L
) {
  key_cols <- c(
    "analysis_subset",
    "distance_zone",
    "contrast",
    "gene"
  )

  g2 <- group_top[
    panel_source ==
      "2K",
    .(
      analysis_subset,
      distance_zone,
      contrast,
      gene,
      logFC_2K =
        logFC,
      P_2K =
        PValue,
      FDR_2K =
        FDR
    )
  ]

  g5 <- group_top[
    panel_source ==
      "5K",
    .(
      analysis_subset,
      distance_zone,
      contrast,
      gene,
      logFC_5K =
        logFC,
      P_5K =
        PValue,
      FDR_5K =
        FDR
    )
  ]

  cross_top <- merge(
    g2,
    g5,
    by =
      key_cols,
    all =
      FALSE,
    sort =
      FALSE
  )

  if (
    nrow(
      cross_top
    ) >
      0L
  ) {
    cross_top[
      ,
      same_direction :=
        sign(
          logFC_2K
        ) ==
        sign(
          logFC_5K
        )
    ]
  }
} else {
  cross_top <- data.table()
}

safe_fwrite(
  cross_top,
  file.path(
    DIR_PANEL,
    "01_top_gene_group_DE_2K_5K_concordance.tsv"
  )
)

# Program concordance is more stable than gene-level top-list overlap.
program_concordance <- data.table()

if (
  nrow(
    program_stats
  ) >
    0L
) {
  p2 <- program_stats[
    panel_source ==
      "2K",
    .(
      endpoint,
      distance_zone,
      contrast,
      effect_2K =
        effect,
      P_2K =
        P.Value,
      FDR_2K =
        FDR_program_family
    )
  ]

  p5 <- program_stats[
    panel_source ==
      "5K",
    .(
      endpoint,
      distance_zone,
      contrast,
      effect_5K =
        effect,
      P_5K =
        P.Value,
      FDR_5K =
        FDR_program_family
    )
  ]

  program_concordance <- merge(
    p2,
    p5,
    by = c(
      "endpoint",
      "distance_zone",
      "contrast"
    ),
    all =
      FALSE,
    sort =
      FALSE
  )

  if (
    nrow(
      program_concordance
    ) >
      0L
  ) {
    program_concordance[
      ,
      same_direction :=
        sign(
          effect_2K
        ) ==
        sign(
          effect_5K
        )
    ]
  }
}

safe_fwrite(
  program_concordance,
  file.path(
    DIR_PANEL,
    "02_program_2K_5K_concordance.tsv"
  )
)


# ==================================================================================================
# 14. Main summary
# ==================================================================================================

message(
  "[14] Building R03-B summary..."
)

summary_rows <- list()

if (
  nrow(
    group_top
  ) >
    0L
) {
  summary_rows[["group_DE"]] <- group_top[
    panel_source ==
      "2K" &
      contrast %in%
        GO_PRIMARY_CONTRASTS,
    head(
      .SD,
      10L
    ),
    by = .(
      analysis_subset,
      distance_zone,
      contrast
    )
  ][
    ,
    analysis_layer :=
      "group_DE_by_zone"
  ]
}

if (
  nrow(
    paired_top
  ) >
    0L
) {
  tmp <- copy(
    paired_top
  )

  tmp[
    ,
    analysis_layer :=
      "paired_zone_DE"
  ]

  summary_rows[["paired_zone"]] <-
    tmp
}

if (
  nrow(
    radial_top
  ) >
    0L
) {
  tmp <- radial_top[
    contrast %in%
      c(
        "Overall_radial_slope",
        GO_PRIMARY_CONTRASTS
      ),
    head(
      .SD,
      10L
    ),
    by = .(
      panel_source,
      analysis_subset,
      contrast
    )
  ]

  tmp[
    ,
    analysis_layer :=
      "radial_gene_slope"
  ]

  summary_rows[["radial"]] <-
    tmp
}

summary_gene <- if (
  length(
    summary_rows
  ) >
    0L
) {
  rbindlist(
    summary_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

safe_fwrite(
  summary_gene,
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_GENES.tsv"
  )
)

summary_program <- if (
  nrow(
    program_stats
  ) >
    0L
) {
  program_stats[
    panel_source ==
      "2K"
  ][
    order(
      P.Value
    )
  ]
} else {
  data.table()
}

safe_fwrite(
  summary_program,
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_PROGRAMS.tsv"
  )
)

summary_go <- if (
  nrow(
    go_all
  ) >
    0L
) {
  go_all[
    panel_source ==
      "2K"
  ][
    order(
      FDR,
      PValue
    )
  ][
    head(
      .SD,
      10L
    ),
    by = .(
      test_type,
      analysis_subset,
      distance_zone,
      contrast
    )
  ]
} else {
  data.table()
}

safe_fwrite(
  summary_go,
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_GO.tsv"
  )
)


# ==================================================================================================
# 15. Figures
# ==================================================================================================

message(
  "[15] Saving program/niche overview figures..."
)

if (
  nrow(
    program_values
  ) >
    0L &&
    "program_score" %in%
      names(
        program_values
      )
) {
  plot_values <- program_values[
    status ==
      "SUCCESS" &
      is.finite(
        program_score
      )
  ]

  if (
    nrow(
      plot_values
    ) >
      0L
  ) {
    plot_summary <- plot_values[
      ,
      .(
        mean_score =
          mean(
            program_score,
            na.rm = TRUE
          ),
        SE =
          sd(
            program_score,
            na.rm = TRUE
          ) /
            sqrt(
              .N
            )
      ),
      by = .(
        panel_source,
        analysis_subset,
        program,
        group4,
        distance_zone
      )
    ]

    p <- ggplot(
      plot_summary[
        panel_source ==
          "2K"
      ],
      aes(
        x =
          distance_zone,
        y =
          mean_score,
        group =
          group4,
        shape =
          group4
      )
    ) +
      geom_line() +
      geom_point() +
      facet_wrap(
        analysis_subset ~ program,
        scales =
          "free_y"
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
          "2K TLS niche-resolved cell-state programs",
        x =
          "TLS distance zone",
        y =
          "Patient-level program score",
        shape =
          "Group"
      )

    ggsave(
      file.path(
        DIR_FIG,
        "01_2K_niche_program_overview.pdf"
      ),
      plot =
        p,
      width =
        12,
      height =
        9
    )
  }
}

if (
  nrow(
    go_significant
  ) >
    0L
) {
  go_plot <- go_significant[
    panel_source ==
      "2K"
  ][
    order(
      FDR
    )
  ][
    head(
      .SD,
      5L
    ),
    by = .(
      test_type,
      analysis_subset,
      distance_zone,
      contrast
    )
  ]

  if (
    nrow(
      go_plot
    ) >
      0L
  ) {
    go_plot[
      ,
      minus_log10_FDR :=
        -log10(
          pmax(
            FDR,
            1e-300
          )
        )
    ]

    p_go <- ggplot(
      go_plot,
      aes(
        x =
          minus_log10_FDR,
        y =
          reorder(
            TERM,
            minus_log10_FDR
          ),
        shape =
          Direction
      )
    ) +
      geom_point() +
      facet_wrap(
        ~ analysis_subset,
        scales =
          "free_y"
      ) +
      theme_bw(
        base_size =
          8
      ) +
      labs(
        title =
          "2K panel-aware GO Biological Process",
        x =
          "-log10(FDR)",
        y =
          NULL,
        shape =
          "Direction"
      )

    ggsave(
      file.path(
        DIR_FIG,
        "02_2K_GO_BP_overview.pdf"
      ),
      plot =
        p_go,
      width =
        12,
      height =
        9
    )
  }
}


# ==================================================================================================
# 16. README / completion
# ==================================================================================================

readme_lines <- c(
  "PRJ-2 R03-B TLS niche-resolved cell-type expression / state / GO",
  "================================================================",
  "",
  paste0(
    "Run ID: ",
    RUN_ID
  ),
  "",
  "DESIGN",
  "------",
  "2K primary; 5K same-patient different-Z-section support.",
  "Patient is the biological replicate.",
  "No 2K/5K cell pooling.",
  "Existing final annotations are authoritative.",
  "",
  "NICHE AXIS",
  "----------",
  "inside -> boundary (0-50um) -> proximal (>50-200um) -> distal (>200um)",
  paste0(
    "Continuous-distance field selected: ",
    ifelse(
      is.na(
        CONTINUOUS_DISTANCE_COL
      ),
      "none; ordinal locked zones used",
      CONTINUOUS_DISTANCE_COL
    )
  ),
  "",
  "ANALYSES",
  "--------",
  "1. Group DE within each cell type and distance zone",
  "2. Paired inside-vs-boundary/proximal/distal DE",
  "3. ABO/treatment effects on the paired niche delta",
  "4. Patient-level radial gene slopes",
  "5. Curated cell-state programs",
  "6. Panel-aware GO Biological Process",
  "7. Interaction-ready ligand/receptor expression for next spatial-contact analysis",
  "",
  "IMPORTANT",
  "---------",
  "Ligand/receptor co-expression is not interpreted as cell-cell interaction in this run.",
  "Explicit B-T/B-FDC/T-FDC/contact enrichment + permutation is the next analysis stage.",
  "",
  "KEY OUTPUTS",
  "-----------",
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_GENES.tsv"
  ),
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_PROGRAMS.tsv"
  ),
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY_GO.tsv"
  ),
  file.path(
    DIR_GROUP_DE,
    "00_group_DE_manifest.tsv"
  ),
  file.path(
    DIR_ZONE_DE,
    "00_paired_zone_DE_manifest.tsv"
  ),
  file.path(
    DIR_ZONE_DE,
    "00_zone_delta_group_manifest.tsv"
  ),
  file.path(
    DIR_RADIAL,
    "00_radial_gene_slope_manifest.tsv"
  ),
  file.path(
    DIR_PROGRAM,
    "01_patient_zone_program_scores.tsv"
  ),
  file.path(
    DIR_GO,
    "02_GO_BP_FDRlt0p10.tsv"
  ),
  file.path(
    DIR_LR,
    "02_patient_zone_subset_LR_expression.tsv"
  ),
  file.path(
    DIR_LR,
    "03_LR_axis_panel_availability.tsv"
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
      "09_sessionInfo.txt"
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
    "PRJ-2 R03-B TLS niche-resolved expression/state/GO completed.",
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
message("PRJ-2 R03-B TLS niche-resolved expression/state/GO completed")
message("============================================================")
message(
  "Output root:\n",
  OUTPUT_ROOT
)
message("\nPlease return the entire output ZIP.")
