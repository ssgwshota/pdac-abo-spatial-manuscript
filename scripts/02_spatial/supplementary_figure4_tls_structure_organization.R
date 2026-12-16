suppressPackageStartupMessages(library(data.table))
# ROI-corrected distance input; preserve original cell filters/metric definitions/statistics.
# ==================================================================================================
# PRJ-2 | R02 | TLS structure-level organization
# Version: v1.2
#
# REVISION v1.2
#   - FIX: make LOPO robust to metrics that have no estimable group contrast.
#   - Some structure metrics (especially optional FDC-like metrics) can legitimately return an empty
#     statistics table when the marker/category is absent or group eligibility is insufficient.
#   - v1.1 directly evaluated `[contrast == ...]` on that zero-column data.table, causing
#     `Object 'contrast' not found amongst []`.
#   - LOPO now checks for a non-empty stats table and the existence of the `contrast` column before
#     subsetting, both for the full model and for each leave-one-patient-out iteration.
#   - Adds defensive empty-table handling before Step 14 summary construction.
#   - No structure metric, zone definition, annotation mapping, or statistical model changed.
#
# REVISION v1.1
#   - FIX: prevent column-name collision between the locked distance table and final-annotation RDS.
#   - The distance table can already contain annotation/core columns. Merging it directly with the
#     authoritative RDS metadata produced annotation_final.x / annotation_final.y, so downstream
#     code could not find a column literally named annotation_final.
#   - Distance source is now restricted before merge to:
#         panel_source, patient_id, raw_cell_id, distance_zone
#   - Cell identity / lineage / core metadata are taken exclusively from the final-annotation RDS.
#   - Adds an audit of overlapping column names to document the source collision.
#   - No structural metric, patient definition, zone definition, or statistical model changed.
#
# PURPOSE
#   Quantify patient-level TLS architecture using the EXISTING Xenium final annotations and the
#   locked TLS-distance zones. This analysis asks whether ABO/treatment context is associated with
#   structural organization of TLS, separately from the previously analyzed transcriptional states.
#
# DESIGN
#   - 2K is PRIMARY.
#   - 5K is same-cohort / different-Z-section / different-panel SUPPORT.
#   - 2K and 5K cells are NEVER pooled as independent biological replicates.
#   - Patient is the biological replicate.
#   - Existing annotation_final / annotation_final_lineage are authoritative.
#   - No cell re-annotation.
#
# LOCKED DISTANCE ZONES
#   inside
#   boundary   = 0-50 um
#   proximal   = >50-200 um
#   distal     = >200 um
#
# PRIMARY STRUCTURE METRICS
#
#   1. B_core_enrichment_log2OR
#      log2 odds ratio of B-lineage abundance in inside vs boundary+proximal.
#
#   2. B_T_radial_segregation_delta
#      [log2(B/T) inside] - [log2(B/T) boundary+proximal].
#      Positive values indicate a relatively B-rich core and T-rich periphery.
#
#   3. FDC_core_enrichment_log2OR
#      FDC-like vs non-FDC odds ratio in inside vs boundary+proximal.
#      FDC-like is identified only from existing annotation labels and is never used to overwrite
#      the existing annotation.
#
#   4. Endothelial_core_enrichment_log2OR
#      Endothelial vs non-endothelial odds ratio in inside vs boundary+proximal.
#
#   5. TLS_inside_B_fraction
#   6. TLS_inside_T_fraction
#
# SECONDARY
#   - zone-resolved cell composition
#   - radial logit-fraction slopes across inside -> boundary -> proximal -> distal
#   - inside occupancy fraction among inside+boundary+proximal
#   - 2K/5K patient-level structural reproducibility
#   - leave-one-patient-out direction stability
#
# PREDEFINED GROUP CONTRASTS
#   SFT_NonO_vs_O
#   NonO_NAT_vs_SFT
#   ABOxTreatment_interaction
#   NAT_NonO_vs_O
#   O_NAT_vs_SFT
#
# INTERPRETATION
#   These are cross-sectional structural associations. NAT/SFT are different patients; do not use
#   causal wording such as "NAT induced TLS organization".
#
# USER EXECUTION
# source("/path/to/project/runs/20260907_Manuscripts/scripts/14_R02_TLS_structure_organization_v1_2.R")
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

SCRIPT_PATH <- "/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0/scripts/14_R02_TLS_structure_organization_v1_2_ROI_v1.R"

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
  "14_R02_TLS_structure_organization",
  RUN_ID
)

DIR_AUDIT <- file.path(
  OUTPUT_ROOT,
  "00_audit"
)

DIR_CELL <- file.path(
  OUTPUT_ROOT,
  "01_mapped_cells"
)

DIR_ZONE <- file.path(
  OUTPUT_ROOT,
  "02_zone_composition"
)

DIR_METRIC <- file.path(
  OUTPUT_ROOT,
  "03_patient_structure_metrics"
)

DIR_STATS <- file.path(
  OUTPUT_ROOT,
  "04_group_statistics"
)

DIR_PANEL <- file.path(
  OUTPUT_ROOT,
  "05_cross_panel"
)

DIR_LOPO <- file.path(
  OUTPUT_ROOT,
  "06_LOPO"
)

DIR_FIG <- file.path(
  OUTPUT_ROOT,
  "07_figures"
)

DIR_CODE <- file.path(
  OUTPUT_ROOT,
  "08_code"
)

for (
  d in c(
    OUTPUT_ROOT,
    DIR_AUDIT,
    DIR_CELL,
    DIR_ZONE,
    DIR_METRIC,
    DIR_STATS,
    DIR_PANEL,
    DIR_LOPO,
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
# 01. Fixed patient map / analysis constants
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

PERIPHERY_ZONES <- c(
  "boundary",
  "proximal"
)

PRIMARY_METRICS <- c(
  "B_core_enrichment_log2OR",
  "B_T_radial_segregation_delta",
  "FDC_core_enrichment_log2OR",
  "Endothelial_core_enrichment_log2OR",
  "TLS_inside_B_fraction",
  "TLS_inside_T_fraction"
)

RADIAL_CATEGORIES <- c(
  "B",
  "T",
  "FDC_like",
  "Endothelial"
)

PSEUDOCOUNT <- 0.5

MIN_TARGET_CELLS_FOR_METRIC <- 5L

MIN_PATIENTS_PER_GROUP_FOR_TEST <- 2L

MIN_PATIENTS_FOR_PANEL_CORRELATION <- 5L


# ==================================================================================================
# 02. Packages
# ==================================================================================================

required_packages <- c(
  "data.table",
  "ggplot2"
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
  library(ggplot2)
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

extract_meta <- function(
  object_path,
  panel
) {
  obj <- readRDS(
    object_path
  )

  meta <- NULL

  if (
    inherits(
      obj,
      "Seurat"
    )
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
  } else if (
    is.data.frame(
      obj
    ) ||
      data.table::is.data.table(
        obj
      )
  ) {
    meta <- as.data.frame(
      obj
    )
  } else if (
    is.list(
      obj
    ) &&
      !is.null(
        obj$
          meta.data
      )
  ) {
    meta <- as.data.frame(
      obj$
        meta.data
    )
  }

  if (
    is.null(
      meta
    )
  ) {
    stop(
      "Could not extract metadata from ",
      object_path,
      call. = FALSE
    )
  }

  meta <- as.data.table(
    meta,
    keep.rownames =
      "cell_id"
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
      "Missing required final-annotation columns in ",
      panel,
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
      panel,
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
            cell_id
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

  rm(
    obj,
    meta
  )

  gc(
    verbose = FALSE
  )

  out
}

map_structure_categories <- function(
  dt
) {
  x <- copy(
    dt
  )

  lineage_norm <- normalize_name(
    x$
      annotation_final_lineage
  )

  annotation_low <- tolower(
    safe_utf8(
      x$
        annotation_final
    )
  )

  annotation_norm <- normalize_name(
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
          "blymphocyte",
          "blymphoid"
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
          "tlymphocyte",
          "tlymphoid"
        ) |
        grepl(
          "tcell|tlymph",
          lineage_norm
        )
  ]

  x[
    ,
    flag_Endothelial :=
      grepl(
        "endothelial|vascular|hev",
        lineage_norm
      ) |
        grepl(
          "endothelial|vascular|hev",
          annotation_norm
        )
  ]

  # FDC-like is intentionally conservative:
  # existing final annotation label must contain FDC / follicular dendritic / CR2 / CD21,
  # and B-lineage labels are excluded to avoid interpreting B-cell CD21 as stromal FDC.
  x[
    ,
    flag_FDC_like :=
      !flag_B &
        (
          grepl(
            "fdc",
            annotation_norm
          ) |
            grepl(
              "follicular.?dendritic",
              annotation_low,
              perl = TRUE
            ) |
            grepl(
              "cr2",
              annotation_norm
            ) |
            grepl(
              "cd21",
              annotation_norm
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
          annotation_norm
        )
  ]

  x
}

log2_odds_ratio <- function(
  target_inside,
  total_inside,
  target_peri,
  total_peri,
  pseudocount =
    PSEUDOCOUNT
) {
  other_inside <- total_inside -
    target_inside

  other_peri <- total_peri -
    target_peri

  if (
    target_inside <
      0 ||
      target_peri <
      0 ||
      other_inside <
      0 ||
      other_peri <
      0
  ) {
    return(
      NA_real_
    )
  }

  log2(
    (
      target_inside +
        pseudocount
    ) /
      (
        other_inside +
          pseudocount
      )
  ) -
    log2(
      (
        target_peri +
          pseudocount
      ) /
        (
          other_peri +
            pseudocount
        )
    )
}

run_group_contrasts <- function(
  patient_dt,
  value_col,
  metric_name,
  panel_name
) {
  x <- copy(
    patient_dt[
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
      list(
        stats =
          data.table(),
        means =
          data.table(),
        eligibility =
          data.table(
            panel_source =
              panel_name,
            metric =
              metric_name,
            n =
              0L,
            status =
              "NO_FINITE_VALUES"
          )
      )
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

  eligibility <- data.table(
    panel_source =
      panel_name,
    metric =
      metric_name,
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
      ),
    formal_fourgroup_eligible =
      all(
        counts >=
          MIN_PATIENTS_PER_GROUP_FOR_TEST
      )
  )

  means <- x[
    ,
    .(
      n =
        .N,
      mean =
        mean(
          get(
            value_col
          ),
          na.rm = TRUE
        ),
      median =
        median(
          get(
            value_col
          ),
          na.rm = TRUE
        ),
      sd =
        sd(
          get(
            value_col
          ),
          na.rm = TRUE
        )
    ),
    by =
      group4
  ]

  means[
    ,
    `:=`(
      panel_source =
        panel_name,
      metric =
        metric_name
    )
  ]

  if (
    !isTRUE(
      eligibility$
        formal_fourgroup_eligible[[1L]]
    )
  ) {
    return(
      list(
        stats =
          data.table(),
        means =
          means,
        eligibility =
          eligibility
      )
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

  contrast_list <- list(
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

  rows <- list()
  ri <- 0L

  for (
    contrast_name in
    names(
      contrast_list
    )
  ) {
    short <- contrast_list[[contrast_name]]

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
        short
      )
    ) {
      coef_name <- paste0(
        "group4",
        g
      )

      cvec[[coef_name]] <- short[[g]]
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

    tval <- effect /
      se

    pval <- 2 *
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
      panel_source =
        panel_name,
      metric =
        metric_name,
      contrast =
        contrast_name,
      effect =
        effect,
      SE =
        se,
      t =
        tval,
      df =
        df_resid,
      P.Value =
        pval,
      CI95_low =
        effect -
        crit *
        se,
      CI95_high =
        effect +
        crit *
        se
    )
  }

  list(
    stats =
      rbindlist(
        rows,
        use.names = TRUE,
        fill = TRUE
      ),
    means =
      means,
    eligibility =
      eligibility
  )
}

run_lopo_metric <- function(
  patient_dt,
  value_col,
  metric_name,
  panel_name,
  contrast_name =
    "NonO_NAT_vs_SFT"
) {
  full_result <- run_group_contrasts(
    patient_dt,
    value_col,
    metric_name,
    panel_name
  )

  full_stats <- full_result$
    stats

  # Some optional metrics legitimately have no estimable group contrast.
  if (
    is.null(
      full_stats
    ) ||
      nrow(
        full_stats
      ) ==
        0L ||
      !"contrast" %in%
        names(
          full_stats
        )
  ) {
    return(
      list(
        iterations =
          data.table(),
        summary =
          data.table()
      )
    )
  }

  full <- full_stats[
    contrast ==
      contrast_name
  ]

  if (
    nrow(
      full
    ) !=
      1L
  ) {
    return(
      list(
        iterations =
          data.table(),
        summary =
          data.table()
      )
    )
  }

  rows <- list()
  ri <- 0L

  for (
    pid in
    unique(
      patient_dt$
        patient_id
    )
  ) {
    now_result <- run_group_contrasts(
      patient_dt[
        patient_id !=
          pid
      ],
      value_col,
      metric_name,
      panel_name
    )

    now_stats <- now_result$
      stats

    if (
      is.null(
        now_stats
      ) ||
        nrow(
          now_stats
        ) ==
          0L ||
        !"contrast" %in%
          names(
            now_stats
          )
    ) {
      next
    }

    now <- now_stats[
      contrast ==
        contrast_name
    ]

    if (
      nrow(
        now
      ) !=
        1L
    ) {
      next
    }

    ri <- ri + 1L

    rows[[ri]] <- data.table(
      panel_source =
        panel_name,
      metric =
        metric_name,
      contrast =
        contrast_name,
      dropped_patient =
        pid,
      full_effect =
        full$
          effect[[1L]],
      lopo_effect =
        now$
          effect[[1L]],
      lopo_P =
        now$
          P.Value[[1L]],
      same_direction =
        sign(
          now$
            effect[[1L]]
        ) ==
        sign(
          full$
            effect[[1L]]
        )
    )
  }

  iter <- if (
    length(
      rows
    ) >
      0L
  ) {
    rbindlist(
      rows,
      use.names = TRUE,
      fill = TRUE
    )
  } else {
    data.table()
  }

  summary <- if (
    nrow(
      iter
    ) >
      0L
  ) {
    iter[
      ,
      .(
        full_effect =
          first(
            full_effect
          ),
        n_lopo =
          .N,
        min_lopo_effect =
          min(
            lopo_effect
          ),
        max_lopo_effect =
          max(
            lopo_effect
          ),
        same_direction_fraction =
          mean(
            same_direction
          ),
        all_same_direction =
          all(
            same_direction %in%
              TRUE
          ),
        max_lopo_P =
          max(
            lopo_P
          )
      ),
      by = .(
        panel_source,
        metric,
        contrast
      )
    ]
  } else {
    data.table()
  }

  list(
    iterations =
      iter,
    summary =
      summary
  )
}


# ==================================================================================================
# 04. Read locked distance table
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
  showProgress = TRUE
)

safe_fwrite(
  data.table(
    column =
      names(
        distance_dt
      )
  ),
  file.path(
    DIR_AUDIT,
    "00_locked_distance_table_columns.tsv"
  )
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
    "Locked distance table missing: ",
    paste(
      missing_distance,
      collapse = ", "
    ),
    call. = FALSE
  )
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

distance_audit <- distance_dt[
  ,
  .(
    rows =
      .N,
    patients =
      uniqueN(
        patient_id
      ),
    unique_patient_cell_keys =
      uniqueN(
        paste(
          patient_id,
          raw_cell_id,
          sep = "||"
        )
      )
  ),
  by =
    panel_source
]

safe_fwrite(
  distance_audit,
  file.path(
    DIR_AUDIT,
    "01_distance_table_audit.tsv"
  )
)

if (
  any(
    distance_audit$
      rows !=
      distance_audit$
        unique_patient_cell_keys
  )
) {
  stop(
    "Distance table patient_id + raw_cell_id keys are not unique within panel.",
    call. = FALSE
  )
}


# ==================================================================================================
# 05. Read final annotation metadata and reproduce validated mapping
# ==================================================================================================

message(
  "[05] Reading 2K/5K final annotations..."
)

meta_2k <- extract_meta(
  RDS_2K,
  "2K"
)

meta_5k <- extract_meta(
  RDS_5K,
  "5K"
)

meta_all <- rbindlist(
  list(
    meta_2k,
    meta_5k
  ),
  use.names = TRUE,
  fill = TRUE
)

rm(
  meta_2k,
  meta_5k
)

gc(
  verbose = FALSE
)

meta_all <- meta_all[
  patient_id %in%
    PATIENT_MAP$
      patient_id
]

meta_all[
  ,
  patient_raw_key :=
    paste(
      patient_id,
      raw_cell_id,
      sep = "||"
    )
]

duplicate_meta <- meta_all[
  duplicated(
    paste(
      panel_source,
      patient_raw_key,
      sep = "||"
    )
  ) |
    duplicated(
      paste(
        panel_source,
        patient_raw_key,
        sep = "||"
      ),
      fromLast = TRUE
    )
]

safe_fwrite(
  duplicate_meta,
  file.path(
    DIR_AUDIT,
    "02_duplicate_final_annotation_keys.tsv"
  )
)

if (
  nrow(
    duplicate_meta
  ) >
    0L
) {
  stop(
    "Final annotation patient_id + raw_last is not unique within panel.",
    call. = FALSE
  )
}

# Mapping is distance-table-centered, matching the already successful R02/R03 convention.
#
# IMPORTANT:
# The locked distance table may already carry old annotation/core columns.
# Identity must come ONLY from the final-annotation RDS. Therefore strip the distance source to the
# locked join keys + distance_zone before the merge, preventing .x/.y suffixes.

meta_for_mapping <- meta_all[
  ,
  .(
    panel_source,
    patient_id,
    raw_cell_id,
    annotation_final,
    annotation_final_lineage,
    core_id,
    core_region
  )
]

overlapping_nonkey_columns <- intersect(
  setdiff(
    names(
      distance_dt
    ),
    c(
      "panel_source",
      "patient_id",
      "raw_cell_id"
    )
  ),
  setdiff(
    names(
      meta_for_mapping
    ),
    c(
      "panel_source",
      "patient_id",
      "raw_cell_id"
    )
  )
)

safe_fwrite(
  data.table(
    overlapping_nonkey_column =
      overlapping_nonkey_columns
  ),
  file.path(
    DIR_AUDIT,
    "02b_distance_RDS_column_collision_audit.tsv"
  )
)

distance_for_mapping <- distance_dt[
  ,
  .(
    panel_source,
    patient_id,
    raw_cell_id,
    distance_zone
  )
]

stopifnot(
  all(
    c(
      "panel_source",
      "patient_id",
      "raw_cell_id",
      "distance_zone"
    ) %in%
      names(
        distance_for_mapping
      )
  ),
  all(
    c(
      "annotation_final",
      "annotation_final_lineage",
      "core_id",
      "core_region"
    ) %in%
      names(
        meta_for_mapping
      )
  )
)

mapped <- merge(
  distance_for_mapping,
  meta_for_mapping,
  by = c(
    "panel_source",
    "patient_id",
    "raw_cell_id"
  ),
  all.x = TRUE,
  sort = FALSE
)

stopifnot(
  all(
    c(
      "annotation_final",
      "annotation_final_lineage",
      "core_id",
      "core_region"
    ) %in%
      names(
        mapped
      )
  ),
  !any(
    grepl(
      "^annotation_final\\.[xy]$|^annotation_final_lineage\\.[xy]$|^core_id\\.[xy]$|^core_region\\.[xy]$",
      names(
        mapped
      )
    )
  )
)

safe_fwrite(
  data.table(
    column =
      names(
        mapped
      )
  ),
  file.path(
    DIR_AUDIT,
    "02c_postmerge_mapped_columns.tsv"
  )
)

mapping_audit <- mapped[
  ,
  .(
    distance_rows =
      .N,
    final_annotation_matched =
      sum(
        !is.na(
          annotation_final
        )
      ),
    final_lineage_matched =
      sum(
        !is.na(
          annotation_final_lineage
        )
      ),
    annotation_match_fraction =
      mean(
        !is.na(
          annotation_final
        )
      ),
    lineage_match_fraction =
      mean(
        !is.na(
          annotation_final_lineage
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

safe_fwrite(
  mapping_audit,
  file.path(
    DIR_AUDIT,
    "03_distance_annotation_mapping_audit.tsv"
  )
)

if (
  any(
    mapping_audit$
      annotation_match_fraction <
      0.999
  ) ||
    any(
      mapping_audit$
        lineage_match_fraction <
        0.999
    )
) {
  print(
    mapping_audit
  )

  stop(
    "Distance -> final annotation mapping failed the >=99.9% hard check.",
    call. = FALSE
  )
}

# Exclude explicit final-annotation failure states.
bad_annotation <- grepl(
  "doublet|flag|unresolved",
  tolower(
    safe_utf8(
      mapped$
        annotation_final
    )
  )
)

bad_lineage <- grepl(
  "doublet|flag|unresolved",
  tolower(
    safe_utf8(
      mapped$
        annotation_final_lineage
    )
  )
)

bad_annotation[
  is.na(
    bad_annotation
  )
] <- FALSE

bad_lineage[
  is.na(
    bad_lineage
  )
] <- FALSE

mapped[
  ,
  excluded_final_identity :=
    bad_annotation |
      bad_lineage |
      is.na(
        annotation_final
      ) |
      is.na(
        annotation_final_lineage
      )
]

final_identity_audit <- mapped[
  ,
  .(
    total =
      .N,
    excluded =
      sum(
        excluded_final_identity
      ),
    retained =
      sum(
        !excluded_final_identity
      )
  ),
  by =
    panel_source
]

safe_fwrite(
  final_identity_audit,
  file.path(
    DIR_AUDIT,
    "04_final_identity_exclusion_audit.tsv"
  )
)

mapped <- mapped[
  excluded_final_identity %in%
    FALSE
]

mapped <- merge(
  mapped,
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
      mapped$
        group4
    )
  )
) {
  stop(
    "Mapped cells contain patient IDs outside the verified 16-patient map.",
    call. = FALSE
  )
}


# ==================================================================================================
# 06. Map structural categories from authoritative existing annotation labels
# ==================================================================================================

message(
  "[06] Mapping structural categories from existing annotations..."
)

label_audit <- unique(
  mapped[
    ,
    .(
      panel_source,
      annotation_final,
      annotation_final_lineage
    )
  ]
)

label_audit <- map_structure_categories(
  label_audit
)

safe_fwrite(
  label_audit,
  file.path(
    DIR_AUDIT,
    "05_annotation_to_structure_category_audit.tsv"
  )
)

mapped <- map_structure_categories(
  mapped
)

category_counts <- mapped[
  ,
  .(
    total_cells =
      .N,
    B_cells =
      sum(
        flag_B
      ),
    T_cells =
      sum(
        flag_T
      ),
    FDC_like_cells =
      sum(
        flag_FDC_like
      ),
    Endothelial_cells =
      sum(
        flag_Endothelial
      ),
    Plasma_cells =
      sum(
        flag_Plasma
      )
  ),
  by =
    panel_source
]

safe_fwrite(
  category_counts,
  file.path(
    DIR_AUDIT,
    "06_structure_category_counts.tsv"
  )
)

# FDC-like is optional, but document if entirely absent.
if (
  all(
    category_counts$
      FDC_like_cells ==
      0L
  )
) {
  message(
    "NOTE: no FDC-like final annotation labels were detected. FDC metrics will be NA."
  )
}

safe_fwrite(
  mapped[
    ,
    .(
      panel_source,
      patient_id,
      group4,
      raw_cell_id,
      distance_zone,
      annotation_final,
      annotation_final_lineage,
      flag_B,
      flag_T,
      flag_FDC_like,
      flag_Endothelial,
      flag_Plasma
    )
  ],
  file.path(
    DIR_CELL,
    "01_structural_category_cells.tsv.gz"
  )
)


# ==================================================================================================
# 07. Zone-resolved composition
# ==================================================================================================

message(
  "[07] Calculating zone-resolved patient composition..."
)

zone_counts <- mapped[
  ,
  .(
    total_cells =
      .N,
    B_cells =
      sum(
        flag_B
      ),
    T_cells =
      sum(
        flag_T
      ),
    FDC_like_cells =
      sum(
        flag_FDC_like
      ),
    Endothelial_cells =
      sum(
        flag_Endothelial
      ),
    Plasma_cells =
      sum(
        flag_Plasma
      )
  ),
  by = .(
    panel_source,
    patient_id,
    ABO_group,
    treatment,
    group4,
    distance_zone
  )
]

zone_counts[
  ,
  `:=`(
    B_fraction =
      B_cells /
      total_cells,
    T_fraction =
      T_cells /
      total_cells,
    FDC_like_fraction =
      FDC_like_cells /
      total_cells,
    Endothelial_fraction =
      Endothelial_cells /
      total_cells,
    Plasma_fraction =
      Plasma_cells /
      total_cells,
    zone_index =
      as.numeric(
        ZONE_INDEX[
          as.character(
            distance_zone
          )
        ]
      )
  )
]

safe_fwrite(
  zone_counts,
  file.path(
    DIR_ZONE,
    "01_patient_zone_composition.tsv"
  )
)


# ==================================================================================================
# 08. Patient-level primary structure metrics
# ==================================================================================================

message(
  "[08] Calculating patient-level TLS structure metrics..."
)

metric_rows <- list()
mi <- 0L

for (
  panel_now in
  PANELS
) {
  for (
    patient_now in
    PATIENT_MAP$
      patient_id
  ) {
    x <- zone_counts[
      panel_source ==
        panel_now &
        patient_id ==
        patient_now
    ]

    if (
      nrow(
        x
      ) ==
        0L
    ) {
      next
    }

    get_zone_sum <- function(
      column_name,
      zones
    ) {
      sum(
        x[
          as.character(
            distance_zone
          ) %in%
            zones,
          get(
            column_name
          )
        ],
        na.rm = TRUE
      )
    }

    total_inside <- get_zone_sum(
      "total_cells",
      "inside"
    )

    total_peri <- get_zone_sum(
      "total_cells",
      PERIPHERY_ZONES
    )

    total_near <- total_inside +
      total_peri

    B_inside <- get_zone_sum(
      "B_cells",
      "inside"
    )

    B_peri <- get_zone_sum(
      "B_cells",
      PERIPHERY_ZONES
    )

    T_inside <- get_zone_sum(
      "T_cells",
      "inside"
    )

    T_peri <- get_zone_sum(
      "T_cells",
      PERIPHERY_ZONES
    )

    FDC_inside <- get_zone_sum(
      "FDC_like_cells",
      "inside"
    )

    FDC_peri <- get_zone_sum(
      "FDC_like_cells",
      PERIPHERY_ZONES
    )

    Endo_inside <- get_zone_sum(
      "Endothelial_cells",
      "inside"
    )

    Endo_peri <- get_zone_sum(
      "Endothelial_cells",
      PERIPHERY_ZONES
    )

    B_core <- if (
      B_inside +
        B_peri >=
        MIN_TARGET_CELLS_FOR_METRIC &&
        total_inside >
        0L &&
        total_peri >
        0L
    ) {
      log2_odds_ratio(
        B_inside,
        total_inside,
        B_peri,
        total_peri
      )
    } else {
      NA_real_
    }

    FDC_core <- if (
      FDC_inside +
        FDC_peri >=
        MIN_TARGET_CELLS_FOR_METRIC &&
        total_inside >
        0L &&
        total_peri >
        0L
    ) {
      log2_odds_ratio(
        FDC_inside,
        total_inside,
        FDC_peri,
        total_peri
      )
    } else {
      NA_real_
    }

    Endo_core <- if (
      Endo_inside +
        Endo_peri >=
        MIN_TARGET_CELLS_FOR_METRIC &&
        total_inside >
        0L &&
        total_peri >
        0L
    ) {
      log2_odds_ratio(
        Endo_inside,
        total_inside,
        Endo_peri,
        total_peri
      )
    } else {
      NA_real_
    }

    BT_delta <- if (
      B_inside +
        B_peri >=
        MIN_TARGET_CELLS_FOR_METRIC &&
        T_inside +
        T_peri >=
        MIN_TARGET_CELLS_FOR_METRIC
    ) {
      log2(
        (
          B_inside +
            PSEUDOCOUNT
        ) /
          (
            T_inside +
              PSEUDOCOUNT
          )
      ) -
        log2(
          (
            B_peri +
              PSEUDOCOUNT
          ) /
            (
              T_peri +
                PSEUDOCOUNT
            )
        )
    } else {
      NA_real_
    }

    meta_patient <- PATIENT_MAP[
      patient_id ==
        patient_now
    ]

    mi <- mi + 1L

    metric_rows[[mi]] <- data.table(
      panel_source =
        panel_now,
      patient_id =
        patient_now,
      ABO_group =
        meta_patient$
          ABO_group[[1L]],
      treatment =
        meta_patient$
          treatment[[1L]],
      group4 =
        meta_patient$
          group4[[1L]],
      inside_cells =
        total_inside,
      periphery_cells =
        total_peri,
      near_cells =
        total_near,
      B_inside_cells =
        B_inside,
      B_periphery_cells =
        B_peri,
      T_inside_cells =
        T_inside,
      T_periphery_cells =
        T_peri,
      FDC_inside_cells =
        FDC_inside,
      FDC_periphery_cells =
        FDC_peri,
      Endothelial_inside_cells =
        Endo_inside,
      Endothelial_periphery_cells =
        Endo_peri,
      B_core_enrichment_log2OR =
        B_core,
      B_T_radial_segregation_delta =
        BT_delta,
      FDC_core_enrichment_log2OR =
        FDC_core,
      Endothelial_core_enrichment_log2OR =
        Endo_core,
      TLS_inside_B_fraction =
        if (
          total_inside >
            0L
        ) {
          B_inside /
            total_inside
        } else {
          NA_real_
        },
      TLS_inside_T_fraction =
        if (
          total_inside >
            0L
        ) {
          T_inside /
            total_inside
        } else {
          NA_real_
        },
      TLS_inside_Endothelial_fraction =
        if (
          total_inside >
            0L
        ) {
          Endo_inside /
            total_inside
        } else {
          NA_real_
        },
      TLS_inside_FDC_fraction =
        if (
          total_inside >
            0L
        ) {
          FDC_inside /
            total_inside
        } else {
          NA_real_
        },
      TLS_inside_occupancy_fraction_near =
        if (
          total_near >
            0L
        ) {
          total_inside /
            total_near
        } else {
          NA_real_
        }
    )
  }
}

patient_metrics <- rbindlist(
  metric_rows,
  use.names = TRUE,
  fill = TRUE
)

safe_fwrite(
  patient_metrics,
  file.path(
    DIR_METRIC,
    "01_patient_TLS_structure_metrics.tsv"
  )
)


# ==================================================================================================
# 09. Secondary radial slopes
# ==================================================================================================

message(
  "[09] Calculating radial structure slopes..."
)

slope_rows <- list()
si <- 0L

fraction_col_map <- c(
  B = "B_fraction",
  T = "T_fraction",
  FDC_like = "FDC_like_fraction",
  Endothelial = "Endothelial_fraction"
)

count_col_map <- c(
  B = "B_cells",
  T = "T_cells",
  FDC_like = "FDC_like_cells",
  Endothelial = "Endothelial_cells"
)

for (
  panel_now in
  PANELS
) {
  for (
    patient_now in
    PATIENT_MAP$
      patient_id
  ) {
    x <- zone_counts[
      panel_source ==
        panel_now &
        patient_id ==
        patient_now
    ]

    if (
      nrow(
        x
      ) <
        3L
    ) {
      next
    }

    for (
      category_now in
      RADIAL_CATEGORIES
    ) {
      frac_col <- fraction_col_map[[category_now]]
      count_col <- count_col_map[[category_now]]

      target_total <- sum(
        x[[count_col]],
        na.rm = TRUE
      )

      if (
        target_total <
          MIN_TARGET_CELLS_FOR_METRIC
      ) {
        next
      }

      # Count-based continuity correction prior to logit slope.
      p_corrected <- (
        x[[count_col]] +
          PSEUDOCOUNT
      ) /
        (
          x$
            total_cells +
            2 *
            PSEUDOCOUNT
        )

      logit_fraction <- qlogis(
        p_corrected
      )

      keep <- is.finite(
        logit_fraction
      ) &
        is.finite(
          x$
            zone_index
        )

      if (
        sum(
          keep
        ) <
          3L
      ) {
        next
      }

      fit <- lm(
        logit_fraction[
          keep
        ] ~
          x$
            zone_index[
            keep
          ]
      )

      cf <- as.data.frame(
        summary(
          fit
        )$
          coefficients
      )

      si <- si + 1L

      slope_rows[[si]] <- data.table(
        panel_source =
          panel_now,
        patient_id =
          patient_now,
        category =
          category_now,
        radial_logit_slope =
          cf[
            2L,
            "Estimate"
          ],
        slope_SE =
          cf[
            2L,
            "Std. Error"
          ],
        slope_P =
          cf[
            2L,
            "Pr(>|t|)"
          ],
        n_zones =
          sum(
            keep
          ),
        total_target_cells =
          target_total
      )
    }
  }
}

radial_slopes <- if (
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

if (
  nrow(
    radial_slopes
  ) >
    0L
) {
  radial_slopes <- merge(
    radial_slopes,
    PATIENT_MAP,
    by =
      "patient_id",
    all.x =
      TRUE,
    sort =
      FALSE
  )
}

safe_fwrite(
  radial_slopes,
  file.path(
    DIR_METRIC,
    "02_patient_radial_logit_slopes.tsv"
  )
)


# ==================================================================================================
# 10. Primary group statistics
# ==================================================================================================

message(
  "[10] Testing primary TLS structure metrics..."
)

stats_rows <- list()
mean_rows <- list()
elig_rows <- list()
sti <- 0L

for (
  panel_now in
  PANELS
) {
  xpanel <- patient_metrics[
    panel_source ==
      panel_now
  ]

  for (
    metric_now in
    PRIMARY_METRICS
  ) {
    rr <- run_group_contrasts(
      xpanel,
      metric_now,
      metric_now,
      panel_now
    )

    if (
      nrow(
        rr$
          stats
      ) >
        0L
    ) {
      sti <- sti + 1L
      stats_rows[[sti]] <-
        rr$
          stats
    }

    mean_rows[[paste0(
      panel_now,
      "__",
      metric_now
    )]] <-
      rr$
        means

    elig_rows[[paste0(
      panel_now,
      "__",
      metric_now
    )]] <-
      rr$
        eligibility
  }
}

primary_stats <- if (
  length(
    stats_rows
  ) >
    0L
) {
  rbindlist(
    stats_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

primary_means <- rbindlist(
  mean_rows,
  use.names = TRUE,
  fill = TRUE
)

primary_eligibility <- rbindlist(
  elig_rows,
  use.names = TRUE,
  fill = TRUE
)

if (
  nrow(
    primary_stats
  ) >
    0L
) {
  primary_stats[
    ,
    FDR_primary_structure :=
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
  primary_stats,
  file.path(
    DIR_STATS,
    "01_primary_structure_group_contrasts.tsv"
  )
)

safe_fwrite(
  primary_means,
  file.path(
    DIR_STATS,
    "02_primary_structure_group_means.tsv"
  )
)

safe_fwrite(
  primary_eligibility,
  file.path(
    DIR_STATS,
    "03_primary_structure_eligibility.tsv"
  )
)


# ==================================================================================================
# 11. Secondary radial-slope group statistics
# ==================================================================================================

message(
  "[11] Testing radial-slope metrics..."
)

slope_stat_rows <- list()
ssi <- 0L

if (
  nrow(
    radial_slopes
  ) >
    0L
) {
  for (
    panel_now in
    PANELS
  ) {
    for (
      category_now in
      RADIAL_CATEGORIES
    ) {
      x <- radial_slopes[
        panel_source ==
          panel_now &
          category ==
          category_now
      ]

      if (
        nrow(
          x
        ) ==
          0L
      ) {
        next
      }

      metric_name <- paste0(
        category_now,
        "_radial_logit_slope"
      )

      rr <- run_group_contrasts(
        x,
        "radial_logit_slope",
        metric_name,
        panel_now
      )

      if (
        nrow(
          rr$
            stats
        ) >
          0L
      ) {
        ssi <- ssi + 1L
        slope_stat_rows[[ssi]] <-
          rr$
            stats
      }
    }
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
    FDR_radial_slopes :=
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
    DIR_STATS,
    "04_radial_slope_group_contrasts.tsv"
  )
)


# ==================================================================================================
# 12. 2K / 5K patient-level reproducibility
# ==================================================================================================

message(
  "[12] Testing 2K/5K structural reproducibility..."
)

panel_cor_rows <- list()
pci <- 0L

for (
  metric_now in
  PRIMARY_METRICS
) {
  x2 <- patient_metrics[
    panel_source ==
      "2K",
    .(
      patient_id,
      value_2K =
        get(
          metric_now
        )
    )
  ]

  x5 <- patient_metrics[
    panel_source ==
      "5K",
    .(
      patient_id,
      value_5K =
        get(
          metric_now
        )
    )
  ]

  mm <- merge(
    x2,
    x5,
    by =
      "patient_id",
    all =
      FALSE
  )

  mm <- mm[
    is.finite(
      value_2K
    ) &
      is.finite(
        value_5K
      )
  ]

  if (
    nrow(
      mm
    ) <
      MIN_PATIENTS_FOR_PANEL_CORRELATION
  ) {
    pci <- pci + 1L

    panel_cor_rows[[pci]] <- data.table(
      metric =
        metric_now,
      n =
        nrow(
          mm
        ),
      Spearman_rho =
        NA_real_,
      P.Value =
        NA_real_
    )

    next
  }

  ct <- suppressWarnings(
    cor.test(
      mm$
        value_2K,
      mm$
        value_5K,
      method =
        "spearman",
      exact =
        FALSE
    )
  )

  pci <- pci + 1L

  panel_cor_rows[[pci]] <- data.table(
    metric =
      metric_now,
    n =
      nrow(
        mm
      ),
    Spearman_rho =
      unname(
        ct$
          estimate
      ),
    P.Value =
      ct$
        p.value
  )
}

panel_cor <- rbindlist(
  panel_cor_rows,
  use.names = TRUE,
  fill = TRUE
)

safe_fwrite(
  panel_cor,
  file.path(
    DIR_PANEL,
    "01_primary_metric_2K_5K_Spearman.tsv"
  )
)

# Cross-panel group-effect concordance.
effect_2k <- primary_stats[
  panel_source ==
    "2K",
  .(
    metric,
    contrast,
    effect_2K =
      effect,
    P_2K =
      P.Value,
    FDR_2K =
      FDR_primary_structure
  )
]

effect_5k <- primary_stats[
  panel_source ==
    "5K",
  .(
    metric,
    contrast,
    effect_5K =
      effect,
    P_5K =
      P.Value,
    FDR_5K =
      FDR_primary_structure
  )
]

effect_concordance <- merge(
  effect_2k,
  effect_5k,
  by = c(
    "metric",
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

  effect_concordance[
    ,
    FDR_both_panels :=
      same_direction &
        FDR_2K <
        0.05 &
        FDR_5K <
        0.05
  ]
}

safe_fwrite(
  effect_concordance,
  file.path(
    DIR_PANEL,
    "02_primary_metric_group_effect_concordance.tsv"
  )
)


# ==================================================================================================
# 13. LOPO for primary metrics
# ==================================================================================================

message(
  "[13] Running LOPO stability for NonO NAT vs SFT..."
)

lopo_iter_rows <- list()
lopo_sum_rows <- list()

for (
  panel_now in
  PANELS
) {
  xpanel <- patient_metrics[
    panel_source ==
      panel_now
  ]

  for (
    metric_now in
    PRIMARY_METRICS
  ) {
    lo <- run_lopo_metric(
      xpanel,
      metric_now,
      metric_now,
      panel_now,
      "NonO_NAT_vs_SFT"
    )

    lopo_iter_rows[[paste0(
      panel_now,
      "__",
      metric_now
    )]] <-
      lo$
        iterations

    lopo_sum_rows[[paste0(
      panel_now,
      "__",
      metric_now
    )]] <-
      lo$
        summary
  }
}

nonempty_lopo_iter <- lopo_iter_rows[
  vapply(
    lopo_iter_rows,
    function(x) {
      !is.null(
        x
      ) &&
        nrow(
          x
        ) >
        0L
    },
    FUN.VALUE =
      logical(1)
  )
]

nonempty_lopo_sum <- lopo_sum_rows[
  vapply(
    lopo_sum_rows,
    function(x) {
      !is.null(
        x
      ) &&
        nrow(
          x
        ) >
        0L
    },
    FUN.VALUE =
      logical(1)
  )
]

lopo_iterations <- if (
  length(
    nonempty_lopo_iter
  ) >
    0L
) {
  rbindlist(
    nonempty_lopo_iter,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

lopo_summary <- if (
  length(
    nonempty_lopo_sum
  ) >
    0L
) {
  rbindlist(
    nonempty_lopo_sum,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

safe_fwrite(
  lopo_iterations,
  file.path(
    DIR_LOPO,
    "01_primary_metric_LOPO_iterations.tsv"
  )
)

safe_fwrite(
  lopo_summary,
  file.path(
    DIR_LOPO,
    "02_primary_metric_LOPO_summary.tsv"
  )
)

lopo_availability <- CJ(
  panel_source =
    PANELS,
  metric =
    PRIMARY_METRICS,
  unique =
    TRUE
)

if (
  nrow(
    lopo_summary
  ) >
    0L &&
    all(
      c(
        "panel_source",
        "metric"
      ) %in%
        names(
          lopo_summary
        )
    )
) {
  lopo_available_keys <- unique(
    lopo_summary[
      ,
      .(
        panel_source,
        metric
      )
    ]
  )

  lopo_available_keys[
    ,
    LOPO_available :=
      TRUE
  ]

  lopo_availability <- merge(
    lopo_availability,
    lopo_available_keys,
    by = c(
      "panel_source",
      "metric"
    ),
    all.x =
      TRUE,
    sort =
      FALSE
  )

  lopo_availability[
    is.na(
      LOPO_available
    ),
    LOPO_available :=
      FALSE
  ]
} else {
  lopo_availability[
    ,
    LOPO_available :=
      FALSE
  ]
}

safe_fwrite(
  lopo_availability,
  file.path(
    DIR_LOPO,
    "03_primary_metric_LOPO_availability.tsv"
  )
)


# ==================================================================================================
# 14. Summary table
# ==================================================================================================

message(
  "[14] Building R02 result summary..."
)

summary_2k <- primary_stats[
  panel_source ==
    "2K"
]

if (
  nrow(
    summary_2k
  ) >
    0L
) {
  summary_2k <- merge(
    summary_2k,
    effect_concordance[
      ,
      .(
        metric,
        contrast,
        effect_5K,
        P_5K,
        FDR_5K,
        same_direction_2K_5K =
          same_direction,
        FDR_both_panels
      )
    ],
    by = c(
      "metric",
      "contrast"
    ),
    all.x =
      TRUE,
    sort =
      FALSE
  )

  summary_2k <- merge(
    summary_2k,
    panel_cor[
      ,
      .(
        metric,
        patient_level_2K_5K_n =
          n,
        patient_level_2K_5K_rho =
          Spearman_rho,
        patient_level_2K_5K_P =
          P.Value
      )
    ],
    by =
      "metric",
    all.x =
      TRUE,
    sort =
      FALSE
  )

  if (
    nrow(
      lopo_summary
    ) >
      0L &&
      all(
        c(
          "panel_source",
          "metric",
          "contrast",
          "same_direction_fraction",
          "all_same_direction",
          "min_lopo_effect",
          "max_lopo_effect",
          "max_lopo_P"
        ) %in%
          names(
            lopo_summary
          )
      )
  ) {
    summary_2k <- merge(
      summary_2k,
      lopo_summary[
        panel_source ==
          "2K" &
          contrast ==
          "NonO_NAT_vs_SFT",
        .(
          metric,
          LOPO_same_direction_fraction =
            same_direction_fraction,
          LOPO_all_same_direction =
            all_same_direction,
          LOPO_min_effect =
            min_lopo_effect,
          LOPO_max_effect =
            max_lopo_effect,
          LOPO_max_P =
            max_lopo_P
        )
      ],
      by =
        "metric",
      all.x =
        TRUE,
      sort =
        FALSE
    )
  }
}

safe_fwrite(
  summary_2k,
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY.tsv"
  )
)


# ==================================================================================================
# 15. Figures
# ==================================================================================================

message(
  "[15] Saving figures..."
)

# Primary patient-level metrics as separate figures.
for (
  metric_now in
  PRIMARY_METRICS
) {
  x <- patient_metrics[
    is.finite(
      get(
        metric_now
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

  p <- ggplot(
    x,
    aes(
      x =
        group4,
      y =
        get(
          metric_now
        ),
      shape =
        panel_source
    )
  ) +
    geom_boxplot(
      aes(
        group =
          interaction(
            group4,
            panel_source
          )
      ),
      position =
        position_dodge(
          width =
            0.6
        ),
      outlier.shape =
        NA
    ) +
    geom_point(
      position =
        position_jitterdodge(
          jitter.width =
            0.06,
          dodge.width =
            0.6
        ),
      size =
        2
    ) +
    theme_bw(
      base_size =
        10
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
        paste0(
          "TLS structure: ",
          metric_now
        ),
      subtitle =
        "2K primary; 5K same-patient different-Z-section support",
      x =
        NULL,
      y =
        metric_now,
      shape =
        "Panel"
    )

  ggsave(
    file.path(
      DIR_FIG,
      paste0(
        metric_now,
        ".pdf"
      )
    ),
    plot =
      p,
    width =
      7.2,
    height =
      5.2
  )
}

# Zone composition plot.
zone_long <- melt(
  zone_counts[
    ,
    .(
      panel_source,
      patient_id,
      group4,
      distance_zone,
      B_fraction,
      T_fraction,
      FDC_like_fraction,
      Endothelial_fraction
    )
  ],
  id.vars = c(
    "panel_source",
    "patient_id",
    "group4",
    "distance_zone"
  ),
  variable.name =
    "category",
  value.name =
    "fraction"
)

zone_summary_plot <- zone_long[
  ,
  .(
    mean_fraction =
      mean(
        fraction,
        na.rm = TRUE
      ),
    SE =
      sd(
        fraction,
        na.rm = TRUE
      ) /
        sqrt(
          sum(
            is.finite(
              fraction
            )
          )
        )
  ),
  by = .(
    panel_source,
    group4,
    distance_zone,
    category
  )
]

p_zone <- ggplot(
  zone_summary_plot,
  aes(
    x =
      distance_zone,
    y =
      mean_fraction,
    group =
      interaction(
        group4,
        panel_source
      ),
    linetype =
      panel_source,
    shape =
      group4
  )
) +
  geom_line() +
  geom_point() +
  facet_wrap(
    ~ category,
    scales =
      "free_y"
  ) +
  theme_bw(
    base_size =
      9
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
      "TLS radial composition",
    subtitle =
      "Patient-level mean cell fractions by distance zone",
    x =
      "TLS distance zone",
    y =
      "Cell fraction",
    linetype =
      "Panel",
    shape =
      "Group"
  )

ggsave(
  file.path(
    DIR_FIG,
    "TLS_radial_composition.pdf"
  ),
  plot =
    p_zone,
  width =
    10,
  height =
    7
)


# ==================================================================================================
# 16. README / completion
# ==================================================================================================

readme_lines <- c(
  "PRJ-2 R02 TLS structure-level organization",
  "==========================================",
  "",
  paste0(
    "Run ID: ",
    RUN_ID
  ),
  "",
  "PRIMARY DESIGN",
  "--------------",
  "2K primary; 5K same-patient different-Z-section support.",
  "Patient is the biological replicate.",
  "No 2K/5K count pooling.",
  "Existing final annotation is authoritative.",
  "",
  "PRIMARY METRICS",
  "---------------",
  paste(
    PRIMARY_METRICS,
    collapse = "\n"
  ),
  "",
  "PRIMARY STRUCTURAL CONTRAST",
  "---------------------------",
  "inside vs boundary+proximal; distal is retained for secondary radial-slope analyses.",
  "",
  "KEY OUTPUTS",
  "-----------",
  file.path(
    OUTPUT_ROOT,
    "00_RESULTS_SUMMARY.tsv"
  ),
  file.path(
    DIR_AUDIT,
    "03_distance_annotation_mapping_audit.tsv"
  ),
  file.path(
    DIR_AUDIT,
    "05_annotation_to_structure_category_audit.tsv"
  ),
  file.path(
    DIR_METRIC,
    "01_patient_TLS_structure_metrics.tsv"
  ),
  file.path(
    DIR_STATS,
    "01_primary_structure_group_contrasts.tsv"
  ),
  file.path(
    DIR_STATS,
    "04_radial_slope_group_contrasts.tsv"
  ),
  file.path(
    DIR_PANEL,
    "01_primary_metric_2K_5K_Spearman.tsv"
  ),
  file.path(
    DIR_PANEL,
    "02_primary_metric_group_effect_concordance.tsv"
  ),
  file.path(
    DIR_LOPO,
    "02_primary_metric_LOPO_summary.tsv"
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
    "PRJ-2 R02 TLS structure-level organization completed.",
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
message("PRJ-2 R02 TLS structure-level organization completed")
message("============================================================")
message(
  "Output root:\n",
  OUTPUT_ROOT
)
message("\nPlease return the entire output ZIP.")
