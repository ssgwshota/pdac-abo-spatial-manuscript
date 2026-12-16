# ============================================================
# PRJ-2 / 20260821_PRJ02
# Figure 2 Plan B full rebuild - shared helpers
# Version: v1
# ============================================================

required_packages <- c(
  "data.table",
  "ggplot2",
  "patchwork",
  "Seurat",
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

if (length(missing_packages) > 0L) {
  stop(
    "Missing package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(Seurat)
  library(SeuratObject)
})

HAS_GGRASTR <- requireNamespace("ggrastr", quietly = TRUE)
HAS_ARROW <- requireNamespace("arrow", quietly = TRUE)

PROJECT_ROOT <-
  "/path/to/project"

RUN_ROOT <- file.path(
  PROJECT_ROOT,
  "runs/test/20260821_xenium_testrun"
)

FINAL_RDS <- c(
  "5K" = file.path(
    RUN_ROOT,
    "step02e_final_annotation_all_lineages",
    "step02e_final_annotation_5K.rds"
  ),
  "2K" = file.path(
    RUN_ROOT,
    "step02e_final_annotation_all_lineages",
    "step02e_final_annotation_2K.rds"
  )
)

RAW_SOURCES <- data.table(
  panel_source = c(
    "5K",
    "5K",
    "2K",
    "2K"
  ),
  slide_key = c(
    "50572",
    "50580",
    "97832",
    "97870"
  ),
  raw_dir = c(
    file.path(
      PROJECT_ROOT,
      "data/output-XETG00502__0050572__0050572__20250612__041404"
    ),
    file.path(
      PROJECT_ROOT,
      "data/output-XETG00502__0050580__0050580__20250612__041404"
    ),
    file.path(
      PROJECT_ROOT,
      "data/output-XETG00502__0097832__Region_1__20260514__042542"
    ),
    file.path(
      PROJECT_ROOT,
      "data/output-XETG00502__0097870__Region_1__20260514__042542"
    )
  )
)

STEP04_DIR <- file.path(
  RUN_ROOT,
  "step04_paired_composition"
)

STEP05_DIR <- file.path(
  RUN_ROOT,
  "step05_raw_pseudobulk_malignant_v2"
)

STEP06_DIR <- file.path(
  RUN_ROOT,
  "step06_panelwise_GSEA_v3"
)

STEP08_DIR <- file.path(
  RUN_ROOT,
  "step08_patient_pathway_scores"
)

STEP11_DIR <- file.path(
  RUN_ROOT,
  "step11_group_context_final_summary_v2"
)

TARGET_PATIENT <- "PATIENT_15"
MIN_JOIN_FRACTION <- 0.999
ALLOW_OVERWRITE <- FALSE

MAJOR_LINEAGES <- c(
  "Epithelial",
  "Stromal",
  "Myeloid",
  "T",
  "B",
  "Endothelial",
  "Neural"
)

MAJOR_COLORS <- c(
  "Epithelial" = "#B84E00",
  "Stromal" = "#007A5A",
  "Myeloid" = "#A64D79",
  "T" = "#005EA8",
  "B" = "#2B7FB8",
  "Endothelial" = "#C27D00",
  "Neural" = "#5E5E5E",
  "Flag" = "#9A9A9A",
  "Doublet" = "#2F2F2F"
)

TLS_FOCUS_TYPES <- c(
  "GC_B",
  "Tfh",
  "FDC",
  "HEV",
  "LAMP3_DC",
  "cDC1",
  "cDC2",
  "FRC_CCL19"
)

TLS_FOCUS_COLORS <- c(
  "GC_B" = "#6A3D9A",
  "Tfh" = "#2B7FB8",
  "FDC" = "#1B9E77",
  "HEV" = "#C27D00",
  "LAMP3_DC" = "#D95F02",
  "cDC1" = "#E7298A",
  "cDC2" = "#A64D79",
  "FRC_CCL19" = "#66A61E"
)

MAIN_LINEAGES <- c(
  "T",
  "B",
  "Endothelial",
  "Epithelial"
)

MAIN_HALLMARKS <- c(
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_HYPOXIA"
)

FINE_ALIASES <- list(
  "CD8 T" = c("CD8_T", "CD8 T", "CD8T", "CD8 T cell"),
  "CD4 T" = c("CD4_T", "CD4 T", "CD4T", "CD4 T cell"),
  "GC B" = c("GC_B", "GC B", "GCB", "Germinal center B"),
  "Tfh" = c("Tfh", "TFH", "T_FH", "T follicular helper"),
  "HEV" = c("HEV", "HEV-like", "High endothelial venule"),
  "FDC" = c("FDC", "FDC-like", "Follicular dendritic cell"),
  "cDC1" = c("cDC1", "cDC_1", "cDC-1", "DC1")
)

MARKER_GENES <- c(
  "CD3D",
  "CD3E",
  "CD4",
  "IL7R",
  "CD8A",
  "NKG7",
  "FOXP3",
  "IL2RA",
  "CXCR5",
  "PDCD1",
  "ICOS",
  "CXCL13",
  "CD79A",
  "MS4A1",
  "CD74",
  "BCL6",
  "AICDA",
  "RGS13",
  "LYZ",
  "FCER1A",
  "CLEC10A",
  "CLEC9A",
  "LAMP3",
  "CCR7",
  "ACKR1",
  "SELE",
  "CHST4",
  "FDCSP",
  "CR1",
  "CR2",
  "CCL19",
  "COL1A1",
  "ACTA2",
  "KRT19",
  "KRT8"
)

normalize_slide <- function(x) {
  y <- gsub(
    "[^0-9]",
    "",
    as.character(x)
  )
  y <- sub(
    "^0+",
    "",
    y
  )
  y[
    y == ""
  ] <- "0"
  y
}

raw_id_from_merged <- function(x) {
  sub(
    "^.*_",
    "",
    as.character(x)
  )
}

safe_path <- function(path) {
  stopifnot(
    length(path) == 1L,
    is.character(path),
    file.exists(path)
  )
  path
}

stop_if_overwrite <- function(path) {
  if (!ALLOW_OVERWRITE && file.exists(path)) {
    stop(
      "Refusing to overwrite existing output: ",
      path,
      call. = FALSE
    )
  }
}

find_cells_file <- function(raw_dir) {
  candidates <- c(
    file.path(
      raw_dir,
      "cells.csv.gz"
    ),
    file.path(
      raw_dir,
      "cells.csv"
    ),
    file.path(
      raw_dir,
      "cells.parquet"
    )
  )

  hit <- candidates[
    file.exists(
      candidates
    )
  ]

  if (length(hit) == 0L) {
    stop(
      "Raw Xenium cells file not found under: ",
      raw_dir,
      call. = FALSE
    )
  }

  hit[[1]]
}

read_raw_coordinates <- function(path) {

  if (grepl(
    "\\.parquet$",
    path,
    ignore.case = TRUE
  )) {

    if (!HAS_ARROW) {
      stop(
        "cells.parquet found but package 'arrow' is unavailable.",
        call. = FALSE
      )
    }

    df <- arrow::read_parquet(
      path,
      as_data_frame = TRUE
    )

    cols <- names(
      df
    )

    id_col <- c(
      "cell_id",
      "CellID",
      "cell",
      "barcode",
      "Barcode"
    )

    id_col <- id_col[
      id_col %in% cols
    ][1]

    pairs <- list(
      c(
        "x_centroid",
        "y_centroid"
      ),
      c(
        "centroid_x",
        "centroid_y"
      ),
      c(
        "x",
        "y"
      )
    )

    pair <- c(
      NA_character_,
      NA_character_
    )

    for (p in pairs) {
      if (all(p %in% cols)) {
        pair <- p
        break
      }
    }

    if (is.na(id_col) || any(is.na(pair))) {
      stop(
        "Could not identify cell ID / centroid columns in: ",
        path,
        call. = FALSE
      )
    }

    dt <- as.data.table(
      df[
        ,
        c(
          id_col,
          pair
        ),
        drop = FALSE
      ]
    )

  } else {

    cols <- names(
      fread(
        path,
        nrows = 0L,
        showProgress = FALSE
      )
    )

    id_col <- c(
      "cell_id",
      "CellID",
      "cell",
      "barcode",
      "Barcode"
    )

    id_col <- id_col[
      id_col %in% cols
    ][1]

    pairs <- list(
      c(
        "x_centroid",
        "y_centroid"
      ),
      c(
        "centroid_x",
        "centroid_y"
      ),
      c(
        "x",
        "y"
      )
    )

    pair <- c(
      NA_character_,
      NA_character_
    )

    for (p in pairs) {
      if (all(p %in% cols)) {
        pair <- p
        break
      }
    }

    if (is.na(id_col) || any(is.na(pair))) {
      stop(
        "Could not identify cell ID / centroid columns in: ",
        path,
        call. = FALSE
      )
    }

    dt <- fread(
      path,
      select = c(
        id_col,
        pair
      ),
      showProgress = FALSE
    )
  }

  setnames(
    dt,
    c(
      id_col,
      pair
    ),
    c(
      "raw_cell_id",
      "spatial_x",
      "spatial_y"
    )
  )

  dt[
    ,
    raw_cell_id := as.character(
      raw_cell_id
    )
  ]

  dt
}

load_panel_metadata <- function(panel_name) {

  stopifnot(
    panel_name %in%
      names(
        FINAL_RDS
      )
  )

  obj <- readRDS(
    FINAL_RDS[[panel_name]]
  )

  md <- as.data.table(
    obj[[]],
    keep.rownames = "merged_cell_id"
  )

  required <- c(
    "sample_id",
    "slide_id",
    "core_id",
    "core_region",
    "annotation_final",
    "annotation_final_lineage"
  )

  missing <- setdiff(
    required,
    names(
      md
    )
  )

  if (length(missing) > 0L) {
    stop(
      panel_name,
      " metadata missing: ",
      paste(
        missing,
        collapse = ", "
      ),
      call. = FALSE
    )
  }

  md[
    ,
    patient_id := as.character(
      sample_id
    )
  ]

  md[
    ,
    slide_key := normalize_slide(
      slide_id
    )
  ]

  md[
    ,
    raw_cell_id := raw_id_from_merged(
      merged_cell_id
    )
  ]

  md[
    ,
    core_id := as.character(
      core_id
    )
  ]

  md[
    ,
    core_category := fifelse(
      as.character(
        core_region
      ) == "TLS",
      "TLS-associated",
      as.character(
        core_region
      )
    )
  ]

  md[
    ,
    annotation_final := as.character(
      annotation_final
    )
  ]

  md[
    ,
    annotation_final_lineage := as.character(
      annotation_final_lineage
    )
  ]

  list(
    object = obj,
    metadata = md
  )
}

join_slide_coordinates <- function(
  panel_name,
  slide_key,
  md
) {

  source_row <- RAW_SOURCES[
    panel_source == panel_name &
      slide_key == as.character(
        slide_key
      )
  ]

  if (nrow(source_row) != 1L) {
    stop(
      "Raw source mapping not unique: ",
      panel_name,
      " / ",
      slide_key,
      call. = FALSE
    )
  }

  cells_file <- find_cells_file(
    source_row$raw_dir[[1]]
  )

  coords <- read_raw_coordinates(
    cells_file
  )

  m <- md[
    slide_key == as.character(
      slide_key
    )
  ]

  if (nrow(m) == 0L) {
    stop(
      "No metadata cells for ",
      panel_name,
      " / ",
      slide_key,
      call. = FALSE
    )
  }

  if (anyDuplicated(
    m$raw_cell_id
  )) {
    stop(
      "Transformed raw cell IDs are duplicated in metadata: ",
      panel_name,
      " / ",
      slide_key,
      call. = FALSE
    )
  }

  joined <- merge(
    m,
    coords,
    by = "raw_cell_id",
    all.x = TRUE,
    sort = FALSE
  )

  ok <- is.finite(
    joined$spatial_x
  ) &
    is.finite(
      joined$spatial_y
    )

  join_fraction <- mean(
    ok
  )

  if (!is.finite(join_fraction) ||
      join_fraction <
        MIN_JOIN_FRACTION) {
    stop(
      "Coordinate join below threshold for ",
      panel_name,
      " / ",
      slide_key,
      ": ",
      signif(
        join_fraction,
        6
      ),
      call. = FALSE
    )
  }

  joined <- joined[
    ok
  ]

  list(
    data = joined,
    cells_file = cells_file,
    join_fraction = join_fraction
  )
}

fine_palette <- function(labels) {

  labels <- sort(
    unique(
      as.character(
        labels
      )
    )
  )

  cols <- grDevices::hcl.colors(
    length(
      labels
    ),
    palette = "Dark 3"
  )

  setNames(
    cols,
    labels
  )
}

geom_spatial_points <- function(
  mapping,
  data = NULL,
  size = 0.10,
  alpha = 0.85
) {

  if (HAS_GGRASTR) {
    return(
      ggrastr::geom_point_rast(
        mapping = mapping,
        data = data,
        size = size,
        alpha = alpha,
        stroke = 0,
        raster.dpi = 600
      )
    )
  }

  geom_point(
    mapping = mapping,
    data = data,
    size = size,
    alpha = alpha,
    stroke = 0
  )
}

sample_by_group <- function(
  dt,
  group_col,
  max_per_group = 10000L,
  seed = 20260826L
) {

  stopifnot(
    group_col %in%
      names(
        dt
      )
  )

  set.seed(
    seed
  )

  dt[
    ,
    if (.N <= max_per_group) {
      .SD
    } else {
      .SD[
        sample(
          .N,
          max_per_group
        )
      ]
    },
    by = group_col
  ]
}

save_pdf <- function(
  plot_obj,
  path,
  width,
  height
) {

  stop_if_overwrite(
    path
  )

  ggsave(
    filename = path,
    plot = plot_obj,
    device = cairo_pdf,
    width = width,
    height = height,
    units = "in"
  )

  stopifnot(
    file.exists(
      path
    ),
    file.info(
      path
    )$size > 0L
  )
}

make_major_spatial_plot <- function(
  dt,
  title_text,
  show_core_labels = FALSE,
  point_size = 0.08
) {

  p <- ggplot(
    dt,
    aes(
      x = spatial_x,
      y = spatial_y,
      color = annotation_final_lineage
    )
  ) +
    geom_spatial_points(
      mapping = aes(
        x = spatial_x,
        y = spatial_y,
        color = annotation_final_lineage
      ),
      size = point_size,
      alpha = 0.88
    ) +
    scale_color_manual(
      values = MAJOR_COLORS,
      na.value = "#BDBDBD",
      drop = FALSE
    ) +
    scale_y_reverse() +
    coord_fixed() +
    labs(
      x = NULL,
      y = NULL,
      color = "Major lineage",
      title = title_text
    ) +
    theme_void(
      base_size = 8
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 9,
        hjust = 0.5
      ),
      legend.title = element_text(
        size = 8
      ),
      legend.text = element_text(
        size = 7
      )
    )

  if (show_core_labels) {

    lab <- dt[
      core_category %in%
        c(
          "Tumor",
          "TLS-associated"
        ),
      .(
        spatial_x = median(
          spatial_x,
          na.rm = TRUE
        ),
        spatial_y = median(
          spatial_y,
          na.rm = TRUE
        ),
        core_label = ifelse(
          core_category == "Tumor",
          "Tumor",
          "TLS"
        )
      ),
      by = .(
        core_id,
        core_category
      )
    ]

    if (nrow(lab) > 0L) {
      p <- p +
        geom_label(
          data = lab,
          aes(
            x = spatial_x,
            y = spatial_y,
            label = core_label
          ),
          inherit.aes = FALSE,
          size = 2.3,
          label.size = 0.15,
          fill = "white",
          alpha = 0.75
        )
    }
  }

  p
}

make_tls_focus_plot <- function(
  dt,
  title_text
) {

  focus <- dt[
    annotation_final %in%
      TLS_FOCUS_TYPES
  ]

  background <- dt[
    !annotation_final %in%
      TLS_FOCUS_TYPES
  ]

  ggplot() +
    geom_spatial_points(
      data = background,
      mapping = aes(
        x = spatial_x,
        y = spatial_y
      ),
      size = 0.08,
      alpha = 0.30
    ) +
    geom_spatial_points(
      data = focus,
      mapping = aes(
        x = spatial_x,
        y = spatial_y,
        color = annotation_final
      ),
      size = 0.18,
      alpha = 0.95
    ) +
    scale_color_manual(
      values = TLS_FOCUS_COLORS,
      drop = FALSE
    ) +
    scale_y_reverse() +
    coord_fixed() +
    labs(
      x = NULL,
      y = NULL,
      color = "TLS-associated\npopulation",
      title = title_text
    ) +
    theme_void(
      base_size = 8
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 9,
        hjust = 0.5
      ),
      legend.text = element_text(
        size = 6.5
      )
    )
}

get_umap_dt <- function(
  obj,
  panel_name
) {

  reductions <- SeuratObject::Reductions(
    obj
  )

  umap_hits <- reductions[
    grepl(
      "umap",
      reductions,
      ignore.case = TRUE
    )
  ]

  if (length(umap_hits) == 0L) {
    stop(
      "No UMAP reduction found in ",
      panel_name,
      " final RDS.",
      call. = FALSE
    )
  }

  reduction_name <- umap_hits[[1]]

  emb <- as.data.table(
    SeuratObject::Embeddings(
      obj,
      reduction = reduction_name
    ),
    keep.rownames = "merged_cell_id"
  )

  md <- as.data.table(
    obj[[]],
    keep.rownames = "merged_cell_id"
  )

  stopifnot(
    "annotation_final" %in%
      names(
        md
      )
  )

  out <- merge(
    emb,
    md[
      ,
      .(
        merged_cell_id,
        annotation_final = as.character(
          annotation_final
        )
      )
    ],
    by = "merged_cell_id",
    all.x = TRUE,
    sort = FALSE
  )

  xy <- setdiff(
    names(
      emb
    ),
    "merged_cell_id"
  )

  stopifnot(
    length(
      xy
    ) >= 2L
  )

  setnames(
    out,
    xy[
      1:2
    ],
    c(
      "UMAP_1",
      "UMAP_2"
    )
  )

  out[
    ,
    panel_source := panel_name
  ]

  out
}

alias_match <- function(
  labels,
  alias_list
) {

  key <- function(x) {
    y <- tolower(
      as.character(
        x
      )
    )
    gsub(
      "[ _/\\-]+",
      "",
      y
    )
  }

  lut <- rbindlist(
    lapply(
      names(
        alias_list
      ),
      function(canonical) {
        data.table(
          canonical = canonical,
          alias_key = key(
            alias_list[[canonical]]
          )
        )
      }
    )
  )

  data.table(
    original = labels,
    alias_key = key(
      labels
    )
  )[
    lut,
    on = "alias_key"
  ]
}

clean_hallmark <- function(x) {
  y <- sub(
    "^HALLMARK_",
    "",
    as.character(
      x
    )
  )
  gsub(
    "_",
    " ",
    y
  )
}

clean_go <- function(x) {
  y <- sub(
    "^GOBP_",
    "",
    as.character(
      x
    )
  )
  gsub(
    "_",
    " ",
    y
  )
}

append_audit <- function(
  audit_list,
  figure_id,
  status,
  output,
  note
) {
  audit_list[[length(
        audit_list
      ) + 1L]] <- data.table(
    figure_id = figure_id,
    status = status,
    output = output,
    note = note
  )
  audit_list
}
