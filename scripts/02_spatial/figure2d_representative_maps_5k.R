#!/usr/bin/env Rscript

HELPER_FILE <- "/path/to/project/runs/test/20260821_xenium_testrun/scripts/70_fig2_planB_shared_helpers_20260826_v1.R"
OUTPUT_DIR <- "/path/to/project/runs/20260910_Manuscripts/01_analyses/Xenium_Upstream_Annotation/results/Figure2F_PATIENT_15_5K_publication_v4"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
source(HELPER_FILE)

TARGET_PATIENT <- "PATIENT_15"
LINEAGES <- c("Epithelial", "Stromal", "Myeloid", "T", "B", "Endothelial", "Neural")
COLORS <- c(
  Epithelial = "#D55E00", Stromal = "#E69F00", Myeloid = "#228833",
  T = "#377EB8", B = "#984EA3", Endothelial = "#332288", Neural = "#8C6D31"
)

join_slide_coordinates_fixed <- function(target_slide, md) {
  source_row <- RAW_SOURCES[panel_source == "5K" & slide_key == target_slide]
  if (nrow(source_row) != 1L) stop("Raw source mapping not unique for 5K / ", target_slide)
  cells_file <- find_cells_file(source_row$raw_dir[[1]])
  coords <- read_raw_coordinates(cells_file)
  m <- md[slide_key == target_slide]
  if (anyDuplicated(m$raw_cell_id)) stop("Duplicated transformed raw cell IDs")
  joined <- merge(m, coords, by = "raw_cell_id", all.x = TRUE, sort = FALSE)
  ok <- is.finite(joined$spatial_x) & is.finite(joined$spatial_y)
  list(data = joined[ok], cells_file = cells_file, join_fraction = mean(ok), n_total = nrow(joined))
}

loaded <- load_panel_metadata("5K")
md <- loaded$metadata
patient_col <- intersect(c("sample_id", "patient_id"), names(md))[[1]]
target_md <- md[get(patient_col) == TARGET_PATIENT]
if (nrow(target_md) == 0L) stop("PATIENT_15 absent from 5K metadata")
target_slide <- unique(target_md$slide_key)
if (length(target_slide) != 1L) stop("PATIENT_15 must map to exactly one 5K slide")

joined <- join_slide_coordinates_fixed(target_slide, target_md)
if (!is.finite(joined$join_fraction) || joined$join_fraction < 0.999) stop("Coordinate join below threshold")
dt_all <- joined$data
region_col <- intersect(c("core_region", "region_group"), names(dt_all))[[1]]
dt_all[, core_category := fifelse(get(region_col) == "TLS", "TLS-associated", as.character(get(region_col)))]
dt_all[, annotation_final_lineage := as.character(annotation_final_lineage)]
excluded <- dt_all[!annotation_final_lineage %in% LINEAGES, .N, by = annotation_final_lineage][order(annotation_final_lineage)]
dt <- dt_all[annotation_final_lineage %in% LINEAGES & core_category %in% c("Tumor", "TLS-associated")]
dt[, annotation_final_lineage := factor(annotation_final_lineage, levels = LINEAGES)]

plot_extents <- dt[
  , .(
    xmin = min(spatial_x), xmax = max(spatial_x),
    ymin = min(spatial_y), ymax = max(spatial_y)
  ),
  by = core_category
]
plot_extents[, `:=`(
  center_x = (xmin + xmax) / 2,
  center_y = (ymin + ymax) / 2,
  width = xmax - xmin,
  height = ymax - ymin
)]
common_span <- 1.05 * max(plot_extents$width, plot_extents$height)
plot_extents[, `:=`(
  plot_xmin = center_x - common_span / 2,
  plot_xmax = center_x + common_span / 2,
  plot_ymin = center_y - common_span / 2,
  plot_ymax = center_y + common_span / 2
)]

make_map <- function(category) {
  x <- dt[core_category == category]
  if (nrow(x) == 0L) stop("No cells for category: ", category)
  e <- plot_extents[core_category == category]
  stopifnot(nrow(e) == 1L)
  ggplot(x, aes(spatial_x, spatial_y, color = annotation_final_lineage)) +
    ggrastr::geom_point_rast(size = 0.28, alpha = 1, stroke = 0, raster.dpi = 600, show.legend = TRUE) +
    scale_color_manual(values = COLORS, limits = LINEAGES, drop = FALSE) +
    scale_x_continuous(limits = c(e$plot_xmin, e$plot_xmax), expand = c(0, 0)) +
    scale_y_reverse(limits = c(e$plot_ymax, e$plot_ymin), expand = c(0, 0)) +
    coord_fixed() +
    labs(
      x = NULL, y = NULL, color = NULL,
      title = paste0(category, " core")
    ) +
    guides(color = guide_legend(override.aes = list(size = 2.7, alpha = 1))) +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      legend.text = element_text(size = 9),
      plot.margin = margin(4, 4, 4, 4)
    )
}

p_tumor <- make_map("Tumor")
p_tls <- make_map("TLS-associated")
final <- (p_tumor + p_tls) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "f"
  ) & theme(legend.position = "right")

out_pdf <- file.path(OUTPUT_DIR, "Figure2F_PATIENT_15_5K_representative_spatial_maps_Major7.pdf")
ggsave(out_pdf, final, device = cairo_pdf, width = 10.5, height = 5.5, units = "in", limitsize = FALSE)

fwrite(
  data.table(
    panel = "5K", patient = TARGET_PATIENT, slide_key = target_slide,
    n_target_cells = joined$n_total, n_joined = nrow(dt_all), join_fraction = joined$join_fraction,
    n_major7_plotted = nrow(dt)
  ),
  file.path(OUTPUT_DIR, "Figure2F_coordinate_and_filter_audit.tsv"), sep = "\t"
)
fwrite(excluded, file.path(OUTPUT_DIR, "Figure2F_excluded_annotation_counts.tsv"), sep = "\t")
fwrite(plot_extents, file.path(OUTPUT_DIR, "Figure2F_equal_scale_extents.tsv"), sep = "\t")
writeLines(c(
  "Figure 2F authoring complete",
  "Panel: PATIENT_15 5K representative Tumor and TLS-associated sampled-core contexts",
  "Major lineages retained: Epithelial, Stromal, Myeloid, T, B, Endothelial, Neural",
  "Flag/Doublet and any other non-biological labels excluded before plotting",
  "This single case is illustrative and does not establish cohort-level representativeness or effect size"
), file.path(OUTPUT_DIR, "STATUS.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))


ggsave(file.path(OUTPUT_DIR,'Figure2f_PATIENT_15_5K.png'), final, width=10.5,height=5.5,dpi=180,bg='white')
fwrite(dt,file.path(OUTPUT_DIR,'PLOTTED_CELLS.tsv.gz'),sep='\t')
