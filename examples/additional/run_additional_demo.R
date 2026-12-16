# Runs the scripts for Figure 4e / Supplementary Figure 7a (display),
# Figure 6a,b, Supplementary Figure 2e and Supplementary Figure 6c on the
# synthetic tables in examples/additional/synthetic/.
#
# Usage, from the repository root:
#   Rscript --vanilla examples/additional/run_additional_demo.R <new_output_dir> [python]
#
# The second argument is the Python interpreter (default "python3"); it needs
# the packages reportlab, pypdfium2, numpy and pillow.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2, !file.exists(args[[1L]]))
python <- if (length(args) == 2L) args[[2L]] else "python3"
input <- normalizePath(file.path("examples", "additional", "synthetic"))
for (pkg in c("survival", "survminer", "ggplot2", "gridExtra", "jsonlite", "data.table")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg, " first.")
}
out <- args[[1L]]
stopifnot(dir.create(out))
out <- normalizePath(out)
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(label, command, script_args, env = character()) {
  message("Running ", label)
  status <- system2(command, shQuote(script_args), env = env)
  if (status != 0L) stop(label, " did not complete.")
}
spatial <- file.path("scripts", "02_spatial")

run("Supplementary Figure 2e", rscript,
    c("--vanilla", file.path(spatial, "supplementary_figure2e_gene_concordance.R"),
      file.path(input, "gene_concordance.tsv"), file.path(out, "supplementary_figure2e")))
run("Supplementary Figure 6c", python,
    c(file.path(spatial, "supplementary_figure6c_radius_agreement.py"),
      file.path(input, "niche_radius_agreement.tsv"), file.path(out, "supplementary_figure6c")))
for (panel in c("2K", "5K")) {
  run(paste("Figure 4e / Supplementary Figure 7a display,", panel), python,
      c(file.path(spatial, "figure4e_supplementary_figure7a_caf_subtype_emt_plot.py"), panel,
        file.path(input, "caf_subtype_emt"), file.path(out, "caf_subtype_emt")))
}
run("Figure 6a,b", rscript,
    c("--vanilla", file.path("scripts", "03_bulk", "figure6ab_delayed_entry_survival.R")),
    env = c(paste0("FIG6_SOURCE=", shQuote(file.path(input, "bulk_survival_source.tsv"))),
            paste0("FIG6_ENTRY=", shQuote(file.path(input, "bulk_survival_entry.json"))),
            paste0("PRJ2_FIG6_OUT=", shQuote(file.path(out, "figure6ab"))),
            "PRJ2_FIG6_OS_FOREST_LETTER=a", "PRJ2_FIG6_TLS_KM_LETTER=b",
            "PRJ2_FIG6_OS_FOREST_FILENAME=Figure6a.pdf", "PRJ2_FIG6_TLS_KM_FILENAME=Figure6b.pdf"))

expected <- c("supplementary_figure2e/Shared_gene_concordance.pdf",
              "supplementary_figure6c/Supplementary_niche_radius_AC.pdf",
              "caf_subtype_emt/Main_CAF_subtype_EMT_2K.pdf",
              "caf_subtype_emt/Supplementary_CAF_subtype_EMT_5K.pdf",
              "figure6ab/Figure6a.pdf", "figure6ab/Figure6b.pdf", "figure6ab/COX_COMPARISON.tsv")
stopifnot(all(file.exists(file.path(out, expected))))
message("PASS: all additional scripts completed on the synthetic tables.")
message("Results: ", out)
