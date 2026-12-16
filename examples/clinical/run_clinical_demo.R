# Runs the clinical scripts in scripts/01_clinical/ on the synthetic table.
#
# Usage, from the repository root:
#   Rscript --vanilla examples/clinical/run_clinical_demo.R <new_output_dir>
#
# The scripts in scripts/01_clinical/ are run as they are. For Figure 1a-c the
# two settings at the top of each script (the input path and the SHA-256 of the
# table used for the manuscript) are set in a temporary copy, because those
# scripts read them from the file and not from the command line.
# Supplementary Figure 1a,b is run with fewer bootstrap replicates than the
# manuscript (200 and 50 here; 1,000 and 400 in the manuscript) to keep the
# demo short.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, !file.exists(args[[1L]]))
scripts <- file.path("scripts", "01_clinical")
table_path <- file.path("examples", "clinical", "synthetic_clinical.csv")
stopifnot(dir.exists(scripts), file.exists(table_path))
if (!nzchar(Sys.which("sha256sum"))) stop("The sha256sum command is required.")
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  stop("Run R in a UTF-8 locale, for example with LC_ALL=en_US.UTF-8. ",
       "The clinical table uses non-ASCII column names.")
}
for (pkg in c("survival", "survminer", "ggplot2", "gridExtra", "ragg", "digest")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg, " first.")
}

out <- args[[1L]]
stopifnot(dir.create(out))
out <- normalizePath(out)
table_path <- normalizePath(table_path)
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(label, script_args, env = character()) {
  message("Running ", label)
  status <- system2(rscript, c("--vanilla", shQuote(script_args)), env = env)
  if (status != 0L) stop(label, " did not complete.")
}

# Figure 1a-c
tmp <- file.path(out, "figure1abc_demo_settings")
stopifnot(dir.create(tmp))
for (panel in c("a", "b", "c")) {
  name <- sprintf("figure1%s_initial_os.R", panel)
  code <- readLines(file.path(scripts, name), encoding = "UTF-8")
  i <- grep("^src <- ", code)
  j <- grep("^expected_sha256 <- ", code)
  stopifnot(length(i) == 1L, length(j) == 1L)
  code[i] <- sprintf("src <- %s", deparse(table_path))
  code[j] <- "expected_sha256 <- NA"
  copy <- file.path(tmp, name)
  writeLines(code, copy, useBytes = TRUE)
  run(paste("Figure 1", panel, sep = ""), c(copy, file.path(out, paste0("figure1", panel)), copy))
}

# Figure 1d and its independent re-computation
fig1d <- file.path(out, "figure1d")
run("Figure 1d", c(file.path(scripts, "figure1d_interaction_forest.R"), table_path, fig1d))
run("Figure 1d check", c(file.path(scripts, "verify_figure1d_independent.R"), table_path, fig1d))

# Supplementary Figure 1a,b
hash <- sub("[[:space:]].*$", "", system2("sha256sum", shQuote(table_path), stdout = TRUE)[[1L]])
run("Supplementary Figure 1a,b",
    file.path(scripts, "supplementary_figure1ab_rmst_time_varying.R"),
    env = c("V4PRJ2_F01_RMST_TV_EXECUTE=1",
            paste0("V4PRJ2_F01_RMST_TV_CLINICAL=", shQuote(table_path)),
            paste0("V4PRJ2_F01_RMST_TV_CLINICAL_SHA256=", hash),
            paste0("V4PRJ2_F01_RMST_TV_OUTPUT=", shQuote(file.path(out, "supplementary_figure1ab"))),
            "V4PRJ2_F01_RMST_TV_BOOT=200", "V4PRJ2_F01_RMST_TV_ADJ_BOOT=50"))

# Supplementary Figure 1b,c (run inside scripts/01_clinical, like the manuscript runs)
s1bc <- file.path(out, "supplementary_figure1bc")
stopifnot(dir.create(s1bc))
curve <- file.path(out, "supplementary_figure1ab", "02_results", "TIME_VARYING_EFFECT_CURVE.tsv")
env1bc <- c(paste0("SUPPFIG1_CLINICAL=", shQuote(table_path)),
            paste0("SUPPFIG1_TV_CURVE=", shQuote(curve)),
            paste0("SUPPFIG1_OUT=", shQuote(s1bc)))
old_wd <- setwd(scripts)
run("Supplementary Figure 1b (reproduction)", "supplementary_figure1b_time_varying_reproduction.R", env = env1bc)
run("Supplementary Figure 1c", "supplementary_figure1c_time_varying_treatment_sensitivity.R", env = env1bc)
run("Supplementary Figure 1b,c display", "supplementary_figure1bc_render.R", env = env1bc)
setwd(old_wd)

message("PASS: all clinical scripts completed on the synthetic table.")
message("Results: ", out)
