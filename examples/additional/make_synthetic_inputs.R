# Writes the synthetic input tables in examples/additional/synthetic/.
# All values are random (fixed seed) and carry no scientific meaning.
#
# Usage, from the repository root:
#   Rscript --vanilla examples/additional/make_synthetic_inputs.R
set.seed(20261216)
out <- file.path("examples", "additional", "synthetic")
stopifnot(!dir.exists(out), dir.create(out))
wt <- function(x, name) write.table(x, file.path(out, name), sep = "\t", quote = FALSE,
                                    row.names = FALSE, na = "")

# Supplementary Figure 2e: gene-level log2 fold changes in two panels
n <- 300
shared <- rnorm(n)
wt(data.frame(gene = sprintf("GENE%03d", seq_len(n)),
              logFC_5K = round(shared + rnorm(n, sd = 0.6), 4),
              logFC_2K = round(shared + rnorm(n, sd = 0.6), 4),
              FDR_5K = round(runif(n), 4), FDR_2K = round(runif(n), 4)),
   "gene_concordance.tsv")

# Supplementary Figure 6c: agreement of neighbourhood assignments per patient
patients <- sprintf("S%02d", 1:12)
wt(rbind(data.frame(panel_source = "2K", patient_id = patients,
                    same_niche_fraction = round(runif(12, 0.75, 0.95), 4)),
         data.frame(panel_source = "5K", patient_id = patients[1:10],
                    same_niche_fraction = round(runif(10, 0.75, 0.95), 4))),
   "niche_radius_agreement.tsv")

# Figure 4e / Supplementary Figure 7a: paired EMT scores by CAF subtype
pairs <- do.call(rbind, lapply(c("2K", "5K"), function(panel) {
  do.call(rbind, lapply(c("Fibroblast", "apCAF", "iCAF", "myCAF"), function(subtype) {
    k <- if (panel == "5K" && subtype != "Fibroblast") 0L else sample(5:10, 1)
    if (k == 0L) return(NULL)
    inside <- rnorm(k, 6, 0.6)
    data.frame(panel = panel, subtype = subtype, patient_id = patients[seq_len(k)],
               distal = round(inside + rnorm(k, 0.5, 0.4), 4), inside = round(inside, 4))
  }))
}))
pairs$delta <- pairs$inside - pairs$distal
sign_flip <- function(d) {
  s <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(d))))
  mean(abs(drop(s %*% d) / length(d)) >= abs(mean(d)) - 1e-12)
}
tests <- do.call(rbind, lapply(split(pairs, list(pairs$panel, pairs$subtype), drop = TRUE),
  function(x) data.frame(panel = x$panel[1], subtype = x$subtype[1], n = nrow(x),
                         mean_delta = mean(x$delta), p = sign_flip(x$delta))))
tests$q <- ave(tests$p, tests$panel, FUN = function(p) p.adjust(p, "BH"))
dir.create(file.path(out, "caf_subtype_emt"))
wt(pairs, file.path("caf_subtype_emt", "SUBTYPE_PAIRS.tsv"))
wt(tests, file.path("caf_subtype_emt", "SUBTYPE_EXPLORATORY_TESTS.tsv"))

# Figure 6a,b: 84 patients, 24 deaths, entry at resection
n <- 84
entry <- sample(0:240, n, replace = TRUE)
exit <- entry + sample(60:2400, n, replace = TRUE)
event <- sample(rep(c(1L, 0L), c(24, 60)))
wt(data.frame(sample_id = sprintf("S%03d", seq_len(n)),
              ABO = sample(c("Non-O", "O"), n, replace = TRUE, prob = c(0.7, 0.3)),
              treatment = sample(c("SFT", "NAT"), n, replace = TRUE),
              OS_event = event, OS_time_months = round(exit / 30.4375, 4),
              TLS12 = round(rnorm(n, 0.05, 0.4), 6),
              fixed3_score = round(rnorm(n), 6), stress = round(rnorm(n), 6)),
   "bulk_survival_source.tsv")
records <- sprintf(paste0('{"sample_id":"S%03d","entry_days":%d,"exit_days":%d,',
                          '"postoperative_days":%d,"date_end_days":%d,',
                          '"entry_matches_duration_difference":true}'),
                   seq_len(n), entry, exit, exit - entry, exit)
writeLines(c('{"records":[', paste(records, collapse = ",\n"), "]}"),
           file.path(out, "bulk_survival_entry.json"))
