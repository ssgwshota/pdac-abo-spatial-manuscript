#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
  library(grid)
  library(gridExtra)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: figure1d_interaction_forest.R <clinical.csv> <output_dir>")
source_path <- normalizePath(args[[1L]], mustWork = TRUE)
out <- args[[2L]]
if (dir.exists(out)) stop("Output directory already exists: ", out)

dirs <- file.path(out, c("code", "figures", "results", "provenance", "manuscript"))
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
sha256 <- function(path) {
  z <- system2("sha256sum", shQuote(path), stdout = TRUE)
  sub("[[:space:]].*$", "", z[[1L]])
}
fmt_p <- function(x, digits = 3L) {
  if (!is.finite(x)) return("NA")
  if (x < 0.001) formatC(x, format = "e", digits = 2) else formatC(x, format = "f", digits = digits)
}

raw <- read.csv(source_path, check.names = FALSE, stringsAsFactors = FALSE)
required <- c("ID", "ABO", "NAT=1", "死亡=1", "Survival from initial tratment (days)")
if (!all(required %in% names(raw))) stop("Missing required columns: ", paste(setdiff(required, names(raw)), collapse = ", "))
if (anyDuplicated(raw[["ID"]])) stop("Duplicate patient IDs")

abo_raw <- trimws(as.character(raw[["ABO"]]))
nat_raw <- suppressWarnings(as.numeric(raw[["NAT=1"]]))
event_raw <- suppressWarnings(as.numeric(raw[["死亡=1"]]))
days_raw <- suppressWarnings(as.numeric(raw[["Survival from initial tratment (days)"]]))

if (any(!is.na(nat_raw) & !nat_raw %in% c(0, 1))) stop("NAT=1 contains values other than 0/1")
if (any(!is.na(event_raw) & !event_raw %in% c(0, 1))) stop("死亡=1 contains values other than 0/1")
if (any(!is.na(days_raw) & (!is.finite(days_raw) | days_raw <= 0))) stop("Initial-treatment OS must be finite and >0")

abo <- ifelse(abo_raw == "O", "O", ifelse(abo_raw %in% c("A", "B", "AB"), "Non-O", NA_character_))
trt <- ifelse(nat_raw == 0, "SFT", ifelse(nat_raw == 1, "NAT", NA_character_))
eligible <- !is.na(abo) & !is.na(trt) & !is.na(event_raw) & !is.na(days_raw)

dd <- data.frame(
  time_months = days_raw[eligible] / 30.4375,
  event = event_raw[eligible],
  ABO = factor(abo[eligible], levels = c("O", "Non-O")),
  TRT = factor(trt[eligible], levels = c("SFT", "NAT")),
  stringsAsFactors = FALSE
)
if (nrow(dd) == 0L || anyNA(dd)) stop("Frozen analysis dataframe is empty or incomplete")

full_formula <- Surv(time_months, event) ~ ABO * TRT
reduced_formula <- Surv(time_months, event) ~ ABO + TRT
full <- coxph(full_formula, data = dd, ties = "efron", x = TRUE, model = TRUE)
reduced <- coxph(reduced_formula, data = dd, ties = "efron", x = TRUE, model = TRUE)

if (!identical(as.integer(full$n), as.integer(reduced$n))) stop("Full and reduced models did not use the same n")
if (!identical(as.integer(full$nevent), as.integer(reduced$nevent))) stop("Full and reduced models did not use the same events")

b <- coef(full)
V <- vcov(full)
coef_names <- names(b)
i_a <- which(grepl("^ABO", coef_names) & !grepl(":", coef_names))[1L]
i_t <- which(grepl("^TRT", coef_names) & !grepl(":", coef_names))[1L]
i_i <- which(grepl(":", coef_names))[1L]
if (anyNA(c(i_a, i_t, i_i))) stop("Could not identify ABO, treatment and interaction coefficients")

contrast_row <- function(id, label, v, kind) {
  est <- sum(v * b)
  se <- sqrt(drop(t(v) %*% V %*% v))
  data.frame(
    contrast_id = id, label = label, kind = kind,
    logHR = est, SE = se, HR = exp(est),
    CI95_lower = exp(est - 1.96 * se), CI95_upper = exp(est + 1.96 * se),
    Wald_P = 2 * pnorm(-abs(est / se)), stringsAsFactors = FALSE
  )
}
v_a <- setNames(rep(0, length(b)), coef_names); v_a[i_a] <- 1
v_t <- setNames(rep(0, length(b)), coef_names); v_t[i_t] <- 1
v_i <- setNames(rep(0, length(b)), coef_names); v_i[i_i] <- 1

contrasts <- rbind(
  contrast_row("C1", "Non-O vs O | SFT", v_a, "Simple contrast"),
  contrast_row("C2", "NAT vs SFT | Non-O", v_t + v_i, "Simple contrast"),
  contrast_row("C3", "NAT vs SFT | O", v_t, "Simple contrast"),
  contrast_row("C4", "Non-O vs O | NAT", v_a + v_i, "Simple contrast"),
  contrast_row("I1", "Interaction ratio: Non-O / O", v_i, "Interaction")
)

lrt <- anova(reduced, full, test = "LRT")
p_col <- grep("^(P|Pr)\\(>\\|Chi\\|\\)$", names(lrt), value = TRUE)
chisq_col <- grep("^Chisq$", names(lrt), value = TRUE)
if (length(p_col) != 1L || length(chisq_col) != 1L) stop("Unexpected LRT table columns")
lrt_result <- data.frame(
  comparison = "Full ABO*TRT versus reduced ABO+TRT",
  chisq = as.numeric(lrt[[chisq_col]][2L]), df = 1L,
  p_value = as.numeric(lrt[[p_col]][2L]), n = full$n, events = full$nevent,
  ties = "efron", stringsAsFactors = FALSE
)

zph <- cox.zph(full)
zph_result <- data.frame(term = rownames(zph$table), zph$table, row.names = NULL, check.names = FALSE)
names(zph_result) <- c("term", "chisq", "df", "p_value")

group_counts <- do.call(rbind, lapply(c("O", "Non-O"), function(a) {
  do.call(rbind, lapply(c("SFT", "NAT"), function(t) {
    z <- dd$ABO == a & dd$TRT == t
    data.frame(ABO = a, treatment = t, n = sum(z), events = sum(dd$event[z]), stringsAsFactors = FALSE)
  }))
}))

cohort_audit <- data.frame(
  metric = c("source_n", "ABO_known_n", "ABO_unknown_n", "missing_initial_OS_among_ABO_known", "analysis_n", "analysis_events"),
  value = c(nrow(raw), sum(!is.na(abo)), sum(is.na(abo)), sum(!is.na(abo) & is.na(days_raw)), nrow(dd), sum(dd$event)),
  stringsAsFactors = FALSE
)

coef_table <- data.frame(term = names(b), coefficient = unname(b), SE = sqrt(diag(V)), row.names = NULL)
model_spec <- data.frame(
  field = c("endpoint", "month_conversion", "full_formula", "reduced_formula", "ABO_reference", "treatment_reference", "ties", "model_matrix_columns", "primary_interaction_test", "primary_interaction_estimand"),
  value = c(
    "Survival from initial tratment (days)", "days / 30.4375",
    paste(deparse(full_formula), collapse = " "), paste(deparse(reduced_formula), collapse = " "),
    "O", "SFT", "efron", paste(colnames(model.matrix(full)), collapse = " | "),
    "1-df likelihood-ratio test: full versus reduced", "HR(NAT vs SFT | Non-O) / HR(NAT vs SFT | O)"
  ), stringsAsFactors = FALSE
)

write_tsv(cohort_audit, file.path(out, "results", "cohort_audit.tsv"))
write_tsv(group_counts, file.path(out, "results", "four_group_counts.tsv"))
write_tsv(contrasts, file.path(out, "results", "cox_contrasts.tsv"))
write_tsv(lrt_result, file.path(out, "results", "interaction_lrt.tsv"))
write_tsv(zph_result, file.path(out, "results", "proportional_hazards.tsv"))
write_tsv(coef_table, file.path(out, "results", "model_coefficients.tsv"))
write_tsv(model_spec, file.path(out, "provenance", "MODEL_SPEC.tsv"))

group_line <- paste(sprintf("%s/%s n=%d, events=%d", group_counts$ABO, group_counts$treatment, group_counts$n, group_counts$events), collapse = "   |   ")
ph_interaction_p <- zph_result$p_value[grepl(":", zph_result$term)]
ph_treatment_p <- zph_result$p_value[zph_result$term == "TRT"]
ph_global_p <- zph_result$p_value[zph_result$term == "GLOBAL"]
subtitle <- sprintf("Initial-treatment OS; n=%d, events=%d   |   P for interaction (1-df LRT) = %s", full$n, full$nevent, fmt_p(lrt_result$p_value))
caption <- paste0(group_line, "\nPH: treatment P=", fmt_p(ph_treatment_p), "; interaction P=", fmt_p(ph_interaction_p), "; global P=", fmt_p(ph_global_p), ". Observational; non-causal.")

plot_data <- contrasts
plot_data$label <- factor(plot_data$label, levels = rev(plot_data$label))
plot_data$result <- sprintf("%.2f (%.2f-%.2f)", plot_data$HR, plot_data$CI95_lower, plot_data$CI95_upper)
plot_data$p_text <- vapply(plot_data$Wald_P, fmt_p, character(1))

make_plot <- function(base_size) {
  forest <- ggplot(plot_data, aes(y = label, x = HR)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "#8c8c8c", linewidth = 0.6) +
    geom_segment(aes(x = CI95_lower, xend = CI95_upper, yend = label, colour = kind), linewidth = 1.0) +
    geom_point(aes(colour = kind), size = 3.1) +
    scale_colour_manual(values = c("Simple contrast" = "#355C7D", "Interaction" = "#B2182B"), guide = "none") +
    scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), limits = c(0.18, 5.0)) +
    labs(x = "Hazard ratio (log scale)", y = NULL) +
    theme_classic(base_size = base_size) +
    theme(axis.text.y = element_text(size = base_size * 0.93, colour = "black"),
          axis.title.x = element_text(margin = margin(t = 9)),
          plot.margin = margin(4, 8, 4, 18))

  table_theme <- theme_void(base_size = base_size) +
    theme(plot.margin = margin(4, 4, 4, 8))
  tab <- ggplot(plot_data, aes(y = label)) +
    geom_text(aes(x = 0.00, label = result, fontface = ifelse(kind == "Interaction", "bold", "plain")), hjust = 0, size = base_size / 3.0) +
    geom_text(aes(x = 0.74, label = p_text, fontface = ifelse(kind == "Interaction", "bold", "plain")), hjust = 0, size = base_size / 3.0) +
    annotate("text", x = 0.00, y = 5.72, label = "HR (95% CI)", hjust = 0, fontface = "bold", size = base_size / 3.0) +
    annotate("text", x = 0.74, y = 5.72, label = "Wald P", hjust = 0, fontface = "bold", size = base_size / 3.0) +
    scale_y_discrete(limits = levels(plot_data$label), drop = FALSE) +
    coord_cartesian(xlim = c(0, 1.15), ylim = c(0.55, 5.85), clip = "off") + table_theme

  body <- arrangeGrob(forest, tab, ncol = 2, widths = c(0.68, 0.32))
  arrangeGrob(
    textGrob("ABO x treatment-context interaction", x = 0.01, hjust = 0, gp = gpar(fontsize = base_size * 1.35, fontface = "bold")),
    textGrob(subtitle, x = 0.01, hjust = 0, gp = gpar(fontsize = base_size * 0.92)),
    body,
    textGrob(caption, x = 0.01, hjust = 0, gp = gpar(fontsize = base_size * 0.78, col = "#333333")),
    ncol = 1, heights = c(0.08, 0.075, 0.72, 0.125)
  )
}

manuscript_plot <- make_plot(12)
presentation_plot <- make_plot(15)
ggsave(file.path(out, "figures", "Figure1D_manuscript.pdf"), manuscript_plot, width = 8.4, height = 6.2, units = "in", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "figures", "Figure1D_presentation.pdf"), presentation_plot, width = 10.0, height = 7.2, units = "in", device = cairo_pdf, bg = "white")
ragg::agg_png(file.path(out, "figures", "Figure1D_manuscript.png"), width = 2520, height = 1860, res = 300, background = "white"); grid.draw(manuscript_plot); dev.off()
ragg::agg_png(file.path(out, "figures", "Figure1D_presentation.png"), width = 2400, height = 1728, res = 240, background = "white"); grid.draw(presentation_plot); dev.off()

ph_note <- if (any(c(ph_treatment_p, ph_interaction_p) < 0.05, na.rm = TRUE)) {
  paste0("Term-specific Schoenfeld-residual tests suggested possible non-proportionality for treatment (P=", fmt_p(ph_treatment_p), ") and the ABO-by-treatment interaction (P=", fmt_p(ph_interaction_p), "), whereas the global test was P=", fmt_p(ph_global_p), "; the prespecified Cox estimates are therefore interpreted cautiously.")
} else {
  paste0("The treatment-term, interaction-term and global proportional-hazards diagnostics were P=", fmt_p(ph_treatment_p), ", P=", fmt_p(ph_interaction_p), " and P=", fmt_p(ph_global_p), ", respectively.")
}

legend <- paste0(
  "Figure 1D | ABO blood group by treatment-context interaction for overall survival from initial treatment. Hazard ratios and 95% confidence intervals were derived consistently from an unadjusted Cox model containing ABO group, treatment context and their interaction, with blood group O and surgery-first treatment (SFT) as reference levels and Efron handling of ties. The formal P value for interaction is from a 1-df likelihood-ratio comparison of the full interaction model with the additive model. The interaction ratio is HR(NAT versus SFT | non-O) divided by HR(NAT versus SFT | O). NAT denotes planned neoadjuvant treatment; S-1 administered solely to adjust surgical waiting time is not classified as NAT. Missing initial-treatment OS was excluded without substitution from postoperative OS. ", ph_note,
  " The model evaluates heterogeneity of an observational association and does not estimate causal treatment effects or establish predictive utility."
)
writeLines(legend, file.path(out, "manuscript", "FIGURE_LEGEND.md"))
writeLines(c(
  "# Figure 1D interpretation", "",
  paste0("The interaction ratio was ", sprintf("%.3f", contrasts$HR[contrasts$contrast_id == "I1"]), " (95% CI ", sprintf("%.3f", contrasts$CI95_lower[contrasts$contrast_id == "I1"]), "-", sprintf("%.3f", contrasts$CI95_upper[contrasts$contrast_id == "I1"]), "); primary 1-df LRT P=", fmt_p(lrt_result$p_value), "."),
  ph_note,
  "This supports heterogeneity in the observed association between treatment context and OS across ABO strata under the prespecified Cox model. It does not establish NAT efficacy, causality, an ABO predictive biomarker, an individual treatment rule or mediation."
), file.path(out, "manuscript", "INTERPRETATION.md"))

validation_lines <- c(
  "PASS: source schema, unique patient IDs, event coding, treatment coding and positive initial-treatment OS",
  paste0("PASS: frozen complete-case analysis dataframe n=", nrow(dd), "; events=", sum(dd$event)),
  "PASS: full and reduced models used identical patients and Efron ties",
  "PASS: all five contrasts derived from the full model coefficient vector and covariance matrix",
  paste0("PASS: primary interaction test fixed as 1-df LRT; P=", format(lrt_result$p_value, digits = 16)),
  paste0("PH diagnostics retained: treatment P=", format(ph_treatment_p, digits = 16), "; interaction P=", format(ph_interaction_p, digits = 16), "; global P=", format(ph_global_p, digits = 16)),
  paste0("Full formula: ", paste(deparse(full_formula), collapse = " ")),
  paste0("Reduced formula: ", paste(deparse(reduced_formula), collapse = " ")),
  "Reference levels: ABO=O; treatment=SFT",
  paste0("Model matrix columns: ", paste(colnames(model.matrix(full)), collapse = " | ")),
  "No historical result value used as a pass/fail gate",
  "Claim boundary: observed association heterogeneity only"
)
writeLines(validation_lines, file.path(out, "results", "VALIDATION.txt"))
writeLines("COMPLETED; independent visual review pending", file.path(out, "STATUS.txt"))
capture.output(sessionInfo(), file = file.path(out, "provenance", "sessionInfo.txt"))

cmd <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", cmd[grepl("^--file=", cmd)])
if (length(script_arg) != 1L) stop("Could not resolve executing script path")
script_src <- normalizePath(script_arg[[1L]], mustWork = TRUE)
file.copy(script_src, file.path(out, "code", basename(script_src)), overwrite = FALSE)

manifest_files <- c(
  file.path(out, "code", basename(script_src)),
  list.files(file.path(out, "figures"), full.names = TRUE),
  list.files(file.path(out, "results"), full.names = TRUE),
  list.files(file.path(out, "manuscript"), full.names = TRUE),
  file.path(out, "provenance", "MODEL_SPEC.tsv"), file.path(out, "provenance", "sessionInfo.txt")
)
manifest <- data.frame(path = sub(paste0("^", out, "/"), "", manifest_files), sha256 = vapply(manifest_files, sha256, character(1)), stringsAsFactors = FALSE)
write_tsv(manifest, file.path(out, "provenance", "MANIFEST.tsv"))

cat("OUTPUT:", out, "\n")
cat("N:", nrow(dd), "EVENTS:", sum(dd$event), "\n")
cat("INTERACTION_HR:", contrasts$HR[contrasts$contrast_id == "I1"], "\n")
cat("INTERACTION_LRT_P:", lrt_result$p_value, "\n")
