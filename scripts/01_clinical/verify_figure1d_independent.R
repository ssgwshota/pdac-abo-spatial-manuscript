args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages(library(survival))

raw <- read.csv(args[[1L]], check.names = FALSE, stringsAsFactors = FALSE)
abo0 <- trimws(as.character(raw[["ABO"]]))
abo <- ifelse(abo0 == "O", "O", ifelse(abo0 %in% c("A", "B", "AB"), "Non-O", NA_character_))
nat <- suppressWarnings(as.numeric(raw[["NAT=1"]]))
trt <- ifelse(nat == 0, "SFT", ifelse(nat == 1, "NAT", NA_character_))
evt <- suppressWarnings(as.numeric(raw[["死亡=1"]]))
day <- suppressWarnings(as.numeric(raw[["Survival from initial tratment (days)"]]))
keep <- complete.cases(abo, trt, evt, day)
d <- data.frame(t = day[keep] / 30.4375, e = evt[keep],
                a = factor(abo[keep], c("O", "Non-O")),
                z = factor(trt[keep], c("SFT", "NAT")))

f <- coxph(Surv(t, e) ~ a * z, d, ties = "efron", x = TRUE)
r <- coxph(Surv(t, e) ~ a + z, d, ties = "efron")
b <- coef(f); V <- vcov(f)
C <- rbind(c(1, 0, 0), c(0, 1, 1), c(0, 1, 0), c(1, 0, 1), c(0, 0, 1))
eta <- drop(C %*% b)
se <- sqrt(diag(C %*% V %*% t(C)))
expected <- cbind(logHR = eta, SE = se, HR = exp(eta),
                  CI95_lower = exp(eta - 1.96 * se),
                  CI95_upper = exp(eta + 1.96 * se),
                  Wald_P = 2 * pnorm(-abs(eta / se)))
observed <- read.delim(file.path(args[[2L]], "results", "cox_contrasts.tsv"), check.names = FALSE)
stopifnot(max(abs(expected - as.matrix(observed[, colnames(expected)]))) < 1e-12)

lrt <- anova(r, f, test = "LRT")
olrt <- read.delim(file.path(args[[2L]], "results", "interaction_lrt.tsv"), check.names = FALSE)
pcol <- grep("^(P|Pr)\\(>\\|Chi\\|\\)$", names(lrt), value = TRUE)
stopifnot(length(pcol) == 1L, length(lrt[[pcol]]) >= 2L)
stopifnot(abs(lrt$Chisq[2] - olrt$chisq) < 1e-12,
          abs(lrt[[pcol]][2] - olrt$p_value) < 1e-12,
          nrow(d) == olrt$n, sum(d$e) == olrt$events)

og <- read.delim(file.path(args[[2L]], "results", "four_group_counts.tsv"), check.names = FALSE)
eg <- do.call(rbind, lapply(c("O", "Non-O"), function(a0) do.call(rbind, lapply(c("SFT", "NAT"), function(z0) {
  ix <- d$a == a0 & d$z == z0
  data.frame(ABO = a0, treatment = z0, n = sum(ix), events = sum(d$e[ix]))
}))))
stopifnot(isTRUE(all.equal(og, eg, check.attributes = FALSE)))

oz <- read.delim(file.path(args[[2L]], "results", "proportional_hazards.tsv"), check.names = FALSE)
ez <- cox.zph(f)$table
stopifnot(max(abs(ez[, "chisq"] - oz$chisq)) < 1e-12,
          max(abs(ez[, "p"] - oz$p_value)) < 1e-12)

cat("INDEPENDENT_RECOMPUTATION_PASS\n")
cat("n=", nrow(d), " events=", sum(d$e), " HR_interaction=", exp(b[3]),
    " LRT_P=", lrt[[pcol]][2], "\n", sep = "")
