# Generates examples/clinical/synthetic_clinical.csv.
#
# The table is fully synthetic. Every value is drawn from a random number
# generator with a fixed seed. No row corresponds to a patient, and the
# results obtained from it carry no scientific meaning.
#
# The table reproduces only the layout that the clinical scripts expect:
# the column names, the value coding, and the cohort sizes that the scripts
# check before running (397 rows; 164 surgery-first rows with a known ABO
# group, 47 O and 117 non-O; 395 rows with a complete endpoint, 205 deaths).
#
# Usage: Rscript --vanilla make_synthetic_clinical.R <output.csv>

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, !file.exists(args[[1L]]))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261216)

n_total <- 397L
abo <- c(rep("O", 47L), sample(c("A", "B", "AB"), 117L, TRUE, c(0.6, 0.3, 0.1)),   # surgery first
         rep("O", 66L), sample(c("A", "B", "AB"), 165L, TRUE, c(0.6, 0.3, 0.1)),   # neoadjuvant
         rep("\u4e0d\u660e", 2L))                                                           # ABO not recorded
nat <- c(rep(0L, 164L), rep(1L, 231L), 0L, 1L)
stopifnot(length(abo) == n_total, length(nat) == n_total)

# Overall survival from the initial treatment, in days.
months <- pmin(rweibull(n_total, shape = 1.1, scale = 48), 150)
initial_days <- pmax(as.integer(round(months * 30.4375)), 30L)

# Exactly 205 deaths among the 395 rows with a known ABO group.
event <- integer(n_total)
event[sample.int(395L, 205L)] <- 1L
event[396:397] <- c(1L, 0L)

# Dates. Surgery-first rows are operated on the day of initial treatment,
# except one row with a 35-day interval. Neoadjuvant rows are operated later.
initial_date <- as.Date("2008-01-01") + sample.int(4000L, n_total, TRUE)
gap <- integer(n_total)
gap[nat == 1L] <- pmin(sample(60:180, sum(nat == 1L), TRUE), initial_days[nat == 1L] - 1L)
gap[100L] <- 35L
initial_days[100L] <- max(initial_days[100L], 400L)
operation_date <- initial_date + gap
postoperative_days <- initial_days - gap
stopifnot(all(postoperative_days > 0L))

# Covariates used by the standardized analysis, with a few missing values.
age <- as.integer(round(pmin(pmax(rnorm(n_total, 68, 9), 35), 90)))
sex <- rbinom(n_total, 1L, 0.55)
resectability <- sample(0:2, n_total, TRUE, c(0.6, 0.3, 0.1))
ca199 <- round(exp(rnorm(n_total, 4.5, 1.6)), 1)
ca199[sample.int(n_total, 8L)] <- NA
age[sample.int(n_total, 2L)] <- NA

out <- data.frame(
  sprintf("SYN%03d", seq_len(n_total)), abo, nat, event, postoperative_days, initial_days,
  format(operation_date, "%Y/%m/%d"), format(initial_date, "%Y/%m/%d"),
  age, sex, resectability, ca199,
  check.names = FALSE, stringsAsFactors = FALSE
)
names(out) <- c("ID", "ABO", "NAT=1", "\u6b7b\u4ea1=1", "Overall (days)",
                "Survival from initial tratment (days)", "Operation day",
                "\u521d\u56de\u6cbb\u7642\u65e5\uff08NAT or Surgery\uff09", "Age", "Gender man=1",
                "R=0, BR=1, UR=2", "CA19-9 (\u521d\u8a3a\u6642)")
out <- out[sample.int(n_total), ]
rownames(out) <- NULL
# Write UTF-8 bytes directly so that the file does not depend on the locale.
quote_text <- function(x) paste0('"', x, '"')
cell <- function(x) if (is.character(x)) quote_text(x) else ifelse(is.na(x), "", as.character(x))
lines <- c(paste(quote_text(names(out)), collapse = ","),
           do.call(paste, c(unname(lapply(out, cell)), sep = ",")))
writeLines(enc2utf8(lines), args[[1L]], useBytes = TRUE)
