# extracting demographic information for verified (strict) vegetarians (Supplementary Table 1)
library(dplyr)

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions"

load("/Users/angelage/veg_excluded_data_strict.RData")
d0 <- veg_excluded_data_strict

# keep participants with any PGS (same filter as all analyses)
prs_cols <- c("TC_Graham_EUR_PRS", "TC_Graham_AFR_PRS", "TC_Graham_EAS_PRS", "TC_Graham_SAS_PRS",
              "TC_Willer_EUR_PRS",
              "TC_Graham_no_UKB_EUR_PRS", "TC_Graham_no_UKB_AFR_PRS", "TC_Graham_no_UKB_SAS_PRS")
bd_pheno_strict <- data.frame(d0[rowSums(!is.na(d0[, prs_cols])) > 0, ])

# factorize covariates with a fixed level order (empty categories show as 0, not NA)
bd_pheno_strict$Smoking_status_cov    <- factor(bd_pheno_strict$smoking_standardized,           levels = c("Never", "Previous", "Current"))
bd_pheno_strict$Alcohol_status_cov    <- factor(bd_pheno_strict$alcohol_standardized,           levels = c("Never", "Previous", "Current"))
bd_pheno_strict$Physical_activity_cov <- factor(bd_pheno_strict$physical_activity_standardized, levels = c("Low", "Moderate", "High"))

# ---- formatting helpers (same as Table 1) ----
mean_sd <- function(x, d) {
  x <- x[!is.na(x)]
  if (length(x) < 2) return("-")
  sd_d <- max(d, 1)
  paste0(format(round(mean(x), d), nsmall = d), " (",
         format(round(sd(x), sd_d), nsmall = sd_d), ")")
}

n_pct <- function(k, n) {
  pct <- 100 * k / n
  pct_lab <- ifelse(k > 0 & pct < 0.5, "<1", as.character(round(pct)))
  paste0(format(k, big.mark = ","), " (", pct_lab, ")")
}

cat_rows <- function(f, n) {
  c(unname(sapply(levels(f), function(l) n_pct(sum(f == l, na.rm = TRUE), n))),
    n_pct(sum(is.na(f)), n))
}

# ---- one column per group ----
demog_col <- function(d, ancestry, group) {
  n <- nrow(d)
  c(ancestry,
    paste0(group, " (n=", format(n, big.mark = ","), ")"),
    mean_sd(d$Age, 0),
    n_pct(sum(d$Sex == 0, na.rm = TRUE), n),
    mean_sd(d$BMI, 1),
    mean_sd(d$Tot_Chol, 2),
    mean_sd(d$LDL, 2),
    mean_sd(d$HDL, 2),
    mean_sd(d$TAGs, 2),
    "", cat_rows(d$Smoking_status_cov, n),
    "", cat_rows(d$Alcohol_status_cov, n),
    "", cat_rows(d$Physical_activity_cov, n),
    n_pct(sum(d$statin_sum_standardized == 1, na.rm = TRUE), n))
}

row_label <- c("",
               "",
               "Age, years (SD)",
               "Sex, female (%)",
               "Body mass index, kg/m^2 (SD)",
               "Total cholesterol, mmol/L (SD)",
               "LDL cholesterol, mmol/L (SD)",
               "HDL cholesterol, mmol/L (SD)",
               "Triglycerides, mmol/L (SD)",
               "Smoking status (%)",
               "    Never", "    Previous", "    Current", "    Missing",
               "Alcohol status (%)",
               "    Never", "    Previous", "    Current", "    Missing",
               "Physical activity (%)",
               "    Low", "    Moderate", "    High", "    Missing",
               "Statin use, yes (%)")

# build vegetarian / non-vegetarian columns for each ancestry (manuscript order)
ancestries <- c(EUR = "European", CSA = "Central/South Asian", AFR = "African", EAS = "East Asian")
cols <- list()
for (p in names(ancestries)) {
  d <- bd_pheno_strict[which(bd_pheno_strict$pop == p), ]
  cols[[paste0(p, "_veg")]] <- demog_col(d[which(d$Strict == 1), ], ancestries[[p]], "Vegetarian")
  cols[[paste0(p, "_not")]] <- demog_col(d[which(d$Strict == 0), ], ancestries[[p]], "Not vegetarian")
}

veg_demographics_new <- cbind(row_label, do.call(cbind, cols))

save(veg_demographics_new, file = file.path(Pathway_out, "veg_demographics_11122026.RData"))
write.table(veg_demographics_new,
            file = file.path(Pathway_out, "veg_demographics_11122026.txt"),
            col.names = FALSE, row.names = FALSE, quote = FALSE, na = "", sep = "\t")