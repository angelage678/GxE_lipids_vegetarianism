# extracting demographic information for main table (Table 1)
library(dplyr)

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions"

load("/Users/angelage/veg_excluded_data_self.RData")
d0 <- veg_excluded_data_self
prs_cols <- c("TC_Graham_EUR_PRS", "TC_Graham_AFR_PRS", "TC_Graham_EAS_PRS", "TC_Graham_SAS_PRS",
              "TC_Willer_EUR_PRS",
              "TC_Graham_no_UKB_EUR_PRS", "TC_Graham_no_UKB_AFR_PRS", "TC_Graham_no_UKB_SAS_PRS")
bd_pheno <- data.frame(d0[rowSums(!is.na(d0[, prs_cols])) > 0, ])

# factorize covariates with a fixed level order (empty categories show as 0, not NA)
bd_pheno$Smoking_status_cov    <- factor(bd_pheno$smoking_standardized,           levels = c("Never", "Previous", "Current"))
bd_pheno$Alcohol_status_cov    <- factor(bd_pheno$alcohol_standardized,           levels = c("Never", "Previous", "Current"))
bd_pheno$Physical_activity_cov <- factor(bd_pheno$physical_activity_standardized, levels = c("Low", "Moderate", "High"))

# ---- formatting helpers ----
# mean (SD); d = decimals for the mean, SD gets at least 1 decimal
mean_sd <- function(x, d) {
  x <- x[!is.na(x)]
  sd_d <- max(d, 1)
  paste0(format(round(mean(x), d), nsmall = d), " (",
         format(round(sd(x), sd_d), nsmall = sd_d), ")")
}

# n (%) with thousands commas; shows "<1" for nonzero counts under 0.5%
n_pct <- function(k, n) {
  pct <- 100 * k / n
  pct_lab <- ifelse(k > 0 & pct < 0.5, "<1", as.character(round(pct)))
  paste0(format(k, big.mark = ","), " (", pct_lab, ")")
}

# one row per factor level, then a Missing row
cat_rows <- function(f, n) {
  c(unname(sapply(levels(f), function(l) n_pct(sum(f == l, na.rm = TRUE), n))),
    n_pct(sum(is.na(f)), n))
}

# ---- build one column per ancestry ----
demog_col <- function(d, name) {
  n <- nrow(d)
  c(name,
    paste0("Total (n=", format(n, big.mark = ","), ")"),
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
    n_pct(sum(d$SelfID == 1, na.rm = TRUE), n),
    n_pct(sum(d$Strict == 1, na.rm = TRUE), n),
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
               "    Never",
               "    Previous",
               "    Current",
               "    Missing",
               "Alcohol status (%)",
               "    Never",
               "    Previous",
               "    Current",
               "    Missing",
               "Physical activity (%)",
               "    Low",
               "    Moderate",
               "    High",
               "    Missing",
               "Self-reported vegetarian, yes (%)",
               "    Verified vegetarian, yes (%)",
               "Statin use, yes (%)")

# column order matches the manuscript: EUR, CSA, AFR, EAS
veg_demographics_main_new <- cbind(
  row_label,
  demog_col(bd_pheno[which(bd_pheno$pop == "EUR"), ], "European"),
  demog_col(bd_pheno[which(bd_pheno$pop == "CSA"), ], "Central/South Asian"),
  demog_col(bd_pheno[which(bd_pheno$pop == "AFR"), ], "African"),
  demog_col(bd_pheno[which(bd_pheno$pop == "EAS"), ], "East Asian")
)

save(veg_demographics_main_new, file = file.path(Pathway_out, "veg_demographics_main_11122026.RData"))
write.table(veg_demographics_main_new,
            file = file.path(Pathway_out, "veg_demographics_main_11122026.txt"),
            col.names = FALSE, row.names = FALSE, quote = FALSE, na = "", sep = "\t")