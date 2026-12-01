#rev03: PGS predictive accuracy (R2) in each ancestry

'%ni%' <- Negate('%in%')
library(dplyr)

load("/Users/angelage/veg_excluded_data_PRS_factorized.RData")
bd_pheno_full <- data.frame(veg_excluded_data_PRS_factorized)

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions/"

r2_rows <- list()

for (x in c("Graham_no_UKB", "Graham", "Willer")) {
  for (popul in c("EUR", "CSA", "AFR", "EAS")) {
    if (popul == "CSA") { sfx <- "SAS" } else { sfx <- popul }
    bd_pop <- bd_pheno_full[which(bd_pheno_full$pop == popul), ]

    for (e in c("TC", "LDL", "HDL", "TGs")) {
      Lipids_name <- paste(e, "_", x, "_", sfx, "_PRS", sep = "")
      if (!(Lipids_name %in% colnames(bd_pop))) next
      d <- bd_pop[!is.na(bd_pop[[Lipids_name]]), ]
      if (nrow(d) == 0) next

      d$PRS_lipds <- as.numeric(scale(d[[Lipids_name]]))
      d$Lipds     <- as.numeric(d[[e]])

      d <- d[complete.cases(d[, c("Lipds", "PRS_lipds", "Sex", "Age", "Array", "BMI", "Townsend", "statin_sum_standardized",
                                  "Smoking_status_cov", "Alcohol_status_cov", "Physical_activity_cov", paste0("PC", 1:20),
                                  "ac11001", "ac11002", "ac11003", "ac11004", "ac11005", "ac11006", "ac11007",
                                  "ac11008", "ac11009", "ac11010", "ac11012", "ac11013", "ac11014",
                                  "ac11016", "ac11017", "ac11018", "ac11020", "ac11021", "ac11022", "ac11023")]), ]

      #covariates only
      m_cov <- lm(Lipds ~ Sex + Age + I(Age^2) + Array +
                    ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                    ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                    ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 + 
                    PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                    PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                    BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                    Physical_activity_cov, data = d)

      #covariates + PGS
      m_full <- lm(Lipds ~ PRS_lipds + Sex + Age + I(Age^2) + Array +
                     ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                     ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                     ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 + 
                     PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                     PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                     BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                     Physical_activity_cov, data = d)

      #PGS alone
      m_pgs <- lm(Lipds ~ PRS_lipds, data = d)

      r2_rows[[length(r2_rows) + 1]] <- data.frame(
        source = x, popul, e, n = nobs(m_full),
        beta_per_SD_PGS = summary(m_full)$coefficients["PRS_lipds", 1],
        p = summary(m_full)$coefficients["PRS_lipds", 4],
        R2_PGS_alone = summary(m_pgs)$r.squared,
        R2_incremental = summary(m_full)$r.squared - summary(m_cov)$r.squared,
        partial_R2 = (sum(resid(m_cov)^2) - sum(resid(m_full)^2)) / sum(resid(m_cov)^2))
    }
  }
}

write.table(do.call(rbind, r2_rows), file = paste0(Pathway_out, "rev03_PGS_R2_by_ancestry_11122026.txt"),
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')