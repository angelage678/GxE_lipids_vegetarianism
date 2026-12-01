#rev04: tertile studies (including intermediate), p val per tertile as well

'%ni%' <- Negate('%in%')
library(dplyr)

load("/Users/angelage/veg_excluded_data_strict_PRS_factorized.RData")
load("/Users/angelage/veg_excluded_data_self_PRS_factorized.RData")
bd_pheno_strict <- data.frame(veg_excluded_data_strict_PRS_factorized)
bd_pheno_self   <- data.frame(veg_excluded_data_self_PRS_factorized)

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions/"
out_t3 <- paste0(Pathway_out, "rev04_Table3_all_tertiles_11122026.txt")

fmt <- function(m, term) {
  b <- summary(m)$coefficients[term, 1]; se <- summary(m)$coefficients[term, 2]
  paste0(format(round(b, 3), nsmall = 3), " (", format(round(b - 1.96 * se, 3), nsmall = 3), ", ", format(round(b + 1.96 * se, 3), nsmall = 3), ")")
}

t3_rows <- list()

for (vegdef in c("Strict", "SelfID")) {
  
  if (vegdef == "Strict") { bd_pheno <- bd_pheno_strict } else { bd_pheno <- bd_pheno_self }
  bd_pheno$Veg <- bd_pheno[[vegdef]]
  
  for (popul in c("EUR", "CSA")) {
    
    if (popul == "CSA") { sfx <- "SAS" } else { sfx <- popul }
    bd_pop <- bd_pheno[which(bd_pheno$pop == popul), ]
    
    for (x in c("Graham_no_UKB", "Graham", "Willer")) {
      for (e in c("TC", "LDL", "HDL", "TGs")) {
        
        Lipids_name <- paste(e, "_", x, "_", sfx, "_PRS", sep = "")
        if (!(Lipids_name %in% colnames(bd_pop))) next      # no Willer for CSA
        
        d <- bd_pop[!is.na(bd_pop[[Lipids_name]]), ]
        if (nrow(d) == 0) next
        
        d$PRS_lipds <- as.numeric(scale(d[[Lipids_name]]))
        d$Lipds     <- as.numeric(d[[e]])
        
        d$tertile   <- ntile(d$PRS_lipds, 3)                         
        d$PRS_lipds_num <- ifelse(d$tertile == 1, 0, ifelse(d$tertile == 3, 1, NA))
        
        #vegetarian effect per each tertile
        m_low <- lm(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                      ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                      ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                      ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                      PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                      PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                      BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                      Physical_activity_cov, data = filter(d, tertile == 1))
        
        m_mid <- lm(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                      ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                      ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                      ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                      PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                      PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                      BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                      Physical_activity_cov, data = filter(d, tertile == 2))
        
        m_high <- lm(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                       ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                       ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                       ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                       PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                       PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                       BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                       Physical_activity_cov, data = filter(d, tertile == 3))
        
        #P-interaction: high vs low, intermediate excluded
        m_int_13 <- lm(Lipds ~ I(PRS_lipds_num * Veg) + Veg + PRS_lipds_num + Sex + Age + I(Age^2) + Array +
                         ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                         ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                         ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                         PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                         PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                         BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                         Physical_activity_cov, data = d, na.action = "na.omit")

        t3_rows[[length(t3_rows) + 1]] <- data.frame(
          vegdef = ifelse(vegdef == "Strict", "verified", "self-reported"), popul, source = x, e,
          low_T1_beta_95CI  = fmt(m_low, "Veg"),  low_T1_p  = summary(m_low)$coefficients["Veg", 4],  low_T1_n_veg  = sum(model.frame(m_low)$Veg == 1),
          mid_T2_beta_95CI  = fmt(m_mid, "Veg"),  mid_T2_p  = summary(m_mid)$coefficients["Veg", 4],  mid_T2_n_veg  = sum(model.frame(m_mid)$Veg == 1),
          high_T3_beta_95CI = fmt(m_high, "Veg"), high_T3_p = summary(m_high)$coefficients["Veg", 4], high_T3_n_veg = sum(model.frame(m_high)$Veg == 1),
          P_int_T3_vs_T1 = summary(m_int_13)$coefficients["I(PRS_lipds_num * Veg)", 4],
          #ranges for footnote
          T1_PGS_range_SD = paste(round(min(d$PRS_lipds[d$tertile == 1]), 2), "to", round(max(d$PRS_lipds[d$tertile == 1]), 2)),
          T2_PGS_range_SD = paste(round(min(d$PRS_lipds[d$tertile == 2]), 2), "to", round(max(d$PRS_lipds[d$tertile == 2]), 2)),
          T3_PGS_range_SD = paste(round(min(d$PRS_lipds[d$tertile == 3]), 2), "to", round(max(d$PRS_lipds[d$tertile == 3]), 2)))
      }
    }
  }
}

write.table(do.call(rbind, t3_rows), file = out_t3,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')