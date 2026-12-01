#rev02:  PGS x vegetarian interaction sensitivity analyses 
#adding betas to table2/fig3, standardization methods, adjusted for/with/without BMI/statin/lipid lowering meds

'%ni%' <- Negate('%in%')
library(dplyr)

load("/Users/angelage/veg_excluded_data_strict_PRS_factorized.RData")
load("/Users/angelage/veg_excluded_data_self_PRS_factorized.RData")
load("/Users/angelage/veg_bd_pheno.RData")   # only used to get raw (unstandardized) LDL and HDL back

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions/"
dir.create(Pathway_out, showWarnings = FALSE)
out_int    <- paste0(Pathway_out, "rev02_interaction_results_11122026.txt")
out_mt     <- paste0(Pathway_out, "rev02_multiple_testing_11122026.txt")
out_willer <- paste0(Pathway_out, "rev02_Willer_scale_checks_11122026.txt")

raw_lipids <- veg_bd_pheno[, c("FID", "LDL", "HDL")]
colnames(raw_lipids) <- c("FID", "raw_LDL", "raw_HDL")

bd_pheno_strict <- merge(data.frame(veg_excluded_data_strict_PRS_factorized), raw_lipids, by = "FID", all.x = TRUE)
bd_pheno_self   <- merge(data.frame(veg_excluded_data_self_PRS_factorized),   raw_lipids, by = "FID", all.x = TRUE)

#same helpers
fit <- function(formula, data) tryCatch(lm(formula, data = data, na.action = "na.omit"), error = function(err) NULL)

coef_row <- function(m, term) {   # beta, se, p for one term (NA if the model failed)
  if (is.null(m) || !(term %in% rownames(summary(m)$coefficients))) return(c(beta = NA, se = NA, p = NA, n = NA))
  c(beta = summary(m)$coefficients[term, 1], se = summary(m)$coefficients[term, 2],
    p = summary(m)$coefficients[term, 4], n = nobs(m))
}

#formatting
fmt <- function(b, se) ifelse(is.na(b), NA, paste0(format(round(b, 3), nsmall = 3), " (", format(round(b - 1.96 * se, 3), nsmall = 3),
                                                   ", ", format(round(b + 1.96 * se, 3), nsmall = 3), ")"))

int_rows <- list()

for (vegdef in c("Strict", "SelfID")) {
  
  if (vegdef == "Strict") { bd_pheno <- bd_pheno_strict } else { bd_pheno <- bd_pheno_self }
  bd_pheno$Veg <- bd_pheno[[vegdef]]
  
  for (x in c("Graham_no_UKB", "Graham", "Willer")) {
    for (popul in c("EUR", "CSA")) {
      
      if (popul == "CSA") { sfx <- "SAS" } else { sfx <- popul }
      bd_pop <- bd_pheno[which(bd_pheno$pop == popul), ]
      
      for (e in c("TC", "LDL", "HDL", "TGs")) {
        
        Lipids_name <- paste(e, "_", x, "_", sfx, "_PRS", sep = "")
        if (!(Lipids_name %in% colnames(bd_pop))) next     
        
        d <- bd_pop[!is.na(bd_pop[[Lipids_name]]), ]
        if (nrow(d) == 0) next
        
        if (e == "TC")  { raw_name <- "Tot_Chol" }
        if (e == "LDL") { raw_name <- "raw_LDL" }
        if (e == "HDL") { raw_name <- "raw_HDL" }
        if (e == "TGs") { raw_name <- "TAGs" }
        
        d$PRS_lipds  <- as.numeric(scale(d[[Lipids_name]]))     
        d$Lipds      <- as.numeric(d[[e]])
        d$Lipds_raw  <- as.numeric(d[[raw_name]])
        d$Lipds_rint <- qnorm((rank(d$Lipds_raw, na.last = "keep") - 0.5) / sum(!is.na(d$Lipds_raw)))
        d$Lipds_log  <- as.numeric(scale(log(d$Lipds_raw)))
        
        #main interaction
        m_int <- fit(Lipds ~ I(PRS_lipds*Veg) + Veg + PRS_lipds + Sex + Age + I(Age^2) + Array +
                       ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                       ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                       ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                       PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                       PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                       BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                       Physical_activity_cov, data = d)
        
        #RINT interaction
        m_int_rint <- fit(Lipds_rint ~ I(PRS_lipds*Veg) + Veg + PRS_lipds + Sex + Age + I(Age^2) + Array +
                            ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                            ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                            ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                            PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                            PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                            BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                            Physical_activity_cov, data = d)
        
        #log interaction
        m_int_log <- fit(Lipds_log ~ I(PRS_lipds*Veg) + Veg + PRS_lipds + Sex + Age + I(Age^2) + Array +
                           ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                           ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                           ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                           PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                           PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                           BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                           Physical_activity_cov, data = d)
        
        #no BMI interaction
        m_int_noBMI <- fit(Lipds ~ I(PRS_lipds*Veg) + Veg + PRS_lipds + Sex + Age + I(Age^2) + Array +
                             ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                             ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                             ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                             PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                             PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                             Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                             Physical_activity_cov, data = d)
        
        #excluding statin users interaction
        m_int_nostatin <- fit(Lipds ~ I(PRS_lipds*Veg) + Veg + PRS_lipds + Sex + Age + I(Age^2) + Array +
                                ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                                ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                                ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                                PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                                PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                                BMI + Townsend + Smoking_status_cov + Alcohol_status_cov +
                                Physical_activity_cov, data = filter(d, statin_sum_standardized == 0))
        
        #excluding any lipid-lowering medications interaction
        m_int_noLLT <- fit(Lipds ~ I(PRS_lipds*Veg) + Veg + PRS_lipds + Sex + Age + I(Age^2) + Array +
                             ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                             ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                             ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                             PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                             PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                             BMI + Townsend + Smoking_status_cov + Alcohol_status_cov +
                             Physical_activity_cov, data = filter(d, any_llt == 0))
        
        #stratified PGS effect by vegetarian status (reproduces Table 2 columns)
        m_veg <- fit(Lipds ~ PRS_lipds + Sex + Age + I(Age^2) + Array +
                       ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                       ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                       ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                       PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                       PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                       BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                       Physical_activity_cov, data = filter(d, Veg == 1))
        
        m_nonveg <- fit(Lipds ~ PRS_lipds + Sex + Age + I(Age^2) + Array +
                          ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                          ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                          ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                          PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                          PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                          BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                          Physical_activity_cov, data = filter(d, Veg == 0))
        
        v  <- coef_row(m_veg, "PRS_lipds")
        nv <- coef_row(m_nonveg, "PRS_lipds")
        diff_b  <- v["beta"] - nv["beta"]
        diff_se <- sqrt(v["se"]^2 + nv["se"]^2)
        
        models <- list("main (as published)" = m_int, "RINT outcome" = m_int_rint, "log outcome" = m_int_log,
                       "no BMI" = m_int_noBMI, "excluding statin users" = m_int_nostatin,
                       "excluding any lipid-lowering meds" = m_int_noLLT)
        
        for (model_name in names(models)) {
          r <- coef_row(models[[model_name]], "I(PRS_lipds * Veg)")
          n_veg <- if (is.null(models[[model_name]])) NA else sum(model.frame(models[[model_name]])$Veg == 1)
          int_rows[[length(int_rows) + 1]] <- data.frame(
            vegdef = ifelse(vegdef == "Strict", "verified", "self-reported"), source = x, popul, e, model_name,
            n = r["n"], n_veg = n_veg,
            beta_int = r["beta"], se_int = r["se"], p_int = r["p"], beta_int_95CI = fmt(r["beta"], r["se"]),
            beta_PGS_veg_95CI    = if (model_name == "main (as published)") fmt(v["beta"], v["se"]) else NA,
            beta_PGS_nonveg_95CI = if (model_name == "main (as published)") fmt(nv["beta"], nv["se"]) else NA,
            beta_PGS_nonveg      = if (model_name == "main (as published)") nv["beta"] else NA,
            diff_slopes_95CI     = if (model_name == "main (as published)") fmt(diff_b, diff_se) else NA,
            row.names = NULL)
        }
      }
    }
  }
}

int_res <- do.call(rbind, int_rows)

write.table(int_res, file = out_int,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')