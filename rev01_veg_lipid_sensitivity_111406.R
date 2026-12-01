#rev01: vegetarian x lipid sensitivity analyses 
#standardization methods, adjusted for/with/without BMI/statin/lipid lowering meds, sequential models, sample size lost to filtering

'%ni%' <- Negate('%in%')
library(dplyr)

load("/Users/angelage/veg_excluded_data_strict_PRS_factorized.RData")
load("/Users/angelage/veg_excluded_data_self_PRS_factorized.RData")
load("/Users/angelage/veg_bd_pheno.RData")   #used to get raw (unstandardized) LDL and HDL back, Tot_Chol and TAGs are still unscaled

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions/"
out_sens <- paste0(Pathway_out, "rev01_veg_lipid_sensitivity_11142026.txt")
out_cc   <- paste0(Pathway_out, "rev01_complete_case_loss_11142026.txt")

#reattaching raw lipid (unscaled)
raw_lipids <- veg_bd_pheno[, c("FID", "LDL", "HDL")]
colnames(raw_lipids) <- c("FID", "raw_LDL", "raw_HDL")

bd_pheno_strict <- merge(data.frame(veg_excluded_data_strict_PRS_factorized), raw_lipids, by = "FID", all.x = TRUE)
bd_pheno_self   <- merge(data.frame(veg_excluded_data_self_PRS_factorized),   raw_lipids, by = "FID", all.x = TRUE)

#fit w NULL error default
fit <- function(formula, data) tryCatch(lm(formula, data = data, na.action = "na.omit"), error = function(err) NULL)

#pull "Veg" row out
veg_row <- function(m, vegdef, popul, e, model_name) {
  if (is.null(m) || !("Veg" %in% rownames(summary(m)$coefficients))) {
    return(data.frame(vegdef, popul, e, model_name, n = NA, n_veg = NA, beta = NA, se = NA, lower = NA, upper = NA, p = NA, beta_95CI = NA))
  }
  b  <- summary(m)$coefficients["Veg", 1]
  se <- summary(m)$coefficients["Veg", 2]
  p  <- summary(m)$coefficients["Veg", 4]
  data.frame(vegdef, popul, e, model_name,
             n = nobs(m), n_veg = sum(model.frame(m)$Veg == 1),
             beta = b, se = se, lower = b + qnorm(0.025) * se, upper = b + qnorm(0.975) * se, p = p,
             beta_95CI = paste0(format(round(b, 3), nsmall = 3), " (", format(round(b + qnorm(0.025) * se, 3), nsmall = 3),
                                ", ", format(round(b + qnorm(0.975) * se, 3), nsmall = 3), ")"))
}

#full covariate model
full_covs <- c("Sex", "Age", "Array",
               "ac11001", "ac11002", "ac11003", "ac11004", "ac11005", "ac11006", "ac11007",
               "ac11008", "ac11009", "ac11010", "ac11012", "ac11013", "ac11014",
               "ac11016", "ac11017", "ac11018", "ac11020", "ac11021", "ac11022", "ac11023",
               paste0("PC", 1:20),
               "BMI", "Townsend", "statin_sum_standardized",
               "Smoking_status_cov", "Alcohol_status_cov", "Physical_activity_cov")

#sequential models, adding one covar at a time (Kaixiong's order)
seq_base  <- paste("Lipds ~ Veg + Sex + Age + I(Age^2) + Array +",
                   "ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 + ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 + ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +",
                   paste0("PC", 1:20, collapse = " + "))
seq_steps <- c("BMI", "Townsend", "statin_sum_standardized", "Smoking_status_cov", "Alcohol_status_cov", "Physical_activity_cov")

all_rows <- list()
cc_rows  <- list()

for (vegdef in c("Strict", "SelfID")) {
  
  if (vegdef == "Strict") { bd_pheno <- bd_pheno_strict } else { bd_pheno <- bd_pheno_self }
  bd_pheno$Veg <- bd_pheno[[vegdef]]
  
  for (popul in c("EUR", "CSA", "AFR", "EAS")) {
    
    bd_pop <- bd_pheno[which(bd_pheno$pop == popul), ]
    
    for (e in c("TC", "LDL", "HDL", "TGs")) {
      
      if (e == "TC")  { raw_name <- "Tot_Chol" }
      if (e == "LDL") { raw_name <- "raw_LDL" }
      if (e == "HDL") { raw_name <- "raw_HDL" }
      if (e == "TGs") { raw_name <- "TAGs" }
      
      #scaling methods
      bd_pop$Lipds        <- as.numeric(bd_pop[[e]])                       #z-score within ancestry (veg_standardizing_data)
      bd_pop$Lipds_raw    <- as.numeric(bd_pop[[raw_name]])
      bd_pop$Lipds_rint   <- qnorm((rank(bd_pop$Lipds_raw, na.last = "keep") - 0.5) / sum(!is.na(bd_pop$Lipds_raw)))  #RINT, within ancestry
      bd_pop$Lipds_log    <- as.numeric(scale(log(bd_pop$Lipds_raw)))     #log, then z-score within ancestry
      bd_pop$Lipds_lograw <- log(bd_pop$Lipds_raw)                         #log, unstandardized: 100*(exp(beta)-1) = % difference
      
      #complete-case sample for the main (full) model
      has_lipid <- !is.na(bd_pop$Lipds) & !is.na(bd_pop$Veg)
      cc <- has_lipid & complete.cases(bd_pop[, full_covs])
      bd_cc <- bd_pop[cc, ]      # sequential models are fit here, so only covariates change between steps
      
      #main model
      m_main <- fit(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                      ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                      ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                      ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                      PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                      PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                      BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                      Physical_activity_cov, data = bd_pop)
      
      #RINT 
      m_rint <- fit(Lipds_rint ~ Veg + Sex + Age + I(Age^2) + Array +
                      ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                      ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                      ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                      PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                      PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                      BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                      Physical_activity_cov, data = bd_pop)
      
      #log (z-scored)
      m_log <- fit(Lipds_log ~ Veg + Sex + Age + I(Age^2) + Array +
                     ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                     ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                     ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                     PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                     PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                     BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                     Physical_activity_cov, data = bd_pop)
      
      #log (unstandardized, % difference)
      m_lograw <- fit(Lipds_lograw ~ Veg + Sex + Age + I(Age^2) + Array +
                        ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                        ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                        ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                        PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                        PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                        BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                        Physical_activity_cov, data = bd_pop)
      
      #no BMI
      m_noBMI <- fit(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                       ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                       ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                       ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                       PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                       PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                       Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov +
                       Physical_activity_cov, data = bd_pop)
      
      #excluding statin users (statin cov dropped)
      m_nostatin <- fit(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                          ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                          ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                          ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                          PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                          PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                          BMI + Townsend + Smoking_status_cov + Alcohol_status_cov +
                          Physical_activity_cov, data = filter(bd_pop, statin_sum_standardized == 0))
      
      #statin users only
      m_statinonly <- fit(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                            ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                            ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                            ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                            PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                            PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                            BMI + Townsend + Smoking_status_cov + Alcohol_status_cov +
                            Physical_activity_cov, data = filter(bd_pop, statin_sum_standardized == 1))
      
      #adjusted for other lipid-lowering medication as well
      m_adjLLT <- fit(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                        ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                        ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                        ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                        PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                        PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                        BMI + Townsend + statin_sum_standardized + other_llt + Smoking_status_cov + Alcohol_status_cov +
                        Physical_activity_cov, data = bd_pop)
      
      #excluding anyone on any lipid-lowering medication
      m_noLLT <- fit(Lipds ~ Veg + Sex + Age + I(Age^2) + Array +
                       ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 +
                       ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 +
                       ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023 +
                       PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +
                       PC11 + PC12 + PC13 + PC14 + PC15 + PC16 + PC17 + PC18 + PC19 + PC20 +
                       BMI + Townsend + Smoking_status_cov + Alcohol_status_cov +
                       Physical_activity_cov, data = filter(bd_pop, any_llt == 0))
      
      #sequential models (Kaixiong's order), all on the same complete-case sample (bd_cc)
      #M0 minimal, M1 +BMI, M2 +Townsend, M3 +statin, M4 +smoking, M5 +alcohol, M6 +physical activity (full model)
      seq_models <- list("seq M0: minimal" = fit(as.formula(seq_base), bd_cc))
      f <- seq_base
      for (k in seq_along(seq_steps)) {
        f <- paste(f, "+", seq_steps[k])
        seq_models[[paste0("seq M", k, ": + ", seq_steps[k])]] <- fit(as.formula(f), bd_cc)
      }
      
      #organize results
      all_rows[[length(all_rows) + 1]] <- rbind(
        veg_row(m_main,       vegdef, popul, e, "main"),
        veg_row(m_rint,       vegdef, popul, e, "RINT outcome"),
        veg_row(m_log,        vegdef, popul, e, "log outcome (z-scored)"),
        veg_row(m_lograw,     vegdef, popul, e, "log outcome (unstandardized)"),
        veg_row(m_noBMI,      vegdef, popul, e, "no BMI"),
        veg_row(m_nostatin,   vegdef, popul, e, "excluding statin users"),
        veg_row(m_statinonly, vegdef, popul, e, "statin users only"),
        veg_row(m_adjLLT,     vegdef, popul, e, "adjusted for other lipid-lowering meds"),
        veg_row(m_noLLT,      vegdef, popul, e, "excluding any lipid-lowering meds"))
      
      all_rows[[length(all_rows) + 1]] <- do.call(rbind, lapply(names(seq_models), function(nm)
        veg_row(seq_models[[nm]], vegdef, popul, e, nm)))
      
      #complete-case sample loss for the main model
      cc_rows[[length(cc_rows) + 1]] <- data.frame(
        vegdef, popul, e,
        n_with_lipid_and_diet = sum(has_lipid), n_veg_with_lipid = sum(has_lipid & bd_pop$Veg == 1),
        n_complete_case = sum(cc), n_veg_complete_case = sum(cc & bd_pop$Veg == 1),
        n_lost = sum(has_lipid) - sum(cc), pct_lost = round(100 * (1 - sum(cc) / sum(has_lipid)), 1),
        missing_BMI = sum(has_lipid & is.na(bd_pop$BMI)), missing_Townsend = sum(has_lipid & is.na(bd_pop$Townsend)),
        missing_smoking = sum(has_lipid & is.na(bd_pop$Smoking_status_cov)), missing_alcohol = sum(has_lipid & is.na(bd_pop$Alcohol_status_cov)),
        missing_activity = sum(has_lipid & is.na(bd_pop$Physical_activity_cov)), missing_PCs = sum(has_lipid & is.na(bd_pop$PC1)))
    }
  }
}

veg_sens <- do.call(rbind, all_rows)
veg_sens$vegdef <- ifelse(veg_sens$vegdef == "Strict", "verified", "self-reported")

#% difference for the unstandardized log model
veg_sens$pct_diff_95CI <- ifelse(veg_sens$model_name == "log outcome (unstandardized)",
                                 paste0(round(100 * (exp(veg_sens$beta) - 1), 1), "% (", round(100 * (exp(veg_sens$lower) - 1), 1),
                                        "%, ", round(100 * (exp(veg_sens$upper) - 1), 1), "%)"), NA)

#output
write.table(veg_sens, file = out_sens,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')
write.table(do.call(rbind, cc_rows), file = out_cc,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')