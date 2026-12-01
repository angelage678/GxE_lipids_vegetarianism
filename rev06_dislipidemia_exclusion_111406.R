#rev06: sensitivity analysis excluding participants with dyslipidemia (dyslipidemia definitions following Sun et al., Am J Clin Nutr 2024) (Yitang's fish oil paper)
#run on full model, graham ukb excluded, verified, eur and csa

'%ni%' <- Negate('%in%')
library(dplyr)

load("/Users/angelage/veg_excluded_data_strict_PRS_factorized.RData")
load("/Users/angelage/veg_bd_pheno.RData")   # raw LDL/HDL (overwritten by scale() in the factorized file)

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions/"
out_res  <- paste0(Pathway_out, "rev06_dyslipidemia_exclusion_11132026.txt")
out_prev <- paste0(Pathway_out, "rev06_dyslipidemia_prevalence_11132026.txt")

raw_lipids <- veg_bd_pheno[, c("FID", "LDL", "HDL")]
colnames(raw_lipids) <- c("FID", "raw_LDL", "raw_HDL")
d0 <- merge(data.frame(veg_excluded_data_strict_PRS_factorized), raw_lipids, by = "FID", all.x = TRUE)

#define dyslipidemia
d0$nonHDL <- d0$Tot_Chol - d0$raw_HDL
crit <- cbind(hyperchol_LDL    = d0$raw_LDL >= 3.4,
              hyperchol_nonHDL = d0$nonHDL  >= 4.1,
              hypertg          = d0$TAGs    >= 1.7)
d0$hyperchol <- as.integer(d0$raw_LDL >= 3.4 | d0$nonHDL >= 4.1)
d0$hypertg   <- as.integer(d0$TAGs >= 1.7)
d0$hyperlip  <- as.integer(d0$nonHDL >= 5.7 & d0$TAGs >= 1.7)
#categorize into dyslip or not
d0$dyslip <- ifelse(rowSums(crit, na.rm = TRUE) > 0, 1,
                    ifelse(rowSums(is.na(crit)) == 0, 0, NA))

#full model
centers <- "ac11001 + ac11002 + ac11003 + ac11004 + ac11005 + ac11006 + ac11007 + ac11008 + ac11009 + ac11010 + ac11012 + ac11013 + ac11014 + ac11016 + ac11017 + ac11018 + ac11020 + ac11021 + ac11022 + ac11023"
pcs     <- paste0("PC", 1:20, collapse = " + ")
covs_full     <- paste("Sex + Age + I(Age^2) + Array +", centers, "+", pcs,
                       "+ BMI + Townsend + statin_sum_standardized + Smoking_status_cov + Alcohol_status_cov + Physical_activity_cov")
covs_nostatin <- sub(" \\+ statin_sum_standardized", "", covs_full)   # statin is constant once lipid-lowering users are excluded

fit <- function(f, data) tryCatch(lm(as.formula(f), data = data, na.action = "na.omit"), error = function(err) NULL)
get <- function(m, term) {
  if (is.null(m) || !(term %in% rownames(summary(m)$coefficients))) return(c(NA, NA, NA))
  summary(m)$coefficients[term, c(1, 2, 4)]
}
fmt <- function(b, se) ifelse(is.na(b), NA, sprintf("%.3f (%.3f, %.3f)", b, b - 1.96 * se, b + 1.96 * se))



samples <- list(
  "all (main analysis, for comparison)"            = function(d) d,
  "excluding dyslipidemia"                         = function(d) d[which(d$dyslip == 0), ], #excluding dyslipidemia ppl
  "excluding dyslipidemia or lipid-lowering meds"  = function(d) d[which(d$dyslip == 0 & d$any_llt == 0), ]) #excluding dyslipidemia OR ppl w lipid lowering meds

res_rows  <- list()
prev_rows <- list()

for (popul in c("EUR", "CSA")) {
  
  sfx <- ifelse(popul == "CSA", "SAS", popul)
  bd_pop <- d0[which(d0$pop == popul), ]
  
  #prevalence of dyslipidemia by vegetarian status
  for (v in c(1, 0)) {
    g <- bd_pop[which(bd_pop$Strict == v), ]
    prev_rows[[length(prev_rows) + 1]] <- data.frame(
      popul, group = ifelse(v == 1, "vegetarian", "non-vegetarian"), n = nrow(g),
      n_dyslip_known = sum(!is.na(g$dyslip)),
      pct_dyslipidemia        = round(100 * mean(g$dyslip == 1, na.rm = TRUE), 1),
      pct_hypercholesterolemia = round(100 * mean(g$hyperchol == 1, na.rm = TRUE), 1),
      pct_hyperlipidemia      = round(100 * mean(g$hyperlip == 1, na.rm = TRUE), 1),
      pct_hypertriglyceridemia = round(100 * mean(g$hypertg == 1, na.rm = TRUE), 1),
      n_kept_no_dyslip        = sum(g$dyslip == 0, na.rm = TRUE),
      n_kept_no_dyslip_no_llt = sum(g$dyslip == 0 & g$any_llt == 0, na.rm = TRUE))
  }
  
  Lipids_PRS <- function(e) paste0(e, "_Graham_no_UKB_", sfx, "_PRS")
  
  for (s in names(samples)) {
    covs <- if (grepl("lipid-lowering", s)) covs_nostatin else covs_full
    
    for (e in c("TC", "LDL", "HDL", "TGs")) {
      bd_pop$PRS_lipds <- as.numeric(scale(bd_pop[[Lipids_PRS(e)]]))
      bd_pop$Lipds     <- as.numeric(bd_pop[[e]])   
      d <- samples[[s]](bd_pop)
      
      m_assoc  <- fit(paste("Lipds ~ Strict +", covs), d)
      m_int    <- fit(paste("Lipds ~ I(PRS_lipds * Strict) + Strict + PRS_lipds +", covs), d)
      m_veg    <- fit(paste("Lipds ~ PRS_lipds +", covs), d[which(d$Strict == 1), ])
      m_nonveg <- fit(paste("Lipds ~ PRS_lipds +", covs), d[which(d$Strict == 0), ])
      
      a  <- get(m_assoc, "Strict")
      it <- get(m_int, "I(PRS_lipds * Strict)")
      v  <- get(m_veg, "PRS_lipds")
      nv <- get(m_nonveg, "PRS_lipds")
      
      res_rows[[length(res_rows) + 1]] <- data.frame(
        sample = s, popul, e,
        n = if (is.null(m_assoc)) NA else nobs(m_assoc),
        n_veg = if (is.null(m_assoc)) NA else sum(model.frame(m_assoc)$Strict == 1),
        veg_effect_95CI = fmt(a[1], a[2]), veg_effect_p = a[3],
        PGS_veg_95CI = fmt(v[1], v[2]), PGS_nonveg_95CI = fmt(nv[1], nv[2]),
        beta_int_95CI = fmt(it[1], it[2]), p_int = it[3],
        row.names = NULL)
    }
  }
}

write.table(do.call(rbind, res_rows), file = out_res,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')
write.table(do.call(rbind, prev_rows), file = out_prev,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')