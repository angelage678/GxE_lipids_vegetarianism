#run prior to veg_excluding_data.R
#recompute statins and add that to dataframe

DIR <- "/Users/angelage/"
load(paste0(DIR, "veg_bd_pheno.RData"))

#confirm presence of raw medication columns 
med_cols <- paste0("Statin", 0:47)
missing  <- setdiff(med_cols, names(veg_bd_pheno))

#back up before overwrite
invisible(file.copy(paste0(DIR, "veg_bd_pheno.RData"), paste0(DIR, "veg_bd_pheno_ORIGINAL_bad_statin.RData"), overwrite = FALSE))

#recode it
statin_codes <- c(1140861958, 1140881748, 1141188146, 1141200040,   # simvastatin, zocor, simvador, zocor heart-pro
                  1140888648, 1140861970,                           # pravastatin, lipostat
                  1140888594, 1140864592,                           # fluvastatin, lescol
                  1141146234, 1141146138,                           # atorvastatin, lipitor
                  1141192410, 1141192414,                           # rosuvastatin, crestor
                  1140910632, 1140910654)                           # eptastatin, velastatin
other_llt_codes <- c(1141192736, 1141192740, 1140861856, 1140861858, 1141157262,
                     1140861924, 1140861926, 1140861928, 1141157260, 1140861944,
                     1140861954, 1141162544, 1141172214, 1140862026, 1140861868,
                     1140910670, 1141188546, 1140865576, 1140909780, 1140861936,
                     1140861942, 1141157416, 1141180722, 1141180734, 1140888590,
                     1141181868, 1140861922)
other_llt_codes <- c(other_llt_codes, 1140861848, 1140861892, 1140861894, 1140862028, 1141201306, 1140861884)

old <- veg_bd_pheno$statin_sum_standardized
M <- as.matrix(veg_bd_pheno[, med_cols])
veg_bd_pheno$statin_sum              <- rowSums(matrix(M %in% statin_codes, nrow = nrow(M)))
veg_bd_pheno$statin_sum_standardized <- as.integer(veg_bd_pheno$statin_sum > 0)
veg_bd_pheno$other_llt               <- as.integer(rowSums(matrix(M %in% other_llt_codes, nrow = nrow(M))) > 0)
veg_bd_pheno$any_llt                 <- as.integer(veg_bd_pheno$statin_sum_standardized == 1 | veg_bd_pheno$other_llt == 1)

cat("\nOld vs new statin coding (rows = old, cols = new):\n")
print(table(old = old, new = veg_bd_pheno$statin_sum_standardized, useNA = "ifany"))
cat("\nNew statin prevalence:", round(100 * mean(veg_bd_pheno$statin_sum_standardized), 1), "%\n")
# expect ~15-20%; every new '1' should have been an old '1'

save(veg_bd_pheno, file = paste0(DIR, "veg_bd_pheno.RData"))
