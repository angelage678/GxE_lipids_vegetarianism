#rev05: Fig 1 counts after each exclusion step for flow, selection bias comparisons (ex: exclusions)

'%ni%' <- Negate('%in%')
library(dplyr)

load("/Users/angelage/veg_bd_pheno.RData")  #pre-exclusion (statin patched)  
load("/Users/angelage/veg_excluded_data_strict_PRS_factorized.RData")
load("/Users/angelage/veg_excluded_data_self_PRS_factorized.RData")
withdrawn <- read.csv("/Users/angelage/Desktop/YeLab/01_2026 Ye work/w48818_2023-04-25.csv", header = FALSE)

bd_pheno_strict <- data.frame(veg_excluded_data_strict_PRS_factorized)
bd_pheno_self   <- data.frame(veg_excluded_data_self_PRS_factorized)

Pathway_out <- "/Users/angelage/Desktop/Fall_2026_Revisions/"
out_flow    <- paste0(Pathway_out, "rev05_flow_counts_11122026.txt")
out_incexc  <- paste0(Pathway_out, "rev05_included_vs_excluded_11122026.txt")

four_pops <- c("EUR", "CSA", "AFR", "EAS")

#n remaining after each exclusion step (Figure 1 counts)
flow <- data.frame(step = "veg_bd_pheno (start)", n = nrow(veg_bd_pheno))
x <- veg_bd_pheno
x <- x[which(x$FID %ni% withdrawn$V1), ];                flow <- rbind(flow, data.frame(step = "after removing withdrawn", n = nrow(x)))
x <- x[which(!is.na(x$Genetic_sex)), ];                  flow <- rbind(flow, data.frame(step = "after no genotype data (missing genetic sex)", n = nrow(x)))
x <- x[which(x$Sex == x$Genetic_sex), ];                 flow <- rbind(flow, data.frame(step = "after sex mismatch", n = nrow(x)))
x <- x[which(is.na(x$Sex_chrom_aneuploidy)), ];          flow <- rbind(flow, data.frame(step = "after sex chromosome aneuploidy", n = nrow(x)))
x <- x[which(is.na(x$Outlier_het_miss_genotype)), ];     flow <- rbind(flow, data.frame(step = "after heterozygosity/missingness outliers", n = nrow(x)))
x <- x[which(x$Genetic_kinship != 10), ];                flow <- rbind(flow, data.frame(step = "after excess relatives (kinship = 10)", n = nrow(x)))
pre_pop <- x
x <- x[which(!is.na(x$pop)), ];                          flow <- rbind(flow, data.frame(step = "after missing Pan-UKB ancestry", n = nrow(x)))

x4 <- x[which(x$pop %in% four_pops), ];                  flow <- rbind(flow, data.frame(step = "after other ancestries (not EUR/CSA/AFR/EAS)", n = nrow(x4)))
for (popul in four_pops) {
  flow <- rbind(flow, data.frame(step = paste("   ancestry", popul), n = sum(x4$pop == popul)))
}

flow <- rbind(flow, data.frame(step = "with verified-vegetarian data", n = sum(!is.na(x4$Strict))))
flow <- rbind(flow, data.frame(step = "with self-reported vegetarian data", n = sum(!is.na(x4$SelfID))))
flow <- rbind(flow, data.frame(step = "final verified sample (after missing PGS)",
                               n = sum(bd_pheno_strict$pop %in% four_pops)))
flow <- rbind(flow, data.frame(step = "final self-reported sample (after missing PGS)",
                               n = sum(bd_pheno_self$pop %in% four_pops)))
for (popul in four_pops) {
  flow <- rbind(flow, data.frame(step = paste("   final verified", popul),      n = sum(bd_pheno_strict$pop == popul)))
}
for (popul in four_pops) {
  flow <- rbind(flow, data.frame(step = paste("   final self-reported", popul), n = sum(bd_pheno_self$pop == popul)))
}

write.table(flow, file = out_flow,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')

#SMD for included vs excluded individuals (selection bias, Supp Table 15)
compare <- function(d, included, label, binvars = c("Sex", "statin_sum_standardized", "SelfID", "Strict")) {
  rows <- list()
  for (v in c("Age", "BMI", "Townsend", "Tot_Chol", "LDL", "HDL", "TAGs")) {
    a <- as.numeric(d[[v]][included]); b <- as.numeric(d[[v]][!included])
    rows[[v]] <- data.frame(comparison = label, variable = paste(v, "mean (SD)"),
                            n_included = sum(included), n_excluded = sum(!included),
                            included = paste0(round(mean(a, na.rm = TRUE), 2), " (", round(sd(a, na.rm = TRUE), 2), ")"),
                            excluded = paste0(round(mean(b, na.rm = TRUE), 2), " (", round(sd(b, na.rm = TRUE), 2), ")"),
                            SMD = round((mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)) / sqrt((var(a, na.rm = TRUE) + var(b, na.rm = TRUE)) / 2), 3))
  }
  for (v in binvars) {
    pa <- mean(d[[v]][included] == 1, na.rm = TRUE); pb <- mean(d[[v]][!included] == 1, na.rm = TRUE)
    rows[[v]] <- data.frame(comparison = label, variable = paste(v, "% = 1"),
                            n_included = sum(included), n_excluded = sum(!included),
                            included = paste0(round(100 * pa, 1), "%"), excluded = paste0(round(100 * pb, 1), "%"),
                            SMD = round((pa - pb) / sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2), 3))
  }
  do.call(rbind, rows)
}

inc_exc <- rbind(
  compare(pre_pop, !is.na(pre_pop$pop), "has Pan-UKB ancestry vs missing ancestry"),
  compare(x4, !is.na(x4$Strict), "has verified-vegetarian diet data vs not (4 ancestries)",
          binvars = c("Sex", "statin_sum_standardized")))

write.table(inc_exc, file = out_incexc,
            col.names = TRUE, append = FALSE, row.names = F, quote = FALSE, na = "", sep = '\t')
