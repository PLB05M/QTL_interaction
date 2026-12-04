# =============================================================================
# QTL main effects and pairwise QTL x QTL interactions (epistasis)
# for Fusarium Head Blight (FHB) resistance traits in wheat
#
# For each of 6 known FHB resistance QTL, this script:
#   1. Codes QTL genotypes as 0 (non-resistant allele) / 2 (resistant allele)
#   2. Builds all 15 pairwise interaction terms (product of the two codes)
#   3. Fits a linear model for each QTL main effect:   trait ~ QTL
#   4. Fits a linear model for each QTL pair:          trait ~ QTL_A + QTL_B + QTL_A:QTL_B
#   5. Saves effect estimates and p-values to a CSV file
#
# Usage: edit the "Settings" section below, then run
#   Rscript qtl_interaction_analysis.R
# =============================================================================


# ---- Settings ---------------------------------------------------------------

geno_file  <- "data/genotype_epistasis.csv"   # QTL genotype calls
pheno_file <- "data/FHBEpistasis_2025.csv"    # phenotype data
out_dir    <- "results"

trait      <- "fhb"             # phenotype column to analyse (e.g. "fhb", "fdk", "don")
location   <- "SN"              # value in the phenotype "location" column to keep
population <- "22VDH-FHB-MAS"   # pattern that identifies lines of the study population
year_label <- "2025"            # only used to name the output file

qtlNames <- c("Fhb1", "Fhb_3B_Massey", "Fhb_1B_Jamestown",
              "Fhb_1A_Neuse", "Fhb_4A_Neuse", "Fhb_6A_Neuse")


# ---- 1. Load and code QTL genotypes -----------------------------------------

qtl <- read.csv(geno_file, header = TRUE, check.names = FALSE)

# Genotype calls -> numbers:
#   "ND" (no data) and "het" (heterozygous)  -> NA
#   calls containing "non" (no resistant allele) -> 0
#   any other call naming the donor allele      -> 2
for (i in qtlNames) {
  g <- as.character(qtl[[i]])
  g[grep("ND",  g)] <- NA
  g[grep("het", g)] <- NA
  g[grep("non", g)] <- 0
  g[grep("[A-Za-z]", g)] <- 2
  qtl[[i]] <- as.numeric(g)
}

# ---- 2. Make all pairwise QTL interaction terms -----------------------------

pairNames <- character(0)
for (i in 1:(length(qtlNames) - 1)) {
  for (j in (i + 1):length(qtlNames)) {
    pair <- paste0(qtlNames[i], ":", qtlNames[j])
    qtl[[pair]] <- qtl[[qtlNames[i]]] * qtl[[qtlNames[j]]]
    pairNames <- c(pairNames, pair)
  }
}
message(length(pairNames), " pairwise interaction terms created")


# ---- 3. Load phenotypes and merge with genotypes ----------------------------

pheno <- read.csv(pheno_file, check.names = FALSE)
pheno <- pheno[pheno$location == location, ]
pheno <- pheno[grep(population, pheno$line), ]

qtl <- qtl[grep(population, qtl$Line), ]
names(qtl)[names(qtl) == "Line"] <- "line"

phenoQtl <- merge(qtl, pheno, by = "line", all = FALSE)
phenoQtl <- phenoQtl[!is.na(phenoQtl$FullSampleName), ]
phenoQtl <- unique(phenoQtl)

phenoQtl[[trait]] <- as.numeric(phenoQtl[[trait]])
message(nrow(phenoQtl), " lines with genotype and phenotype data")


# ---- 4. QTL main effects: trait ~ QTL ---------------------------------------

# Returns the estimate and p-value of one coefficient, or NA if the model
# could not estimate it (for example, a QTL that does not segregate).
get_coef <- function(fit, term) {
  cf <- summary(fit)$coefficients
  row <- match(term, gsub("`", "", rownames(cf)))
  if (is.na(row)) return(c(Effect = NA, P_value = NA))
  c(Effect = cf[row, "Estimate"], P_value = cf[row, "Pr(>|t|)"])
}

mainRes <- t(sapply(qtlNames, function(i) {
  fit <- lm(as.formula(paste0(trait, " ~ `", i, "`")),
            data = phenoQtl, na.action = na.omit)
  get_coef(fit, i)
}))


# ---- 5. Pairwise interactions: trait ~ QTL_A + QTL_B + QTL_A:QTL_B -----------

epiRes <- t(sapply(pairNames, function(i) {
  q <- strsplit(i, ":")[[1]]
  fit <- lm(as.formula(paste0(trait, " ~ `", q[1], "` + `", q[2], "` + `", i, "`")),
            data = phenoQtl, na.action = na.omit)
  get_coef(fit, i)
}))


# ---- 6. Results table -------------------------------------------------------

results <- data.frame(
  QTL     = c(rownames(mainRes), rownames(epiRes)),
  Effect  = c(mainRes[, "Effect"],  epiRes[, "Effect"]),
  P_value = c(mainRes[, "P_value"], epiRes[, "P_value"]),
  row.names = NULL
)
results$Significant <- ifelse(!is.na(results$P_value) & results$P_value < 0.05, "*", "")

print(results)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(out_dir, paste0("QTL_interaction_", toupper(trait), "_", year_label, ".csv"))
write.csv(results, out_file, row.names = FALSE)
message("Results saved to ", out_file)
