# QTL Main Effects and QTL × QTL Interactions for Fusarium Head Blight (FHB) in Wheat

This repository tests whether six known FHB resistance QTL act on their own (main effects) and whether they interact with each other (epistasis). It runs one linear model per QTL and one per QTL pair, and reports the effect estimate and p-value for each. The whole analysis is one R script.

The traits analysed are:

- **FHB**: Fusarium head blight disease severity
- **FDK**: Fusarium-damaged kernels
- **DON**: deoxynivalenol (mycotoxin) content

---

## QTL studied

| QTL | Chromosome | Source |
|---|---|---|
| `Fhb1` | 3B | Sumai 3 |
| `Fhb_3B_Massey` | 3B | Massey |
| `Fhb_1B_Jamestown` | 1B | Jamestown |
| `Fhb_1A_Neuse` | 1A | Neuse |
| `Fhb_4A_Neuse` | 4A | Neuse |
| `Fhb_6A_Neuse` | 6A | Neuse |

Six QTL give 15 pairwise combinations.

---

## Requirements

- R (version 4.0 or later)
- Base R only. No extra packages are needed.

---

## Input data

Put both files in a `data/` folder, or change the paths in the **Settings** section at the top of the script.

### `genotype_epistasis.csv`: QTL genotype calls

| Column | Description |
|---|---|
| `Line` | Line (individual) name |
| One column per QTL | Genotype call, named exactly as in the QTL table above |

Genotype calls are converted to numbers like this:

| Call contains | Coded as | Meaning |
|---|---|---|
| `ND` | `NA` | No data |
| `het` | `NA` | Heterozygous (left out) |
| `non` | `0` | Line does not carry the resistance allele |
| any other text | `2` | Line carries the resistance allele |

### `FHBEpistasis_2025.csv`: phenotype data

| Column | Description |
|---|---|
| `line` | Line name, matching `Line` in the genotype file |
| `location` | Field location (the script keeps one location, e.g. `SN`) |
| `FullSampleName` | Sample ID. Rows without it are dropped. |
| `fhb`, `fdk`, `don` | Trait values |

---

## How to run

1. Open `qtl_interaction_analysis.R` and edit the **Settings** section:

   ```r
   geno_file  <- "data/genotype_epistasis.csv"
   pheno_file <- "data/FHBEpistasis_2025.csv"
   trait      <- "fhb"            # "fhb", "fdk" or "don"
   location   <- "SN"
   population <- "22VDH-FHB-MAS"  # pattern that picks out the study lines
   year_label <- "2025"
   ```

2. Run it:

   ```bash
   Rscript qtl_interaction_analysis.R
   ```

3. To analyse another trait or year, change `trait`, `pheno_file` and `year_label`, then run it again.

---

## Method

**Main effect of each QTL.** One model per QTL:

```
trait ~ QTL
```

**Interaction between two QTL.** One model per pair, with both main effects included so that the interaction term measures only the effect beyond what the two QTL do separately:

```
trait ~ QTL_A + QTL_B + QTL_A × QTL_B
```

The interaction variable is the product of the two QTL codes, so it is `4` only when a line carries both resistance alleles and `0` otherwise.

Lines with missing values for the QTL in a model are dropped from that model only.

---

## Output

`results/QTL_interaction_<TRAIT>_<YEAR>.csv`, for example `results/QTL_interaction_FHB_2025.csv`:

| Column | Description |
|---|---|
| `QTL` | QTL name (main effect) or `QTL_A:QTL_B` (interaction) |
| `Effect` | Regression coefficient (change in trait per unit of 0/2 coding) |
| `P_value` | p-value of the coefficient (t-test) |
| `Significant` | `*` if p < 0.05 |

The file has 21 rows: 6 main effects followed by 15 interactions.

---

## Interpreting the results

- **Negative effect**: the resistance allele (or allele combination) **reduces** the trait, meaning less disease, fewer damaged kernels or less toxin. This is the desired direction.
- **Positive effect**: the trait **increases**.
- **Significant interaction**: the two QTL together do not simply add up. A positive interaction means the pair gives less resistance than expected from the two QTL separately. A negative interaction means it gives more.

Each test uses p < 0.05 without correction for multiple testing (21 tests per trait), so treat single significant interactions with caution.

---

## Repository structure

```
.
├── README.md
├── qtl_interaction_analysis.R
├── data/        # input files (not included)
└── results/     # created by the script
```
