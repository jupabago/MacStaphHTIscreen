# Genome-wide high-Content Imaging CRISPR screen of macrophage–*Staphylococcus aureus* interactions

R code for the primary screen analysis in *Macrophage factors that restrict* Staphylococcus aureus *growth identified through an image-based CRISPR screen* (Reyes Ruiz, Barraza, et al.). It takes per-cell measurements exported from INCarta and produces per-plate z-scores, log₂ fold-change statistics and the consolidated burden and two-component-system (TCS) reporter hit lists.

---

## Overview

Immortalized bone marrow-derived macrophages expressing Cas9 were transduced with an arrayed genome-wide CRISPR knockout library (MilliporeSigma Mouse Sanger Arrayed Whole-Genome Lentiviral CRISPR Library, MSANGERV; two gRNAs per gene, one gRNA per well), infected with fluorescent *S. aureus*, and imaged at high content. The screen was run in **duplicate across two reporter strains**, each expressing:

- a **constitutive mCherry** marker, used to quantify **intracellular bacterial burden**, and
- one of two **TCS transcriptional reporters** — **P*lrgA*** or **P*atl*** (GFP) — used to quantify **bacterial TCS activity** inside the host cell.

Images were segmented in **INCarta**, and per-cell features (macrophage morphology, mCherry burden, GFP reporter intensity) were exported for analysis. The dataset spans **63,166,589 segmented macrophages** across 236 plate acquisitions (118 library plates × 2 reporter strains), counted after quality-control filtering and removal of unassigned wells.

All results in the paper derive from images with **more than 50 cells**, analysed in three cell populations (all macrophages, infected macrophages, reporter-positive macrophages), with a reporter z-score threshold of **1.5**.

### Hit identification

Genes were called as hits using two complementary criteria:

1. **Population-outlier z-scores** across multiple metrics (mean/median burden per cell, bacterial area and intensity per image, and burden normalized to cell count per image). Z-scores are computed **per plate**, and a gene is retained only if **both** of its gRNAs pass the threshold ("double hit").
2. **Log₂ fold-change vs. scrambled controls.** Each library well's total mCherry area is compared to the scrambled-gRNA control wells on the same plate by a two-sided Wilcoxon rank-sum test; per-well *p*-values are median-synthesized across controls and adjusted with the **Benjamini–Hochberg** procedure independently per strain. Significance: log₂FC > 1 and −log₁₀(adjusted *p*) > 1.3 (adjusted *p* < 0.05).

Final hits satisfy these criteria across multiple independent metrics. Full details are in the paper's Methods.

---

## Input data

The pipeline reads two inputs, both deposited in the **BioImage Archive** alongside the raw images and segmentation masks (accession: see the paper's Key Resources Table):

- **Per-cell INCarta object tables**, one per plate acquisition. The code expects the deposited folder layout:

  ```
  <input folder>/
    <plate folder>/                       # leading letters = strain (PlrgA or Patl); digits = plate number
      <analysis folder>/
        <analysis folder>_Mac expanded_ObjectData.csv
  ```

  Use the files as deposited. `ReadFile()` selects and renames columns by position, reads the first folder inside each plate folder, and takes strain and plate number from the plate folder's name.

- **`PlateKey.csv`**, the library map assigning gene, gRNA, controls and QC status to each well. `CleanPlateKey()` also reads columns by position, so use the deposited file, not a reformatted library table.

No other reference files are needed.

---

## Requirements

- **R 4.5.2**; the pipeline was verified under this version.
- Packages:
  - **Attached with `library()`**: `readr`, `dplyr`, `stringr`, `purrr`; `psych` (`SD`), `plotrix` (`std.error`), `poolr` (*p*-value synthesis)
  - **Called as `pkg::fn()` only, but required**: `tidyr` (`unite`), `plyr` (`join_all`), `ggVennDiagram` (`Venn`, `process_region_data`). Do not attach `plyr`: it masks `dplyr`'s `summarise`, `mutate` and `rename` with incompatible versions.

  Wilcoxon tests and Benjamini–Hochberg correction use base `stats`.
- **Memory:** the full per-cell dataset is large. Both scripts save and release each object as they go rather than holding everything at once.

### Restoring the environment

`renv.lock` pins the package versions used for the verified run. Open the project's `.Rproj` file (or start R in the repository folder); renv bootstraps itself from `.Rprofile`. Then run:

```r
renv::restore()
```

renv does not manage the R version itself; use R 4.5.2.

### R version and the Wilcoxon test

The published results were produced with R 4.5.2. R 4.6.0 changed `wilcox.test()`: with ties in samples of fewer than 50 values, it now computes an exact conditional *p*-value ([R 4.6.0 NEWS](https://cran.r-project.org/doc/manuals/r-patched/NEWS.html): "`wilcox.test()` can now perform exact (conditional) inference in case of ties"). Up to R 4.5, the same call fell back to the normal approximation with continuity correction and warned "cannot compute exact p-value with ties".

In this screen the change only affects wells with few cells, which in practice means the reporter-positive population (`inCarta50rep0.5`). On R 4.6.2, z-scores and fold changes are identical, some *p*-values in that population are lower, and a few borderline genes enter its intermediate log₂FC hit lists. The final hit lists are unchanged.

To apply the R ≤ 4.5 rule on R 4.6 or later, add this to `SkaarImaging_1.R` directly after `source(functionsPath)`. It redefines `WilcoxPval()` from `FinalFunctions.R`:

```r
WilcoxPval <- function(a, b, metric){
  expVal     <- a[[metric]]
  controlVal <- b[[metric]]
  # R <= 4.5 rule: exact p-value only when both samples have fewer than 50 values
  # and there are no ties (ranks taken on 7 significant digits); otherwise the
  # normal approximation with continuity correction.
  useExact <- length(controlVal) < 50 && length(expVal) < 50 &&
    !anyDuplicated(signif(c(controlVal, expVal), 7))
  list(ExpWell     = unique(a$Well),
       ControlWell = unique(b$Well),
       Pval        = wilcox.test(controlVal, expVal, exact = useExact)$p.value)
}
```

---

## Running the analysis

### 1. Point `Config.R` at your data

Download the INCarta object tables and `PlateKey.csv` from the BioImage Archive (accession in the paper's Key Resources Table). Open the project's `.Rproj` file, or start R in the repository folder, then edit the three paths at the top of `Config.R`:

```r
dataPath     <- "path/to/INCarta object tables"   # the <input folder> above
plateKeyPath <- "path/to/PlateKey.csv"
outputPath   <- "path/to/output"                  # created if missing; use a new or empty folder
```

Nothing else needs editing; the scripts contain no paths. When sourced, `Config.R` stops with a message if `FinalFunctions.R` is not in the working directory, if either input path does not exist, or if `dataPath` holds anything other than plate folders (`PlrgA###`, `Patl###`). It then reports how many plate folders it found; the published analysis used 236.

### 2. Run the two scripts in order

```
INCarta object tables (one per plate)  +  PlateKey.csv
        │
        ▼
┌─ SkaarImaging_1.R ──────────────────────────────────────────────────┐
│  Read every plate, assign the experimental design (gene, gRNA,      │
│  control, strain, infection), then filter to the three analysis     │
│  datasets. For each, compute the four z-score variants and the      │
│  log2FC / Wilcoxon / Benjamini-Hochberg statistics.                 │
└─────────────────────────────────────────────────────────────────────┘
        │
        ├─→  inCartaAllData.RData     all QC-passed cells
        ├─→  inCarta50.RData          all macrophages, images with >50 cells
        ├─→  inCarta50bug0.5.RData    infected macrophages
        ├─→  inCarta50rep0.5.RData    reporter-positive macrophages
        ├─→  zScoreLists<dataset>.RData
        └─→  volcanoLists<dataset>.RData
        │
        ▼
┌─ SkaarImaging_2.R ──────────────────────────────────────────────────┐
│  Consolidate hits across metrics and cell populations, requiring    │
│  agreement between both gRNAs of a gene, then build the per-gene    │
│  mean z-score datasets.                                             │
└─────────────────────────────────────────────────────────────────────┘
        │
        ├─→  BurdenHitsAllDataSets.RData
        ├─→  ReporterHitsAllDataSets.RData
        ├─→  ReporterHitsReporterDataSets.RData
        ├─→  Top-hit CSV exports (burden and reporter)
        └─→  Per-gene analysis datasets (CSV and Zscore50CellMeanDfbyGene.rds)
```

`.RData` outputs go to `<outputPath>/R objects/`; CSV exports go to `<outputPath>/Finalized screen data/`.

### Loading the `.RData` outputs by hand

`.RData` keeps the **object** name independently of the **file** name. Every `zScoreLists<dataset>.RData` holds an object called `zScoreLists`, and every `volcanoLists<dataset>.RData` one called `volcanoLists`, so `load()` silently overwrites whatever was loaded before. The scripts read these files with `LoadObject()` (in `FinalFunctions.R`), which returns the single object a file holds. If you use `load()` yourself, assign the result before loading the next file.

---

## Verification

The pipeline was run end to end on the original INCarta output under R 4.5.2, with the package versions in `renv.lock`. The reproduction is exact: a z-score table for the >50-cell, all-macrophage dataset (from `zScoreListsinCarta50.RData`, 80,343 × 42) is identical to the intermediate the published results were built from (`all.equal()` returns `TRUE`).

**One difference from the original analysis code.** In the original, `AppendRepDataToHits()` dropped the cell-number-normalized per-image reporter z-scores from the reporter hit tables, because two pairs of columns shared names across a keyless join. This code keeps them, as `Rep Area over cell number Z by image` and `Rep Int over cell number Z by image`. Hit calling does not pass through this function, so the genes called are the same.

---

## Repository contents

```
Config.R            # The three paths to set: input tables, plate key, output folder
FinalFunctions.R    # Function library sourced by both scripts: read INCarta data,
                    #   clean the plate key, name wells, cell-number filters,
                    #   population subsets, z-score and log2FC calculators,
                    #   Wilcoxon + BH-FDR, control-vs-control FDR, volcano assembly
SkaarImaging_1.R    # Step 1: object tables in, per-dataset statistics out
SkaarImaging_2.R    # Step 2: hit consolidation and per-gene datasets
renv.lock           # R and package versions
.Rprofile, renv/    # renv bootstrap
*.Rproj             # RStudio project; opening it sets the working directory the scripts expect
```

This repository covers the primary screen analysis. Code for the manuscript figures, the targeted validation screen and the cell-line and primary-cell experiments is not included; it is available from the lead contact.

---

## Citation

If you use this code, please cite the paper:

> Valeria M. Reyes Ruiz, Juan P. Barraza, Callie B. Valtierra, Jeffrey A. Freiberg, Joshua A. Bauer, Thomas P. Hasaka, Merrick Hunter, Owen Burroughs, Sydney D. Miquelon, Bradley E. Akin, Laura Stevens, Tegy Vadakkan, Rocío Tapia, Catherine S. Leasure, Siyuan Ma, Ruben Martinez-Barricarte, Janet G. Markle, Matthew Tyska, Eric P. Skaar. Macrophage factors that restrict *Staphylococcus aureus* growth identified through an image-based CRISPR screen.

To cite the code itself, use **Cite this repository** on GitHub or the Zenodo record.

## Contact

- **Analysis and code:** Juan P. Barraza — juan.barraza@vumc.org
- **Lead contact:** Eric P. Skaar — eric.skaar@vumc.org

## License

MIT — see [`LICENSE`](LICENSE).
