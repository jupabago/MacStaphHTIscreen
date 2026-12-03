# =============================================================================
# Config.R
# Paths used by SkaarImaging_1.R and SkaarImaging_2.R.
#
# To reproduce the analysis: edit the three paths under "EDIT THESE", then run
# SkaarImaging_1.R followed by SkaarImaging_2.R from the repository folder
# (open the project's .Rproj file, or start R in that folder).
# =============================================================================

## EDIT THESE ------------------------------------------------------------------

# 1. Folder holding the INCarta object tables, as downloaded: one subfolder per
#    plate acquisition (PlrgA001 ... PlrgA118, Patl001 ... Patl118), each
#    containing one analysis folder with its "_Mac expanded_ObjectData.csv".
dataPath     <- "path/to/INCarta object tables"

# 2. The plate key: gene, gRNA, control and QC status for every well.
plateKeyPath <- "path/to/PlateKey.csv"

# 3. Folder for the outputs. Created if it does not exist. Files already there
#    with the same names are overwritten, so use a new or empty folder.
outputPath   <- "path/to/output"

## Checks: stop early if a path is wrong ---------------------------------------

if (!file.exists("FinalFunctions.R"))
  stop("FinalFunctions.R is not in the working directory (", getwd(), ").\n",
       "Open the project's .Rproj file, or start R in the repository folder.")

if (!dir.exists(dataPath))
  stop("dataPath not found: ", dataPath, "\nSet it at the top of Config.R.")

if (!file.exists(plateKeyPath))
  stop("plateKeyPath not found: ", plateKeyPath, "\nSet it at the top of Config.R.")

plateFolders <- list.files(dataPath)
notPlates    <- plateFolders[!grepl("^(PlrgA|Patl)[0-9]+$", plateFolders)]
if (length(notPlates))
  stop("dataPath must contain only plate folders (PlrgA### or Patl###). Move these out:\n  ",
       paste(notPlates, collapse = "\n  "))

## Derived paths: no need to edit below this line ------------------------------

functionsPath <- file.path(getwd(), "FinalFunctions.R")
rObjectsPath  <- file.path(outputPath, "R objects", "")              # ends in "/"
finalDataPath <- file.path(outputPath, "Finalized screen data", "")  # ends in "/"

for (d in c(rObjectsPath,
            file.path(finalDataPath, c("Burden", "Reporter", "Analysis datasets"))))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

message("Config.R loaded\n",
        "  plate folders: ", length(plateFolders), " (the published analysis used 236)\n",
        "  plate key:     ", plateKeyPath, "\n",
        "  output:        ", outputPath)
