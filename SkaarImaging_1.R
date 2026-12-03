# =============================================================================
# SkaarImaging_1.R
# Stage 1 of the genome-wide CRISPR imaging screen analysis pipeline.
#
# PURPOSE
#   1. Read raw INCarta object-level data for every plate, assign the
#      experimental design (gene names, controls, infection/vector), and filter
#      into the three analysis datasets used by the manuscript: all cells,
#      infected cells, and reporting cells, each at a minimum of 50 cells
#      per image.
#   2. For each dataset, compute the four z-score variants and the
#      log2FC / p-value / FDR / volcano statistics, saving all intermediate
#      R objects for the downstream hit-consolidation stage (SkaarImaging_2.R).
#
# INPUTS (external, not in repo)
#   - INCarta results folder (see `dataPath`): one <sample>_Mac expanded_ObjectData.csv per plate
#   - PlateKey.csv
#   Requires the function library FinalFunctions.R (sourced below).
#
# OUTPUTS (written to `rObjectsPath`)
#   - inCartaAllData.RData plus inCarta50.RData, inCarta50bug0.5.RData,
#     inCarta50rep0.5.RData
#   - zScoreLists<dataset>.RData and volcanoLists<dataset>.RData for each of the
#     three datasets
#
# NOTE ON MEMORY
#   The datasets cannot be held in memory simultaneously. Stage 1 generates,
#   saves, and removes each object as it goes; Stage 2 reloads them one at a
#   time with gc() between iterations.
#
# NOTE ON OBJECT NAMES
#   Objects are read back with LoadObject() (FinalFunctions.R) rather than
#   load() + eval(parse(text = dfname)). The original idiom assumed the object
#   name inside each .RData equalled the filename stem; where that failed it did
#   not error but fell through to the global environment. LoadObject() returns
#   whatever single object the file contains, so identity never depends on the
#   saved name.
#
# NOTE ON PATHS
#   No paths appear in this script. They are defined in Config.R at the
#   repository root, which is sourced below and derives everything from a single
#   data root, overridable per machine via SKAAR_DATA_ROOT in ~/.Renviron.
# =============================================================================

library(readr)
library(dplyr)
library(plotrix)#for SE calculations
library("psych")
library(poolr)#for stats stuff

#Paths and function library ####
#Every path constant - dataPath, plateKeyPath, rObjectsPath, functionsPath - is
#defined in Config.R, which sits beside this script. To run this pipeline
#against a different data location, edit that one file (or set SKAAR_DATA_ROOT
#in ~/.Renviron); nothing in this script needs to change.
#Run from the repository root: open SkaarImaging.Rproj, or start R in this folder.
if (!file.exists("Config.R"))
  stop("Config.R not found in ", getwd(), ". Open SkaarImaging.Rproj and run again.")
source("Config.R")
source(functionsPath)

# =============================================================================
# STAGE 1 - Read INCarta output, assign biology, generate & save the datasets
# =============================================================================
filesList<-list.files(path = dataPath, full.names = F)

inputData<-bind_rows(lapply(filesList,ReadFile, dataPath))

PlateKey <- read_csv(plateKeyPath, col_types = cols(plate = col_integer()))
inCartaAllData<-NameWells(inputData,CleanPlateKey(PlateKey))
save(inCartaAllData,file=paste0(rObjectsPath,"inCartaAllData.RData"))

inCarta50<-CellnumFilter(inCartaAllData,50)
save(inCarta50,file=paste0(rObjectsPath,"inCarta50.RData"))
inCarta50bug0.5<-GetInfectedDf(inCarta50)
save(inCarta50bug0.5,file=paste0(rObjectsPath,"inCarta50bug0.5.RData"))
inCarta50rep0.5<-GetReportingDf(inCarta50)
save(inCarta50rep0.5,file=paste0(rObjectsPath,"inCarta50rep0.5.RData"))

gc()
rm(inCarta50)
rm(inCarta50bug0.5)
rm(inCarta50rep0.5)

gc()

# =============================================================================
# STAGE 2 - Per-dataset z-scores and volcano/FDR statistics (memory-safe)
# =============================================================================
datasetNames<-c("inCarta50bug0.5","inCarta50rep0.5","inCarta50")

GenerateZscoreData<-function(dfname){
  df<-LoadObject(paste0(rObjectsPath,dfname,".RData"))
  ZscoreMeanCell<-GetZscoreMean(df)
  ZscoreMedianCell<-GetZscoreMedian(df)
  ZscoreMeanImage<-GetZscoreMeanImageSum(df)
  ZscoreMeanImageNorm<-GetZscoreMeanImageSumNorm(df)
  zScoreLists<-list("ZscoreCellMean" = ZscoreMeanCell,
                   "ZscoreMedianCell" = ZscoreMedianCell,
                   "ZscoreMeanImage" = ZscoreMeanImage,
                   "ZscoreMeanImageNorm" = ZscoreMeanImageNorm)
  save(zScoreLists,file=paste0(rObjectsPath,"zScoreLists",dfname,".RData"))
  gc()
  return(invisible(NULL))
  }

GenerateVolcanoData<-function(dfname){
  df<-LoadObject(paste0(rObjectsPath,dfname,".RData"))
  print(paste("Loaded", dfname))
  posControlList<-c("O17", "O18", "O19")
  negControlList<-c("O20", "O21", "O22")
  print("Calculating log2FC vs control wells")
  Log2FCdf<-GetLog2FCMedian(df, posControlList)
  
  #Calculate p values
  print("Calculating p values")
  ##Experimental wells against the positive controls
  print("Experimental wells against the positive controls")
  repIntPvalsAll2<-PvalsDf2(df, "RepIntensity",posControlList)
  repTotIntPvalsAll2<-PvalsDf2(df, "RepTotIntensity",posControlList)
  burdenPvalsAll2<-PvalsDf2(df, "BugSumArea",posControlList)
  print("Experimental wells against the negative controls")
  repIntPvalsAll2Neg<-PvalsDf2(df, "RepIntensity",negControlList)
  repTotIntPvalsAll2Neg<-PvalsDf2(df, "RepTotIntensity",negControlList)
  burdenPvalsAll2Neg<-PvalsDf2(df, "BugSumArea",negControlList)
  print("Positive against positive controls")
  repIntPvalsAllControl2<-PvalsDf2Control(df, "RepIntensity",posControlList,posControlList)
  repTotIntPvalsAllControl2<-PvalsDf2Control(df, "RepTotIntensity",posControlList,posControlList)
  burdenPvalsAllControl2<-PvalsDf2Control(df, "BugSumArea",posControlList,posControlList)
  print("Positive against negative controls")
  repIntPvalsAll2NegControl<-PvalsDf2Control(df, "RepIntensity",posControlList,negControlList)
  repTotIntPvalsAll2NegControl<-PvalsDf2Control(df, "RepTotIntensity",posControlList,negControlList)
  burdenPvalsAll2NegControl<-PvalsDf2Control(df, "BugSumArea",posControlList,negControlList)
  print("Multiple comparisons")
  print("Exp vs positive controls")
  FDRrepIntPvalsAll2<-GetFDR(repIntPvalsAll2)
  FDRrepTotIntPvalsAll2<-GetFDR(repTotIntPvalsAll2)
  FDRburdenPvalsAll2 <-GetFDR(burdenPvalsAll2)
  print("Exp vs negative controls")
  FDRrepIntPvalsAll2Neg <-GetFDR(repIntPvalsAll2Neg)
  FDRrepTotIntPvalsAll2Neg<-GetFDR(repTotIntPvalsAll2Neg)
  FDRburdenPvalsAll2Neg <-GetFDR(burdenPvalsAll2Neg)
  
  # Get FDR within control wells  ####
  print("Getting FDR control wells")
  ##Within Positive controls
  print("Within Positive controls")
  FDRrepIntAllPos<-GetControlFDR(repIntPvalsAllControl2, "Positive")
  FDRrepTotIntAllPos<-GetControlFDR(repTotIntPvalsAllControl2, "Positive")
  FDRburdenAllPos <-GetControlFDR(burdenPvalsAllControl2, "Positive")
  
  ##Unique comparison without synthesis
  print("Unique comparison without synthesis")
  FDRrepIntAllPos2 <-GetControlFDR2(repIntPvalsAllControl2, "Positive")
  FDRrepTotIntAllPos2<-GetControlFDR2(repTotIntPvalsAllControl2, "Positive")
  FDRburdenAllPos2 <-GetControlFDR2(burdenPvalsAllControl2, "Positive")
  
  ##Positive Against negative, pooling positive controls, outputting negative control wells
  FDRrepIntAllNeg <-GetControlFDR(repIntPvalsAll2NegControl, "Negative")
  FDRrepTotIntAllNeg <-GetControlFDR(repTotIntPvalsAll2NegControl, "Negative")
  FDRburdenAllNeg<-GetControlFDR(burdenPvalsAll2NegControl, "Negative")
  
  #Positive Against negative, pooling negative controls, outputting positive control wells
  FDRrepIntAllNegInv <-GetControlFDRRev(repIntPvalsAll2NegControl, "Negative")
  FDRrepTotIntAllNegInv <-GetControlFDRRev(repTotIntPvalsAll2NegControl, "Negative")
  FDRburdenAllNegInv<-GetControlFDRRev(burdenPvalsAll2NegControl, "Negative")
  
  #Combine p values and Signal
  print("Combining p values and signal")
  volcanoDfLog2FCAllRepInt<-GetVolcanoExpDf(Log2FCdf,FDRrepIntPvalsAll2,FDRrepIntAllNeg)
  volcanoDfLog2FCAllTotRepInt<-GetVolcanoExpDf(Log2FCdf,FDRrepTotIntPvalsAll2,FDRrepTotIntAllNeg)
  volcanoDfLog2FCAllBurden<-GetVolcanoExpDf(Log2FCdf,FDRburdenPvalsAll2,FDRburdenAllNeg)
  volcanoLists<-list("VolcanoDfRepInt" = volcanoDfLog2FCAllRepInt,
                     "VolcanoDfTotRepInt" = volcanoDfLog2FCAllTotRepInt,
                     "VolcanoDfBurden" = volcanoDfLog2FCAllBurden)
  save(volcanoLists,file=paste0(rObjectsPath,"volcanoLists",dfname,".RData"))
  gc()
  return(invisible(NULL))
}

lapply(datasetNames, GenerateZscoreData)
lapply(datasetNames, GenerateVolcanoData)
