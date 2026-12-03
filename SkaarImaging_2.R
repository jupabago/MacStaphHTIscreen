# =============================================================================
# SkaarImaging_2.R
# Stage 2 of the genome-wide CRISPR imaging screen analysis pipeline:
# hit consolidation and figure-ready dataset construction.
#
# PURPOSE
#   Consume the zScoreLists*/volcanoLists* objects written by SkaarImaging_1.R
#   and produce:
#     1. Consolidated bacterial-burden hit lists across metrics and cell
#        populations.
#     2. Consolidated TCS-reporter hit lists, both across all cell populations
#        and restricted to the reporter-positive population.
#     3. Per-gene mean z-score datasets that bridge the hit lists to the
#        figure scripts.
#
# INPUTS (all written by SkaarImaging_1.R - no external reference files)
#   - zScoreLists<dataset>.RData and volcanoLists<dataset>.RData for
#     inCarta50, inCarta50bug0.5, inCarta50rep0.5
#
# OUTPUTS
#   - BurdenHitsAllDataSets.RData, ReporterHitsAllDataSets.RData,
#     ReporterHitsReporterDataSets.RData
#   - Top-hit CSV exports for burden and reporter
#   - Per-gene analysis-dataset CSVs
#
# NOTE ON PATHS
#   No paths appear in this script. They are set at the top of Config.R, in the
#   repository folder, which is sourced below.
# =============================================================================

library(readr)
library(dplyr)
library(plotrix)#for SE calculations
library("psych")
library(poolr)#for stats stuff
library(stringr)
library(purrr)

#Paths and function library ####
#Every path - rObjectsPath, finalDataPath, functionsPath - is defined
#in Config.R, which sits beside this script. To run this pipeline on your data,
#edit the three paths at the top of Config.R; nothing in this script changes.
#Run from the repository folder: open the project's .Rproj file, or start R there.
if (!file.exists("Config.R"))
  stop("Config.R not found in ", getwd(), ". Open the project's .Rproj file and run again.")
source("Config.R")
source(functionsPath)

# =============================================================================
# SECTION 1 - Shared helpers
# =============================================================================
datasetNames<-c("inCarta50bug0.5","inCarta50rep0.5","inCarta50")

#Call a gene a hit when BOTH of its gRNAs pass the threshold on a given metric
#("double hit"), separately per strain, and return the four resulting sets ready
#for Venn/overlap analysis.
DoubleHitVennNamed<-function(df, metric1, metric2, name){
list_metric1_Patl<-df%>% filter(df[[metric1]]> 2) %>%
  filter(Infection=="WT Patl")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)

list_metric1_PlrgA<-df%>% filter(df[[metric1]]> 2) %>%
  filter(Infection=="WT PlrgA")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)

list_metric2_Patl<-df%>% filter(df[[metric2]]> 2) %>%
  filter(Infection=="WT Patl")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)

list_metric2_PlrgA<-df%>% filter(df[[metric2]]> 2) %>%
  filter(Infection=="WT PlrgA")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)

VennList<-list(as.character(list_metric1_PlrgA),
               as.character(list_metric1_Patl),
               as.character(list_metric2_PlrgA),
               as.character(list_metric2_Patl))
names(VennList) <- c(paste("Z score", metric1,"PlrgA", name),
                     paste("Z score", metric1, "Patl", name),
                     paste("Z score", metric2, "PlrgA", name),
                     paste("Z score", metric2, "Patl", name))
return(VennList)}

VennListToDf<-function(list){
  gc()
  HitsMasterdf<-ggVennDiagram::process_region_data(ggVennDiagram::Venn(list))|> tidyr::unnest(item)
  HitsMasterdf<-dplyr::rename(HitsMasterdf, marker_symbol = item)
  dfalldataconsolidatedfull<-HitsMasterdf %>% mutate(OverlappingCount = stringr::str_count(id, "/")+1)
}

#Load the z-score and volcano lists for one dataset. LoadObject() returns the
#single object each file holds.
GetDataLists<-function(dataset,sufix){
  ZList<-LoadObject(paste0(rObjectsPath,"zScoreLists",dataset,sufix,".RData"))
  VList<-LoadObject(paste0(rObjectsPath,"volcanoLists",dataset,sufix,".RData"))
  gc()
  return(list("ZList" =ZList, "VList" = VList))
}

# =============================================================================
# SECTION 2 - Bacterial burden hit consolidation
# =============================================================================
AppendBurdenDataToHits<-function(zList,log2FCList, dfhits){
  print("Getting Z score data")
  #Z score Data
  df1 <- zList$ZscoreMeanImage%>% select(marker_symbol,Well,PlateID, Infection, ScaledMeanBugArea, ScaledMeanCellNumber)%>% rename(c(`Burden Z by image`= ScaledMeanBugArea, `Cell num Z` = ScaledMeanCellNumber))
  df2 <- zList$ZscoreMeanImageNorm%>% select(marker_symbol,Well,PlateID, Infection, ScaledMeanBugArea )%>% rename(c(`Burden over cell number z score by image` = ScaledMeanBugArea))
  df3 <- zList$ZscoreCellMean %>% select(marker_symbol,Well,PlateID, Infection, ScaledMeanBurden, ScaledSumBurden)%>% rename(c(`Mean burden mean Z by cell`= ScaledMeanBurden,`Mean burden sum Z by cell`= ScaledSumBurden))
  df4 <- zList$ZscoreMedianCell%>% select(marker_symbol,Well,PlateID, Infection, ScaledMeanBurden, ScaledSumBurden)%>% rename(c(`Median burden mean Z by cell`= ScaledMeanBurden,`Median burden sum Z by cell`= ScaledSumBurden))
  print("Getting Log 2FC data")
  df5 <- log2FCList$VolcanoDfBurden %>% select(marker_symbol,Well,PlateID, Infection, Log2FCburden,LogPVal)
  print("Appending data to hits")
  outputDf<-dfhits %>%left_join(df1) %>%  left_join(df2) %>%
    left_join(df3) %>%  left_join(df4) %>% left_join(df5)
  return(outputDf)
  }

GenerateBurdenHitsList<-function(dfname){
  ZscoreData<-LoadObject(paste0(rObjectsPath,"zScoreLists",dfname,".RData"))
  print("Getting Z score data")
  #Z score Data
  ZscoreCellMeanBurden<-DoubleHitVennNamed(ZscoreData$ZscoreCellMean, "ScaledMeanBurden", "ScaledSumBurden", paste("Z score cell mean", dfname))
  ZscoreCellMedianBurden<-DoubleHitVennNamed(ZscoreData$ZscoreMedianCell, "ScaledMeanBurden", "ScaledSumBurden", paste("Z score cell median", dfname))
  zScoreMeanImageBurden<-DoubleHitVennNamed(ZscoreData$ZscoreMeanImage,"ScaledMeanBugArea", "ScaledMeanBugInt", paste("Z score image mean", dfname))
  zScoreMeanImageNormBurden<-DoubleHitVennNamed(ZscoreData$ZscoreMeanImageNorm,"ScaledMeanBugArea", "ScaledMeanBugInt", paste("Z score image mean over cells", dfname))

  #Lof2FC
  Log2FCdata<-LoadObject(paste0(rObjectsPath,"volcanoLists",dfname,".RData"))
  print("Getting Log2FC data")
  list_burdenDoubleHitsFDR0.05_NegVals_Patl<-Log2FCdata$VolcanoDfBurden %>% filter(LogPVal>1.3, Log2FCburden>1) %>% filter(Strain=="Patl") %>%
    group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2) %>% pull(marker_symbol)
  list_burdenDoubleHitsFDR0.05_NegVals_PlrgA<-Log2FCdata$VolcanoDfBurden %>% filter(LogPVal>1.3, Log2FCburden>1) %>% filter(Strain=="PlrgA") %>%
    group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)
  log2FCburdenList<-list( as.character(list_burdenDoubleHitsFDR0.05_NegVals_PlrgA),
                          as.character(list_burdenDoubleHitsFDR0.05_NegVals_Patl))
  names(log2FCburdenList) <- c(paste("Log2FC PlrgA per cell",dfname),paste("Log2FC Patl per cell" ,dfname))
  #Consolidate all data
  consolidatedlist<-c(ZscoreCellMeanBurden,ZscoreCellMedianBurden,zScoreMeanImageBurden,zScoreMeanImageNormBurden,
                         log2FCburdenList)
  print("Calculating overlaps")
  vennHitsDf<-VennListToDf(consolidatedlist)
  print("Appending all data")
  hitsInContext<-AppendBurdenDataToHits(ZscoreData,Log2FCdata,vennHitsDf%>% filter(OverlappingCount>5))

  return(list("NaiveList" = consolidatedlist, "VennHitsDf" = vennHitsDf, "TopHitsData"=hitsInContext))
}

#Run burden hit calling over all three min-50 populations.
burdenHitsinCarta50bug0.5<-GenerateBurdenHitsList("inCarta50bug0.5")
burdenHitsinCarta50rep0.5<-GenerateBurdenHitsList("inCarta50rep0.5")
burdenHitsinCarta50<-GenerateBurdenHitsList("inCarta50")

save(burdenHitsinCarta50bug0.5,burdenHitsinCarta50rep0.5,burdenHitsinCarta50,
     file=paste0(rObjectsPath,"BurdenHitsAllDataSets.RData"))

write.csv(burdenHitsinCarta50$TopHitsData,
          file=paste0(finalDataPath,"Burden/Top hits all cells min 50.csv"), row.names=FALSE)

write.csv(burdenHitsinCarta50bug0.5$TopHitsData,
          file=paste0(finalDataPath,"Burden/Top hits infected cells min 50.csv"), row.names=FALSE)

# =============================================================================
# SECTION 3 - TCS reporter hit consolidation
# =============================================================================
GetHitList<-function(ZscoreData,Log2FCdata, strain, filter, threshold){

  #by cell####
  df1metric1<-ZscoreData$ZscoreCellMean%>% filter(ScaledMeanRepInt< -threshold) %>%
  filter(Strain==strain)%>% filter(Vector!="Scrambled")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)%>% unique()

  df2metric1<-ZscoreData$ZscoreMedianCell%>% filter(ScaledMeanRepInt< -threshold) %>%
  filter(Strain==strain)%>% filter(Vector!="Scrambled")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)%>% unique()

  #by image####
  df3metric2<-ZscoreData$ZscoreMeanImage%>% filter(ScaledMeanRepInt< -threshold) %>%
  filter(Strain==strain)%>% filter(Vector!="Scrambled")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)%>% unique()

  df4metric2<-ZscoreData$ZscoreMeanImageNorm%>% filter(ScaledMeanRepInt< -threshold) %>%
  filter(Strain==strain)%>% filter(Vector!="Scrambled")%>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)%>% pull(marker_symbol)%>% unique()

  #Log2FC####
  ##calculate threshold based on dataset and filter
  repIntCuoff<-Log2FCdata$VolcanoDfRepInt %>% filter(marker_symbol =="lytS::TnControl") %>%
    summarise(MeanLog2FC = mean(Log2FCrepInt, na.rm=TRUE)) %>% pull(MeanLog2FC)
  df5<-Log2FCdata$VolcanoDfRepInt %>% filter(LogPVal>1.3, Log2FCrepInt<= repIntCuoff) %>% filter(Strain==strain) %>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)  %>% pull(marker_symbol)%>% unique()

  repTotIntCuoff<-Log2FCdata$VolcanoDfTotRepInt %>% filter(marker_symbol =="lytS::TnControl") %>%
    summarise(MeanLog2FC = mean(Log2FCrepTotInt, na.rm=TRUE)) %>% pull(MeanLog2FC)
  df6<-Log2FCdata$VolcanoDfTotRepInt %>% filter(LogPVal>1.3, Log2FCrepTotInt<repTotIntCuoff) %>% filter(Strain==strain) %>%
  group_by(marker_symbol) %>% mutate(HitCount = n()) %>% filter(HitCount == 2)  %>% pull(marker_symbol) %>% unique()

  VennList<-list(as.character(df1metric1),as.character(df2metric1),
                 as.character(df3metric2),as.character(df4metric2),
                 as.character(df5),as.character(df6))

  names(VennList) <- c(paste("Z score cell mean Rep Int", strain,filter),
                       paste("Z score cell median Rep Int", strain,filter),
                       paste("Z score image mean Rep Int", strain,filter),
                       paste("Z score image mean over cells Rep Int", strain,filter),
                       paste("Log2FC Rep Norm Int", strain,filter),
                       paste("Log2FC Rep Tot Int", strain,filter))
  return(VennList)
  }

#Append each hit's per-well reporter z-scores and log2FC values. Every join
#states its keys.
AppendRepDataToHits<-function(strain, zList,log2FCList, dfhits){
  print("Getting Z score data")
  #Z score Data
  df1 <- zList$ZscoreMeanImage%>% filter(Strain==strain)%>%
    select(marker_symbol,Well,PlateID, Infection, ScaledMeanRepArea,ScaledMeanRepInt,ScaledMeanCellNumber)%>%
    rename(c(`Rep Area Z by image`=ScaledMeanRepArea,`Rep Int Z by image`=ScaledMeanRepInt,`Cell num Z`=ScaledMeanCellNumber))
  df2 <- zList$ZscoreMeanImageNorm%>% filter(Strain==strain)%>%
    select(marker_symbol,Well,PlateID, Infection, ScaledMeanRepArea,ScaledMeanRepInt) %>%
    rename(c(`Rep Area over cell number Z by image`= ScaledMeanRepArea,`Rep Int over cell number Z by image`= ScaledMeanRepInt))
  df3 <- zList$ZscoreCellMean %>% filter(Strain==strain)%>%
    select(marker_symbol,Well,PlateID, Infection, ScaledMeanRepInt, ScaledMeanTotRepInt)%>%
    rename(c(`Mean Rep Norm Int mean Z by cell`= ScaledMeanRepInt,`Mean Rep Tot Int mean Z by cell`= ScaledMeanTotRepInt))
  df4 <- zList$ZscoreMedianCell%>% filter(Strain==strain)%>%
    select(marker_symbol,Well,PlateID, Infection, ScaledMeanRepInt, ScaledMeanTotRepInt)%>%
    rename(c(`Median Rep Norm Int mean Z by cell`= ScaledMeanRepInt,`Median Rep Tot Int mean Z by cell`= ScaledMeanTotRepInt))
  print("Getting Log 2FC data")
  df5 <- log2FCList$VolcanoDfRepInt %>% filter(Strain==strain)%>%
    select(marker_symbol,Well,PlateID, Infection, Log2FCrepInt,LogPVal) %>% rename(c(`Log p Norm Rep Int`= LogPVal))
  df6 <- log2FCList$VolcanoDfTotRepInt %>% filter(Strain==strain)%>%
    select(marker_symbol,Well,PlateID, Infection, Log2FCrepTotInt,LogPVal)%>% rename(c(`Log p Tot Rep Int`= LogPVal))
  print("Appending data to hits")
  wellKeys<-c("marker_symbol","Well","PlateID","Infection")
  outputDf<-dfhits %>% left_join(df1, by = "marker_symbol") %>% left_join(df2, by = wellKeys) %>%
    left_join(df3, by = wellKeys) %>% left_join(df4, by = wellKeys) %>%
    left_join(df5, by = wellKeys) %>% left_join(df6, by = wellKeys)
  return(outputDf)
  }

#Populations are passed as a named list (All, Infected, Reporting) and bound by
#name, with column prefixes All_ / Inf_ / Rep_. The list names are spelled out
#because `Inf` is a reserved numeric constant in R.
CombinePopulationsCellNum<-function(populations, strain){
  missing <- setdiff(c("All","Infected","Reporting"), names(populations))
  if (length(missing))
    stop("CombinePopulationsCellNum(): missing population(s): ", paste(missing, collapse = ", "))
  PrefixPopulation<-function(df, prefix){
    df %>% filter(Vector =="Library") %>% filter(Strain == strain) %>%
      select(marker_symbol,Well,Strain, Infection, ScaledMeanCellNumber) %>%
      rename_with(~ paste0(prefix,"_", .), -c(marker_symbol,Well, Strain))
  }
  zMeanAllPops<- plyr::join_all(list(PrefixPopulation(populations$Reporting,"Rep"),
                                     PrefixPopulation(populations$Infected,"Inf"),
                                     PrefixPopulation(populations$All,"All")))
  return(zMeanAllPops)
}

GenerateReporterHitsList<-function(dfname, threshold, strain){
  print("Pulling Data")
  print("All cells")
  listAllCells<-GetDataLists(dfname, "")
  print("Getting hits ")
  hitsAllCells<-GetHitList(listAllCells$ZList, listAllCells$VList, strain, filter = dfname, threshold)
  print("Infected cells")
  listInfCells<-GetDataLists(dfname, "bug0.5")
  hitsInfCells<-GetHitList(listInfCells$ZList, listInfCells$VList, strain, filter = paste0(dfname,"bug0.5"), threshold)
  print("Reporter cells")
  listRepCells<-GetDataLists(dfname, "rep0.5")
  hitsRepCells<-GetHitList(listRepCells$ZList, listRepCells$VList, strain, filter = paste0(dfname, "rep0.5"), threshold)
  #Hits by cell number in reporter population
  print("Cell number hits")
  cellNumCombined<-CombinePopulationsCellNum(
    list(All = listAllCells$ZList$ZscoreMeanImage,
         Infected = listInfCells$ZList$ZscoreMeanImage,
         Reporting = listRepCells$ZList$ZscoreMeanImage), strain)
  cellNumRepHits<-cellNumCombined %>%
    filter(All_ScaledMeanCellNumber> -2, Inf_ScaledMeanCellNumber> -2, Rep_ScaledMeanCellNumber< -2) %>%
    group_by(marker_symbol) %>% mutate(HitRate = n()) %>% filter(HitRate==2) %>% pull(marker_symbol) %>% unique()
  cellNumRepHitsList<-list( as.character(cellNumRepHits))
  names(cellNumRepHitsList) <- c(paste("Z score rep cell num diff", strain,dfname))

  listOfHits<-c(hitsAllCells,hitsInfCells,hitsRepCells,cellNumRepHitsList)
  print("Calculating overlaps")
  vennHitsDf<-VennListToDf(listOfHits)
  print("Appending data for reporter population")#adding only the data for reporter population
  hitsInContext<-AppendRepDataToHits(strain, listRepCells$ZList,listRepCells$VList,vennHitsDf%>% filter(OverlappingCount>3))

  return(list("NaiveList" = listOfHits, "VennHitsDf" = vennHitsDf, "TopHitsData"=hitsInContext))
}

GenerateReporterHitsList_ReporterOnly<-function(dfname, threshold, strain, overlapThreshold){
  print("Pulling Data")
  print("All cells")
  listAllCells<-GetDataLists(dfname, "")
  print("Infected cells")
  listInfCells<-GetDataLists(dfname, "bug0.5")
  print("Reporter cells")
  listRepCells<-GetDataLists(dfname, "rep0.5")
  hitsRepCells<-GetHitList(listRepCells$ZList, listRepCells$VList, strain, filter = paste0(dfname, "rep0.5"), threshold)
  #Hits by cell number in reporter population
  print("Cell number hits")
  cellNumCombined<-CombinePopulationsCellNum(
    list(All = listAllCells$ZList$ZscoreMeanImage,
         Infected = listInfCells$ZList$ZscoreMeanImage,
         Reporting = listRepCells$ZList$ZscoreMeanImage), strain)
  cellNumRepHits<-cellNumCombined %>%
    filter(All_ScaledMeanCellNumber> -2, Inf_ScaledMeanCellNumber> -2, Rep_ScaledMeanCellNumber< -2) %>%
    group_by(marker_symbol) %>% mutate(HitRate = n()) %>% filter(HitRate==2) %>% pull(marker_symbol) %>% unique()
  cellNumRepHitsList<-list( as.character(cellNumRepHits))
  names(cellNumRepHitsList) <- c(paste("Z score rep cell num diff", strain,dfname))

  listOfHits<-c(hitsRepCells,cellNumRepHitsList)
  print("Calculating overlaps")
  vennHitsDf<-VennListToDf(listOfHits)
  print("Appending data for reporter population")#adding only the data for reporter population
  hitsInContext<-AppendRepDataToHits(strain, listRepCells$ZList,listRepCells$VList,vennHitsDf%>%
                                       filter(OverlappingCount>overlapThreshold))

  return(list("NaiveList" = listOfHits, "VennHitsDf" = vennHitsDf, "TopHitsData"=hitsInContext))
}

## Reporter hits across all cell populations, z-score threshold 1.5 ####
repinCarta50HitsPlrgA1.5<-GenerateReporterHitsList("inCarta50", 1.5, "PlrgA")
repinCarta50HitsPatl1.5<-GenerateReporterHitsList("inCarta50", 1.5, "Patl")

save(repinCarta50HitsPlrgA1.5,repinCarta50HitsPatl1.5,
     file=paste0(rObjectsPath,"ReporterHitsAllDataSets.RData"))

write.csv(repinCarta50HitsPlrgA1.5$TopHitsData,
          file=paste0(finalDataPath,"Reporter/Top hits z<1.5 PlrgA min 50.csv"), row.names=FALSE)

write.csv(repinCarta50HitsPatl1.5$TopHitsData,
          file=paste0(finalDataPath,"Reporter/Top hits z<1.5 Patl min 50.csv"), row.names=FALSE)

## Reporter hits restricted to the reporter-positive population ####
##These are the objects consumed by PaperFigures.qmd.
##Per-strain overlapThreshold: PlrgA = 2, Patl = 1.
repinCarta50HitsPlrgA1.5_ReporterOnly<-GenerateReporterHitsList_ReporterOnly("inCarta50", 1.5, "PlrgA",2)
repinCarta50HitsPatl1.5_ReporterOnly<-GenerateReporterHitsList_ReporterOnly("inCarta50", 1.5, "Patl", 1)

save(repinCarta50HitsPlrgA1.5_ReporterOnly,repinCarta50HitsPatl1.5_ReporterOnly,
     file=paste0(rObjectsPath,"ReporterHitsReporterDataSets.RData"))

write.csv(repinCarta50HitsPlrgA1.5_ReporterOnly$TopHitsData,
          file=paste0(finalDataPath,"Reporter/Reporter only Top hits z<1.5 PlrgA min 50.csv"), row.names=FALSE)

write.csv(repinCarta50HitsPatl1.5_ReporterOnly$TopHitsData,
          file=paste0(finalDataPath,"Reporter/Reporter only Top hits z<1.5 Patl min 50.csv"), row.names=FALSE)

# =============================================================================
# SECTION 4 - Per-gene mean z-score datasets
# One data point per gene: the well-level z-scores from the three min-50
# populations are joined side by side, then averaged across the four wells that
# share a gene. Zscore50CellMeanDfbyGene is the object PaperFigures.qmd rebuilds
# for the manuscript scatter plots.
# =============================================================================
inCarta50datasets<-c("inCarta50bug0.5","inCarta50rep0.5","inCarta50")

zscore50CellMeanList<-map(inCarta50datasets, getColumnsfromDf,"ZscoreCellMean", rObjectsPath,
                          ScaledMeanBurden,ScaledSumBurden, ScaledMeanTotRepInt, ScaledMeanRepInt, ScaledCellCount)
zscore50CellMeanDf<- plyr::join_all(zscore50CellMeanList)
zscore50CellMeanDf$Well<-as.factor(zscore50CellMeanDf$Well)

write.csv(zscore50CellMeanDf,file=paste0(finalDataPath,"Analysis datasets/All data 50 cells min.csv"), row.names=FALSE)

#Now only for the datasets that make sense for burden:
zscore50CellMeanListBurden<-purrr::map(inCarta50datasets, getColumnsfromDf,"ZscoreCellMean", rObjectsPath,
                                ScaledMeanBurden,ScaledSumBurden,ScaledCellCount)
zscore50CellMeanDfBurden<- plyr::join_all(zscore50CellMeanListBurden)
zscore50CellMeanDfBurden$Well<-as.factor(zscore50CellMeanDfBurden$Well)

write.csv(zscore50CellMeanDfBurden,file=paste0(finalDataPath,"Analysis datasets/All data 50 cells min by gene burden only.csv"), row.names=FALSE)

#Mean by gene: four wells per gene (two gRNAs x two strains)
Zscore50CellMeanDfbyGene<-zscore50CellMeanDf %>%
  group_by(marker_symbol) %>%
  summarise(dplyr::across(where(is.numeric), list(mean = mean, sd = sd)))

saveRDS(Zscore50CellMeanDfbyGene,
        file.path(finalDataPath, "Analysis datasets", "Zscore50CellMeanDfbyGene.rds"))
