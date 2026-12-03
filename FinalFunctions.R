#Input Data####
ReadFile<-function(sampleName, path){
  fullSampleCode<-list.files(path = paste0(path,"/",sampleName), full.names = F)
  fullMainFolder<-list.files(path = paste0(path,"/",sampleName), full.names = T)
  cellData<- read_csv(paste0(fullMainFolder[[1]], "/",fullSampleCode,"_Mac expanded_ObjectData.csv"), show_col_types = F)
  cellData$`Plate ID`<-sampleName
  print(paste0("Now reading ", sampleName))
  cellData<-cellData %>% mutate(colCorrected = if_else(nchar(Column)==1,sprintf("%02d",Column), as.character(Column) )) %>%
    tidyr::unite(Well, c("Row", "colCorrected"), sep = '', remove = T)
  cellData<-cellData[-c(2,4,6,7,9,10,11)] #remove irrelevant columns
  colnames(cellData)<-c("PlateID","Well","Position","ID","MacArea","MacMeanInt","MacMaxInt","MacX", "MacY", 
                        "RepMacAreaRatio","RepCount","RepSumArea","RepMeanArea", "NormTotIntRep", "RepTotIntensity", "RepX", "RepY", "RepCorr",
                        "BacMacAreaRatio","BugCount","BugSumArea","BugMeanArea", "NormTotIntBug", "BugTotIntensity", "BugX", "BugY", "BacCorr")
  cellData[is.na(cellData)] <-  0#Replace NA for 0
  cellData<-cellData %>% mutate(plate = parse_number(as.character(PlateID)),Strain = sub("^([[:alpha:]]*).*", "\\1", PlateID))
  return(cellData)
}

#Name the control wells
CleanPlateKey<-function(PlateKey){
  MasterKeyGenes<-PlateKey[c(2,3,4,7,8,18)]
  MasterKeyGenes<-MasterKeyGenes %>% tidyr::unite(Well, c("384well row", "384well col"), sep = '', remove = T)
  MasterKeyGenes$marker_symbol <- ifelse(MasterKeyGenes$Well%in%c("O17","O18","O19"),#this is in case there is a gene in those wells
                                         "WtControl",MasterKeyGenes$marker_symbol)
  MasterKeyGenes$marker_symbol <- ifelse(MasterKeyGenes$Well%in%c("O20","O21","O22"), "lytS::TnControl",MasterKeyGenes$marker_symbol)
  MasterKeyGenes$marker_symbol <- ifelse(MasterKeyGenes$Well%in%c("O23","O24"), "UninfControl",MasterKeyGenes$marker_symbol)
  return(MasterKeyGenes)
}

#this adds Reporter per bacteria area and count, adds gene names, infection and vector, removes non control omits, creates cell ID
NameWells<-function(df,masterKeyGenes){ 
  labeledData<-left_join(df, masterKeyGenes, by= c("plate", "Well"))#add gene names
  
  labeledData<-labeledData %>% mutate(Vector = if_else(marker_symbol%in%c("WtControl","lytS::TnControl","UninfControl"), "Scrambled", "Library"))
  NonControlOMITs<-labeledData %>% filter(Vector=="Library", marker_symbol=="OMIT")
  labeledData <- anti_join(labeledData, NonControlOMITs)
  labeledData$`QC pass/fail`[labeledData$Vector=="Scrambled"]<-"PASS"
  labeledData<-labeledData %>% filter(`QC pass/fail`=="PASS")%>% select(-`QC pass/fail`)
  labeledData<-labeledData %>% filter(!is.na(marker_symbol))
  labeledData<-labeledData %>% mutate(Infection = if_else(marker_symbol=="lytS::TnControl", "lyts::Tn PlrgA",
                                                          if_else(Strain=="PlrgA", "WT PlrgA", "WT Patl")))
  labeledData$Infection[labeledData$marker_symbol=="UninfControl"]<-"Uninfected"
  
  labeledData$marker_symbol<-as.factor(labeledData$marker_symbol)
  labeledData$Infection<-as.factor(labeledData$Infection)
  labeledData$Vector <- factor(labeledData$Vector, levels = c("Scrambled", "Library"))
  labeledData$PlateID<-as.factor(labeledData$PlateID)
  labeledData$Strain<-as.factor(labeledData$Strain)
  
  labeledData<-labeledData %>% tidyr::unite(CellID, c("PlateID", "Well", "Position","ID" ), sep = '_', remove = F)
  labeledData<-labeledData %>% mutate(BugIntensity = NormTotIntBug,RepIntensity = NormTotIntRep)
  return(labeledData)
}

#QC and Biology Assignments####
#Filter to minimum cells per image
CellnumFilter<-function(df,numOfCells){
  df<-df %>% group_by(Well,Position, PlateID) %>% 
    mutate(CellsPerImage= n()) %>% ungroup()
  DataFilterCells <- df %>% filter(CellsPerImage>numOfCells) #filter according to number of cells
  #create summary data frame to count images left per gene 
  DataFilterCellsSummary<-DataFilterCells %>% group_by(Well,Position,marker_symbol, PlateID, Infection) %>% 
    summarise(CellsPerImage= n()) %>% ungroup() %>% 
    group_by(marker_symbol, PlateID) %>% 
    mutate(MeanCellsPerImage= mean(CellsPerImage), SECellsPerImage = std.error(CellsPerImage))%>% ungroup()
  
  #now count the images left per gene, and remove any gene that has less than 3 images
  countIms<-DataFilterCellsSummary %>% group_by (PlateID,marker_symbol)%>% summarise(ImageCount=n())
  IDfiltermean<-countIms %>% filter(ImageCount<3) %>% pull(marker_symbol)#identify genes with less than 3 images
  DataFilterMeanCells<-DataFilterCells %>% filter(!marker_symbol%in%c(IDfiltermean))#create dataframe  identified genes
  DataFilterMeanCells<-DataFilterMeanCells %>%mutate(ReporterPerBugCount = RepCount/BugCount,ReporterPerBugArea = RepSumArea/BugSumArea)
  return(DataFilterMeanCells)
}
CellZscoreFilter<-function(df){
  dfZscoreMean<-df %>% group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain) %>% #grouping all cells by well
    mutate(CellsCounted = n()) %>% ungroup() %>%
    group_by(PlateID) %>% #now the mean values per plate for the scaling
    mutate(MeanCellsPerWellByPlate = mean(CellsCounted),SDRCellsPerWellByPlate = sd(CellsCounted)) %>% 
    ungroup() %>% 
    mutate(CellZscore = (CellsCounted-MeanCellsPerWellByPlate)/SDRCellsPerWellByPlate) %>% filter(CellZscore >= -2)
  return(dfZscoreMean)
}

#Remove noise in bacteria and clear noise reporter noise
GetInfectedDf<-function(df){
  infectedDf<-df %>% dplyr::filter(BugMeanArea>0.5)
  infectedDf$RepMeanArea[infectedDf$RepMeanArea<0.5] <- 0
  infectedDf$RepCount[infectedDf$RepMeanArea<0.5] <- 0
  infectedDf$NormTotIntRep[infectedDf$RepMeanArea<0.5] <- 0
  infectedDf$RepTotIntensity[infectedDf$RepMeanArea<0.5] <- 0
  infectedDf<-infectedDf%>%dplyr::mutate(ReporterPerBugCount = RepCount/BugCount,ReporterPerBugArea = RepSumArea/BugSumArea)
  return(infectedDf)
}

#Remove noise in reporter and clear bacteria noise
GetReportingDf<-function(df){
  reportingDf<-df %>% dplyr::filter(RepMeanArea>0.5)
  reportingDf$BugMeanArea[reportingDf$BugMeanArea<0.5] <- 0
  reportingDf$BugCount[reportingDf$BugMeanArea<0.5] <- 0
  reportingDf$NormTotIntBug[reportingDf$BugMeanArea<0.5] <- 0
  reportingDf$BugTotIntensity[reportingDf$BugMeanArea<0.5] <- 0
  reportingDf<-reportingDf%>%dplyr::mutate(ReporterPerBugCount = RepCount/BugCount,ReporterPerBugArea = RepSumArea/BugSumArea)
  return(reportingDf)
}

#Calculations####
#Centering and normalizing
scale2 <- function(x, na.rm = FALSE) (x - mean(x, na.rm = na.rm)) / sd(x, na.rm)#this is borrowed from https://dplyr.tidyverse.org/reference/mutate_all.html

#Z score using the mean
GetZscoreMean<-function(df){
  dfZscoreMean<-df %>% group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain) %>% #grouping all cells by well
    summarise(MeanRepIntensity = mean(RepIntensity), SDRep = SD(RepIntensity),SERep = std.error(RepIntensity), 
              MeanRepTotIntensity = mean(RepTotIntensity), SDTotRep = SD(RepTotIntensity),SETotRep = std.error(RepTotIntensity), 
              MeanBurden = mean(BugSumArea), SDBurden = SD(BugSumArea), SEBurden = std.error(BugSumArea),
              SumBurden = sum(BugSumArea), 
              CellsCounted = n()) %>%
    ungroup() %>% group_by(PlateID) %>% #now the mean values per plate for the scaling
    mutate(MeanRepIntByPlate = mean(MeanRepIntensity),SDRepIntByPlate = sd(MeanRepIntensity), 
           MeanTotRepIntByPlate = mean(MeanRepTotIntensity),SDTotRepIntByPlate = sd(MeanRepTotIntensity), 
           MeanBurdenByPlate = mean(MeanBurden), SDMeanBurden = SD(MeanBurden),
           MeanSumBurden = mean(SumBurden), SDSumBurden = SD(SumBurden),
           MeanCellCountByPlate = mean(CellsCounted), SDCellCountByPlate = sd(CellsCounted)) %>% 
    ungroup() %>% 
    mutate(ScaledMeanRepInt = (MeanRepIntensity-MeanRepIntByPlate)/SDRepIntByPlate, 
           ScaledSDRepInt =SDRep/SDRepIntByPlate,ScaledSERepInt =SERep/SDRepIntByPlate,
           ScaledMeanTotRepInt = (MeanRepTotIntensity-MeanTotRepIntByPlate)/SDTotRepIntByPlate, 
           ScaledSDTotRepInt =SDTotRep/SDTotRepIntByPlate,ScaledSETotRepInt =SETotRep/SDTotRepIntByPlate,
           ScaledSumBurden = (SumBurden-MeanSumBurden)/SDSumBurden, 
           ScaledMeanBurden = (MeanBurden-MeanBurdenByPlate)/SDMeanBurden, 
           ScaledSEBurden = SEBurden/SDMeanBurden,
           ScaledCellCount = (CellsCounted-MeanCellCountByPlate)/SDCellCountByPlate, 
           )%>%  
    mutate(across(c(MeanRepIntensity, MeanRepTotIntensity, MeanBurden,SumBurden, CellsCounted), 
                  list(GlobalZ = scale2)))
  #also thinking about adding infection rate and stuff
  return(dfZscoreMean)
}
##Z score with median
GetZscoreMedian<-function(df){
  dfZscoreMedian<-df %>% group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain) %>% 
    summarise(MedianRepIntensity = median(RepIntensity), 
              MedianRepTotIntensity = median(RepTotIntensity),
              MedianBurden = median(BugSumArea),
              SumBurden = sum(BugSumArea), 
              CellsCounted = n()) %>% 
    ungroup() %>% group_by(PlateID) %>% 
    mutate(MeanRepIntByPlate = mean(MedianRepIntensity),SDRepIntByPlate = sd(MedianRepIntensity),
           MeanTotRepIntByPlate = mean(MedianRepTotIntensity),SDRepTotIntByPlate = sd(MedianRepTotIntensity),
           MeanBurdenByPlate = mean(MedianBurden), SDMeanBurden = sd(MedianBurden), 
           MeanSumBurden = mean(SumBurden), SDSumBurden = sd(SumBurden))%>% 
    ungroup() %>% 
    mutate(ScaledMeanRepInt = (MedianRepIntensity-MeanRepIntByPlate)/SDRepIntByPlate, 
           ScaledMeanTotRepInt = (MedianRepTotIntensity-MeanTotRepIntByPlate)/SDRepTotIntByPlate, 
           ScaledMeanBurden = (MedianBurden-MeanBurdenByPlate)/SDMeanBurden,
           ScaledSumBurden = (SumBurden-MeanSumBurden)/SDSumBurden) %>% 
    mutate(across(c(MedianRepIntensity, MedianRepTotIntensity, MedianBurden,SumBurden, CellsCounted), 
                  list(GlobalZ = scale2)))
  return(dfZscoreMedian)
}
#Log2FC with median
GetLog2FCMedian<-function (df,ControlList){
  ####This is not the ideal way of doing it, I haven't figured out an elegant way of adding a column with the mean of just the control wells, so I am calculating the median for all wells, then creating another df with the control wells, getting the mean, and then merging
  ##Calculate metrics per well for all wells, in this case, the median  
  medianMetrics<-df  %>%  group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain) %>% 
    summarise(MedianRepIntensity = median(RepIntensity), 
              MedianRepTotIntensity = median(RepTotIntensity),
              MedianBurden = median(BugSumArea),
              SumBurden = sum(BugSumArea), 
              CellsCounted = n()) %>% ungroup() 
  #Select only the control wells and get the mean value of the medians
  expWellsDf<-medianMetrics%>% filter(Well%in%ControlList) %>% group_by(PlateID) %>% 
    summarise(ExpRepInt = mean(MedianRepIntensity),
              ExpRepTotInt = mean(MedianRepTotIntensity),
              ExpBurden = mean(MedianBurden))
  
  #Merge with the experimental data
  dfLog2FC<-merge(medianMetrics, expWellsDf, by = "PlateID") %>% 
    mutate(FCrepInt=MedianRepIntensity/ExpRepInt,
           FCrepTotInt=MedianRepTotIntensity/ExpRepTotInt,
           FCburden=MedianBurden/ExpBurden) %>% 
    mutate(Log2FCrepInt= log2(FCrepInt),
           Log2FCrepTotInt = log2(FCrepTotInt),
           Log2FCburden= log2(FCburden))
  return(dfLog2FC)
}

GetZscoreMeanImageSum<-function(df){
  dfZscoreMeanImage<-df %>% group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain, Position) %>% #add all the signal across each image
    summarise(ImageRepInt = sum(RepTotIntensity), ImageRepArea = sum(RepSumArea), #total reporter intensity and area per image
              ImageBugInt = sum(BugTotIntensity), ImageBugArea = sum(BugSumArea), #total bug intensity and area per image
              CellsCounted = n()) %>% ungroup() %>% 
    group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain,) %>% #cells per image
    summarise(
      #mean reporter intensity and area per well 
      MeanImageRepInt = mean(ImageRepInt), SDImageRepInt = SD(ImageRepInt),SEImageRepInt = std.error(ImageRepInt),
      MeanImageRepArea = mean(ImageRepArea), SDImageRepArea = SD(ImageRepArea),SEImageRepArea = std.error(ImageRepArea),
      #mean bug intensity and area per well 
      MeanImageBugInt = mean(ImageBugInt), SDImageBugInt = SD(ImageBugInt), SEImageBugInt = std.error(ImageBugInt),
      MeanImageBugArea = mean(ImageBugArea), SDImageBugArea = SD(ImageBugArea), SEImageBugArea = std.error(ImageBugArea),
      MeanCellsperImage = mean(CellsCounted)) %>%
    ungroup() %>% group_by(PlateID) %>% #now the mean values per plate for the scaling
    
    mutate( #this is the mean of means by plate
      MeanRepIntByPlate = mean(MeanImageRepInt),SDRepIntByPlate = sd(MeanImageRepInt),
      MeanRepAreaByPlate = mean(MeanImageRepArea),SDRepAreaByPlate = sd(MeanImageRepArea), 
      
      MeanBugIntByPlate = mean(MeanImageBugInt),SDBugIntByPlate = sd(MeanImageBugInt),
      MeanBugAreaByPlate = mean(MeanImageBugArea),SDBugAreaByPlate = sd(MeanImageBugArea), 
      
      MeanCellsperPlate = mean(MeanCellsperImage),SDCellsperPlate = sd(MeanCellsperImage)) %>% ungroup() %>% 
    mutate(#Calculate z score
      ScaledMeanRepInt = (MeanImageRepInt-MeanRepIntByPlate)/SDRepIntByPlate, #z score
      ScaledSDRepInt =SDImageRepInt/SDRepIntByPlate,ScaledSERepInt =SEImageRepInt/SDRepIntByPlate,#Noise in z score
      
      ScaledMeanRepArea = (MeanImageRepArea-MeanRepAreaByPlate)/SDRepAreaByPlate, #z score
      ScaledSDRepArea =SDImageRepArea/SDRepAreaByPlate,ScaledSERepArea =SEImageRepArea/SDRepAreaByPlate,#Noise in z score
      
      ScaledMeanBugInt = (MeanImageBugInt-MeanBugIntByPlate)/SDBugIntByPlate, #z score
      ScaledSDBugInt =SDImageBugInt/SDBugIntByPlate,ScaledSEBugInt =SEImageBugInt/SDBugIntByPlate,#Noise in z score
      
      ScaledMeanBugArea = (MeanImageBugArea-MeanBugAreaByPlate)/SDBugAreaByPlate, #z score
      ScaledSDBugArea =SDImageBugArea/SDBugAreaByPlate,ScaledSEBugArea =SEImageBugArea/SDBugAreaByPlate,#Noise in z score
      #Cells counted
      ScaledMeanCellNumber = (MeanCellsperImage-MeanCellsperPlate)/SDCellsperPlate) %>% ungroup() %>% 
    #add a global z score
    mutate(across(c(MeanImageRepInt,MeanImageRepArea,MeanImageBugInt,MeanImageBugArea,MeanCellsperImage), 
                  list(GlobalZ = scale2)))
  
  return(dfZscoreMeanImage)
}
GetZscoreMeanImageSumNorm<-function(df){
  dfZscoreMeanImage<-df %>% group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain, Position) %>% #add all the signal across each image
    summarise(ImageRepInt = sum(RepTotIntensity), ImageRepArea = sum(RepSumArea), #total reporter intensity and area per image
              ImageBugInt = sum(BugTotIntensity), ImageBugArea = sum(BugSumArea), #total bug intensity and area per image
              CellsCounted = n()) %>% ungroup() %>% 
    #divide by number of cells to normalize signal
    mutate(ImageRepIntNorm = ImageRepInt/CellsCounted, ImageRepAreaNorm = ImageRepArea/CellsCounted, #total reporter intensity and area per image
           ImageBugIntNorm = ImageBugInt/CellsCounted, ImageBugAreaNorm = ImageBugArea/CellsCounted)%>%  #total bug intensity and area per image
    group_by(marker_symbol,Well,Infection,Vector, PlateID, Strain) %>% #cells per image
    summarise(
      #mean reporter intensity and area per well 
      MeanImageRepInt = mean(ImageRepIntNorm), SDImageRepInt = SD(ImageRepIntNorm),SEImageRepInt = std.error(ImageRepIntNorm),
      MeanImageRepArea = mean(ImageRepAreaNorm), SDImageRepArea = SD(ImageRepAreaNorm),SEImageRepArea = std.error(ImageRepAreaNorm),
      #mean bug intensity and area per well 
      MeanImageBugInt = mean(ImageBugIntNorm), SDImageBugInt = SD(ImageBugIntNorm), SEImageBugInt = std.error(ImageBugIntNorm),
      MeanImageBugArea = mean(ImageBugAreaNorm), SDImageBugArea = SD(ImageBugAreaNorm), SEImageBugArea = std.error(ImageBugAreaNorm),
      MeanCellsperImage = mean(CellsCounted)) %>%
    ungroup() %>% group_by(PlateID) %>% #now the mean values per plate for the scaling
    
    mutate( #this is the mean of means by plate
      MeanRepIntByPlate = mean(MeanImageRepInt),SDRepIntByPlate = sd(MeanImageRepInt),
      MeanRepAreaByPlate = mean(MeanImageRepArea),SDRepAreaByPlate = sd(MeanImageRepArea), 
      
      MeanBugIntByPlate = mean(MeanImageBugInt),SDBugIntByPlate = sd(MeanImageBugInt),
      MeanBugAreaByPlate = mean(MeanImageBugArea),SDBugAreaByPlate = sd(MeanImageBugArea), 
      
      MeanCellsperPlate = mean(MeanCellsperImage),SDCellsperPlate = sd(MeanCellsperImage)) %>% ungroup() %>% 
    mutate(#Calculate z score
      ScaledMeanRepInt = (MeanImageRepInt-MeanRepIntByPlate)/SDRepIntByPlate, #z score
      ScaledSDRepInt =SDImageRepInt/SDRepIntByPlate,ScaledSERepInt =SEImageRepInt/SDRepIntByPlate,#Noise in z score
      
      ScaledMeanRepArea = (MeanImageRepArea-MeanRepAreaByPlate)/SDRepAreaByPlate, #z score
      ScaledSDRepArea =SDImageRepArea/SDRepAreaByPlate,ScaledSERepArea =SEImageRepArea/SDRepAreaByPlate,#Noise in z score
      
      ScaledMeanBugInt = (MeanImageBugInt-MeanBugIntByPlate)/SDBugIntByPlate, #z score
      ScaledSDBugInt =SDImageBugInt/SDBugIntByPlate,ScaledSEBugInt =SEImageBugInt/SDBugIntByPlate,#Noise in z score
      
      ScaledMeanBugArea = (MeanImageBugArea-MeanBugAreaByPlate)/SDBugAreaByPlate, #z score
      ScaledSDBugArea =SDImageBugArea/SDBugAreaByPlate,ScaledSEBugArea =SEImageBugArea/SDBugAreaByPlate,#Noise in z score
      #Cells counted
      ScaledMeanCellNumber = (MeanCellsperImage-MeanCellsperPlate)/SDCellsperPlate) %>% ungroup() %>% 
    #add a global z score
    mutate(across(c(MeanImageRepInt,MeanImageRepArea,MeanImageBugInt,MeanImageBugArea,MeanCellsperImage), 
                  list(GlobalZ = scale2))) #z score
  
  return(dfZscoreMeanImage)
}


#P value calculations

#Functions to get adjustment and synthesis#####
GetControlFDR<-function(df, controlType){
  contPvals<-df  %>% group_by(ExpWell, Plate, Strain, PlateNumber) %>% 
    summarise(FisherP = fisher(Pval)$p, StoufferP =stouffer(Pval)$p, BinomtestP = binomtest(Pval)$p,TippettP= tippett(Pval)$p,InvchisqP =invchisq(Pval)$p, BonferroniP = bonferroni(Pval)$p, MedianP = median(Pval)) %>% mutate(ControlType = controlType)
  
  #Separate by strain and adjust for multiple comparisons
  contFDRPlrgA<-contPvals %>% ungroup()%>% filter(Strain=="PlrgA") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj)
  contFDRPatl<-contPvals %>% ungroup() %>% filter(Strain=="Patl") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj)
  contFDRAll<-bind_rows(contFDRPlrgA,contFDRPatl)    
  return(contFDRAll) 
}
GetControlFDRRev<-function(df, controlType){
  contPvals<-df  %>% group_by(ControlWell, Plate, Strain, PlateNumber) %>% 
    summarise(FisherP = fisher(Pval)$p, StoufferP =stouffer(Pval)$p, BinomtestP = binomtest(Pval)$p,TippettP= tippett(Pval)$p,InvchisqP =invchisq(Pval)$p, BonferroniP = bonferroni(Pval)$p, MedianP = median(Pval)) %>% mutate(ControlType = controlType)
  
  #Separate by strain and adjust for multiple comparisons
  contFDRPlrgA<-contPvals %>% ungroup()%>% filter(Strain=="PlrgA") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj)
  contFDRPatl<-contPvals %>% ungroup() %>% filter(Strain=="Patl") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj)
  contFDRAll<-bind_rows(contFDRPlrgA,contFDRPatl)
  return(contFDRAll) 
}

#This is without synthesizing, but only picking the unique comparisons, "A vs. B" "B vs.C" and "A vs. C"
GetControlFDR2<-function(df, controlType){
  contPvals<-df  %>% group_by(Plate, Strain, PlateNumber) %>% filter((ExpWell=="O18"&ControlWell=="O17") |(ExpWell=="O19"&ControlWell=="O17")|(ExpWell=="O18"&ControlWell=="O19")) %>% mutate(ControlType = controlType)
  
  #Separate by strain and adjust for multiple comparisons
  contFDRPlrgA<-contPvals %>% ungroup()%>% filter(Strain=="PlrgA") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj)
  contFDRPatl<-contPvals %>% ungroup() %>% filter(Strain=="Patl") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj)
  contFDRAll<-bind_rows(contFDRPlrgA,contFDRPatl)    
  return(contFDRAll) 
}





#P value synthesis and Volcano assembly ####
#Migrated verbatim from MainFunctions.R on 2026-07-24 so the hit-identification
#pipeline (AllDataQC.Rmd, GenerateData.R) no longer depends on the deprecated
#MainFunctions.R. Functions copied (call chains): PvalsDf2 -> GetPlatePvalsExpControl
#-> CompareControltoAllExp -> WilcoxPval; PvalsDf2Control -> GetPlatePvalsControlControl
#-> CompareControltoControl -> WilcoxPval; plus GetFDR and GetVolcanoExpDf.
#Second iteration p-value Strategy functions ###### 

##Experimental wells against control wells
WilcoxPval<-function(a,b, metric){
  expWell<-unique(a$Well)
  expVal<-a[[metric]]
  controlWell<-unique(b$Well)
  controlVal<-b[[metric]]
  pVal<-wilcox.test(controlVal,expVal)$p.value
  return(list(ExpWell=expWell, ControlWell =controlWell,Pval = pVal))
}
CompareControltoAllExp<-function(controlWell, expDf, metric){#compare control well to list of experimentals and output vector of p values
  expList<-expDf %>% group_by(Well) %>% group_split()
  pvalsVector<-lapply(expList, WilcoxPval,controlWell, metric)
  return(bind_rows(pvalsVector))
}
GetPlatePvalsExpControl<-function(plateDf, metric, ControlWellsList){
  controlList<-plateDf %>% filter(Well%in%ControlWellsList) %>%group_by(Well) %>% group_split()
  dfExp<-plateDf %>% filter(Vector == "Library")
  listOutput<-lapply(controlList,CompareControltoAllExp,dfExp, metric)
  outputDf<-bind_rows(listOutput) %>% mutate(Plate = unique(plateDf$PlateID), 
                                             Strain = unique(plateDf$Strain), PlateNumber = unique(plateDf$plate))
  outputDf$Plate<-as.factor(outputDf$Plate)
  outputDf$Strain<-as.factor(outputDf$Strain)
  outputDf$ExpWell<-as.factor(outputDf$ExpWell)
  outputDf$ControlWell<-as.factor(outputDf$ControlWell)
  return(outputDf)
}
PvalsDf2<-function(df,metric, ControlWellList){
  allDataList<-df%>% group_by(PlateID) %>% group_split()#create list by plateName
  pValsData <- lapply(allDataList, GetPlatePvalsExpControl, metric,ControlWellList )%>% bind_rows()
  pValsData[is.na(pValsData)] <-  1#Replace NA for 0
  return(pValsData)
}

GetFDR<-function(df){
  #Synthesize using all strategies
  pValsSynth<-df  %>% group_by(ExpWell, Plate, Strain, PlateNumber) %>% 
    summarise(FisherP = fisher(Pval)$p, StoufferP =stouffer(Pval)$p, BinomtestP = binomtest(Pval)$p,TippettP= tippett(Pval)$p,InvchisqP =invchisq(Pval)$p, BonferroniP = bonferroni(Pval)$p, MedianP = median(Pval))
  #Adjust for multiple comparisons
  ## Separate by strain since mutate_if doesn't allow groupings
  repPvalsSynthPlrgA<-pValsSynth %>% ungroup()%>% filter(Strain=="PlrgA") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj)
  repPvalsSynthPatl<-pValsSynth %>% ungroup() %>% filter(Strain=="Patl") %>% mutate_if(is.numeric, list(adj =~p.adjust(.,method = "BH"))) %>% dplyr::select(-PlateNumber_adj) 
  
  FDRdf<-bind_rows(repPvalsSynthPlrgA,repPvalsSynthPatl)
  return(FDRdf)
}

##Experimental wells among each other####
CompareControltoControl<-function(controlWell, controlDf, metric){#compare control well to list of other control wells
  ControlList<-controlDf %>%filter(!Well == unique(controlWell$Well)) %>%  group_by(Well) %>% group_split()#Create list without control well
  pvalsVector<-lapply(ControlList, WilcoxPval,controlWell, metric)
  return(bind_rows(pvalsVector))
}

GetPlatePvalsControlControl<-function(plateDf, metric, ControlWellsList,ControlWellsList2){
  controlList<-plateDf %>% filter(Well%in%ControlWellsList) %>%group_by(Well) %>% group_split()
  controlDf2<-plateDf %>% filter(Well%in%ControlWellsList2)
  listOutput<-lapply(controlList,CompareControltoControl,controlDf2, metric)
  outputDf<-bind_rows(listOutput) %>% mutate(Plate = unique(plateDf$PlateID), 
                                             Strain = unique(plateDf$Strain), 
                                             PlateNumber = unique(plateDf$plate))
  outputDf$Plate<-as.factor(outputDf$Plate)
  outputDf$Strain<-as.factor(outputDf$Strain)
  outputDf$ExpWell<-as.factor(outputDf$ExpWell)
  outputDf$ControlWell<-as.factor(outputDf$ControlWell)
  return(outputDf)
}

PvalsDf2Control<-function(df,metric, ControlWellList1,ControlWellList2){
  allDataList<-df%>% group_by(PlateID) %>% group_split()#create list by plateName
  pValsData <- lapply(allDataList, GetPlatePvalsControlControl, metric,ControlWellList1,ControlWellList2)%>% bind_rows()
  pValsData[is.na(pValsData)] <-  1#Replace NA for 0
  return(pValsData)
}

#Volcano plot functions####

GetVolcanoExpDf<-function(MetricDf,FDRExpDf, FDRcontrolDf){
  FDRdf2<-FDRExpDf %>% dplyr::select(c(1,2,3,4,18)) %>% mutate(LogPVal = -(log10(MedianP_adj)))
  colnames(FDRdf2)[which(names(FDRdf2) == "Plate")] <- "PlateID"
  colnames(FDRdf2)[which(names(FDRdf2) == "ExpWell")] <- "Well"#this is because the wells are named differently
  volcanoDfExp<-merge(FDRdf2, MetricDf, by = c("Well","PlateID", "Strain"))#This adds the name of the genes to the wells
  
  NegContFDR<-FDRcontrolDf %>% dplyr::select(c(1,2,3,4,19)) %>% mutate(LogPVal = -(log10(MedianP_adj)))
  colnames(NegContFDR)[which(names(NegContFDR) == "Plate")] <- "PlateID"
  colnames(NegContFDR)[which(names(NegContFDR) == "ExpWell")] <- "Well"#this is because the wells are named differently
  volcanoDfControl<-merge(NegContFDR, MetricDf, by = c("Well","PlateID", "Strain"))#This adds the name of the genes to the wells
  
  volcanoDf<-bind_rows(volcanoDfExp,volcanoDfControl)
  return(volcanoDf)
}


# =============================================================================
# I/O helpers
# Added 2026-08-05 during cleanup for publication. These are plumbing only -
# they change how objects are read off disk, not how anything is calculated.
#
# WHY THESE EXIST
#   .RData preserves the *object* name, which is independent of the *file* name.
#   Every zScoreLists<dataset>.RData contains an object called `zScoreLists`,
#   and every volcanoLists<dataset>.RData one called `volcanoLists`, for all
#   datasets. Dataset identity is therefore carried only by the filename.
#   The original scripts resolved the loaded object with
#   `load(...); eval(parse(text = dfname))`, which assumes the object name
#   equals the filename stem. Where that assumption failed, `eval()` did not
#   error - it fell through to the global environment and could silently
#   return an unrelated object of the same name.
#   LoadObject() removes the assumption entirely: it loads into a scratch
#   environment and returns whatever single object the file contains.
# =============================================================================

LoadObject<-function(path){
  e <- new.env()
  load(path, envir = e)
  nm <- ls(e)
  if (length(nm) != 1L)
    stop("Expected exactly one object in ", path, "; found: ", paste(nm, collapse = ", "))
  e[[nm]]
}

#Multi-object variant, for the bundled hit collections
#(BurdenHitsAllDataSets.RData, ReporterHits*.RData) which hold several objects.
LoadObjects<-function(path){
  e <- new.env()
  load(path, envir = e)
  as.list(e)
}

#Pull selected columns from one member of a saved zScoreLists object and prefix
#them with the dataset name, so several datasets can be joined side by side.
#Migrated here 2026-08-05: it was defined identically in both
#FollowUpDataCleaning.Rmd (line 291) and PaperFigures.qmd (line 56), and is
#credited in the former to PCAallData.Rmd. Body unchanged except that the
#object is now obtained via LoadObject() instead of load() + implicit name.
getColumnsfromDf<-function(dataset,dfname,rObjectsPath, ...){
  zScoreLists<-LoadObject(paste0(rObjectsPath,"zScoreLists",dataset,".RData"))
  output<-zScoreLists[[dfname]] %>% dplyr::select(marker_symbol,Well,PlateID, Strain,...)%>%
    rename_with(~ paste0(dataset,"_", .), -c(marker_symbol,Well, Strain,PlateID))
}
