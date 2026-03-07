### Required packages 
library(MASS)
library(nlme)
library(splines)

#Read geo-located DHS data of infants 6-59 months, with a valid malaria microscopy result linked using GPS to 
#one-month lagged SPEIbase2.9 (https://digital.csic.es/handle/10261/332007)
#one-month lagged ERA5 temperature (https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels-monthly-means?tab=overview)
#Koppen-geiger climate classifications (https://www.gloh2o.org/koppen/)
dhslinked <- read.csv('DHSlinked.csv')

#function to categorise SPEI
categorise_SPEI <- function(spei_column) {
  category <- cut(spei_column, breaks = c(-Inf, -1.28, -0.43, 0.43, 1.28, Inf), 
                  labels = c("severe drought", "moderate drought", "normal conditions", "moderate wetness", "severe wetness"), 
                  include.lowest = TRUE, right = FALSE)
  return(factor(category, levels = c("normal conditions", "moderate wetness", "severe wetness", "moderate drought", "severe drought"), ordered = FALSE))
}

#Categorising each SPEI timescale 
dhslinked$SPEI1Cat <- categorise_SPEI(dhslinked$SPEI1)
dhslinked$SPEI6Cat <- categorise_SPEI(dhslinked$SPEI6)
dhslinked$SPEI12Cat <- categorise_SPEI(dhslinked$SPEI12)

#Set up dataframe to hold model results 
mainresults <- data.frame(
      OR = NA,
      Exposure = rep(c("Moderate Wetness", "Severe Wetness", "Moderate Drought", "Severe Drought"),3),
      SPEI = factor(c((rep("SPEI1",4)), (rep("SPEI6", 4)), (rep("SPEI12", 4))), levels = c("SPEI1", "SPEI6", "SPEI12")),
      LCI = NA,
      UCI = NA
    )

#Generate reasonable starting variables for the model 
startmodel <- glmmPQL(Malaria_Result ~ SPEI1Cat + ns(Month, df=4) + Year + Climate_Zone + ns(Temp, df=3), random= ~1|Country/Cluster, dhslinked, family=binomial(link="log"))
startval <- data.frame(intervals(startmodel, which='fixed')[1])[,2]
    
#Run the model for each SPEI timescale and fill dataframe with results 
for (spei in c("SPEI1", "SPEI6", "SPEI12")){
     print(spei)
     formula <- as.formula(paste0("Malaria_Result ~ ", spei, "Cat + ns(Month, df=4) + Year + Climate_Zone + ns(Temp, df=3)"))
     model <- glmmPQL(formula, random= ~1|Country/Cluster, start=startval, dhslinked, family=binomial(link="log"))
     result <- exp(fixef(model))
     mainresults[mainresults$SPEI == spei,][1,1] <- result[as.character(paste0(spei, "Cat", "moderate wetness"))]
     mainresults[mainresults$SPEI == spei,][2,1] <- result[as.character(paste0(spei, "Cat", "severe wetness"))]
     mainresults[mainresults$SPEI == spei,][3,1] <- result[as.character(paste0(spei, "Cat", "moderate drought"))]
     mainresults[mainresults$SPEI == spei,][4,1] <- result[as.character(paste0(spei, "Cat", "severe drought"))]
        confints <- exp(as.data.frame((intervals(model, which='fixed'))$fixed))
        mainresults[mainresults$SPEI == spei,][1,4] <- confints[as.character(paste0(spei, "Cat", "moderate wetness")),][1]
        mainresults[mainresults$SPEI == spei,][1,5] <- confints[as.character(paste0(spei, "Cat", "moderate wetness")),][3]
        mainresults[mainresults$SPEI == spei,][2,4] <- confints[as.character(paste0(spei, "Cat", "severe wetness")),][1]
        mainresults[mainresults$SPEI == spei,][2,5] <- confints[as.character(paste0(spei, "Cat", "severe wetness")),][3]
        mainresults[mainresults$SPEI == spei,][3,4] <- confints[as.character(paste0(spei, "Cat", "moderate drought")),][1]
        mainresults[mainresults$SPEI == spei,][3,5] <- confints[as.character(paste0(spei, "Cat", "moderate drought")),][3]
        mainresults[mainresults$SPEI == spei,][4,4] <- confints[as.character(paste0(spei, "Cat", "severe drought")),][1]
        mainresults[mainresults$SPEI == spei,][4,5] <- confints[as.character(paste0(spei, "Cat", "severe drought")),][3]
      }
  
#results then plotted using ggplot2   
    
#For stratified results, run the same model stratifying by each level of the vulnerability variable
#e.g. for ITN

#Extract levels of binary ITN variable 
ITNlevels <- unique(dhslinked$ITN_use_binary)

#Set up dataframe to hold model results 
ITNresults <- data.frame(
    OR = NA,
    Exposure = rep(c("Moderate Wetness", "Severe Wetness", "Moderate Drought", "Severe Drought"), length(ITNlevels)),
    ITN_use = factor(rep(ITNlevels, each=4)),
    LCI = NA,
    UCI = NA,
    SPEI =  rep(c('SPEI1', 'SPEI6', 'SPEI12'), each=4*length(ITNlevels)))
    
#Run the model for each SPEI timescale and ITN strata fill dataframe with results 
    for (spei in c("SPEI1", "SPEI6", "SPEI12")){
      print(spei)
      for (itnuse in ITNlevels){
        print(itnuse)
        formula <- as.formula(paste0("Malaria_Result ~ ", spei, "Cat + ns(Month, df=4) + Year + Climate_Zone + ns(Temp, df=3)"))
        model <- glmmPQL(formula, random= ~1|Country/Cluster, start=startval, data=subset(dhslinked, ITN_use_binary == itnuse), family=binomial(link="log"))
        result <- exp(fixef(model))
        ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][1,1] <- result[as.character(paste0(spei, "Cat", "moderate wetness"))]
        ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][2,1] <- result[as.character(paste0(spei, "Cat", "severe wetness"))]
        ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][3,1] <- result[as.character(paste0(spei, "Cat", "moderate drought"))]
        ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][4,1] <- result[as.character(paste0(spei, "Cat", "severe drought"))]
        confints <- exp(as.data.frame((intervals(model, which='fixed'))$fixed))
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][1,4] <- confints[as.character(paste0(spei, "Cat", "moderate wetness")),][1]
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][1,5] <- confints[as.character(paste0(spei, "Cat", "moderate wetness")),][3]
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][2,4] <- confints[as.character(paste0(spei, "Cat", "severe wetness")),][1]
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][2,5] <- confints[as.character(paste0(spei, "Cat", "severe wetness")),][3]
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][3,4] <- confints[as.character(paste0(spei, "Cat", "moderate drought")),][1]
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][3,5] <- confints[as.character(paste0(spei, "Cat", "moderate drought")),][3]
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][4,4] <- confints[as.character(paste0(spei, "Cat", "severe drought")),][1]
          ITNresults[ITNresults$ITN_use == itnuse & ITNresults$SPEI == spei,][4,5] <- confints[as.character(paste0(spei, "Cat", "severe drought")),][3]
        }
    }
    

    
