library(ggplot2)
library(nimble)
library(reshape2)
library(remotes)
library(ckanr) # Note: dev version needed (> 0.9.)
library(purrr)
library(dplyr)
library(patchwork)
library(coda)

options(tibble.width = Inf)

#**********#
# 0) SETUP #
#**********#

## Set seed for pipeline execution
mySeed <- 23

## Set general parameters
Amax <- 5 # Number of age classes

minYear <- 1997 # First year to consider
maxYear <- 2024 # Last year to consider
Tmax <- maxYear - minYear + 1  # Number of years

area_selection <- "Advent-/Sassendalen" # Areas to consider

## Set COAT dataset names, versions, and directories, and access
carcass.dataset.name <- "s_arcticfox_carcass_examination"
carcass.dataset.version <- 1

denSurvey.dataset.name <- "s_arcticfox_reproduction_svalbard"
denSurvey.dataset.version <- 2

cmrr.dataset.name <- "s_arcticfox_capturerecapture"
cmrr.dataset.version <- 1

reindeer.dataset.name <-"s_ungulates_carcasses_adventdalen_summer"
reindeer.dataset.version <- 6

goose.dataset.name <-"s_geese_nest_nestfate_pinkfootedgoose"
goose.dataset.version <- 1

COAT_key <- Sys.getenv("COAT_API")

## Set filepaths for local datasheets
carcass.data.path <- c("Data/200108_carcass_trap.csv")
denSurvey.data.path <- c("Data/200214_DenSurvey.csv")
cmrr.data.path <- c("Data/SvalbardArcticFox_CaptureRecapture_1984-2016.csv")
#gps.data.path <- c("Data/Survival_GPS.csv")
#gps.metadata.path <- c("Data/Metadata_Survival_GPS.csv")

seaIce.data.path <- c("Data/Sea_ice_coverage_Svalbard_foxes_habitat_1997-2024/Areal_combined_1997-01-01_2024-06-19.csv")


## Source all functions in "R" folder
sourceDir <- function(path, trace = TRUE, ...) {
  for (nm in list.files(path, pattern = "[.][RrSsQq]$")) {
    if(trace) cat(nm,":")
    source(file.path(path, nm), ...)
    if(trace) cat("\n")
  }
}
sourceDir('R')

## Generate plotting directory if not available
if(!dir.exists("Plots")){
  dir.create("Plots")
}

## Test run
testRun <- TRUE 

## IPM vs. independent vital rate model run
ipmRun <- TRUE
#ipmRun <- FALSE

## Set "switches" for running different model versions

## Lognormal vs. truncated normal distribution for yearly # immigrants
# logN_Imm <- TRUE
logN_Imm <- FALSE

#*********************#
# 1) DATA PREPARATION #
#*********************#

# 1a) Load and reformat carcass data
#----------------------------------#

## Download carcass data from COAT data portal
carcass.data.raw <- downloadData_COAT(COAT_key = COAT_key,
                                      COAT_module = "arctic-fox-module",
                                      COATdataset.name = carcass.dataset.name,
                                      COATdataset.version = carcass.dataset.version)

## Reformat carcass data
carcass.data <- reformatData_carcass(Amax = Amax, 
                                     minYear = minYear, 
                                     maxYear = maxYear,
                                     area_selection = area_selection,
                                     carcass.data.raw = carcass.data.raw)


# 1b) Age-at-Harvest data #
#--------------------------------#

## Extract AaH data from processed carcass data
AaH.data <- list(C = carcass.data$AaH.mat,
                 pLoc = carcass.data$pLoc,
                 pAgeSex = carcass.data$pAgeSex)



# 1c) Reproduction data #
#-----------------------#

## Extract reproduction data from processed carcass data
rep.data <- list(P1 = carcass.data$P1.data,
                 P2 = carcass.data$P2.data)


# 1d) Mark-recapture recovery data #
#----------------------------------#

# Download den survey from COAT data portal
cmrr.data.raw <- downloadData_COAT(COAT_key = COAT_key,
                                   COAT_module = "arctic-fox-module",
                                   COATdataset.name = cmrr.dataset.name,
                                   COATdataset.version = cmrr.dataset.version)

## Prepare CMRR data
cmrr.data <- reformatData_cmrr(cmrr.data.raw = cmrr.data.raw,
                               minYear = minYear, maxYear = maxYear,
                               area_selection = area_selection)


# 1e) Den survey data #
#---------------------#

# Download den survey from COAT data portal
denS.data.raw <- downloadData_COAT(COAT_key = COAT_key,
                                   COAT_module = "arctic-fox-module",
                                   COATdataset.name = denSurvey.dataset.name,
                                   COATdataset.version = denSurvey.dataset.version)
## Prepare den survey data
denS.data <- wrangleData_denS(denS.data.raw = denS.data.raw ,
                              minYear = minYear,
                              maxYear = maxYear)


# 1f) GPS collar survival data #
#------------------------------#

## Load GPS collar data
# gps.data <- readr::read_csv(gps.data.path)
# gps.metadata <- readr::read_csv(gps.metadata.path)

# reformatData_gps(gps.data, gps.metadata, 
#                  minYear, nMonths_aggregate = 1,
#                  area_selection)

# 1g) Environmental data #
#------------------------#

## REINDEER CARCASSES

# Download reindeer data from COAT data portal
reindeer.data.raw <- downloadData_COAT(COAT_key = COAT_key,
                                       COAT_module = "ungulate-module",
                                       COATdataset.name = reindeer.dataset.name,
                                       COATdataset.version = reindeer.dataset.version)

## Reformat reindeer data
reindeer.data <- reformatData_reindeerCov(reindeer.data.raw = reindeer.data.raw)


## GOOSE REPRODUCTION

# Download goose data from COAT data portal
goose.data.raw <- downloadData_COAT(COAT_key = COAT_key,
                                    COAT_module = "goose-module",
                                    COATdataset.name = goose.dataset.name,
                                    COATdataset.version = goose.dataset.version)

# Reformat goose data
goose.data <- reformatData_gooseCov(goose.data.raw = goose.data.raw)


## SEA ICE AVAILABILITY

# Load sea ice data from file
seaIce.data.raw <- readr::read_csv(seaIce.data.path)

# Reformat sea ice data
seaIce.data <- reformatData_seaIceCov(seaIce.data.raw = seaIce.data.raw)


## HUNTING PERIOD
HPeriod.data <- data.frame(Year = minYear:maxYear) %>%
  dplyr::mutate(HPeriod = ifelse(Year < 2009, 0, 1))



# 1h) Conceptual year information #
#---------------------------------#

YearInfo <- collate_yearInfo(minYear = minYear,
                             Tmax = Tmax)


#**********************#
# 2) PRIOR INFORMATION #
#**********************#

## Define general parameters for setting model priors
maxPups <- 16 # Maximum number of pups per litter
uLim.N <- 400 # Upper limit for age-specific initial population size
uLim.Imm <- 400 # Upper limit for number of immigrants/year

## Set parameters for defining informative priors
nrDens_unknown <- 4 # Expected number of unknown/unmonitored dens (defined by expert elicitation)

## Collate all prior information
info.priors <- list(maxPups = maxPups,
                    uLim.N = uLim.N,
                    uLim.Imm = uLim.Imm,
                    nrDens_unknown = nrDens_unknown)


#****************#
# 3) MODEL SETUP #
#****************#

# 3a) Write model code #
#----------------------#

if(!ipmRun){
  arcticfox.code <- writeCode_arcticfoxIMs()
}else{
  arcticfox.code <- writeCode_arcticfoxIPM()
}


# 3b) Assemble IPM input data #
#-----------------------------#

input.data <- assemble_inputData(Amax = Amax,
                                 Tmax = Tmax,
                                 minYear = minYear,
                                 AaH.data = AaH.data,
                                 rep.data = rep.data,
                                 cmrr.data = cmrr.data,
                                 denS.data = denS.data,
                                 reindeer.data = reindeer.data,
                                 goose.data = goose.data,
                                 seaIce.data = seaIce.data,
                                 HPeriod.data = HPeriod.data,
                                 info.priors = info.priors,
                                 YearInfo = YearInfo,
                                 logN_Imm = logN_Imm,
                                 save = TRUE)

# ## Load old input data - for comparison
# input.data.old <- readRDS("AF_IPM_Data.rds")
# 
# ## Recode life stage variable 
# lifestage <- ifelse(input.data.old$firstyear == 0, 2, input.data.old$firstyear)
# for(i in 1:nrow(lifestage)){
#   
#   if(input.data.old$first[i] > 1){
#     for(t in 1:(input.data.old$first[i]-1)){
#       lifestage[i, t] <- 0
#     } 
#   }
# }
# 
# ## Assemble nimble data and constants
# IPM.data.old <- list(
#   C = input.data.old$C,
#   y = input.data.old$y.CMR, 
#   P1 = input.data.old$P1,
#   P2 = input.data.old$P2,
#   NoOcc = input.data.old$NoOcc, NoMon=input.data.old$NoMon, 
#   NoPups = input.data.old$NoPups, 
#   RdCarcass = input.data.old$RdCarcass, 
#   GooseRep = input.data.old$GooseJuvProp,
#   #JanJunSeaIceIsfj = input.data.old$JanJunSeaIceIsfj,
#   SeaIceIsfj = input.data.old$JanJunSeaIceIsfj,
#   HPeriod = c(rep(0, 12), rep(1, 11)))
# 
# 
# IPM.constants.old <- list(
#   Amax = input.data.old$A, 
#   Juv = c(1, rep(0, input.data.old$A - 1)),
#   Tmax = input.data.old$Tmax, 
#   TmaxC = input.data.old$TmaxC, 
#   TmaxD = input.data.old$TmaxD,
#   n.occasions = input.data.old$n.occasions, 
#   nind = input.data.old$nind, 
#   first = input.data.old$first, 
#   #firstyear = input.data.old$firstyear, 
#   lifestage = lifestage,
#   X1 = input.data.old$X1,  
#   P1_age = input.data.old$P1_age, 
#   P1_year = input.data.old$P1_year,
#   X2 = input.data.old$X2, 
#   P2_age = input.data.old$P2_age, 
#   P2_year = input.data.old$P2_year,
#   X3 = input.data.old$X3,
#   DS_year = input.data.old$DS_year, 
#   k.Dens = input.data.old$k.Dens,
#   pAgeSex = input.data.old$pAgeSex, 
#   pLoc = input.data.old$pLoc,
#   uLim.N = uLim.N,
#   uLim.Imm = uLim.Imm,
#   maxPups = maxPups,
#   nrDens_unknown = nrDens_unknown,
#   logN_Imm = logN_Imm)
# 
# 
# input.data.old <- list(IPM.data = IPM.data.old,
#                        IPM.constants = IPM.constants.old)




# 3c) Set up for model run (incl. simulating initial values) #
#------------------------------------------------------------#

model.setup <- setupModel(modelCode = arcticfox.code, 
                          nim.data = input.data$IPM.data, 
                          nim.constants = input.data$IPM.constants, 
                          z_inits = cmrr.data$BinitsCH,
                          minN1 = c(100, 50, 50, 50, 50), 
                          maxN1 = rep(uLim.N, Amax), 
                          minImm = 25, 
                          maxImm = 50,
                          testRun = testRun,
                          ipmRun = ipmRun,
                          initVals.seed = mySeed)


####################
# 4) MODEL FITTING #
####################

t1 <- Sys.time()
IPM.out <- nimbleMCMC(code = model.setup$modelCode,
                      data = input.data$IPM.data, 
                      constants = input.data$IPM.constants,
                      inits = model.setup$initVals, 
                      monitors = model.setup$modelParams,
                      nchains = model.setup$mcmcParams$nchains, 
                      niter = model.setup$mcmcParams$niter, 
                      nburnin = model.setup$mcmcParams$nburn, 
                      thin = model.setup$mcmcParams$nthin, 
                      samplesAsCodaMCMC = TRUE, 
                      setSeed = rep(mySeed, model.setup$mcmcParams$nchains))
Sys.time() - t1


saveRDS(IPM.out, file = "ArcticFoxIPM_newSetup_COATData_t2024.rds") 
#saveRDS(IPM.out, file = "ArcticFoxIMs2_newSetup_COATData_t2024.rds") 

MCMCvis::MCMCtrace(IPM.out)


########################
# 5) MODEL COMPARISONS #
########################

## Updated data (COAT database)
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup_ImmT_tNormal2.rds",
                                 "ArcticFoxIPM_newSetup_localData2.rds",
                                 "ArcticFoxIPM_newSetup_COATData.rds"), 
              model.names = c("Original input data", 
                              "Reassembled input data",
                              "Updated input data (COAT)"), 
              plotFolder = "Plots/Comp_InputDataCOAT")

## Updated data (COAT database, until 2024)
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIPM_newSetup_ImmT_tNormal2.rds",
                                 "ArcticFoxIPM_newSetup_COATData_t2019.rds",
                                 "ArcticFoxIPM_newSetup_COATData_t2024.rds"), 
              model.names = c("Original input data", 
                              "COAT data until 2019",
                              "COAT data until 2024"), 
              plotFolder = "Plots/Comp_DataCOAT2024")

## Updated data, independent models (COAT database, until 2024)
compareModels(Amax = Amax, 
              Tmax = Tmax, 
              minYear = minYear, 
              post.filepaths = c("ArcticFoxIMs_newSetup_COATData_t2024.rds",
                                 "ArcticFoxIMs2_newSetup_COATData_t2024.rds",
                                 "ArcticFoxIPM_newSetup_COATData_t2024.rds"), 
              model.names = c("Independent, S0-rho link", 
                              "Independent",
                              "Integrated"), 
              plotFolder = "Plots/Comp_DataCOAT2024_IndepVSIntegr")


###########################################
# 6) IPM RESULTS - STUDY PERIOD ESTIMATES #
###########################################

IPM.out <- readRDS("ArcticFoxIPM_newSetup_COATData_t2024.rds")
input.data <- readRDS("inputData_formatted.rds")


## Process posterior samples
post.data <- processPosteriorSamples(MCMC.samples = IPM.out,
                                     Amax = Amax, 
                                     Tmax = Tmax, 
                                     minYear = minYear)

## Plot basic IPM outputs (vital rate & population size estimates)
plotIPM_basicOutputs(post.data = post.data,
                     nim.data = input.data$IPM.data,
                     nim.constants = input.data$IPM.constants,
                     Amax = Amax, 
                     Tmax = Tmax, 
                     minYear = minYear)

## Specify covariate effects to visualize
cov.names <- c(rep("RdCarcass", 4),
               rep("SeaIceIsfj", 4),
               "GooseRep",
               rep("Year", 4))

slope.names <- c("betaRC.mO", "betaRC.Psi", "betaRC.rho", "betaRC.m0",
                 "betaSI.mO", "betaSI.Psi", "betaSI.rho", "betaSI.m0",
                 "betaG.mO",
                 "betaY.mO", "betaY.Psi", "betaY.rho", "betaY.m0")

cov.labels <- c(RdCarcass = "Number of reindeer carcasses",
                SeaIceIsfj = "Sea ice coverage",
                GooseRep = "Goose nest success proportion",
                Year = "Year")

## Plot covariate relationships
plotIPM_covariateEffects(MCMC.samples = IPM.out,
                         cov.names = cov.names, 
                         slope.names = slope.names,
                         envCov.metadata = input.data$envCov.metadata,
                         Amax = Amax, 
                         Tmax = Tmax, 
                         minYear = minYear,
                         RepAgeClass = 2, 
                         addMean = FALSE,
                         juv.only = "betaG.mO", 
                         cov.labels = cov.labels)

## Plot age effects on reproductive parameters
plotIPM_ageEffects(MCMC.samples = IPM.out,
                   nim.data = input.data$IPM.data,
                   nim.constants = input.data$IPM.constants,
                   Amax = Amax)


#########################
# 7) FOLLOW-UP ANALYSES #
#########################

## Define credible interval for derivative results
CI <- 0.95

## Set sensitivity/LTRE options
HazardRates <- TRUE
PopStructure <- TRUE
Immigration <- "perCapita" # "perCapita", "absolute", "perRecruit"

## Extract parameter samples
paramSamples <- extractParamSamples(sampleMat = post.data$sampleMat,
                                    Amax = Amax, 
                                    Tmax = Tmax)

## Calculate sensitivities and elasticities
sensitivities <- calculateSensitivities(paramSamples = paramSamples,
                                        Amax = Amax, 
                                        CI = CI, 
                                        Immigration = Immigration,
                                        HazardRates = HazardRates)

## Plot sensitivities
plotSensitivities(sensitivities = sensitivities,
                  Amax = Amax, 
                  PopStructure = PopStructure,
                  CI = CI)

## Run random design LTRE
randomLTRE <- runLTRE_randomDesign(paramSamples = paramSamples, 
                                   sensitivities = sensitivities, 
                                   Amax = Amax, 
                                   Tmax = Tmax, 
                                   HazardRates = HazardRates, 
                                   PopStructure = PopStructure,
                                   CI = CI, 
                                   Immigration = Immigration)

## Plot results from random design LTRE
plotLTRE_randomDesign(LTRE_results = randomLTRE,
                      Amax = Amax,
                      HazardRates = HazardRates,
                      PopStructure = PopStructure)

## Check approximation quality of random design LTRE
randomLTRE.check <- checkLTRE_randomDesign(LTRE_results = randomLTRE,
                                           paramSamples = paramSamples,
                                           Amax = Amax, 
                                           Tmax = Tmax, 
                                           CI = CI)

## Optional: Summarize temporal variance and covariance contributions
varCont <- summarizeLTRE_variance(LTRE_results = randomLTRE,
                                  paramSamples = paramSamples,
                                  sensitivities = sensitivities,
                                  Amax = Amax, 
                                  CI = CI, 
                                  save = TRUE)

## Run fixed design LTRE
fixedLTRE <- runLTRE_fixedDesign_allYears(paramSamples = paramSamples, 
                                          Amax = Amax, Tmax = Tmax, 
                                          HazardRates = HazardRates, 
                                          PopStructure = PopStructure,
                                          CI = CI, Immigration = Immigration)

## Plot results from fixed design LTRE
plotLTRE_fixedDesign(LTRE_results = fixedLTRE, 
                     Amax = Amax, Tmax = Tmax, minYear = minYear, 
                     HazardRates = HazardRates, 
                     PopStructure = PopStructure)

## Check approximation quality of fixed design LTRE
fixedLTRE.check <- checkLTRE_fixedDesign(LTRE_results = fixedLTRE,
                                           paramSamples = paramSamples,
                                           Amax = Amax, Tmax = Tmax, minYear = minYear, CI = CI)

## Decompose temporal variance in vital rates
varDecomp <- calculateVarianceDecomposition(post.data = post.data,
                                            nim.data = input.data$IPM.data,
                                            Tmax = Tmax,
                                            cov.names = c(cov.names, "HPeriod"),
                                            slope.names = c(slope.names, "betaHP.mH"),
                                            cov.labels = c(cov.labels[names(cov.labels) != "Year"],
                                                           Year = "Time trend", 
                                                           HPeriod = "Hunting period"),
                                            juv.only = "betaG.mO",
                                            cov.offset = c(betaRC.mO = 1, betaSI.mO = 1),
                                            time.offset = c(mO = -1, mH = -1),
                                            CI = CI, 
                                            plot = TRUE, save = TRUE)

## Calculate post-hoc parameter correlations to check for signs of density dependence & trade-offs
paramCorr <- calculate_ParameterCorrelation(post.data = post.data,
                                            Amax = Amax, 
                                            Tmax = Tmax,
                                            RepAgeClass = 2, 
                                            CI = CI,
                                            plot = TRUE, save = TRUE)
