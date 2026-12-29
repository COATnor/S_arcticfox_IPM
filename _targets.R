## Load packages required to define the pipeline
library(targets)
library(nimble)

options(tibble.width = Inf)


## Source all functions in "R" folder
sourceDir <- function(path, trace = TRUE, ...) {
  for (nm in list.files(path, pattern = "[.][RrSsQq]$")) {
    if(trace) cat(nm,":")
    source(file.path(path, nm), ...)
    if(trace) cat("\n")
  }
}
sourceDir('R')


#-----------------------------#
# Workflow and model settings #
#-----------------------------#

## Seed
mySeed <- 23

## Test run vs. full run
#testRun <- TRUE # Runs a test with only 50 MCMC iterations for model fitting
testRun <- FALSE # Runs the full MCMC (settings specified in setupModel())

## General parameters
Amax <- 5 # Number of age classes
minYear <- 1997 # First year to consider
maxYear <- 2024 # Last year to consider
Tmax <- maxYear - minYear + 1 # Number of years
area_selection <- "Advent-/Sassendalen" # Areas to consider in analyses

## Dataset names, versions, and directories
carcass.dataset.name <- "s_arcticfox_carcass_examination"
carcass.dataset.version <- 1

denSurvey.dataset.name <- "s_arcticfox_reproduction_svalbard"
denSurvey.dataset.version <- 2

cmrr.dataset.name <- "s_arcticfox_capturerecapture"
cmrr.dataset.version <- 1

reindeer.dataset.name <- "s_ungulates_carcasses_adventdalen_summer"
reindeer.dataset.version <- 6

goose.dataset.name <- "s_geese_nest_nestfate_pinkfootedgoose"
goose.dataset.version <- 1

seaIce.data.path <- "Data/Sea_ice_coverage_Svalbard_foxes_habitat_1997-2024/Areal_combined_1997-01-01_2024-06-19.csv"

## Credentials for accessing the COAT database
COAT_key <- Sys.getenv("COAT_API")


# Lognormal vs. truncated normal distribution for yearly # immigrants
#logN_Imm <- TRUE
logN_Imm <- FALSE


## Prior information
maxPups <- 16 # Maximum number of pups per litter
uLim.N <- 400 # Upper limit for age-specific initial population size
uLim.Imm <- 400 # Upper limit for number of immigrants/year
nrDens_unknown <- 4 # Expected number of unknown/unmonitored dens (defined by expert elicitation)


## Model fitting output
# Include the final study year in the filename and avoid overwriting full fits with test runs
model.out.file <- paste0("ArcticFoxIPM_newSetup_COATData_t", maxYear,
                         ifelse(testRun, "_testRun", ""), ".rds")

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


## Define credible interval for derivative results
CI <- 0.95

## Toggles for sensitivity/LTRE analyses
HazardRates <- TRUE
PopStructure <- TRUE
Immigration <- "perCapita" # "perCapita", "absolute", "perRecruit"


## Generate plotting directory if not available
if(!dir.exists("Plots")){
  dir.create("Plots")
}


#-------------------#
# Workflow pipeline #
#-------------------#

## Set target-specific options such as packages.
tar_option_set(packages = c("tidyverse", "nimble", "reshape2", "remotes", "ckanr",
                            "purrr", "dplyr", "ggplot2", "patchwork", "coda"),
               format = "qs",
               memory = "transient",
               garbage_collection = TRUE,
               seed = mySeed)


## Download COAT data and return the path to the locally stored datafile
downloadData_COAT_file <- function(COAT_key, COAT_module, COATdataset.name, COATdataset.version){
  downloadData_COAT(COAT_key = COAT_key,
                     COAT_module = COAT_module,
                     COATdataset.name = COATdataset.name,
                     COATdataset.version = COATdataset.version)
  return(paste0("Data/COATdb_local/", COATdataset.name, "_v", COATdataset.version, ".rds"))
}


## Define Targets List
list(
  
  # Download raw arctic fox carcass data from COAT database
  tar_target(
    carcass.data.file,
    downloadData_COAT_file(COAT_key = COAT_key,
                           COAT_module = "arctic-fox-module",
                           COATdataset.name = carcass.dataset.name,
                           COATdataset.version = carcass.dataset.version),
    format = "file"
  ),

  tar_target(
    carcass.data.raw,
    readRDS(carcass.data.file)
  ),

  # Reformat arctic fox carcass data
  tar_target(
    carcass.data,
    reformatData_carcass(Amax = Amax,
                         minYear = minYear,
                         maxYear = maxYear,
                         area_selection = area_selection,
                         carcass.data.raw = carcass.data.raw)
  ),

  # Extract age-at-harvest data
  tar_target(
    AaH.data,
    list(C = carcass.data$AaH.mat,
         pLoc = carcass.data$pLoc,
         pAgeSex = carcass.data$pAgeSex)
  ),

  # Extract reproduction data
  tar_target(
    rep.data,
    list(P1 = carcass.data$P1.data,
         P2 = carcass.data$P2.data)
  ),

  # Download mark-recapture recovery data from COAT database
  tar_target(
    cmrr.data.file,
    downloadData_COAT_file(COAT_key = COAT_key,
                           COAT_module = "arctic-fox-module",
                           COATdataset.name = cmrr.dataset.name,
                           COATdataset.version = cmrr.dataset.version),
    format = "file"
  ),

  tar_target(
    cmrr.data.raw,
    readRDS(cmrr.data.file)
  ),

  # Reformat mark-recapture recovery data
  tar_target(
    cmrr.data,
    reformatData_cmrr(cmrr.data.raw = cmrr.data.raw,
                       minYear = minYear, maxYear = maxYear,
                       area_selection = area_selection)
  ),

  # Download den survey data from COAT database
  tar_target(
    denS.data.file,
    downloadData_COAT_file(COAT_key = COAT_key,
                           COAT_module = "arctic-fox-module",
                           COATdataset.name = denSurvey.dataset.name,
                           COATdataset.version = denSurvey.dataset.version),
    format = "file"
  ),

  tar_target(
    denS.data.raw,
    readRDS(denS.data.file)
  ),

  # Reformat den survey data
  tar_target(
    denS.data,
    wrangleData_denS(denS.data.raw = denS.data.raw,
                     minYear = minYear,
                     maxYear = maxYear)
  ),

  # Download raw reindeer carcass data from COAT database
  tar_target(
    reindeer.data.file,
    downloadData_COAT_file(COAT_key = COAT_key,
                           COAT_module = "ungulate-module",
                           COATdataset.name = reindeer.dataset.name,
                           COATdataset.version = reindeer.dataset.version),
    format = "file"
  ),

  tar_target(
    reindeer.data.raw,
    readRDS(reindeer.data.file)
  ),

  # Reformat reindeer carcass data
  tar_target(
    reindeer.data,
    reformatData_reindeerCov(reindeer.data.raw = reindeer.data.raw)
  ),

  # Download raw goose reproduction data from COAT database
  tar_target(
    goose.data.file,
    downloadData_COAT_file(COAT_key = COAT_key,
                           COAT_module = "goose-module",
                           COATdataset.name = goose.dataset.name,
                           COATdataset.version = goose.dataset.version),
    format = "file"
  ),

  tar_target(
    goose.data.raw,
    readRDS(goose.data.file)
  ),

  # Reformat goose reproduction data
  tar_target(
    goose.data,
    reformatData_gooseCov(goose.data.raw = goose.data.raw)
  ),

  # Load and reformat sea ice data
  tar_target(
    seaIce.data.file,
    seaIce.data.path,
    format = "file"
  ),

  tar_target(
    seaIce.data.raw,
    readr::read_csv(seaIce.data.file)
  ),

  tar_target(
    seaIce.data,
    reformatData_seaIceCov(seaIce.data.raw = seaIce.data.raw)
  ),

  # Define hunting period covariate
  tar_target(
    HPeriod.data,
    data.frame(Year = minYear:maxYear) %>%
      dplyr::mutate(HPeriod = ifelse(Year < 2009, 0, 1))
  ),

  # Collate conceptual year information
  tar_target(
    YearInfo,
    collate_yearInfo(minYear = minYear,
                     Tmax = Tmax)
  ),

  # Collate prior information
  tar_target(
    info.priors,
    list(maxPups = maxPups,
         uLim.N = uLim.N,
         uLim.Imm = uLim.Imm,
         nrDens_unknown = nrDens_unknown)
  ),

  # Write model code
  tar_target(
    arcticfox.code,
    writeCode_arcticfoxIPM()
  ),

  # Assemble model input data
  tar_target(
    input.data,
    assemble_inputData(Amax = Amax,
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
                       save = FALSE)
  ),

  # Save model input data as .rds
  tar_target(
    input.data.saveRDS,
    {
      saveRDS(input.data, file = "inputData_formatted.rds")
      "inputData_formatted.rds"
    },
    format = "file"
  ),

  # Set up model
  tar_target(
    model.setup,
    setupModel(modelCode = arcticfox.code,
               nim.data = input.data$IPM.data,
               nim.constants = input.data$IPM.constants,
               z_inits = cmrr.data$BinitsCH,
               minN1 = c(100, 50, 50, 50, 50),
               maxN1 = rep(uLim.N, Amax),
               minImm = 25,
               maxImm = 50,
               testRun = testRun,
               ipmRun = TRUE,
               initVals.seed = mySeed)
  ),

  # Run model
  tar_target(
    IPM.out,
    nimbleMCMC(code = model.setup$modelCode,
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
  ),

  # Save model output as .rds
  tar_target(
    IPM.out.saveRDS,
    {
      saveRDS(IPM.out, file = model.out.file)
      model.out.file
    },
    format = "file"
  ),

  # Plot MCMC traces
  tar_target(
    tracePlots,
    {
      MCMCvis::MCMCtrace(IPM.out, pdf = TRUE, open_pdf = FALSE,
                        filename = "MCMCtrace")
      "MCMCtrace.pdf"
    },
    format = "file"
  ),

  # Process posterior samples
  tar_target(
    post.data,
    processPosteriorSamples(MCMC.samples = IPM.out,
                             Amax = Amax,
                             Tmax = Tmax,
                             minYear = minYear)
  ),

  # Plot basic IPM results
  tar_target(
    basePlots,
    plotIPM_basicOutputs(post.data = post.data,
                         nim.data = input.data$IPM.data,
                         nim.constants = input.data$IPM.constants,
                         Amax = Amax, 
                         Tmax = Tmax, 
                         minYear = minYear),
    format = "file"
  ),

  # Plot vital rate - covariate relationships
  tar_target(
    covariatePlots,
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
                             cov.labels = cov.labels),
    format = "file"
  ),

  # Plot age effects on reproductive parameters
  tar_target(
    agePlots,
    plotIPM_ageEffects(MCMC.samples = IPM.out,
                       nim.data = input.data$IPM.data,
                       nim.constants = input.data$IPM.constants,
                       Amax = Amax),
    format = "file"
  ),

  # Extract parameter samples for further analyses
  tar_target(
    paramSamples,
    extractParamSamples(sampleMat = post.data$sampleMat,
                        Amax = Amax,
                        Tmax = Tmax)
  ),

  # Calculate sensitivities and elasticities
  tar_target(
    sensitivities,
    calculateSensitivities(paramSamples = paramSamples,
                           Amax = Amax,
                           CI = CI,
                           Immigration = Immigration,
                           HazardRates = HazardRates)
  ),

  # Plot sensitivities and elasticities
  tar_target(
    sensitivityPlots,
    plotSensitivities(sensitivities = sensitivities,
                      Amax = Amax,
                      PopStructure = PopStructure,
                      CI = CI),
    format = "file"
  ),

  # Run random design transient LTRE analysis
  tar_target(
    randomLTRE,
    runLTRE_randomDesign(paramSamples = paramSamples,
                         sensitivities = sensitivities,
                         Amax = Amax, Tmax = Tmax,
                         HazardRates = HazardRates,
                         PopStructure = PopStructure,
                         CI = CI, Immigration = Immigration)
  ),

  # Plot results from random design transient LTRE
  tar_target(
    LTREPlots.random,
    plotLTRE_randomDesign(LTRE_results = randomLTRE,
                          Amax = Amax,
                          HazardRates = HazardRates,
                          PopStructure = PopStructure),
    format = "file"
  ),

  # Check approximation quality of random design LTRE
  tar_target(
    randomLTRE.check,
    checkLTRE_randomDesign(LTRE_results = randomLTRE,
                           paramSamples = paramSamples,
                           Amax = Amax,
                           Tmax = Tmax,
                           CI = CI)
  ),

  # Summarize temporal variance and covariance contributions
  tar_target(
    varCont,
    summarizeLTRE_variance(LTRE_results = randomLTRE,
                           paramSamples = paramSamples,
                           sensitivities = sensitivities,
                           Amax = Amax,
                           CI = CI,
                           save = FALSE)
  ),

  # Save temporal variance and covariance contributions
  tar_target(
    varCont.file,
    {
      filename <- paste0("VarEst_VS_LTRECont", ifelse(Immigration == "perRecruit", "", paste0("_", Immigration)), ".csv")
      write.csv(varCont, filename, row.names = FALSE)
      filename
    },
    format = "file"
  ),

  # Run fixed design transient LTRE analysis
  tar_target(
    fixedLTRE,
    runLTRE_fixedDesign_allYears(paramSamples = paramSamples,
                                 Amax = Amax, Tmax = Tmax,
                                 HazardRates = HazardRates,
                                 PopStructure = PopStructure,
                                 CI = CI, Immigration = Immigration)
  ),

  # Plot results from fixed design transient LTRE
  tar_target(
    LTREPlots.fixed,
    plotLTRE_fixedDesign(LTRE_results = fixedLTRE,
                         Amax = Amax, Tmax = Tmax, minYear = minYear,
                         HazardRates = HazardRates,
                         PopStructure = PopStructure),
    format = "file"
  ),

  # Check approximation quality of fixed design LTRE
  tar_target(
    fixedLTRE.check,
    checkLTRE_fixedDesign(LTRE_results = fixedLTRE,
                          paramSamples = paramSamples,
                          Amax = Amax,
                          Tmax = Tmax,
                          minYear = minYear,
                          CI = CI)
  ),

  # Decompose temporal variance in vital rates, and save results and plots
  tar_target(
    varDecomp.files,
    {
      calculateVarianceDecomposition(post.data = post.data,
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
                                     plot = TRUE,
                                     save = TRUE)
      c("VarianceDecomposition.rds",
        "VarianceDecomposition_summary.csv",
        "VarianceDecomposition_diagnostics.csv",
        "Plots/VarianceDecomposition_Violins.pdf")
    },
    format = "file"
  ),

  tar_target(
    varDecomp,
    readRDS(varDecomp.files[1])
  ),

  # Calculate post-hoc parameter correlations, and save results and plots
  tar_target(
    paramCorr.files,
    {
      calculate_ParameterCorrelation(post.data = post.data,
                                     Amax = Amax,
                                     Tmax = Tmax,
                                     RepAgeClass = 2,
                                     CI = CI,
                                     plot = TRUE,
                                     save = TRUE)
      c("ParameterCorrelations.rds",
        "ParameterCorrelations_density.csv",
        "ParameterCorrelations_VRcompensation.csv",
        "Plots/ParamCorr_DensityDependence_Heatmap.pdf",
        "Plots/ParamCorr_DensityDependence_Densities.pdf",
        "Plots/ParamCorr_Compensation_Heatmap.pdf",
        "Plots/ParamCorr_Compensation_Densities.pdf")
    },
    format = "file"
  ),

  tar_target(
    paramCorr,
    readRDS(paramCorr.files[1])
  )
)

# Test by running tar_manifest(fields = all_of("command")) and tar_visnetwork() in the console

# Run workflow using tar_make() in the console

# We can then use tar_read() and tar_load() to inspect and work with results
