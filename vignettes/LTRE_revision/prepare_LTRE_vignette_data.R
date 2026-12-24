## Prepare data for the LTRE revision vignette
## Run from the repository root on the completed fix_LTRE branch.
## Does not refit the IPM, change the working tree's source files, or overwrite model fits.
## Outputs aggregated demographic contributions and diagnostic data, not full posterior fits.

library(coda)
library(dplyr)
library(tidyr)
library(reshape2)
library(matrixStats)
library(stringr)

## Settings
Amax <- 5
minYear <- 1997
CI <- 0.95
out.dir <- "LTRE_vignette_data"
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

## Set to TRUE to reuse paramSamples already extracted for 1997-2024
## (only if from the final versions of processPosteriorSamples and extractParamSamples).
reuse2024 <- FALSE
run2019 <- TRUE
run2024 <- TRUE
exportFixed <- TRUE
## Optional additional runs beyond the minimum inputs needed for the vignette
exportAllCurrent <- FALSE
exportFixed2019 <- FALSE
## The intermediate immigration comparison from 22/23 Dec used the older reference
## conditions. Read those two functions from the verified commit, without checking it out.
exportHistorical <- TRUE
historical.commit <- "d07b932b19cb347091a502572d1b2eb8e313feb6"

## Source current functions in a private environment
fun <- new.env()
## Production LTRE functions save RDS outputs automatically. Suppress only these
## automatic writes in the private evaluation environments; CSV outputs below remain.
fun$saveRDS <- function(...) invisible(NULL)
for(f in c("processPosteriorSamples", "extractParamSamples", "calculateSensitivities",
           "runLTRE_randomDesign", "runLTRE_fixedDesign", "runLTRE_fixedDesign_allYears",
           "checkLTRE_randomDesign", "checkLTRE_fixedDesign")){
  sys.source(file.path("R", paste0(f, ".R")), envir = fun)
}
stopifnot("HazardRates" %in% names(formals(fun$calculateSensitivities)),
          "returnSamples" %in% names(formals(fun$checkLTRE_randomDesign)),
          identical(formals(fun$runLTRE_randomDesign)$Immigration, "perCapita"))

writeData <- function(x, name){
  write.csv(x, file.path(out.dir, paste0(name, ".csv")), row.names = FALSE)
}

## Historical comparison functions, isolated from the current workspace
if(exportHistorical){
  old <- new.env()
  old$saveRDS <- function(...) invisible(NULL)
  for(f in c("calculateSensitivities", "runLTRE_randomDesign")){
    cmd <- paste0(historical.commit, ":R/", f, ".R")
    code <- system2("git", c("show", cmd), stdout = TRUE, stderr = TRUE)
    if(!is.null(attr(code, "status"))){stop(paste("Cannot retrieve", cmd))}
    eval(parse(text = code), envir = old)
  }
}

## Group contributions within each posterior draw (NOT by adding posterior medians)
groupRandom <- function(x, Immigration, PopStructure){
  cont <- x$contList$cont
  imm.param <- switch(Immigration, absolute = "Imm", perCapita = "immPC",
                      perRecruit = if("immPR" %in% names(cont)){"immPR"}else{"immR"})
  res <- data.frame(Harvest = cont$mH_sum, Natural = cont$mO_sum,
                     Annual_mortality = cont$mH_sum + cont$mO_sum,
                     Pregnancy = cont$Psi_sum, Fetus = cont$rho_sum,
                     Denning = cont$m0, Immigration = cont[[imm.param]])
  if(PopStructure){res$Structure <- cont$n_sum}else{res$Population_size <- cont$N_sum}
  if("N_tot" %in% names(cont)){res$Population_size <- cont$N_tot}
  res$Draw <- seq_len(nrow(res))
  return(res)
}

runRandom <- function(p, Immigration, PopStructure, engine = fun){
  Tmax <- ncol(p$t$N_tot)
  args <- list(paramSamples = p, Amax = Amax, CI = CI, Immigration = Immigration)
  if("HazardRates" %in% names(formals(engine$calculateSensitivities))){
    args$HazardRates <- TRUE
  }
  s <- do.call(engine$calculateSensitivities, args)
  engine$runLTRE_randomDesign(paramSamples = p, sensitivities = s,
                              Amax = Amax, Tmax = Tmax, HazardRates = TRUE,
                              PopStructure = PopStructure, CI = CI, Immigration = Immigration)
}

## Run using the final checks. For historical draws, the checks reconstruct the same
## demographic projections independently; the old results are not silently recalculated.
exportRandom <- function(x, p, label, Immigration, PopStructure){
  Tmax <- ncol(p$t$N_tot)
  d <- fun$checkLTRE_randomDesign(LTRE_results = x, paramSamples = p,
                                  Amax = Amax, Tmax = Tmax, CI = CI,
                                  returnSamples = TRUE)
  writeData(d$var.summary, paste0(label, "_variance_summary"))
  writeData(d$ratio.summary, paste0(label, "_ratio_summary"))
  writeData(d$cor.summary, paste0(label, "_cor_summary"))
  correlations <- d$samples$correlations
  names(correlations) <- paste0("cor_", names(correlations))
  writeData(cbind(Draw = seq_len(nrow(d$samples$variance)), d$samples$variance,
                  d$samples$ratios, correlations),
            paste0(label, "_diagnostics"))
  writeData(groupRandom(x, Immigration, PopStructure), paste0(label, "_contributions"))
}

## Independent projection for the historical comparison (uses only current extracted samples)
exportHistoricalRandom <- function(p, label, Immigration, PopStructure){
  q <- p
  ## The historical commit used immR in place of immPR. Do not change the current objects.
  for(k in c("t", "t_mean")){
    names(q[[k]])[names(q[[k]]) == "immPR"] <- "immR"
  }
  x <- runRandom(q, Immigration, PopStructure, engine = old)
  ## Support historical spelling in the archived contributions; restore it for the checks.
  x$Immigration <- Immigration
  exportRandom(x, p, label, Immigration, PopStructure)
}

## Reconstruct the published random-design figure from the archived LTRE results.
## The original fitted RDS and LTRE workspace were not interchangeable.
old.file <- "Results_original/AF_LTRE_Random.RData"
if(file.exists(old.file)){
  e <- new.env()
  load(old.file, envir = e)
  h <- e$contH.all
  stopifnot(!is.null(h))
  old.cont <- data.frame(
    Annual_mortality = rowSums(h[, c("cont_mHj", "cont_mOj", "cont_mHa", "cont_mOa")]),
    Denning = h[, "cont_m0"],
    Pregnancy = rowSums(h[, paste0("cont_Psi", 2:5)]),
    Fetus = rowSums(h[, paste0("cont_rho", 2:5)]),
    Population_size = rowSums(h[, paste0("cont_N_", 1:5)]),
    Immigration = h[, "cont_Imm"])
  writeData(old.cont, "legacy_random_contributions")
}else{message("Original random LTRE workspace not found. Skipping archival violin data.")}

## Original fixed design: only if the saved original results are available
old.fixed <- "Results_original/AF_LTRE_Fixed.RData"
if(file.exists(old.fixed)){
  e <- new.env()
  load(old.fixed, envir = e)
  h <- as.data.frame(e$results)
  stopifnot(nrow(h) > 0, all(c("t1", "t2") %in% names(h)))
  old.cont <- data.frame(
    Year = minYear + h$t2 - 1,
    Annual_mortality = rowSums(h[, c("cont_mHj", "cont_mOj", "cont_mHa", "cont_mOa")]),
    Denning = h[, "cont_m0"],
    Pregnancy = rowSums(h[, paste0("cont_Psi", 2:5)]),
    Fetus = rowSums(h[, paste0("cont_rho", 2:5)]),
    Population_size = rowSums(h[, paste0("cont_N_", 1:5)]),
    Immigration = h$cont_Imm)
  old.sum <- old.cont %>% group_by(Year) %>%
    summarise(across(everything(), median), .groups = "drop")
  writeData(old.sum, "legacy_fixed_contributions")
}else{message("Original fixed LTRE workspace not found. Supply the original plot/PDF if available.")}

## Export only the requested time periods and options
for(maxYear in c(2024, 2019)){
  if(maxYear == 2024 && !run2024 || maxYear == 2019 && !run2019){next}
  Tmax <- maxYear - minYear + 1
  if(maxYear == 2024 && reuse2024){
    p <- get("paramSamples", envir = .GlobalEnv)
  }else{
    IPM.out <- readRDS(paste0("ArcticFoxIPM_newSetup_COATData_t", maxYear, ".rds"))
    post.data <- fun$processPosteriorSamples(MCMC.samples = IPM.out,
                                             Amax = Amax, Tmax = Tmax, minYear = minYear)
    p <- fun$extractParamSamples(sampleMat = post.data$sampleMat, Amax = Amax, Tmax = Tmax)
    rm(IPM.out, post.data)
    gc()
  }
  stopifnot(ncol(p$t$N_tot) == Tmax, all(c("immPC", "immPR", "Imm") %in% names(p$t)))
  options <- if(maxYear == 2024){
    data.frame(Run = c("absolute", "perCapita", "perRecruit"),
                Immigration = c("absolute", "perCapita", "perRecruit"), PopStructure = TRUE)
  }else{
    data.frame(Run = c("A", "B", "C"), Immigration = c("absolute", "absolute", "perCapita"),
                PopStructure = c(FALSE, TRUE, TRUE))
  }

  for(i in seq_len(nrow(options))){
    opt <- options[i, ]
    label <- paste0(maxYear, "_", opt$Run)
    if(exportAllCurrent || (maxYear == 2024 && opt$Run == "perCapita")){
      message("Current: ", label)
      x <- runRandom(p, opt$Immigration, opt$PopStructure)
      exportRandom(x, p, label, opt$Immigration, opt$PopStructure)
      rm(x)
      gc()
    }
    if(exportHistorical){
      message("Historical reference: ", label)
      tryCatch(exportHistoricalRandom(p, paste0("historical_", label), opt$Immigration, opt$PopStructure),
               error = function(e) warning("Historical export failed for ", label, ": ", conditionMessage(e)))
      gc()
    }
  }

  if(exportFixed && (maxYear == 2024 || exportFixed2019)){
    message("Fixed design: ", maxYear)
    x <- fun$runLTRE_fixedDesign_allYears(paramSamples = p, Amax = Amax, Tmax = Tmax,
                                         HazardRates = TRUE, PopStructure = TRUE,
                                         CI = CI, Immigration = "perCapita")
    d <- fun$checkLTRE_fixedDesign(LTRE_results = x, paramSamples = p,
                                   Amax = Amax, Tmax = Tmax, minYear = minYear, CI = CI)
    for(k in names(d)[sapply(d, is.data.frame)]){writeData(d[[k]], paste0(maxYear, "_fixed_", k))}
    ## Sum age classes within each draw, then summarize
    fixed.sum <- do.call(rbind, lapply(seq_len(Tmax-2), function(t){
      c <- x$contList$cont[[paste0("t", t, "t", t+1)]]
      mat <- cbind(Harvest = c$mH_sum, Natural = c$mO_sum,
                   Annual_mortality = c$mH_sum + c$mO_sum, Denning = c$m0,
                   Pregnancy = c$Psi_sum, Fetus = c$rho_sum,
                   Structure = c$n_sum, Immigration = c$immPC)
      data.frame(Year = minYear + t, as.list(apply(mat, 2, median)))
    }))
    writeData(fixed.sum, paste0(maxYear, "_fixed_contributions"))
    rm(x, d)
  }
  rm(p)
  gc()
}

## Record the version used to prepare the inputs; no source files are modified
writeLines(system2("git", c("rev-parse", "HEAD"), stdout = TRUE),
           file.path(out.dir, "export_commit.txt"))
writeLines(if(exportHistorical) historical.commit else "Not requested",
           file.path(out.dir, "historical_commit.txt"))
capture.output(sessionInfo(), file = file.path(out.dir, "export_sessionInfo.txt"))
message("Completed. Send the LTRE_vignette_data folder as a zip archive.")
