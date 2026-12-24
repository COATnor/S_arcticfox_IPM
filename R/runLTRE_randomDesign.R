#' Run random design transient life table response experiment (LTRE)
#'
#' @param paramSamples a list of lists containing posterior samples for all vital rates and
#' population-level quantities. The sublist "t" contains time-specific parameters
#' while the sublist "t_mean" contains time-average parameters. 
#' @param sensitivities a list of lists containing posterior samples for transient 
#' sensitivities and elasticities for all vital rate parameters as well as
#' population structure (n) and population sizes per age class (N).
#' @param Amax integer. Number of age classes. 
#' @param Tmax integer. Number of years in analysis. 
#' @param HazardRates logical. If TRUE (default), runs LTRE with respect to mortality 
#' hazard rates. If FALSE, runs LTRE with respect to survival probabilities. 
#' @param PopStructure logical. If TRUE (default), runs LTRE with respect to population 
#' proportions (n). If FALSE, runs LTRE with respect to age-specific population numbers (N).
#' @param Immigration character. Immigration parameterization: perCapita (default), absolute, or perRecruit.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#'
#' @return a list of lists containing results of the LTRE analysis. Object 'contList' 
#' collects posterior distributions for all parameters' LTRE contributions (sublist 'cont'),
#' as well as some auxiliary quantities (variances, co-variances, sublist 'other') as lists.
#' Object 'contData' is a dataframe consisting of posterior distributions for all parameters'
#' LTRE contributions. Object 'contData_summary' contains posterior summaries (medians and 
#' credible intervals, 95\% by default) for the same information. 
#' @export
#'
#' @examples

runLTRE_randomDesign <- function(paramSamples, sensitivities, Amax, Tmax, HazardRates = TRUE, PopStructure = TRUE, CI = 0.95, Immigration = "perCapita"){

  #-------#
  # SETUP #
  #-------#
  
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  Immigration <- match.arg(Immigration, c("perCapita", "absolute", "perRecruit"))
  if(!identical(Immigration, sensitivities$Immigration)){
    stop("Immigration parameterization does not match that of the sensitivities.")
  }
  if(!identical(HazardRates, sensitivities$HazardRates)){
    stop("Mortality reference condition does not match that of the sensitivities.")
  }
  imm.param <- switch(Immigration, perRecruit = "immPR", absolute = "Imm", perCapita = "immPC")
  
  ## Extract number of samples
  nosamples <- length(paramSamples$t_mean$lambda)

  ## List parameters to ignore
  dropParams <- setdiff(c("immPR", "Imm", "immPC"), imm.param)
  if(Immigration != "absolute" || !PopStructure){
    dropParams <- c(dropParams, "N_tot")
  }
  
  if(HazardRates){
    dropParams <- c(dropParams, "S", "S0")
  }else{
    dropParams <- c(dropParams, "mH", "mO", "m0")
  }
  
  if(PopStructure){
    dropParams <- c(dropParams, "N")
  }else{
    dropParams <- c(dropParams, "n")
  }
  
  dropIdx <- which(names(paramSamples$t) %in% dropParams)
  
  paramList <- paramSamples$t[-dropIdx]
  ## Match sensitivities to parameters by name (lambda has no sensitivity)
  sensNames <- paste0("sens_", setdiff(names(paramList), "lambda"))
  if(anyDuplicated(names(paramList)) || anyDuplicated(names(sensitivities$sensitivity$samples)) ||
     !all(sensNames %in% names(sensitivities$sensitivity$samples))){
    stop("Parameter and sensitivity names do not match.")
  }
  sensList <- sensitivities$sensitivity$samples[paste0("sens_", names(paramList))]
  for(param in setdiff(names(paramList), "lambda")){
    sens <- sensList[[paste0("sens_", param)]]
    if(length(dim(paramList[[param]])) == 3){
      if(!identical(dim(sens), c(as.integer(nosamples), as.integer(Amax)))){
        stop(paste("Unexpected sensitivity dimensions for", param))
      }
    }else{
      if(!is.null(dim(sens)) || length(sens) != nosamples){
        stop(paste("Unexpected sensitivity dimensions for", param))
      }
    }
  }
  
  ## Set up list of arrays for storing calculated LTRE contributions
  contList <- list()
  
  for(x in 1:length(paramList)){
    
    if(names(paramList[x]) == "lambda"){
      next
    }
    
    if(length(dim(paramList[[x]])) == 3){
      
      tempList <- list()
      for(a in 1:Amax){
        tempList <- c(tempList, list(as.numeric(rep(NA, nosamples))))
      }
      names(tempList) <- paste0(names(paramList)[x], "_", 1:Amax)
      
    }else{
      
      tempList <- list(as.numeric(rep(NA, nosamples)))
      names(tempList) <- names(paramList)[x]
    }
    
    contList <- c(contList, tempList)
  }
  
  contCount <- length(contList)
  contNames <- names(contList)
  
  contList$est_var <- matrix(as.numeric(NA), nrow = contCount, ncol = nosamples, dimnames = list(contNames, NULL))
  contList$est_covar <- matrix(as.numeric(NA), nrow = contCount, ncol = nosamples, dimnames = list(contNames, NULL))
  
  
  #---------------------------------------------------------#
  # CALCULATE LTRE CONTRIBUTIONS PER SAMPLE - RANDOM DESIGN #
  #---------------------------------------------------------#
  
  for(i in 1:nosamples){
    
    ## Make lists of vital rates/population structure and of sensitivities
    dp_stoch_list <- list()
    sens_list <- list()
    for(x in 1:length(paramList)){
      
      # Skip lambda
      if(names(paramList)[x] == "lambda"){
        next
      }
      
      # Set time interval based on parameter
      if(names(paramList)[x] %in% c("Psi", "rho", "S0", "m0", "immPR", "Imm", "immPC")){
        tInt <- 2:Tmax
      }else{
        tInt <- 1:(Tmax-1)
      }
      
      # Expand age class if required and list relevant parameter estimates
      if(length(dim(paramList[[x]])) == 3){
        
        tempList <- list()
        tempListS <- list()
        
        for(a in 1:Amax){
          tempList <- c(tempList, list(paramList[[x]][i, a, tInt]))
          tempListS <- c(tempListS, list(sensList[[paste0("sens_", names(paramList)[x])]][i, a]))
        }
        names(tempList) <- paste0(names(paramList)[x], "_", 1:Amax)
        names(tempListS) <- paste0(names(paramList)[x], "_", 1:Amax)
      }else{
        
        tempList <- list(paramList[[x]][i, tInt])
        tempListS <- list(sensList[[paste0("sens_", names(paramList)[x])]][i])
        names(tempList) <- names(paramList)[x]
        names(tempListS) <- names(paramList)[x]
      }
      
      dp_stoch_list <- c(dp_stoch_list, tempList)
      sens_list <- c(sens_list, tempListS)
    }
    
    ## Convert parameter list to matrix
    dp_stoch <- do.call(cbind, dp_stoch_list)
    
    ## Check expanded parameter and sensitivity names and use a common order
    sensvec <- do.call(c, sens_list)
    if(anyDuplicated(colnames(dp_stoch)) || anyDuplicated(names(sensvec)) ||
       !setequal(colnames(dp_stoch), contNames) || !setequal(names(sensvec), contNames)){
      stop("Expanded parameter and sensitivity names do not match.")
    }
    dp_stoch <- dp_stoch[, contNames, drop = FALSE]
    sensvec <- sensvec[contNames]
    
    ## Derive process variances and covariances
    dp_varcov <- var(dp_stoch)
    
    ## Save total estimated (co)variance per parameter
    contList$est_var[,i] <- diag(dp_varcov)
    contList$est_covar[,i] <- rowSums(dp_varcov, na.rm = T)
    
    ## Calculate demographic contributions
    # NOTE: Here we multiply sensitivities and (co)variances
    
    cont.mat <- matrix(NA, nrow = length(sensvec), ncol = length(sensvec))
    for(k in 1:length(sensvec)){
      for(m in 1:length(sensvec)){
        cont.mat[k, m] <- dp_varcov[k, m]*sensvec[k]*sensvec[m]
      }
    }
    
    ## Summarise contributions (sum of variances and covariances)
    cont <- rowSums(cont.mat)
    names(cont) <- names(sensvec)
    
    ## Insert contributions into storage list
    for(x in 1:length(cont)){
      contList[[names(cont)[x]]][i] <- cont[x]
    }
    
  }
  
  ## Restructure results list
  contList <- list(cont = contList[1:contCount],
                   other = list(est_var = contList$est_var,
                                est_covar = contList$est_covar)
                   )
  
  #-------------------#
  # SUMMARIZE RESULTS #
  #-------------------#
  
  ## Check sum of contributions against variance in lambda
  contList$other$total.contSum <- rowSums(dplyr::bind_rows(contList$cont))
  quantile(contList$other$total.contSum, probs = probs)
  
  contList$other$tempvar_lambda <- matrixStats::rowVars(paramList$lambda[,1:(Tmax-1), drop = FALSE])
  quantile(contList$other$tempvar_lambda, probs = probs)
  
  
  ## Calculate summed contributions for age-specific parameters
  sumParams <- names(paramList)[sapply(paramList, function(x) length(dim(x)) == 3)] 
  
  for(x in 1:length(sumParams)){
    subList <- contList$cont[paste0(sumParams[x], "_", 1:Amax)]
    
    contList$cont$newSum <- rowSums(dplyr::bind_rows(subList))
    names(contList$cont)[which(names(contList$cont) == "newSum")] <- paste0(sumParams[x], "_sum")
  }
  
  
  ## Calculate summed contributions for adult survival and mortality
  for(x in intersect(sumParams, c("S", "mH", "mO"))){
    subList <- contList$cont[paste0(x, "_", 2:Amax)]
    
    contList$cont$newSum <- rowSums(dplyr::bind_rows(subList))
    names(contList$cont)[which(names(contList$cont) == "newSum")] <- paste0(x, "_adult")
  }
  
  
  ## Arrange results as dataframe
  contData <- melt(dplyr::bind_rows(contList$cont, .id = "column_label")) 
  contData <- contList$cont %>%
    dplyr::bind_rows() %>%
    tidyr::pivot_longer(cols = everything())
  
  contData <- cbind(contData, stringr::str_split_fixed(contData$name, "_", 2))
  colnames(contData) <- c("Variable", "Contribution", "Parameter", "AgeClass")
  
  contData$Parameter[contData$Variable == "N_tot"] <- "N_tot"
  contData$AgeClass[contData$Variable == "N_tot"] <- NA
  contData$AgeClass[which(contData$AgeClass == "")] <- NA
  
  
  ## Make posterior summaries
  contData_summary <- contData %>%
    dplyr::group_by(Variable) %>%
    dplyr::summarise(lCI = quantile(Contribution, probs[1]),
                     median = median(Contribution),
                     uCI = quantile(Contribution, probs[3]))
  
  ## Collect and return results
  
  results <- list(contList = contList,
                  contData = contData,
                  contData_summary = contData_summary,
                  Immigration = Immigration,
                  HazardRates = HazardRates)
  
  saveRDS(results, file = paste0("RandomLTRE", ifelse(Immigration == "perRecruit", "", paste0("_", Immigration)), ".rds"))
  
  return(results)
  
}
