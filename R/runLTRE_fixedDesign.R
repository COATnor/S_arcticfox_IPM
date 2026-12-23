#' Run fixed design transient life table response experiment (LTRE) for a pair of years
#'
#' @param paramSamples a list of lists containing posterior samples for all vital rates and
#' population-level quantities. The sublist "t" contains time-specific parameters
#' while the sublist "t_mean" contains time-average parameters. 
#' @param t_pair integer vector of length 2 specifying the indices of the two years
#' to compare in the analysis. 
#' @param Amax integer. Number of age classes. 
#' @param HazardRates logical. If TRUE (default), runs LTRE with respect to mortality 
#' hazard rates. If FALSE, runs LTRE with respect to survival probabilities. 
#' @param PopStructure logical. If TRUE (default), runs LTRE with respect to population 
#' proportions (n). If FALSE, runs LTRE with respect to age-specific population numbers (N).
#' @param save logical. If TRUE, saves the results as an .rds file. If FALSE (default) 
#' results are only returned in the console. 
#' @param Immigration character. Immigration parameterization: perCapita (default), absolute, or perRecruit.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#'
#' @return  a list of lists containing results of the LTRE analysis. Object 'contList' 
#' collects posterior distributions for all parameters' LTRE contributions (sublist 'cont'),
#' as well as some auxiliary quantities (variances, co-variances, sublist 'other') as lists.
#' Object 'contData' is a dataframe consisting of posterior distributions for all parameters'
#' LTRE contributions. Object 'contData_summary' contains posterior summaries (medians and 
#' credible intervals, 95\% by default) for the same information. 
#' @export
#'
#' @examples

runLTRE_fixedDesign <- function(paramSamples, t_pair, Amax, HazardRates = TRUE, PopStructure = TRUE, save = FALSE, CI = 0.95, Immigration = "perCapita"){

  #-------#
  # SETUP #
  #-------#
  
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  if(length(t_pair) != 2 || any(!is.finite(t_pair)) || t_pair[1] >= t_pair[2]){
    stop("t_pair must specify two distinct growth intervals in chronological order.")
  }
  
  Immigration <- match.arg(Immigration, c("perCapita", "absolute", "perRecruit"))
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
  
  contList$delta_lambda <- rep(NA, nosamples)
  contList$delta_loglambda <- rep(NA, nosamples)
  
  
  #------------------------------------------------#
  # CALCULATE SENSITIVITIES FOR RELEVANT YEAR PAIR #
  #------------------------------------------------#
  
  sensitivities <- calculateSensitivities(paramSamples = paramSamples,
                                          Amax = Amax,
                                          t_period = t_pair,
                                          CI = CI, Immigration = Immigration, HazardRates = HazardRates)
  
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
  
  
  #--------------------------------------------------------#
  # CALCULATE LTRE CONTRIBUTIONS PER SAMPLE - FIXED DESIGN #
  #--------------------------------------------------------#
  
  for(i in 1:nosamples){
    
    ## Make lists of vital rates/population structure and of sensitivities
    param_list <- list()
    sens_list <- list()
    
    for(x in 1:length(paramList)){
      
      # Skip lambda
      if(names(paramList)[x] == "lambda"){
        next
      }
      
      # Set time interval based on parameter
      if(names(paramList)[x] %in% c("Psi", "rho", "S0", "m0", "immPR", "Imm", "immPC")){
        tInt <- t_pair + 1
      }else{
        tInt <- t_pair
      }
      
      # Expand age class if required and list relevant parameter estimates
      if(length(dim(paramList[[x]])) == 3){
        
        tempList <- list()
        tempListS <- list()
        
        for(a in 1:Amax){
          tempList <- c(tempList, list(diff(paramList[[x]][i, a, tInt])))
          tempListS <- c(tempListS, list(sensList[[paste0("sens_", names(paramList)[x])]][i, a]))
        }
        names(tempList) <- paste0(names(paramList)[x], "_", 1:Amax)
        names(tempListS) <- paste0(names(paramList)[x], "_", 1:Amax)
      }else{
        
        tempList <- list(diff(paramList[[x]][i, tInt]))
        tempListS <- list(sensList[[paste0("sens_", names(paramList)[x])]][i])
        names(tempList) <- names(paramList)[x]
        names(tempListS) <- names(paramList)[x]
      }
      
      param_list <- c(param_list, tempList)
      sens_list <- c(sens_list, tempListS)
    }
    
    ## Convert parameter and sensitivity lists to vectors
    paramvec <- do.call(c, param_list)
    sensvec <- do.call(c, sens_list)
    
    ## Check expanded parameter and sensitivity names and use a common order
    if(anyDuplicated(names(paramvec)) || anyDuplicated(names(sensvec)) ||
       !setequal(names(paramvec), contNames) || !setequal(names(sensvec), contNames)){
      stop("Expanded parameter and sensitivity names do not match.")
    }
    paramvec <- paramvec[contNames]
    sensvec <- sensvec[contNames]
    
    ## Calculate and save change in lambda 
    contList$delta_lambda[i] <- diff(paramList$lambda[i, t_pair])
    contList$delta_loglambda[i] <- diff(log(paramList$lambda[i, t_pair]))
    

    ## Calculate demographic contributions
    # NOTE: Here we multiply sensitivities and parameter differences
    cont <- paramvec * sensvec
    names(cont) <- names(sensvec)
    
    ## Insert contributions into storage list
    for(x in 1:length(cont)){
      contList[[names(cont)[x]]][i] <- cont[x]
    }
    
  }
  
  ## Restructure results list
  contList <- list(cont = contList[1:contCount],
                   other = list(delta_lambda = contList$delta_lambda,
                                delta_loglambda = contList$delta_loglambda)
                   )
  
  #-------------------#
  # SUMMARIZE RESULTS #
  #-------------------#
  

  ## Check sum of contributions against change in lambda
  contList$other$total.contSum <- rowSums(dplyr::bind_rows(contList$cont))
  
  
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
                  HazardRates = HazardRates,
                  PopStructure = PopStructure)
  
  if(save){
    saveRDS(results, file = paste0("FixedLTRE_t", t_pair[1], "-t", t_pair[2], ifelse(Immigration == "perRecruit", "", paste0("_", Immigration)), ".rds"))
  }
  
  return(results)
}
