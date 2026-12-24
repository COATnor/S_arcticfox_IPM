#' Summarize process variance and covariance contributions from a random design transient LTRE
#'
#' @param LTRE_results a list of lists containing results of a random design
#' transient LTRE.
#' @param paramSamples a list of lists containing posterior samples for all vital rates and
#' population-level quantities.
#' @param sensitivities a list of lists containing posterior samples for transient
#' sensitivities and elasticities.
#' @param Amax integer. Number of age classes.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @param AgeSpecificMortality logical. Whether to summarize all age classes instead of juveniles and adults.
#' @param save logical. If TRUE, saves posterior summaries as a .csv file.
#'
#' @return a dataframe of posterior summaries (medians and credible intervals) for
#' temporal parameter variance, sensitivity, contributions from own variance and
#' covariance with other parameters, and total and absolute total LTRE contributions.
#' @export
#'
#' @examples

summarizeLTRE_variance <- function(LTRE_results, paramSamples, sensitivities, Amax,
                                    CI = 0.95, AgeSpecificMortality = FALSE, save = FALSE){
  
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  
  if(!identical(LTRE_results$Immigration, sensitivities$Immigration)){
    stop("Immigration parameterization does not match that of the sensitivities.")
  }
  
  if(!identical(LTRE_results$HazardRates, sensitivities$HazardRates)){
    stop("Mortality reference condition does not match that of the sensitivities.")
  }
  
  ## Extract age-specific parameter contributions and temporal variance estimates
  contList <- LTRE_results$contList$cont
  paramNames <- names(contList)[!grepl("_(sum|adult)$", names(contList))]
  est_var <- LTRE_results$contList$other$est_var
  sensList <- sensitivities$sensitivity$samples
  
  if(anyDuplicated(rownames(est_var)) || !setequal(rownames(est_var), paramNames)){
    stop("Temporal variance names do not match LTRE parameters.")
  }
  
  
  ## Calculate posterior summaries for each parameter
  results <- data.frame()
  
  for(x in 1:length(paramNames)){
    
    # Identify parameter and age class
    varName <- paramNames[x]
    idx <- if(varName == "N_tot"){varName}else{strsplit(varName, "_")[[1]]}
    param <- idx[1]
    
    # Extract temporal variance and total LTRE contribution
    V <- est_var[varName, ]
    cont <- contList[[varName]]
    
    # Extract sensitivity
    if(length(idx) == 2){
      a <- as.numeric(idx[2])
      sens <- sensList[[paste0("sens_", param)]][, a]
      
      # Pool adult survival/mortality parameters if requested
      if(!AgeSpecificMortality & param %in% c("S", "mH", "mO") & a > 1){
        if(a > 2){next}
        
        # All adult age classes must share the same vital rate
        if(Amax > 2){
          for(b in 3:Amax){
            if(!isTRUE(all.equal(paramSamples$t[[param]][, 2, ], paramSamples$t[[param]][, b, ]))){
              stop("Adult survival/mortality rates are not shared across age classes. Use AgeSpecificMortality = TRUE.")
            }
          }
        }
        
        varName <- paste0(param, "_adult")
        sens <- rowSums(sensList[[paste0("sens_", param)]][, 2:Amax, drop = FALSE])
        cont <- contList[[varName]]
      }
    }else{
      sens <- sensList[[paste0("sens_", param)]]
    }
    
    # Calculate contributions from own variance and covariances with other parameters
    cont_var <- V*sens^2
    cont_covar <- cont - cont_var
    
    # Summarize posterior samples (all calculations before taking quantiles)
    data_temp <- cbind(TemporalVariance = V,
                        Sensitivity = sens,
                        VarianceContribution = cont_var,
                        CovarianceContribution = cont_covar,
                        TotalContribution = cont,
                        AbsoluteContribution = abs(cont))
    
    quantiles <- apply(data_temp, 2, quantile, probs = probs)
    dimnames(quantiles)[[1]] <- c("lCI", "median", "uCI")
    
    results <- rbind(results, cbind(data.frame(Variable = varName, Quantity = colnames(data_temp)),
                                     t(quantiles)))
  }
  
  
  rownames(results) <- NULL
  
  ## Save and return results
  if(save){
    write.csv(results, paste0("VarEst_VS_LTRECont", ifelse(LTRE_results$Immigration == "perRecruit", "", paste0("_", LTRE_results$Immigration)), ".csv"), row.names = FALSE)
  }
  
  return(results)
}
