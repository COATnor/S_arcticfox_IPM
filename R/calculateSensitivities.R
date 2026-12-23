#' Calculate transient sensitivities and elasticities
#'
#' @param paramSamples a list of lists containing posterior samples for all vital rates and
#' population-level quantities.
#' @param Amax integer. Number of age classes. 
#' @param t_period integer vector. Optional argument for specifying the years
#' to use for calculating sensitivities. 
#' @param Immigration character. Immigration parameterization: perCapita (default), absolute, or perRecruit.
#' @param HazardRates logical. If TRUE (default), evaluates shared sensitivities at the mean mortality hazards.
#' If FALSE, evaluates them at the mean survival probabilities.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @return a list of lists containing posterior samples for transient 
#' sensitivities and elasticities for all vital rate parameters as well as
#' population structure (n) and population sizes per age class (N). 
#' 
#' @export
#'
#' @examples

calculateSensitivities <- function(paramSamples, Amax, t_period = NULL, CI = 0.95, Immigration = "perCapita", HazardRates = TRUE){
  
  Immigration <- match.arg(Immigration, c("perCapita", "absolute", "perRecruit"))
  if(!is.logical(HazardRates) || length(HazardRates) != 1 || is.na(HazardRates)){
    stop("HazardRates must be TRUE or FALSE.")
  }
  
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  
  #----------------------------------------#
  # CALCULATION OF TRANSIENT SENSITIVITIES #
  #----------------------------------------#
  
  ## Check parameter names and census-to-census intervals
  if(anyDuplicated(names(paramSamples$t)) || anyDuplicated(names(paramSamples$t_mean)) ||
     !setequal(names(paramSamples$t), names(paramSamples$t_mean))){
    stop("Time-specific and time-average parameter names do not match.")
  }
  if(!is.null(t_period)){
    if(!length(t_period) || any(!is.finite(t_period)) || any(t_period != as.integer(t_period)) ||
       any(!t_period %in% seq_len(ncol(paramSamples$t$lambda))) || anyDuplicated(t_period)){
      stop("t_period must contain distinct indices of growth intervals (1 to Tmax-1).")
    }
  }
  
  ## Unpack objects from parameter list
  if(is.null(t_period)){
    for(i in 1:length(paramSamples$t_mean)){
      assign(names(paramSamples$t_mean)[i], 
             paramSamples$t_mean[[i]])
    } 
  }else{
    for(i in 1:length(paramSamples$t_mean)){
      
      paramName <- names(paramSamples$t_mean)[i]
      t_offset <- ifelse(paramName %in% c("Psi", "rho", "S0", "m0", "immPR", "Imm", "immPC"), 1, 0)
      
      focalParam <- paramSamples$t[[paramName]]
      
      if(length(dim(focalParam)) > 2){
        focalParam_mean <- apply(focalParam[, , t_period + t_offset, drop = FALSE], c(1, 2), mean)
      }else{
        focalParam_mean <- rowMeans(focalParam[, t_period + t_offset, drop = FALSE])
      }
      assign(paramName, focalParam_mean)
    } 
  }
  
  
  ## Select immigration parameter and its dependence on local recruitment
  imm.param <- switch(Immigration, perRecruit = "immPR", absolute = "Imm", perCapita = "immPC")
  imm.factor <- if(Immigration == "perRecruit"){1 + immPR}else{rep(1, length(lambda))}
  
  ## Reference survival probabilities implied by the mean mortality hazards
  S_haz <- exp(-(mH + mO))
  S0_haz <- exp(-m0)
  
  ## Use the selected reference for parameters shared by both LTRE formulations
  S_ref <- if(HazardRates){S_haz}else{S}
  S0_ref <- if(HazardRates){S0_haz}else{S0}
  
  ## Set sample number
  nosamples <- length(lambda)
  
  ## Set up list of arrays for storing transient sensitivities
  sensList <- list(
    sens_S = matrix(NA, nrow = nosamples, ncol = Amax),
    sens_mH = matrix(NA, nrow = nosamples, ncol = Amax),
    sens_mO = matrix(NA, nrow = nosamples, ncol = Amax),
    
    sens_Psi = matrix(NA, nrow = nosamples, ncol = Amax),
    sens_rho = matrix(NA, nrow = nosamples, ncol = Amax),
    
    sens_S0 = rep(NA, nosamples),
    sens_m0 = rep(NA, nosamples),
    
    sens_immPR = rep(NA, nosamples),
    
    sens_n = matrix(NA, nrow = nosamples, ncol = Amax),
    sens_N = matrix(NA, nrow = nosamples, ncol = Amax)
  )
  
  
  ## Calculate transient sensitivities for vital rates and population size/structure (evaluated at the temporal mean)
  
  for(i in 1:nosamples){
    for(a in 1:Amax){
      
      x <- ifelse(a < Amax, 1, 0)
      
      sensList$sens_S[i, a] <- n[i, a]*(1 + 0.5*Psi[i, a+x]*rho[i, a+x]*S0[i]*imm.factor[i])
      
      sensList$sens_mH[i, a] <- sensList$sens_mO[i, a] <- -S_haz[i, a]*n[i, a]*(1 + 0.5*Psi[i, a+x]*rho[i, a+x]*S0_haz[i]*imm.factor[i])
      
      
      # Reproductive sensitivities are indexed by age at t+1; survival is from t to t+1
      if(a == 1){
        sensList$sens_Psi[i, a] <- 0
        sensList$sens_rho[i, a] <- 0
      }else{
        
        if(a < Amax){
          sensList$sens_Psi[i, a] <- S_ref[i, a-1]*n[i, a-1]*0.5*rho[i, a]*S0_ref[i]*imm.factor[i]
          sensList$sens_rho[i, a] <- S_ref[i, a-1]*n[i, a-1]*0.5*Psi[i, a]*S0_ref[i]*imm.factor[i]
        }else{
          sensList$sens_Psi[i, a] <- (S_ref[i, a-1]*n[i, a-1] + S_ref[i, a]*n[i, a])*0.5*rho[i, a]*S0_ref[i]*imm.factor[i]
          sensList$sens_rho[i, a] <- (S_ref[i, a-1]*n[i, a-1] + S_ref[i, a]*n[i, a])*0.5*Psi[i, a]*S0_ref[i]*imm.factor[i]
        }
      }
      
      sensList$sens_n[i, a] <-   S_ref[i, a]*(1 + 0.5*Psi[i, a+x]*rho[i, a+x]*S0_ref[i]*imm.factor[i])
      if(Immigration == "perCapita"){
        sensList$sens_N[i, a] <- (sensList$sens_n[i, a] - (lambda[i] - immPC[i])) / (sum(N[i, 1:Amax]))
      }else{
        sensList$sens_N[i, a] <- (sensList$sens_n[i, a] - lambda[i]) / (sum(N[i, 1:Amax]))
      }
    } 
    
    sensList$sens_S0[i] <- sum(S[i, 1:(Amax-1)]*Psi[i, 2:Amax]*rho[i, 2:Amax]*n[i, 1:(Amax-1)], 
                               S[i, Amax]*Psi[i, Amax]*rho[i, Amax]*n[i, Amax])*0.5*imm.factor[i]
    
    sensList$sens_m0[i] <- -S0_haz[i]*sum(S_haz[i, 1:(Amax-1)]*Psi[i, 2:Amax]*rho[i, 2:Amax]*n[i, 1:(Amax-1)], 
                                         S_haz[i, Amax]*Psi[i, Amax]*rho[i, Amax]*n[i, Amax])*0.5*imm.factor[i]
    
    sensList$sens_immPR[i] <- sum(S_ref[i, 1:(Amax-1)]*Psi[i, 2:Amax]*rho[i, 2:Amax]*n[i, 1:(Amax-1)], 
                                 S_ref[i, Amax]*Psi[i, Amax]*rho[i, Amax]*n[i, Amax])*0.5*S0_ref[i]
  }
  
  
  ## Replace immigration sensitivity if immigration is independent of recruitment
  if(Immigration == "absolute"){
    sensList$sens_immPR <- 1/N_tot
    sensList$sens_N_tot <- -Imm/N_tot^2
  }
  if(Immigration == "perCapita"){
    sensList$sens_immPR <- rep(1, nosamples)
  }
  names(sensList)[names(sensList) == "sens_immPR"] <- paste0("sens_", imm.param)
  
  
  ## Get posterior summaries for transient sensitivities
  postSum_sens <- data.frame()
  
  for(i in 1:length(sensList)){
    
    if(is.matrix(sensList[[i]])){
      
      # Extract quantiles for age-specific parameters
      quantiles <- apply(sensList[[i]], 2, stats::quantile, probs = probs)
      dimnames(quantiles)[[1]] <- c("lCI", "median", "uCI")
      
      data_temp <- cbind(data.frame(Parameter = names(sensList[i]), AgeClass = 1:Amax), t(quantiles))
      
      # Extract quantiles for sensitivities summed over age classes
      sum_temp <- cbind(data.frame(Parameter = names(sensList[i]), AgeClass = "summed"), 
                        t(quantile(rowSums(sensList[[i]]), probs = probs)))
      colnames(sum_temp)[3:5] <- c("lCI", "median", "uCI")
      
      data_temp <- rbind(data_temp, sum_temp)
      
      # Extract quantiles for adult survival and mortality
      if(names(sensList)[i] %in% c("sens_S", "sens_mH", "sens_mO")){
        adult_temp <- cbind(data.frame(Parameter = names(sensList[i]), AgeClass = "adult"),
                            t(quantile(rowSums(sensList[[i]][, 2:Amax, drop = FALSE]), probs = probs)))
        colnames(adult_temp)[3:5] <- c("lCI", "median", "uCI")
        data_temp <- rbind(data_temp, adult_temp)
      }
      
      # Merge into storage data frame
      postSum_sens <- rbind(postSum_sens, data_temp)
      
    }else{
      
      # Extract quantiles for age-specific parameters
      quantiles <- quantile(sensList[[i]], probs = probs)
      names(quantiles) <- c("lCI", "median", "uCI")
      
      data_temp <- cbind(data.frame(Parameter = names(sensList[i]), AgeClass = NA), t(quantiles))
      
      # Merge into storage data frame
      postSum_sens <- rbind(postSum_sens, data_temp)
    }
  }
  
  
  #---------------------------------------#
  # CALCULATION OF TRANSIENT ELASTICITIES #
  #---------------------------------------#
  
  ## Calculate transient elasiticities for vital rates and population size/structure (evaluated at the temporal mean)
  elasList <- list(
    elas_S = sensList$sens_S*(S/lambda),
    elas_mH = sensList$sens_mH*(mH/lambda),
    elas_mO = sensList$sens_mO*(mO/lambda),
    
    elas_Psi = sensList$sens_Psi*(Psi/lambda),
    elas_rho = sensList$sens_rho*(rho/lambda),
    
    elas_S0 = sensList$sens_S0*(S0/lambda),
    elas_m0 = sensList$sens_m0*(m0/lambda),
    
    elas_immPR = sensList[[paste0("sens_", imm.param)]]*(get(imm.param)/lambda),
    
    elas_n = sensList$sens_n*(n/lambda),
    elas_N = sensList$sens_N*(N/lambda)
  )
  
  
  names(elasList)[names(elasList) == "elas_immPR"] <- paste0("elas_", imm.param)
  if(Immigration == "absolute"){
    elasList$elas_N_tot <- sensList$sens_N_tot*(N_tot/lambda)
  }
  
  
  ## Get posterior summaries for transient elasticities
  postSum_elas <- data.frame()
  
  for(i in 1:length(elasList)){
    
    if(is.matrix(elasList[[i]])){
      
      # Extract quantiles for age-specific parameters
      quantiles <- apply(elasList[[i]], 2, stats::quantile, probs = probs)
      dimnames(quantiles)[[1]] <- c("lCI", "median", "uCI")
      
      data_temp <- cbind(data.frame(Parameter = names(elasList[i]), AgeClass = 1:Amax), t(quantiles))
      
      # Extract quantiles for elasitivities summed over age classes
      sum_temp <- cbind(data.frame(Parameter = names(elasList[i]), AgeClass = "summed"), 
                        t(quantile(rowSums(elasList[[i]]), probs = probs)))
      colnames(sum_temp)[3:5] <- c("lCI", "median", "uCI")
      
      data_temp <- rbind(data_temp, sum_temp)
      
      # Extract quantiles for adult survival and mortality
      if(names(elasList)[i] %in% c("elas_S", "elas_mH", "elas_mO")){
        adult_temp <- cbind(data.frame(Parameter = names(elasList[i]), AgeClass = "adult"),
                            t(quantile(rowSums(elasList[[i]][, 2:Amax, drop = FALSE]), probs = probs)))
        colnames(adult_temp)[3:5] <- c("lCI", "median", "uCI")
        data_temp <- rbind(data_temp, adult_temp)
      }
      
      # Merge into storage data frame
      postSum_elas <- rbind(postSum_elas, data_temp)
      
    }else{
      
      # Extract quantiles for age-specific parameters
      quantiles <- quantile(elasList[[i]], probs = probs)
      names(quantiles) <- c("lCI", "median", "uCI")
      
      data_temp <- cbind(data.frame(Parameter = names(elasList[i]), AgeClass = NA), t(quantiles))
      
      # Merge into storage data frame
      postSum_elas <- rbind(postSum_elas, data_temp)
    }
  }
  
  
  #-----------------------------------------------#
  # OPTIONAL: PLOT SENSITIVITIES AND ELASTICITIES #
  #-----------------------------------------------#
  
  
  #-----------------------------------------------------------------------------
  
  ## Save and return results
  sensResults <- list(sensitivity = list(samples = sensList, 
                                         summaries = postSum_sens),
                      elasticity = list(samples = elasList,
                                        summaries = postSum_elas),
                      Immigration = Immigration,
                      HazardRates = HazardRates)
  
  if(is.null(t_period)){
    saveRDS(sensResults, file = paste0("Sensitivities", ifelse(Immigration == "perRecruit", "", paste0("_", Immigration)), ".rds"))
  }
  
  return(sensResults)
  
}
