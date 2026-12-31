#' Filter and reformat posterior samples for visualization and further analysis
#'
#' @param MCMC.samples an mcmc.list containing the output of the fitted IPM.  
#' @param Amax integer. Number of age classes. 
#' @param Tmax integer. Number of years in the analysis.
#' @param minYear integer. First year in the analysis. 
#'
#' @param rho.shift numeric. Shift in the litter size link function: 1 for
#' log(rho - 1) (default), 0 for log(rho) in earlier model fits.
#' @returns
#' @export
#'
#' @examples
#' 
processPosteriorSamples <- function(MCMC.samples, 
                                    Amax = Amax, Tmax = Tmax, 
                                    minYear = minYear, rho.shift = 1){
  
  ## Check input argument
  if(length(rho.shift) != 1 || !is.numeric(rho.shift) || !(rho.shift %in% c(0, 1))){
    stop("rho.shift must be 0 (log(rho)) or 1 (log(rho - 1)).")
  }
  
  ## Convert samples to matrix
  out.mat <- as.matrix(MCMC.samples)
  
  
  # Calculate derivative quantities #
  #---------------------------------#
  
  ## Average immigration rate (immigrants/local recruit)
  Mu.immPR <- rowMeans(out.mat[, paste0("Imm[", 2:Tmax, "]"), drop = FALSE]/out.mat[, paste0("R.tot[", 2:Tmax, "]"), drop = FALSE])
  out.mat <- cbind(out.mat, Mu.immPR)
  colnames(out.mat)[ncol(out.mat)] <- "Mu.immPR"
  
  ## Yearly immigration rate (immigrants/local recruits)
  for(t in 2:Tmax){
    immPR <- out.mat[, paste0("Imm[", t, "]")]/out.mat[, paste0("R.tot[", t, "]")]
    out.mat <- cbind(out.mat, immPR)
    colnames(out.mat)[ncol(out.mat)] <- paste0("immPR[", t, "]")
  }
  
  ## Average immigration rate (immigrants/initial population size)
  Mu.immPC <- rowMeans(out.mat[, paste0("Imm[", 2:Tmax, "]"), drop = FALSE]/out.mat[, paste0("N.tot[", 1:(Tmax-1), "]"), drop = FALSE])
  out.mat <- cbind(out.mat, Mu.immPC)
  colnames(out.mat)[ncol(out.mat)] <- "Mu.immPC"
  
  ## Yearly immigration rate (immigrants/initial population size)
  for(t in 2:Tmax){
    immPC <- out.mat[, paste0("Imm[", t, "]")]/out.mat[, paste0("N.tot[", t-1, "]")]
    out.mat <- cbind(out.mat, immPC)
    colnames(out.mat)[ncol(out.mat)] <- paste0("immPC[", t, "]")
  }
  
  ## Yearly immigration rate (immigrants/local population size)
  Nlocal <- out.mat[, paste0("N.tot[", 2:Tmax, "]"), drop = FALSE] - out.mat[, paste0("Imm[", 2:Tmax, "]"), drop = FALSE]
  immPL <- out.mat[, paste0("Imm[", 2:Tmax, "]"), drop = FALSE]/Nlocal
  immPL[which(Nlocal <= 0)] <- NA
  colnames(immPL) <- paste0("immPL[", 2:Tmax, "]")
  out.mat <- cbind(out.mat, immPL)
  
  ## Average immigration rate (immigrants/local population size)
  Mu.immPL <- rowMeans(immPL)
  out.mat <- cbind(out.mat, Mu.immPL)
  colnames(out.mat)[ncol(out.mat)] <- "Mu.immPL"
  
  ## Yearly survival -- if not present
  if(!("S[1, 1]" %in% colnames(out.mat))){
    for(t in 1:(Tmax-1)){
      Sa <- exp(- (out.mat[, paste0("mH[", 1:Amax, ", ", t, "]")] + out.mat[, paste0("mO[", 1:Amax, ", ", t, "]")]))
      out.mat <- cbind(out.mat, Sa)
      colnames(out.mat)[(ncol(out.mat) - Amax + 1):ncol(out.mat)] <- paste0("S[", 1:Amax, ", ", t, "]")
    }
  }
  
  ## Yearly denning survival -- if not present
  if(!("S0[1]" %in% colnames(out.mat))){
    for(t in 1:Tmax){
      S0 <- exp(-out.mat[, paste0("m0t[", t, "]")])
      out.mat <- cbind(out.mat, S0)
      colnames(out.mat)[ncol(out.mat)] <- paste0("S0[", t, "]")
    }
  }
  
  ## Yearly age-specific population proportions
  for(t in 1:Tmax){
    n <- out.mat[, paste0("N[", 1:Amax, ", ", t, "]"), drop = FALSE]/out.mat[, paste0("N.tot[", t, "]")]
    out.mat <- cbind(out.mat, n)
    colnames(out.mat)[(ncol(out.mat) - Amax + 1):ncol(out.mat)] <- paste0("n[", 1:Amax, ", ", t, "]")
  }
  
  ## Population growth rate
  for(t in 1:(Tmax-1)){
    lambda <- out.mat[, paste0("N.tot[", t+1, "]")]/out.mat[, paste0("N.tot[", t, "]")]
    out.mat <- cbind(out.mat, lambda)
    colnames(out.mat)[ncol(out.mat)] <- paste0("lambda[", t, "]")
  }
  
  
  ## Retain all-zero parameters (legitimate zeros may be used in downstream analyses)
  
  # Convert posterior sample matrix to dataframe #
  #----------------------------------------------#
  
  ## Reformat posterior samples as longitudinal dataframe
  results <- out.mat %>%
    as.data.frame() %>%
    dplyr::mutate(
      
      # Calculate average survival probabilities
      `Mu.S[1]` = exp(-(`Mu.mH[1]` + `Mu.mO[1]`)),
      `Mu.S[2]` = exp(-(`Mu.mH[2]` + `Mu.mO[2]`)),
      `Mu.S[3]` = exp(-(`Mu.mH[3]` + `Mu.mO[3]`)),
      `Mu.S[4]` = exp(-(`Mu.mH[4]` + `Mu.mO[4]`)),
      `Mu.S[5]` = exp(-(`Mu.mH[5]` + `Mu.mO[5]`)),
      
      # Calculate average pregnancy rates
      `Mu.Psi[2]` = par.a*plogis(par.b*(par.c - 2)),
      `Mu.Psi[3]` = par.a*plogis(par.b*(par.c - 3)),
      `Mu.Psi[4]` = par.a*plogis(par.b*(par.c - 4)),
      `Mu.Psi[5]` = par.a*plogis(par.b*(par.c - 5)),
      
      # Calculate average litter sizes
      `Mu.rho[2]` = rho.shift + exp(log(mean.rho-rho.shift) + a.eff1*(2)),
      `Mu.rho[3]` = rho.shift + exp(log(mean.rho-rho.shift) + a.eff1*(3)),
      `Mu.rho[4]` = rho.shift + exp(log(mean.rho-rho.shift) + a.eff1*(4)),
      `Mu.rho[5]` = rho.shift + exp(log(mean.rho-rho.shift) + a.eff1*(5)),
      
      # Add sample ID          
      SampleID = 1:nrow(as.matrix(MCMC.samples))) %>%
    
    tidyr::pivot_longer(cols = -SampleID) %>%
    dplyr::rename(Parameter = name,
                  Value = value)
  
  ## Extract and add age and year information
  idx.data <- data.frame(cbind(unique(results$Parameter), stringr::str_extract_all(unique(results$Parameter), pattern = "\\d+", simplify = TRUE))) %>%
    dplyr::rename("Parameter" = "X1",
                  "Idx1" = "X2", 
                  "Idx2" = "X3") %>%
    
    dplyr::mutate(Idx1 = as.numeric(ifelse(Idx1 %in% c("", 0), NA, Idx1)),
                  Idx2 = as.numeric(ifelse(Idx2 %in% c("", 0), NA, Idx2)),
                  YearIdx = dplyr::case_when(!is.na(Idx2) ~ Idx2,
                                             !is.na(Idx1) & !grepl("Mu", Parameter) ~ Idx1),
                  AgeIdx = dplyr::case_when(!is.na(Idx2) ~ Idx1, 
                                            !is.na(Idx1) & grepl("Mu", Parameter) ~ Idx1),
                  Year = YearIdx + minYear - 1,
                  Age = ifelse(AgeIdx == Amax, paste0(Amax-1, "+"), AgeIdx-1),
                  ParamName = stringr::word(Parameter, 1, sep = "\\["))
  
  
  results <- results %>%
    dplyr::left_join(idx.data, by = "Parameter")
  
  
  # Summarize posterior samples #
  #-----------------------------#
  
  ## Make dataframe of posterior summaries
  results.sum <- results %>%
    dplyr::group_by(Parameter, Year, Age, ParamName) %>%
    dplyr::summarise(median = median(Value, na.rm = TRUE),
                     lCI = quantile(Value, probs = 0.025, na.rm = TRUE),
                     uCI = quantile(Value, probs = 0.975, na.rm = TRUE),
                     .groups = "keep") %>%
    dplyr::ungroup()
  
  ## Make dataframe containing population proportions
  Ntot.data <- results %>%
    dplyr::filter(ParamName == "N.tot") %>%
    dplyr::select(SampleID, Value, Year) %>%
    dplyr::rename(Ntot = Value)
  
  Btot.data <- results %>%
    dplyr::filter(ParamName == "B.tot") %>%
    dplyr::select(SampleID, Value, Year) %>%
    dplyr::rename(Btot = Value)
  
  results.pp <- results %>%
    dplyr::filter(ParamName %in% c("B", "N")) %>%
    dplyr::left_join(Ntot.data, by = c("Year", "SampleID")) %>%
    dplyr::left_join(Btot.data, by = c("Year", "SampleID")) %>%
    dplyr::mutate(prop = dplyr::case_when(ParamName == "N" ~ Value / Ntot,
                                          ParamName == "B" ~ Value / Btot)) %>%
    dplyr::group_by(Parameter, Year, Age, ParamName) %>%
    dplyr::summarise(median = median(prop, na.rm = TRUE),
                     lCI = quantile(prop, probs = 0.025, na.rm = TRUE),
                     uCI = quantile(prop, probs = 0.975, na.rm = TRUE),
                     .groups = "keep") %>%
    dplyr::ungroup()
  
  
  ## Assemble and return processed posterior data
  postData <- list(
    sampleMat = out.mat,
    sampleData = results,
    sampleSummaryData = results.sum,
    sampleSummaryData_pp = results.pp
  )
  
  return(postData)
}