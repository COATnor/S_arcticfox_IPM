#' Plot age effects on reproductive parameters
#'
#' @param MCMC.samples an mcmc.list containing the output of the fitted IPM.
#' @param nim.data a list containing the input data for the model.
#' @param nim.constants a list containing the input constants for the model.
#' @param Amax integer. Number of age classes.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @param plotData logical. If TRUE (default), also plots raw data and empirical
#' means per age class.
#' @param rho.shift numeric. Shift in the litter size link function: 1 for
#' log(rho - 1) (default), 0 for log(rho) in earlier model fits.
#'
#' @return character vector of plot names. The plots themselves are saved
#' as pdf's in the subfolder "Plots".
#' @export
#'
#' @examples

plotIPM_ageEffects <- function(MCMC.samples, nim.data, nim.constants,
                               Amax, CI = 0.95, plotData = TRUE, rho.shift = 1){
  
  ## Check input arguments
  if(length(rho.shift) != 1 || !is.numeric(rho.shift) || !(rho.shift %in% c(0, 1))){
    stop("rho.shift must be 0 (log(rho)) or 1 (log(rho - 1)).")
  }
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  
  ## Create plot folder if not present
  if(!dir.exists("Plots")){dir.create("Plots")}
  
  #--------------------------------#
  # Make age-dependent predictions #
  #--------------------------------#
  
  ## Make vector of age indices for which to predict
  ageC <- seq(2, Amax, length.out = 100)
  
  ## Set up empty dataframe to store results
  agePred.data <- data.frame()
  
  ## Convert MCMC samples to matrix
  out.mat <- as.matrix(MCMC.samples)
  
  ## Set quantiles for posterior summaries
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  ## Make posterior predictions for age effects
  for(a in 1:length(ageC)){
    
    # Pregnancy rate
    Psi.pred <- out.mat[, "par.a"]*plogis(out.mat[, "par.b"]*(out.mat[, "par.c"] - ageC[a]))
    
    # Fetus number
    rho.pred <- rho.shift + exp(log(out.mat[, "mean.rho"]-rho.shift) + out.mat[, "a.eff1"]*ageC[a])
    
    # Assemble in temporary data frame
    data.temp <- rbind(quantile(Psi.pred, probs = probs),
                       quantile(rho.pred, probs = probs)) %>%
      as.data.frame() %>%
      dplyr::rename(lCI = 1, median = 2, uCI = 3) %>%
      dplyr::mutate(VitalRate = c("Pregnancy rate", "Fetus number"),
                    Age = ageC[a]-1)
    
    # Combine in main data frame
    agePred.data <- rbind(agePred.data, data.temp)
  }
  
  ## Define age class labels and plot colors
  age.labs <- c(seq_len(Amax-2), paste0(Amax-1, "+"))
  plot.colors <- c("#52BA88FF", "#BED68AFF")
  
  #----------------------#
  # Plot age predictions #
  #----------------------#
  
  ## Pregnancy rate
  p.Psi_age <- agePred.data %>%
    dplyr::filter(VitalRate == "Pregnancy rate") %>%
    ggplot(aes(x = Age)) +
    geom_line(aes(y = median), color = plot.colors[1]) +
    geom_ribbon(aes(ymin = lCI, ymax = uCI), fill = plot.colors[1], alpha = 0.5) +
    scale_x_continuous(breaks = 1:(Amax-1), labels = age.labs) +
    ylab("Pregnancy rate") + xlab("Age class") +
    theme_bw() + theme(panel.grid = element_blank())
  
  pdf("Plots/AgeEff_PregnancyRate_age.pdf", width = 5, height = 3.5)
  print(p.Psi_age)
  dev.off()
  
  ## Fetus number
  p.rho_age <- agePred.data %>%
    dplyr::filter(VitalRate == "Fetus number") %>%
    ggplot(aes(x = Age)) +
    geom_line(aes(y = median), color = plot.colors[2]) +
    geom_ribbon(aes(ymin = lCI, ymax = uCI), fill = plot.colors[2], alpha = 0.5) +
    scale_x_continuous(breaks = 1:(Amax-1), labels = age.labs) +
    ylab("Fetus number") + xlab("Age class") +
    theme_bw() + theme(panel.grid = element_blank())
  
  pdf("Plots/AgeEff_PlacentalScars_age.pdf", width = 5, height = 3.5)
  print(p.rho_age)
  dev.off()
  
  plotList <- c("Plots/AgeEff_PregnancyRate_age.pdf",
                "Plots/AgeEff_PlacentalScars_age.pdf")
  
  ## Optional: add raw data and empirical means per age class
  if(plotData){
    
    # Pregnancy rate
    P2.data <- data.frame(Preg = nim.data$P2, Age = nim.constants$P2_age-1) %>%
      dplyr::filter(Age > 0)
    P2.data.sum <- P2.data %>%
      dplyr::group_by(Age) %>%
      dplyr::summarise(Mean.Preg = mean(Preg, na.rm = TRUE), .groups = "drop")
    
    p.Psi_age_data <- p.Psi_age +
      geom_jitter(data = P2.data, aes(x = Age, y = Preg), color = viridis::magma(5)[3],
                  alpha = 0.2, height = 0.1, width = 0.2) +
      geom_point(data = P2.data.sum, aes(x = Age, y = Mean.Preg), color = viridis::magma(5)[3],
                 shape = 17, size = 2)
    
    pdf("Plots/AgeEff_PregnancyRate_age_P2Data.pdf", width = 5, height = 3.5)
    print(p.Psi_age_data)
    dev.off()
    
    # Fetus number
    P1.data <- data.frame(rho = nim.data$P1, Age = nim.constants$P1_age-1) %>%
      dplyr::filter(Age > 0)
    P1.data.sum <- P1.data %>%
      dplyr::group_by(Age) %>%
      dplyr::summarise(Mean.rho = mean(rho, na.rm = TRUE), .groups = "drop")
    
    p.rho_age_data <- p.rho_age +
      geom_point(data = P1.data, aes(x = Age, y = rho), color = viridis::magma(5)[3],
                 alpha = 0.3, position = position_jitter(w = 0.2, h = 0)) +
      geom_point(data = P1.data.sum, aes(x = Age, y = Mean.rho), color = viridis::magma(5)[3],
                 shape = 17, size = 2)
    
    pdf("Plots/AgeEff_PlacentalScars_age_P1Data.pdf", width = 5, height = 3.5)
    print(p.rho_age_data)
    dev.off()
    
    plotList <- c(plotList, "Plots/AgeEff_PregnancyRate_age_P2Data.pdf",
                  "Plots/AgeEff_PlacentalScars_age_P1Data.pdf")
  }
  
  ## Return list of plots
  return(plotList)
}
